//! Round-4 Pure Index Calculus HECDLP solver suite on general ordinary non-special
//! genus-2 Jacobians `Jac(C_2)(F_p)` (`|B| < 0.50 * sqrt(r)` enforced on every solve,
//! zero non-IC methods, zero random or sequential group-walk target descent in Round-4 arms):
//! - **Frozen Round-3 Pure-IC Champions (`PR #7586` baselines)**:
//!   1. `Frozen-R3-OddGray-SpanningTree-IC` (`PairwiseInvTable` + Odd Gray + 1-Level `L(3 D_inf)` + `SpanningTree` + `ScalarB1`)
//!   2. `Frozen-R3-FusedEvenGrayPade-BW4-IC` (`R3-L2` 1D Even Gray-Padé + 1-Level `L(3 D_inf)` + `SpanningTree` + `FrozenR3BlockB4`)
//!   3. `Frozen-R3-Dcap3-BW4-IC` (`R3-L4a` Odd Gray + 1-Level `L(3 D_inf)` + `FrozenDcap3LpOnly` + `FrozenR3BlockB4`)
//! - **Round-4 Pure-IC Candidate Leads (`R4-L1..R4-L4`)**:
//!   4. `Lead-R4-L2-TwoLevelTreeDescent-IC` (`LazyAnchorInvCache` + Odd Gray Pellet Sieve + **R4-L2 2-Level Algebraic `L(4 D_inf)`/`1LP` Tree Target Descent** + `R4L3MarkowitzSge` + `R4L4DelayedBlockB8`)
//!   5. `Lead-R4-L3-BiGrayEvenPade-SGE-IC` (**R4-L3 2D Bi-Gray Split-Even Padé Sieve** + **Exact Reverse-Backsubstituted Markowitz SGE** + **R4-L2 2-Level Tree Descent** + `DelayedBlockB4`)
//!   6. `Lead-R4-L4-BiGray-SGE-BW8-Delayed-IC` (**2D Bi-Gray Split-Even Padé Sieve** + **Markowitz SGE** + **CSR Delayed-Reduction `b = 8` Block Wiedemann** + **R4-L2 2-Level Tree Descent**)
//!   7. `Lead-R4-L4-OrderFree-UnimodSGE-BW8-IC` (`r = None`: **Unimodular `+-1` Markowitz SGE over `Z` + `U1024` CRT** certifying `ord(D_1)` + **Markowitz SGE + Delayed `b = 8` Block Wiedemann** + **R4-L2 2-Level Tree Descent**)
//! - Plus `solve_multi_target_pure_ic_r4` for `K in {1, 4, 16, 32}` Known-Order and Order-Free (`r = None`)
//!   zero-walk algebraic tree target descent, and `benchmark_identical_matrix_la_ablation` comparing
//!   all 5 `(ReduceStrategy x WiedemannMode)` pairs on the exact same harvested relation matrix.

use crate::bigray_even_sieve::SplitEvenModelG2;
use crate::curve::{CurveG2, DivisorG2};
use crate::field::{FieldTables, OpCount, Rng64};
use crate::invariants::validate_subgroup_security_invariants;
use crate::linalg::{
    build_full_fb_kernel_mod_r, certify_order_free_unimodular_sge_u1024_crt,
    solve_spanning_tree_single_target_mod_r, FactorBase, FullDiscreteLogKernel, LinalgTelemetry,
    ReduceStrategy, WiedemannMode, ZRelation,
};
use crate::tree_descent::{
    collect_odd_gray_pellet_sieve_relations, decompose_frozen_r3_l3dinf_one_level,
    decompose_r4_l2_two_level_algebraic_tree, LazyAnchorInvCache, PairwiseInvTable,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PureIcArmR4 {
    FrozenR3OddGraySpanningTreeIc,
    FrozenR3FusedEvenGrayPadeBw4Ic,
    FrozenR3Dcap3Bw4Ic,
    LeadR4L2TwoLevelTreeDescentIc,
    LeadR4L3BiGrayEvenPadeSgeIc,
    LeadR4L4BiGraySgeBw8DelayedIc,
    LeadR4L4OrderFreeUnimodSgeBw8Ic,
}

impl PureIcArmR4 {
    pub const fn name(self) -> &'static str {
        match self {
            Self::FrozenR3OddGraySpanningTreeIc => "Frozen-R3-OddGray-SpanningTree-IC",
            Self::FrozenR3FusedEvenGrayPadeBw4Ic => "Frozen-R3-FusedEvenGrayPade-BW4-IC",
            Self::FrozenR3Dcap3Bw4Ic => "Frozen-R3-Dcap3-BW4-IC",
            Self::LeadR4L2TwoLevelTreeDescentIc => "Lead-R4-L2-TwoLevelTreeDescent-IC",
            Self::LeadR4L3BiGrayEvenPadeSgeIc => "Lead-R4-L3-BiGrayEvenPade-SGE-IC",
            Self::LeadR4L4BiGraySgeBw8DelayedIc => "Lead-R4-L4-BiGray-SGE-BW8-Delayed-IC",
            Self::LeadR4L4OrderFreeUnimodSgeBw8Ic => "Lead-R4-L4-OrderFree-UnimodSGE-BW8-IC",
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct PureIcOutcomeR4 {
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
    pub two_core_cols: usize,
    pub reduced_rows: usize,
    pub reduced_cols: usize,
    pub sge_eliminated_pivots: usize,
    pub block_width_used: usize,
    pub known_places: usize,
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
pub struct MultiTargetOutcomeR4 {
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
    pub two_core_cols: usize,
    pub reduced_cols: usize,
    pub sge_eliminated_pivots: usize,
    pub block_width_used: usize,
    pub seq_spmv_passes: u64,
    pub setup_ops: OpCount,
    pub rel_ops: OpCount,
    pub la_ops: OpCount,
    pub descent_ops: OpCount,
    pub verify_ops: OpCount,
    pub total_ops: OpCount,
}

#[derive(Clone, Debug, Default)]
pub struct LaVariantStats {
    pub label: &'static str,
    pub verified: bool,
    pub recovered_d: Option<u64>,
    pub two_core_cols: usize,
    pub reduced_cols: usize,
    pub sge_eliminated_pivots: usize,
    pub block_width_used: usize,
    pub matrix_nnz: usize,
    pub seq_spmv_passes: u64,
    pub reduce_ops: OpCount,
    pub wiedemann_ops: OpCount,
    pub total_la_ops: OpCount,
}

#[derive(Clone, Debug, Default)]
pub struct IdenticalMatrixLaAblationRow {
    pub p: u64,
    pub r: u64,
    pub fb_cols: usize,
    pub raw_relations: usize,
    pub variants: Vec<LaVariantStats>,
}

#[inline]
fn sub_sqrt_fb_budget(p: u64, r_opt: Option<u64>, c_scale: f64, has_reg: bool) -> usize {
    let base = ((p as f64).sqrt() * c_scale).ceil() as usize;
    if let Some(r) = r_opt {
        let cap =
            (((r as f64).sqrt() * 0.45).floor() as usize).saturating_sub(usize::from(has_reg));
        base.min(cap).max(8)
    } else {
        // Order-Free sub-sqrt scaling (`|B| / sqrt(r) < 0.45` across all `p >= 251` with `h <= 8`,
        // while keeping `|B|^3 / p` high enough for rich `1LP` collisions up to `p = 16411`):
        let safe_scale = if p <= 521 {
            c_scale.min(2.2)
        } else if p <= 2081 {
            c_scale.min(2.7)
        } else {
            c_scale.min(3.0)
        };
        (((p as f64).sqrt() * safe_scale).ceil() as usize).max(10)
    }
}

fn record_tel(
    out: &mut PureIcOutcomeR4,
    fb: &FactorBase,
    rels_len: usize,
    tel: &LinalgTelemetry,
    known_places: usize,
) {
    out.lp_vertices = fb.total_lp_vertices();
    out.relations = rels_len;
    out.two_core_cols = tel.two_core_cols;
    out.reduced_rows = tel.reduced_rows;
    out.reduced_cols = tel.reduced_cols;
    out.sge_eliminated_pivots = tel.sge_eliminated_pivots;
    out.block_width_used = tel.block_width_used;
    out.known_places = known_places;
    out.matrix_nnz = tel.nnz;
    out.max_row_weight = tel.max_row_weight;
    out.avg_row_weight_x100 = tel.avg_row_weight_x100;
    out.seq_spmv_passes = tel.seq_spmv_passes;
}

fn kernel_known_masks(kernel: &FullDiscreteLogKernel, fb: &FactorBase) -> (Vec<bool>, Vec<bool>) {
    let num_base = kernel.num_base;
    let num_lp = kernel.num_lp;
    let fb_mask: Vec<bool> = (0..fb.num_fb)
        .map(|c| kernel.known.get(c).copied().unwrap_or(false))
        .collect();
    let lp_mask: Vec<bool> = (0..=num_lp)
        .map(|id| {
            id >= 1
                && kernel
                    .known
                    .get(num_base + id - 1)
                    .copied()
                    .unwrap_or(false)
        })
        .collect();
    (fb_mask, lp_mask)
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

/// Coordinate-only single-target Round-4 Pure-IC HECDLP entrypoint (`secret d` NEVER passed in).
pub fn solve_pure_ic_r4(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r_or_none: Option<u64>,
    seed: u64,
    arm: PureIcArmR4,
) -> PureIcOutcomeR4 {
    if arm == PureIcArmR4::LeadR4L4OrderFreeUnimodSgeBw8Ic || r_or_none.is_none() {
        return run_order_free_single_target_r4(curve, d1, d2, seed);
    }
    let r = r_or_none.unwrap();

    let mut out = PureIcOutcomeR4 {
        arm: arm.name(),
        p: curve.p,
        supplied_r: Some(r),
        ..PureIcOutcomeR4::default()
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
        PureIcArmR4::FrozenR3OddGraySpanningTreeIc => {
            run_frozen_r3_odd_gray_spanning_tree_ic(curve, d1, d2, r, seed, &mut out)
        }
        PureIcArmR4::FrozenR3FusedEvenGrayPadeBw4Ic => {
            run_frozen_r3_fused_even_gray_pade_bw4_ic(curve, d1, d2, r, seed, &mut out)
        }
        PureIcArmR4::FrozenR3Dcap3Bw4Ic => {
            run_frozen_r3_dcap3_bw4_ic(curve, d1, d2, r, seed, &mut out)
        }
        PureIcArmR4::LeadR4L2TwoLevelTreeDescentIc => {
            run_r4_l2_two_level_tree_descent_ic(curve, d1, d2, r, seed, &mut out)
        }
        PureIcArmR4::LeadR4L3BiGrayEvenPadeSgeIc => run_r4_bigray_even_sge_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WiedemannMode::DelayedBlockB4,
            &mut out,
        ),
        PureIcArmR4::LeadR4L4BiGraySgeBw8DelayedIc => run_r4_bigray_even_sge_ic(
            curve,
            d1,
            d2,
            r,
            seed,
            WiedemannMode::R4L4DelayedBlockB8,
            &mut out,
        ),
        PureIcArmR4::LeadR4L4OrderFreeUnimodSgeBw8Ic => unreachable!(),
    }

    out.total_ops = out.setup_ops + out.rel_ops + out.la_ops + out.verify_ops;
    out
}

/// Frozen Round-3 Baseline 1 (`PR #7586`):
/// `PairwiseInvTable` + Odd Gray Sieve + 1-Level `L(3 D_inf)` + `SpanningTree` + `ScalarB1`.
fn run_frozen_r3_odd_gray_spanning_tree_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    out: &mut PureIcOutcomeR4,
) {
    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), 2.4, false);
    let mut fb = FactorBase::new(curve, max_fb, None, &tables, &mut out.setup_ops);
    let ratio = fb.assert_sub_sqrt_bound(r);
    out.fb_cols = fb.num_fb;
    out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;

    let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut out.setup_ops);
    let mut inv_cache = LazyAnchorInvCache::new(curve.p, &fb);
    let mut rng = Rng64::new(seed ^ 0xC3A9_F00D_7711_5533);
    let deg1_tot = fb.num_fb + fb.total_lp_vertices();
    let base_target = ((deg1_tot * 112) / 100) + 20;

    for attempt in 0..4usize {
        let target_rels = base_target + attempt * (fb.num_fb / 2 + 28);
        let (mut rels, _) = collect_odd_gray_pellet_sieve_relations(
            curve,
            &mut fb,
            &mut inv_cache,
            &tables,
            2,
            false,
            target_rels,
            &mut rng,
            &mut out.rel_ops,
        );

        let (active_fb, active_lp) =
            cascading_2core_masks(&rels, fb.num_fb, fb.total_lp_vertices());
        let gen_rows = decompose_frozen_r3_l3dinf_one_level(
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
        let tgt_rows = decompose_frozen_r3_l3dinf_one_level(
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

        let (d_opt, tel) = solve_spanning_tree_single_target_mod_r(
            curve,
            d1,
            d2,
            r,
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            WiedemannMode::ScalarB1,
            &mut rng,
            &mut out.verify_ops,
        );
        out.la_ops += tel.reduce_ops + tel.wiedemann_ops;
        record_tel(out, &fb, rels.len(), &tel, tel.reduced_cols);
        if let Some(d_hat) = d_opt {
            out.recovered_d = Some(d_hat);
            out.verified = true;
            return;
        }
    }
}

/// Frozen Round-3 Baseline 2 (`Lead-R3-L2`, `PR #7586`):
/// 1D Fused Split-Even Padé Sieve + `PairwiseInvTable` + 1-Level `L(3 D_inf)` + `SpanningTree` + `FrozenR3BlockB4`.
fn run_frozen_r3_fused_even_gray_pade_bw4_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    out: &mut PureIcOutcomeR4,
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
        let target_rels = base_target + attempt * (fb.num_fb / 2 + 28);
        let mut rels = even_model.collect_frozen_r3_even_gray_pade_relations(
            &fb,
            &tables,
            2,
            target_rels,
            &mut rng,
            &mut out.rel_ops,
        );
        let (active_fb, active_lp) =
            cascading_2core_masks(&rels, fb.num_fb, fb.total_lp_vertices());
        let gen_rows = decompose_frozen_r3_l3dinf_one_level(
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
        let tgt_rows = decompose_frozen_r3_l3dinf_one_level(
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

        let (d_opt, tel) = solve_spanning_tree_single_target_mod_r(
            curve,
            d1,
            d2,
            r,
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            WiedemannMode::FrozenR3BlockB4,
            &mut rng,
            &mut out.verify_ops,
        );
        out.la_ops += tel.reduce_ops + tel.wiedemann_ops;
        record_tel(out, &fb, rels.len(), &tel, tel.reduced_cols);
        if let Some(d_hat) = d_opt {
            out.recovered_d = Some(d_hat);
            out.verified = true;
            return;
        }
    }
}

/// Frozen Round-3 Baseline 3 (`Lead-R3-L4a`, `PR #7586`):
/// `PairwiseInvTable` + Odd Gray `Quad-1LP` Sieve + `FrozenDcap3LpOnly` + `FrozenR3BlockB4` + 1-Level `L(3 D_inf)`.
fn run_frozen_r3_dcap3_bw4_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    out: &mut PureIcOutcomeR4,
) {
    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), 2.4, false);
    let mut fb = FactorBase::new(curve, max_fb, None, &tables, &mut out.setup_ops);
    let ratio = fb.assert_sub_sqrt_bound(r);
    out.fb_cols = fb.num_fb;
    out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;

    let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut out.setup_ops);
    let mut inv_cache = LazyAnchorInvCache::new(curve.p, &fb);
    let mut rng = Rng64::new(seed ^ 0x7586_4444_B4B4_0001);
    let deg1_tot = fb.num_fb + fb.total_lp_vertices();
    let base_target = ((deg1_tot * 112) / 100) + 20;

    for attempt in 0..4usize {
        let target_rels = base_target + attempt * (fb.num_fb / 2 + 28);
        let (mut rels, quad_cols) = collect_odd_gray_pellet_sieve_relations(
            curve,
            &mut fb,
            &mut inv_cache,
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
        let gen_rows = decompose_frozen_r3_l3dinf_one_level(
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
            ReduceStrategy::FrozenDcap3LpOnly,
            WiedemannMode::FrozenR3BlockB4,
            &mut rng,
        ) else {
            continue;
        };
        out.la_ops += kernel.telemetry.reduce_ops + kernel.telemetry.wiedemann_ops;
        let known_cnt = kernel.known.iter().filter(|&&b| b).count();
        record_tel(out, &fb, rels.len(), &kernel.telemetry, known_cnt);

        let (k_fb, k_lp) = kernel_known_masks(&kernel, &fb);
        let tgt_rows = decompose_frozen_r3_l3dinf_one_level(
            curve,
            d2,
            &fb,
            &k_fb,
            &k_lp,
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

/// Lead R4-L2: `LazyAnchorInvCache` + Odd Gray Pellet Sieve + **2-Level Deterministic Algebraic
/// `L(4 D_inf)` / `1LP` Tree Target Descent** (`0` group walks!) + `R4L3MarkowitzSge` + `R4L4DelayedBlockB8`.
fn run_r4_l2_two_level_tree_descent_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    out: &mut PureIcOutcomeR4,
) {
    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), 2.4, false);
    let mut fb = FactorBase::new(curve, max_fb, None, &tables, &mut out.setup_ops);
    let ratio = fb.assert_sub_sqrt_bound(r);
    out.fb_cols = fb.num_fb;
    out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;

    let mut inv_cache = LazyAnchorInvCache::new(curve.p, &fb);
    let mut rng = Rng64::new(seed ^ 0xA402_2026_1144_88CC);
    let deg1_tot = fb.num_fb + fb.total_lp_vertices();
    let base_target = ((deg1_tot * 108) / 100) + 18;

    for attempt in 0..4usize {
        let target_rels = base_target + attempt * (fb.num_fb / 2 + 28);
        let (mut rels, quad_cols) = collect_odd_gray_pellet_sieve_relations(
            curve,
            &mut fb,
            &mut inv_cache,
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
        let gen_rows = decompose_r4_l2_two_level_algebraic_tree(
            curve,
            d1,
            &fb,
            &active_fb,
            &active_lp,
            &mut inv_cache,
            &tables,
            0,
            -1,
            2,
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
            ReduceStrategy::R4L3MarkowitzSge {
                max_deg: 3,
                max_fill: 4,
            },
            WiedemannMode::R4L4DelayedBlockB8,
            &mut rng,
        ) else {
            continue;
        };
        out.la_ops += kernel.telemetry.reduce_ops + kernel.telemetry.wiedemann_ops;
        let known_cnt = kernel.known.iter().filter(|&&b| b).count();
        record_tel(out, &fb, rels.len(), &kernel.telemetry, known_cnt);

        let (k_fb, k_lp) = kernel_known_masks(&kernel, &fb);
        let tgt_rows = decompose_r4_l2_two_level_algebraic_tree(
            curve,
            d2,
            &fb,
            &k_fb,
            &k_lp,
            &mut inv_cache,
            &tables,
            1,
            0,
            1,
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

/// Lead R4-L3 (`w_mode = DelayedBlockB4`) & Lead R4-L4a (`w_mode = R4L4DelayedBlockB8`):
/// **2D Bi-Gray Split-Even (`Y^2 = F_6(X)`) Division-Free Norm + Pellet-Prefiltered Padé Sieve**
/// + **Exact Reverse-Backsubstituted Markowitz SGE** (`weight <= 3`, `max_fill <= 4`)
/// + **CSR Row-Wise Delayed-Reduction `b = 8` / `b = 4` Block Wiedemann**
/// + **R4-L2 2-Level Deterministic Algebraic Tree Target Descent** (`0` group walks!).
fn run_r4_bigray_even_sge_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    w_mode: WiedemannMode,
    out: &mut PureIcOutcomeR4,
) {
    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let Ok(even_model) = SplitEvenModelG2::from_odd_curve(curve, &tables, &mut out.setup_ops)
    else {
        return;
    };
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), 3.0, true);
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

    let mut inv_cache = LazyAnchorInvCache::new(curve.p, &fb);
    let mut rng = Rng64::new(seed ^ 0xA403_B162_2026_8808);
    let base_net_target = ((fb.dense_base_cols() * 145) / 100) + 28;

    for attempt in 0..4usize {
        let target_net = base_net_target + attempt * (fb.dense_base_cols() / 2 + 24);
        let mut rels = even_model.collect_r4_l3_bigray_even_pade_relations(
            &fb,
            &tables,
            2,
            true,
            target_net,
            &mut rng,
            &mut out.rel_ops,
        );

        let (active_fb, active_lp) =
            cascading_2core_masks(&rels, fb.num_fb, fb.total_lp_vertices());
        let gen_rows = decompose_r4_l2_two_level_algebraic_tree(
            curve,
            d1,
            &fb,
            &active_fb,
            &active_lp,
            &mut inv_cache,
            &tables,
            0,
            -1,
            2,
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
            ReduceStrategy::R4L3MarkowitzSge {
                max_deg: 3,
                max_fill: 4,
            },
            w_mode,
            &mut rng,
        ) else {
            continue;
        };
        out.la_ops += kernel.telemetry.reduce_ops + kernel.telemetry.wiedemann_ops;
        let known_cnt = kernel.known.iter().filter(|&&b| b).count();
        record_tel(out, &fb, rels.len(), &kernel.telemetry, known_cnt);

        let (k_fb, k_lp) = kernel_known_masks(&kernel, &fb);
        let tgt_rows = decompose_r4_l2_two_level_algebraic_tree(
            curve,
            d2,
            &fb,
            &k_fb,
            &k_lp,
            &mut inv_cache,
            &tables,
            1,
            0,
            1,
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

/// Lead R4-L4b Single-Target Order-Free (`r = None`):
/// Certifies `ord(D_1) = r_hat` via **Unimodular `+-1` Markowitz SGE over `Z` + `U1024` CRT**
/// and recovers `d_hat` via **Markowitz SGE + Delayed `b = 8` Block Wiedemann + R4-L2 2-Level Tree Descent**
/// (`0` group walks!).
fn run_order_free_single_target_r4(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    seed: u64,
) -> PureIcOutcomeR4 {
    let mut out = PureIcOutcomeR4 {
        arm: PureIcArmR4::LeadR4L4OrderFreeUnimodSgeBw8Ic.name(),
        p: curve.p,
        supplied_r: None,
        ..PureIcOutcomeR4::default()
    };

    if d1.is_identity()
        || !curve.is_valid_divisor(d1, &mut out.setup_ops)
        || !curve.is_valid_divisor(d2, &mut out.setup_ops)
    {
        out.total_ops = out.setup_ops;
        return out;
    }

    let mt = solve_multi_target_pure_ic_r4(curve, d1, &[*d2], None, seed);
    out.certified_r = mt.certified_r;
    out.recovered_d = mt.recovered_ds.first().copied().flatten();
    out.verified = mt.all_verified;
    out.fb_cols = mt.fb_cols;
    out.fb_over_sqrt_r_x1000 = mt.fb_over_sqrt_r_x1000;
    out.group_steps = mt.group_steps;
    out.two_core_cols = mt.two_core_cols;
    out.reduced_cols = mt.reduced_cols;
    out.sge_eliminated_pivots = mt.sge_eliminated_pivots;
    out.block_width_used = mt.block_width_used;
    out.seq_spmv_passes = mt.seq_spmv_passes;
    out.setup_ops = mt.setup_ops;
    out.rel_ops = mt.rel_ops + mt.descent_ops;
    out.la_ops = mt.la_ops;
    out.verify_ops = mt.verify_ops;
    out.total_ops = mt.total_ops;
    out
}

/// Lead R4-L4 Multi-Target Pure-IC Solver (`K in {1, 4, 16, 32}`, Known-Order OR Order-Free `r = None`):
/// - One cold **R4-L3 2D Bi-Gray Split-Even Padé Sieve** (`1LP`-collision-first),
/// - Optional **Order-Free (`r = None`) Unimodular `+-1` Markowitz SGE over `Z` + `U1024` CRT** certifying `ord(D_1)`,
/// - Programmatic `|B| / sqrt(r) < 0.50` assertion + subgroup security invariants check,
/// - One cold **Markowitz SGE + CSR Delayed-Reduction `b = 8` Block Wiedemann** full discrete-log kernel,
/// - Zero-walk **R4-L2 2-Level Deterministic Algebraic Tree Target Descent** per target `Q_k` (`0` group walks!).
pub fn solve_multi_target_pure_ic_r4(
    curve: &CurveG2,
    d1: &DivisorG2,
    targets: &[DivisorG2],
    r_or_none: Option<u64>,
    seed: u64,
) -> MultiTargetOutcomeR4 {
    let order_free = r_or_none.is_none();
    let mut out = MultiTargetOutcomeR4 {
        mode_label: if order_free {
            "Lead-R4-L4-OrderFree-UnimodSGE-BW8-MultiTarget"
        } else {
            "Lead-R4-L4-KnownOrder-SGE-BW8-MultiTarget"
        },
        p: curve.p,
        num_targets: targets.len(),
        order_free,
        recovered_ds: vec![None; targets.len()],
        ..MultiTargetOutcomeR4::default()
    };

    if targets.is_empty()
        || d1.is_identity()
        || !curve.is_valid_divisor(d1, &mut out.setup_ops)
        || targets
            .iter()
            .any(|q| !curve.is_valid_divisor(q, &mut out.setup_ops))
    {
        out.total_ops = out.setup_ops;
        return out;
    }

    if let Some(r_in) = r_or_none {
        if validate_subgroup_security_invariants(curve.p, curve.invariants.jacobian_order, r_in)
            .is_err()
        {
            out.total_ops = out.setup_ops;
            return out;
        }
        if !curve
            .harley_scalar_mul(d1, r_in, &mut out.setup_ops)
            .is_identity()
            || targets.iter().any(|q| {
                !curve
                    .harley_scalar_mul(q, r_in, &mut out.setup_ops)
                    .is_identity()
            })
        {
            out.total_ops = out.setup_ops;
            return out;
        }
        out.certified_r = Some(r_in);
    }

    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let Ok(even_model) = SplitEvenModelG2::from_odd_curve(curve, &tables, &mut out.setup_ops)
    else {
        out.total_ops = out.setup_ops;
        return out;
    };
    let c_scale = 3.0;
    let max_fb = sub_sqrt_fb_budget(curve.p, r_or_none, c_scale, true);
    let fb = FactorBase::new(
        curve,
        max_fb,
        Some((even_model.x0, even_model.y0)),
        &tables,
        &mut out.setup_ops,
    );
    out.fb_cols = fb.dense_base_cols();
    if let Some(r_in) = r_or_none {
        let ratio = fb.assert_sub_sqrt_bound(r_in);
        out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;
    }

    let mut inv_cache = LazyAnchorInvCache::new(curve.p, &fb);
    let mut rng = Rng64::new(seed ^ 0xA404_C277_3232_2026);
    let base_net_target = ((fb.dense_base_cols() * 150) / 100) + 32;

    let mut built_kernel: Option<(FullDiscreteLogKernel, u64)> = None;
    for attempt in 0..4usize {
        let target_net = base_net_target + attempt * (fb.dense_base_cols() / 2 + 28);
        let mut rels = even_model.collect_r4_l3_bigray_even_pade_relations(
            &fb,
            &tables,
            2,
            true,
            target_net,
            &mut rng,
            &mut out.rel_ops,
        );

        let (active_fb, active_lp) =
            cascading_2core_masks(&rels, fb.num_fb, fb.total_lp_vertices());
        let gen_rows = decompose_r4_l2_two_level_algebraic_tree(
            curve,
            d1,
            &fb,
            &active_fb,
            &active_lp,
            &mut inv_cache,
            &tables,
            0,
            -1,
            2,
            &mut out.rel_ops,
        );
        if gen_rows.is_empty() {
            continue;
        }
        rels.extend(gen_rows);

        let r_work = if let Some(r_known) = out.certified_r {
            r_known
        } else {
            let Some(r_hat) = certify_order_free_unimodular_sge_u1024_crt(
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
            if validate_subgroup_security_invariants(
                curve.p,
                curve.invariants.jacobian_order,
                r_hat,
            )
            .is_err()
            {
                continue;
            }
            if targets.iter().any(|q| {
                !curve
                    .harley_scalar_mul(q, r_hat, &mut out.verify_ops)
                    .is_identity()
            }) {
                out.total_ops =
                    out.setup_ops + out.rel_ops + out.la_ops + out.descent_ops + out.verify_ops;
                return out;
            }
            let ratio = fb.assert_sub_sqrt_bound(r_hat);
            out.fb_over_sqrt_r_x1000 = (ratio * 1000.0).round() as u64;
            out.certified_r = Some(r_hat);
            r_hat
        };

        if let Some(kernel) = build_full_fb_kernel_mod_r(
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            r_work,
            ReduceStrategy::R4L3MarkowitzSge {
                max_deg: 3,
                max_fill: 4,
            },
            WiedemannMode::R4L4DelayedBlockB8,
            &mut rng,
        ) {
            out.la_ops += kernel.telemetry.reduce_ops + kernel.telemetry.wiedemann_ops;
            out.two_core_cols = kernel.telemetry.two_core_cols;
            out.reduced_cols = kernel.telemetry.reduced_cols;
            out.sge_eliminated_pivots = kernel.telemetry.sge_eliminated_pivots;
            out.block_width_used = kernel.telemetry.block_width_used;
            out.seq_spmv_passes += kernel.telemetry.seq_spmv_passes;
            built_kernel = Some((kernel, r_work));
            break;
        }
    }

    let Some((kernel, _r_work)) = built_kernel else {
        out.total_ops = out.setup_ops + out.rel_ops + out.la_ops + out.descent_ops + out.verify_ops;
        return out;
    };

    let (k_fb, k_lp) = kernel_known_masks(&kernel, &fb);
    for (idx, q) in targets.iter().enumerate() {
        if q.is_identity() {
            out.recovered_ds[idx] = Some(0);
            continue;
        }
        if q == d1 {
            out.recovered_ds[idx] = Some(1);
            continue;
        }
        let tgt_rows = decompose_r4_l2_two_level_algebraic_tree(
            curve,
            q,
            &fb,
            &k_fb,
            &k_lp,
            &mut inv_cache,
            &tables,
            1,
            0,
            1,
            &mut out.descent_ops,
        );
        for tr in &tgt_rows {
            if let Some(d_hat) = kernel.evaluate_target_relation(tr, &mut out.descent_ops) {
                let check = curve.harley_scalar_mul(d1, d_hat, &mut out.verify_ops);
                if &check == q {
                    out.recovered_ds[idx] = Some(d_hat);
                    break;
                }
            }
        }
    }

    out.all_verified = out.recovered_ds.iter().all(Option::is_some);
    out.total_ops = out.setup_ops + out.rel_ops + out.la_ops + out.descent_ops + out.verify_ops;
    out
}

/// Apples-to-Apples Identical-Matrix Linear Algebra Ablation:
/// Harvests ONE single fixed relation set `(rels, tgt_rows)` on `(curve, d1, d2, r)` and runs all
/// 5 `(ReduceStrategy x WiedemannMode)` pairs on that EXACT SAME relation matrix!
pub fn benchmark_identical_matrix_la_ablation(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
) -> IdenticalMatrixLaAblationRow {
    let mut dummy = OpCount::ZERO;
    let tables = FieldTables::new_counted(curve.p, &mut dummy);
    let even_model =
        SplitEvenModelG2::from_odd_curve(curve, &tables, &mut dummy).expect("split-even model");
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), 3.0, true);
    let fb = FactorBase::new(
        curve,
        max_fb,
        Some((even_model.x0, even_model.y0)),
        &tables,
        &mut dummy,
    );
    let _ = fb.assert_sub_sqrt_bound(r);

    let mut inv_cache = LazyAnchorInvCache::new(curve.p, &fb);
    let mut rng = Rng64::new(seed ^ 0xAB1A_7104_2026_0008);
    let base_net = ((fb.dense_base_cols() * 165) / 100) + 36;
    let mut rels = Vec::new();
    let mut tgt_rows = Vec::new();
    for attempt in 0..4usize {
        let target_net = base_net + attempt * (fb.dense_base_cols() / 2 + 28);
        let mut cand_rels = even_model.collect_r4_l3_bigray_even_pade_relations(
            &fb, &tables, 2, true, target_net, &mut rng, &mut dummy,
        );
        let (active_fb, active_lp) =
            cascading_2core_masks(&cand_rels, fb.num_fb, fb.total_lp_vertices());
        let gen_rows = decompose_r4_l2_two_level_algebraic_tree(
            curve,
            d1,
            &fb,
            &active_fb,
            &active_lp,
            &mut inv_cache,
            &tables,
            0,
            -1,
            2,
            &mut dummy,
        );
        let cand_tgt = decompose_r4_l2_two_level_algebraic_tree(
            curve,
            d2,
            &fb,
            &active_fb,
            &active_lp,
            &mut inv_cache,
            &tables,
            1,
            0,
            2,
            &mut dummy,
        );
        if gen_rows.is_empty() || cand_tgt.is_empty() {
            continue;
        }
        cand_rels.extend(gen_rows);
        let mut probe_rng = Rng64::new(seed ^ 0x55AA_7733_9911_BBCC);
        if let Some(probe_k) = build_full_fb_kernel_mod_r(
            &cand_rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            r,
            ReduceStrategy::R4L3MarkowitzSge {
                max_deg: 3,
                max_fill: 4,
            },
            WiedemannMode::R4L4DelayedBlockB8,
            &mut probe_rng,
        ) {
            let ok = cand_tgt.iter().any(|tr| {
                let mut eops = OpCount::ZERO;
                probe_k
                    .evaluate_target_relation(tr, &mut eops)
                    .is_some_and(|dh| &curve.harley_scalar_mul(d1, dh, &mut eops) == d2)
            });
            if ok {
                rels = cand_rels;
                tgt_rows = cand_tgt;
                break;
            }
        }
    }

    let configs: [(&'static str, ReduceStrategy, WiedemannMode); 5] = [
        (
            "Frozen-R3-Dcap3+ScalarB1",
            ReduceStrategy::FrozenDcap3LpOnly,
            WiedemannMode::ScalarB1,
        ),
        (
            "Frozen-R3-Dcap3+BlockB4",
            ReduceStrategy::FrozenDcap3LpOnly,
            WiedemannMode::FrozenR3BlockB4,
        ),
        (
            "R4-L3-MarkowitzSGE+FrozenBlockB4",
            ReduceStrategy::R4L3MarkowitzSge {
                max_deg: 3,
                max_fill: 4,
            },
            WiedemannMode::FrozenR3BlockB4,
        ),
        (
            "R4-L3-MarkowitzSGE+DelayedBlockB4",
            ReduceStrategy::R4L3MarkowitzSge {
                max_deg: 3,
                max_fill: 4,
            },
            WiedemannMode::DelayedBlockB4,
        ),
        (
            "R4-L4-MarkowitzSGE+DelayedBlockB8",
            ReduceStrategy::R4L3MarkowitzSge {
                max_deg: 3,
                max_fill: 4,
            },
            WiedemannMode::R4L4DelayedBlockB8,
        ),
    ];

    let mut variants = Vec::with_capacity(configs.len());
    for (label, strat, wm) in configs {
        let mut sub_rng = Rng64::new(seed ^ 0x55AA_7733_9911_BBCC);
        let mut st = LaVariantStats {
            label,
            ..LaVariantStats::default()
        };
        if let Some(kernel) = build_full_fb_kernel_mod_r(
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            r,
            strat,
            wm,
            &mut sub_rng,
        ) {
            st.two_core_cols = kernel.telemetry.two_core_cols;
            st.reduced_cols = kernel.telemetry.reduced_cols;
            st.sge_eliminated_pivots = kernel.telemetry.sge_eliminated_pivots;
            st.block_width_used = kernel.telemetry.block_width_used;
            st.matrix_nnz = kernel.telemetry.nnz;
            st.seq_spmv_passes = kernel.telemetry.seq_spmv_passes;
            st.reduce_ops = kernel.telemetry.reduce_ops;
            st.wiedemann_ops = kernel.telemetry.wiedemann_ops;
            st.total_la_ops = kernel.telemetry.reduce_ops + kernel.telemetry.wiedemann_ops;
            for tr in &tgt_rows {
                let mut eval_ops = OpCount::ZERO;
                if let Some(d_hat) = kernel.evaluate_target_relation(tr, &mut eval_ops) {
                    let mut v_ops = OpCount::ZERO;
                    let check = curve.harley_scalar_mul(d1, d_hat, &mut v_ops);
                    if &check == d2 {
                        st.verified = true;
                        st.recovered_d = Some(d_hat);
                        break;
                    }
                }
            }
        }
        variants.push(st);
    }

    IdenticalMatrixLaAblationRow {
        p: curve.p,
        r,
        fb_cols: fb.dense_base_cols(),
        raw_relations: rels.len(),
        variants,
    }
}

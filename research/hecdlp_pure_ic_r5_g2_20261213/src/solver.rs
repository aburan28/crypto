//! Round-5 Pure Index Calculus HECDLP solver suite on general ordinary non-special
//! genus-2 Jacobians `Jac(C_2)(F_p)` across 8 prime rungs up to `p = 32771` (`>30`-bit `r`,
//! `|B| < 0.50 * sqrt(r)` enforced on every solve, zero non-IC methods, `0` group-walk steps):
//! - **Frozen Round-4 Pure-IC Champions (`PR #8101` baselines)**:
//!   1. `Frozen-R4-BiGray-SGE-DelayedB4-IC`
//!   2. `Frozen-R4-BiGray-SGE-DelayedB8-IC`
//! - **Round-5 Pure-IC Candidate Leads (`R5-L1 .. R5-L4`)**:
//!   3. `Lead-R5-L2-2Hit1LP-Contract-SignSplitB4-IC`
//!   4. `Lead-R5-L1L3-2Hit1LP-SignSplit-BW8-IC`
//!   5. `Lead-R5-L1L3-2Hit1LP-SignSplit-BW16-IC`
//!   6. `Lead-R5-L4-OrderFree-2Hit1LP-UnimodSGE-U1024-IC` (`r = None`, up to `p = 32771`!)

use crate::bigray_even_sieve::SplitEvenModelG2;
use crate::curve::{CurveG2, DivisorG2};
use crate::field::{FieldTables, OpCount, Rng64};
use crate::invariants::validate_subgroup_security_invariants;
use crate::linalg::{
    benchmark_sign_split_vs_generic_spmv, build_full_fb_kernel_mod_r,
    certify_order_free_unimodular_sge_u1024_crt, FactorBase, FullDiscreteLogKernel,
    LinalgTelemetry, ReduceStrategy, SignSplitSpmvBenchRow, SparseRow, WiedemannMode, ZRelation,
};
use crate::tree_descent::{decompose_r4_l2_two_level_algebraic_tree, LazyAnchorInvCache};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PureIcArmR5 {
    FrozenR4BiGraySgeDelayedB4Ic,
    FrozenR4BiGraySgeDelayedB8Ic,
    LeadR5L2TwoHit1LpContractSignSplitB4Ic,
    LeadR5L1L3SignSplitDelayedBw8Ic,
    LeadR5L1L3SignSplitDelayedBw16Ic,
    LeadR5L4OrderFreeUnimodSgeSignSplitIc,
}

impl PureIcArmR5 {
    pub const fn name(self) -> &'static str {
        match self {
            Self::FrozenR4BiGraySgeDelayedB4Ic => "Frozen-R4-BiGray-SGE-DelayedB4-IC",
            Self::FrozenR4BiGraySgeDelayedB8Ic => "Frozen-R4-BiGray-SGE-DelayedB8-IC",
            Self::LeadR5L2TwoHit1LpContractSignSplitB4Ic => {
                "Lead-R5-L2-2Hit1LP-Contract-SignSplitB4-IC"
            }
            Self::LeadR5L1L3SignSplitDelayedBw8Ic => "Lead-R5-L1L3-2Hit1LP-SignSplit-BW8-IC",
            Self::LeadR5L1L3SignSplitDelayedBw16Ic => "Lead-R5-L1L3-2Hit1LP-SignSplit-BW16-IC",
            Self::LeadR5L4OrderFreeUnimodSgeSignSplitIc => {
                "Lead-R5-L4-OrderFree-2Hit1LP-UnimodSGE-U1024-IC"
            }
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct PureIcOutcomeR5 {
    pub arm: &'static str,
    pub p: u64,
    pub supplied_r: Option<u64>,
    pub certified_r: Option<u64>,
    pub recovered_d: Option<u64>,
    pub verified: bool,
    pub fb_cols: usize,
    pub fb_over_sqrt_r_x1000: u64,
    pub group_steps: u64,
    pub relations: usize,
    pub two_core_cols: usize,
    pub one_lp_contracted: usize,
    pub reduced_rows: usize,
    pub reduced_cols: usize,
    pub sge_eliminated_pivots: usize,
    pub unit_nnz: usize,
    pub heavy_nnz: usize,
    pub block_width_used: usize,
    pub seq_spmv_passes: u64,
    pub spmv_fmul_saved: u64,
    pub mod_reductions_saved: u64,
    pub setup_ops: OpCount,
    pub rel_ops: OpCount,
    pub la_ops: OpCount,
    pub verify_ops: OpCount,
    pub total_ops: OpCount,
}

#[derive(Clone, Debug, Default)]
pub struct MultiTargetOutcomeR5 {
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
    pub one_lp_contracted: usize,
    pub reduced_cols: usize,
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
pub struct LaVariantStatsR5 {
    pub label: &'static str,
    pub verified: bool,
    pub recovered_d: Option<u64>,
    pub two_core_cols: usize,
    pub one_lp_contracted: usize,
    pub reduced_cols: usize,
    pub sge_pivots: usize,
    pub block_width: usize,
    pub nnz: usize,
    pub unit_nnz: usize,
    pub spmv_passes: u64,
    pub spmv_fmul_saved: u64,
    pub mod_reductions_saved: u64,
    pub reduce_ops: OpCount,
    pub wiedemann_ops: OpCount,
    pub total_la_ops: OpCount,
}

#[derive(Clone, Debug, Default)]
pub struct IdenticalMatrixR5AblationRow {
    pub p: u64,
    pub r: u64,
    pub fb_cols: usize,
    pub raw_relations: usize,
    pub spmv_bench: SignSplitSpmvBenchRow,
    pub variants: Vec<LaVariantStatsR5>,
}

#[inline]
fn sub_sqrt_fb_budget(p: u64, r_opt: Option<u64>, c_scale: f64, has_reg: bool) -> usize {
    let base = ((p as f64).sqrt() * c_scale).ceil() as usize;
    if let Some(r) = r_opt {
        let cap =
            (((r as f64).sqrt() * 0.45).floor() as usize).saturating_sub(usize::from(has_reg));
        base.min(cap).max(8)
    } else {
        let safe_scale = if p <= 521 {
            c_scale.min(2.2)
        } else if p <= 2081 {
            c_scale.min(2.7)
        } else if p <= 16411 {
            c_scale.min(3.0)
        } else {
            c_scale.min(2.9)
        };
        (((p as f64).sqrt() * safe_scale).ceil() as usize).max(10)
    }
}

fn record_tel(out: &mut PureIcOutcomeR5, rels_len: usize, tel: &LinalgTelemetry) {
    out.relations = rels_len;
    out.two_core_cols = tel.two_core_cols;
    out.one_lp_contracted = tel.one_lp_contracted;
    out.reduced_rows = tel.reduced_rows;
    out.reduced_cols = tel.reduced_cols;
    out.sge_eliminated_pivots = tel.sge_eliminated_pivots;
    out.unit_nnz = tel.unit_nnz;
    out.heavy_nnz = tel.heavy_nnz;
    out.block_width_used = tel.block_width_used;
    out.seq_spmv_passes = tel.seq_spmv_passes;
    out.spmv_fmul_saved = tel.spmv_fmul_saved;
    out.mod_reductions_saved = tel.mod_reductions_saved;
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

/// Coordinate-only single-target Round-5 Pure-IC HECDLP entrypoint (`secret d` NEVER passed in).
pub fn solve_pure_ic_r5(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r_or_none: Option<u64>,
    seed: u64,
    arm: PureIcArmR5,
) -> PureIcOutcomeR5 {
    if arm == PureIcArmR5::LeadR5L4OrderFreeUnimodSgeSignSplitIc || r_or_none.is_none() {
        return run_order_free_single_target_r5(curve, d1, d2, seed);
    }
    let r = r_or_none.unwrap();

    let mut out = PureIcOutcomeR5 {
        arm: arm.name(),
        p: curve.p,
        supplied_r: Some(r),
        ..PureIcOutcomeR5::default()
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

    let (strategy, w_mode, c_scale) = match arm {
        PureIcArmR5::FrozenR4BiGraySgeDelayedB4Ic => (
            ReduceStrategy::R4L3MarkowitzSge {
                max_deg: 3,
                max_fill: 4,
            },
            WiedemannMode::DelayedBlockB4,
            if curve.p >= 32771 { 3.2 } else { 3.0 },
        ),
        PureIcArmR5::FrozenR4BiGraySgeDelayedB8Ic => (
            ReduceStrategy::R4L3MarkowitzSge {
                max_deg: 3,
                max_fill: 4,
            },
            WiedemannMode::R4L4DelayedBlockB8,
            if curve.p >= 32771 { 3.2 } else { 3.0 },
        ),
        PureIcArmR5::LeadR5L2TwoHit1LpContractSignSplitB4Ic => (
            ReduceStrategy::R5TwoHit1LpContractMarkowitzSge {
                max_deg: 4,
                max_fill: 4,
            },
            WiedemannMode::R5SignSplitDelayedBlockB4,
            if curve.p >= 32771 { 3.2 } else { 3.0 },
        ),
        PureIcArmR5::LeadR5L1L3SignSplitDelayedBw8Ic => (
            ReduceStrategy::R5TwoHit1LpContractMarkowitzSge {
                max_deg: 4,
                max_fill: 4,
            },
            WiedemannMode::R5SignSplitDelayedBlockB8,
            if curve.p >= 32771 { 3.2 } else { 3.0 },
        ),
        PureIcArmR5::LeadR5L1L3SignSplitDelayedBw16Ic => (
            ReduceStrategy::R5TwoHit1LpContractMarkowitzSge {
                max_deg: 4,
                max_fill: 4,
            },
            WiedemannMode::R5SignSplitDelayedBlockB16,
            if curve.p >= 32771 { 3.2 } else { 3.0 },
        ),
        PureIcArmR5::LeadR5L4OrderFreeUnimodSgeSignSplitIc => unreachable!(),
    };

    run_bigray_even_sge_r5_ic(curve, d1, d2, r, seed, strategy, w_mode, c_scale, &mut out);
    out.total_ops = out.setup_ops + out.rel_ops + out.la_ops + out.verify_ops;
    out
}

#[allow(clippy::too_many_arguments)]
fn run_bigray_even_sge_r5_ic(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
    strategy: ReduceStrategy,
    w_mode: WiedemannMode,
    c_scale: f64,
    out: &mut PureIcOutcomeR5,
) {
    let tables = FieldTables::new_counted(curve.p, &mut out.setup_ops);
    let Ok(even_model) = SplitEvenModelG2::from_odd_curve(curve, &tables, &mut out.setup_ops)
    else {
        return;
    };
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), c_scale, true);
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
    let mut rng = Rng64::new(seed ^ 0xA505_B162_2026_1616);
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
            strategy,
            w_mode,
            &mut rng,
        ) else {
            continue;
        };
        out.la_ops += kernel.telemetry.reduce_ops + kernel.telemetry.wiedemann_ops;
        record_tel(out, rels.len(), &kernel.telemetry);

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

fn run_order_free_single_target_r5(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    seed: u64,
) -> PureIcOutcomeR5 {
    let mut out = PureIcOutcomeR5 {
        arm: PureIcArmR5::LeadR5L4OrderFreeUnimodSgeSignSplitIc.name(),
        p: curve.p,
        supplied_r: None,
        ..PureIcOutcomeR5::default()
    };

    if d1.is_identity()
        || !curve.is_valid_divisor(d1, &mut out.setup_ops)
        || !curve.is_valid_divisor(d2, &mut out.setup_ops)
    {
        out.total_ops = out.setup_ops;
        return out;
    }

    let mt = solve_multi_target_pure_ic_r5(curve, d1, &[*d2], None, seed);
    out.certified_r = mt.certified_r;
    out.recovered_d = mt.recovered_ds.first().copied().flatten();
    out.verified = mt.all_verified;
    out.fb_cols = mt.fb_cols;
    out.fb_over_sqrt_r_x1000 = mt.fb_over_sqrt_r_x1000;
    out.group_steps = mt.group_steps;
    out.two_core_cols = mt.two_core_cols;
    out.one_lp_contracted = mt.one_lp_contracted;
    out.reduced_cols = mt.reduced_cols;
    out.block_width_used = mt.block_width_used;
    out.seq_spmv_passes = mt.seq_spmv_passes;
    out.setup_ops = mt.setup_ops;
    out.rel_ops = mt.rel_ops + mt.descent_ops;
    out.la_ops = mt.la_ops;
    out.verify_ops = mt.verify_ops;
    out.total_ops = mt.total_ops;
    out
}

/// Round-5 Multi-Target Pure-IC Solver (`K in {1, 4, 16, 32}`, Known-Order OR Order-Free `r = None`,
/// up to `p = 16411` and `p = 32771`):
/// 2D Bi-Gray Split-Even Padé + 2-Hit `1LP` Collision-Graph Contraction + Unimodular `+-1` `Z`-SGE
/// `U1024`/`U2048` CRT + Sign-Split Zero-Mul CSR Delayed Block Wiedemann + Zero-Walk 2-Level Tree Descent.
pub fn solve_multi_target_pure_ic_r5(
    curve: &CurveG2,
    d1: &DivisorG2,
    targets: &[DivisorG2],
    r_or_none: Option<u64>,
    seed: u64,
) -> MultiTargetOutcomeR5 {
    let order_free = r_or_none.is_none();
    let mut out = MultiTargetOutcomeR5 {
        mode_label: if order_free {
            "Lead-R5-L4-OrderFree-2Hit1LP-UnimodSGE-MultiTarget"
        } else {
            "Lead-R5-L2-KnownOrder-2Hit1LP-SignSplit-MultiTarget"
        },
        p: curve.p,
        num_targets: targets.len(),
        order_free,
        recovered_ds: vec![None; targets.len()],
        ..MultiTargetOutcomeR5::default()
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
    let c_scale = if curve.p >= 32771 { 3.2 } else { 3.0 };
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
    let mut rng = Rng64::new(seed ^ 0xA505_C277_3232_2026);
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
            ReduceStrategy::R5TwoHit1LpContractMarkowitzSge {
                max_deg: 4,
                max_fill: 4,
            },
            WiedemannMode::R5SignSplitDelayedBlockB4,
            &mut rng,
        ) {
            out.la_ops += kernel.telemetry.reduce_ops + kernel.telemetry.wiedemann_ops;
            out.two_core_cols = kernel.telemetry.two_core_cols;
            out.one_lp_contracted = kernel.telemetry.one_lp_contracted;
            out.reduced_cols = kernel.telemetry.reduced_cols;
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

/// Apples-to-Apples Round-5 Identical-Matrix LA & Sign-Split `SpMV` Ablation across 5 variants
/// on ONE fixed harvested relation matrix per prime!
pub fn benchmark_identical_matrix_r5_la_ablation(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    seed: u64,
) -> IdenticalMatrixR5AblationRow {
    let mut dummy = OpCount::ZERO;
    let tables = FieldTables::new_counted(curve.p, &mut dummy);
    let even_model =
        SplitEvenModelG2::from_odd_curve(curve, &tables, &mut dummy).expect("split-even model");
    let c_scale = if curve.p >= 32771 { 3.2 } else { 3.0 };
    let max_fb = sub_sqrt_fb_budget(curve.p, Some(r), c_scale, true);
    let fb = FactorBase::new(
        curve,
        max_fb,
        Some((even_model.x0, even_model.y0)),
        &tables,
        &mut dummy,
    );
    let _ = fb.assert_sub_sqrt_bound(r);

    let mut inv_cache = LazyAnchorInvCache::new(curve.p, &fb);
    let mut rng = Rng64::new(seed ^ 0xAB1A_0005_2026_0016);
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
            ReduceStrategy::R5TwoHit1LpContractMarkowitzSge {
                max_deg: 4,
                max_fill: 4,
            },
            WiedemannMode::R5SignSplitDelayedBlockB4,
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

    // Build a direct sparse matrix of the harvested pure-FB + 1LP contracted rows to microbenchmark
    // Generic CSR `SpMV` vs Round-5 Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction `b = 16` `SpMV`:
    let num_base = fb.dense_base_cols();
    let total_vars = num_base + fb.total_lp_vertices();
    let mut spmv_rows: Vec<SparseRow> = Vec::new();
    for rel in &rels {
        if rel.t_mult != 0 {
            continue;
        }
        let mut terms = Vec::with_capacity(rel.base_terms.len() + rel.lp_terms.len());
        for &(c, m) in &rel.base_terms {
            let v = crate::linalg::i64_mod_r(m, r);
            if v != 0 {
                terms.push((c, v));
            }
        }
        for &(lp_id, m) in &rel.lp_terms {
            let v = crate::linalg::i64_mod_r(m, r);
            if v != 0 {
                terms.push(((num_base as u32) + lp_id - 1, v));
            }
        }
        terms.sort_unstable_by_key(|x| x.0);
        if !terms.is_empty() {
            spmv_rows.push((terms, crate::linalg::i64_mod_r(rel.rhs_mult, r)));
        }
    }
    let spmv_bench = benchmark_sign_split_vs_generic_spmv(curve.p, &spmv_rows, total_vars, r, seed);

    let configs: [(&'static str, ReduceStrategy, WiedemannMode); 5] = [
        (
            "Frozen-R3-Dcap3+ScalarB1",
            ReduceStrategy::FrozenDcap3LpOnly,
            WiedemannMode::ScalarB1,
        ),
        (
            "Frozen-R4-SGE+DelayedB4",
            ReduceStrategy::R4L3MarkowitzSge {
                max_deg: 3,
                max_fill: 4,
            },
            WiedemannMode::DelayedBlockB4,
        ),
        (
            "Frozen-R4-SGE+DelayedB8",
            ReduceStrategy::R4L3MarkowitzSge {
                max_deg: 3,
                max_fill: 4,
            },
            WiedemannMode::R4L4DelayedBlockB8,
        ),
        (
            "R5-2Hit1LP-SGE+SignSplitB4",
            ReduceStrategy::R5TwoHit1LpContractMarkowitzSge {
                max_deg: 4,
                max_fill: 4,
            },
            WiedemannMode::R5SignSplitDelayedBlockB4,
        ),
        (
            "R5-2Hit1LP-SGE+SignSplitB16",
            ReduceStrategy::R5TwoHit1LpContractMarkowitzSge {
                max_deg: 4,
                max_fill: 4,
            },
            WiedemannMode::R5SignSplitDelayedBlockB16,
        ),
    ];

    let mut variants = Vec::with_capacity(configs.len());
    for (label, strat, wm) in configs {
        let mut sub_rng = Rng64::new(seed ^ 0x55AA_7733_9911_BBCC);
        let mut st = LaVariantStatsR5 {
            label,
            ..LaVariantStatsR5::default()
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
            st.one_lp_contracted = kernel.telemetry.one_lp_contracted;
            st.reduced_cols = kernel.telemetry.reduced_cols;
            st.sge_pivots = kernel.telemetry.sge_eliminated_pivots;
            st.block_width = kernel.telemetry.block_width_used;
            st.nnz = kernel.telemetry.nnz;
            st.unit_nnz = kernel.telemetry.unit_nnz;
            st.spmv_passes = kernel.telemetry.seq_spmv_passes;
            st.spmv_fmul_saved = kernel.telemetry.spmv_fmul_saved;
            st.mod_reductions_saved = kernel.telemetry.mod_reductions_saved;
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

    IdenticalMatrixR5AblationRow {
        p: curve.p,
        r,
        fb_cols: fb.dense_base_cols(),
        raw_relations: rels.len(),
        spmv_bench,
        variants,
    }
}

//! Unified Coordinate-Only Pure Index Calculus HECDLP Solver Dispatch (`Jac(C_4)(F_p)`):
//! - Frozen Round-3 (`PR #7588`) Pure-IC Baselines (upgraded to zero-walk `0 JOPS` target descent):
//!   1. `Frozen-R3-FusedSplitEvenGray-IC`: 1D Split-Even `Y^2 = F_{10}(X)` Gray Padé sieve + `D_cap = 3` 2-core + `b = 4` Block Wiedemann
//!   2. `Frozen-R3-OddGray-BW4-IC`: Odd-model Rank-1 Gray quintic-residual sieve + `D_cap = 3` 2-core + `b = 4` Block Wiedemann
//! - Round-4 Pure-IC Leads (`R4-L1..R4-L4`):
//!   3. `R4-L3-BiGraySplitEven-IC`: 2D Bi-Gray Split-Even (`0 fmul` 3-bit sign-cube + rank-1 shift norm) + `R4-L1a` Pellet Jacobi + Reverse-Backsubstituted Markowitz SGE + CSR Delayed-Reduction `b = 8 / b = 4` BW + Zero-Walk (`0 JOPS`) 2-Level Padé/RR Tree Descent
//!   4. `R4-L4-OddGray-ZeroWalk-SGE-BW8-IC`: Odd-model Gray sieve + `R4-L1a` Pellet Jacobi + Markowitz SGE + CSR Delayed-Reduction `b = 8 / b = 4` BW + Zero-Walk (`0 JOPS`) 2-Level RR/Gray Tree Descent
//!   5. `R4-L4-OrderFree-UnimodularSGE-IC`: Order-Free (`r = None`) Unimodular `+-1` Markowitz SGE over `Z` + Multi-Prime CRT + Delayed `b = 8 / b = 4` BW + Zero-Walk (`0 JOPS`) Multi-Target Descent
//!   (Plus `R4-L2-Phi4-Cremona2NodeConic-IC` vs `Frozen-R3-Phi4-NodeAnchored-IC` in `phi4_cremona_conic.rs`.)

use std::collections::HashSet;

use crate::bi_gray_sieve::{
    solve_frozen_r3_split_even_gray_ic, solve_r4_bi_gray_split_even_ic,
    solve_r5_fused_bi_gray_dcap3_sge_sign_split_ic,
};
use crate::block_wiedemann_b8::{
    compare_five_way_r5_la_on_system, compare_four_way_la_on_system, FiveWayR5LaComparison,
    FourWayLaComparison,
};
use crate::curve::{Curve4, Div4};
use crate::field::{FieldTables, ModR, OpCounter};
use crate::odd_sieve_zerowalk::{
    collect_homogeneous_z_relations, couple_divisor_zero_walk_into_dsu,
    solve_odd_sieve_zerowalk_ic, solve_r4_order_free_unimodular_sge_multi_target_ic,
    solve_r5_odd_sieve_dcap3_sge_sign_split_ic, FactorBase, SlopeSieveScratch,
};
use crate::sge::{build_bounded_2core, LpGraphDsu, Relation};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PureIcSolverArmR4 {
    FrozenR3FusedSplitEvenGray,
    FrozenR3OddGrayBw4,
    R4L3BiGraySplitEven,
    R4L4OddGrayZeroWalkSgeBw8,
    R4L4OrderFreeUnimodularSge,
    R5L2FusedBiGrayDcap3SgeSignSplit,
    R5L3OddGrayDcap3SgeSignSplit,
}

impl PureIcSolverArmR4 {
    pub const fn label(self) -> &'static str {
        match self {
            Self::FrozenR3FusedSplitEvenGray => "Frozen-R3-FusedSplitEvenGray-IC",
            Self::FrozenR3OddGrayBw4 => "Frozen-R3-OddGray-BW4-IC",
            Self::R4L3BiGraySplitEven => "Frozen-R4-BiGraySplitEven-IC",
            Self::R4L4OddGrayZeroWalkSgeBw8 => "Frozen-R4-OddGray-SGE-BW8-IC",
            Self::R4L4OrderFreeUnimodularSge => "R5-OrderFree-UnimodularSGE-SignSplit-IC",
            Self::R5L2FusedBiGrayDcap3SgeSignSplit => "R5-Fused-BiGray-Dcap3-SGE-SignSplitBW-IC",
            Self::R5L3OddGrayDcap3SgeSignSplit => "R5-OddGray-Dcap3-SGE-SignSplitBW-IC",
        }
    }
}

#[derive(Clone, Debug)]
pub struct UnifiedSolveReportR4 {
    pub arm: &'static str,
    pub p: u64,
    pub r_used: u128,
    pub order_discovered_via_crt: Option<u128>,
    pub d_hat: u128,
    pub verified: bool,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
    pub lp_discovered: usize,
    pub relations_collected: usize,
    pub active_la_cols_before_sge: usize,
    pub active_la_cols_after_sge: usize,
    pub block_width_used: usize,
    pub descent_jops: u64,
    pub setup_ops: OpCounter,
    pub relation_ops: OpCounter,
    pub descent_ops: OpCounter,
    pub la_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
}

/// Top-level single-target coordinate-only Pure-IC HECDLP dispatch (`r_opt` may be `None` for
/// `PureIcSolverArmR4::R4L4OrderFreeUnimodularSge`). Zero secret `d` access, zero group walks!
pub fn solve_pure_ic_r4(
    arm: PureIcSolverArmR4,
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r_opt: Option<u128>,
    seed: u64,
) -> Option<UnifiedSolveReportR4> {
    match arm {
        PureIcSolverArmR4::FrozenR3FusedSplitEvenGray => {
            let r = r_opt?;
            let res = solve_frozen_r3_split_even_gray_ic(curve, d1, d2, r, seed)?;
            Some(UnifiedSolveReportR4 {
                arm: arm.label(),
                p: curve.p(),
                r_used: r,
                order_discovered_via_crt: None,
                d_hat: res.d_hat,
                verified: res.verified,
                fb_size: res.fb_size,
                fb_over_sqrt_r: res.fb_over_sqrt_r,
                lp_discovered: res.lp_discovered,
                relations_collected: res.relations_collected,
                active_la_cols_before_sge: res.active_la_cols_before_sge,
                active_la_cols_after_sge: res.active_la_cols_after_sge,
                block_width_used: res.block_width_used,
                descent_jops: res.descent_ops.jops,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                descent_ops: res.descent_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArmR4::FrozenR3OddGrayBw4 => {
            let r = r_opt?;
            let res = solve_odd_sieve_zerowalk_ic(curve, d1, d2, r, seed, false)?;
            Some(UnifiedSolveReportR4 {
                arm: arm.label(),
                p: curve.p(),
                r_used: r,
                order_discovered_via_crt: None,
                d_hat: res.d_hat,
                verified: res.verified,
                fb_size: res.fb_size,
                fb_over_sqrt_r: res.fb_over_sqrt_r,
                lp_discovered: res.lp_discovered,
                relations_collected: res.relations_collected,
                active_la_cols_before_sge: res.active_la_cols_before_sge,
                active_la_cols_after_sge: res.active_la_cols_after_sge,
                block_width_used: res.block_width_used,
                descent_jops: res.descent_ops.jops,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                descent_ops: res.descent_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArmR4::R4L3BiGraySplitEven => {
            let r = r_opt?;
            let res = solve_r4_bi_gray_split_even_ic(curve, d1, d2, r, seed)?;
            Some(UnifiedSolveReportR4 {
                arm: arm.label(),
                p: curve.p(),
                r_used: r,
                order_discovered_via_crt: None,
                d_hat: res.d_hat,
                verified: res.verified,
                fb_size: res.fb_size,
                fb_over_sqrt_r: res.fb_over_sqrt_r,
                lp_discovered: res.lp_discovered,
                relations_collected: res.relations_collected,
                active_la_cols_before_sge: res.active_la_cols_before_sge,
                active_la_cols_after_sge: res.active_la_cols_after_sge,
                block_width_used: res.block_width_used,
                descent_jops: res.descent_ops.jops,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                descent_ops: res.descent_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArmR4::R4L4OddGrayZeroWalkSgeBw8 => {
            let r = r_opt?;
            let res = solve_odd_sieve_zerowalk_ic(curve, d1, d2, r, seed, true)?;
            Some(UnifiedSolveReportR4 {
                arm: arm.label(),
                p: curve.p(),
                r_used: r,
                order_discovered_via_crt: None,
                d_hat: res.d_hat,
                verified: res.verified,
                fb_size: res.fb_size,
                fb_over_sqrt_r: res.fb_over_sqrt_r,
                lp_discovered: res.lp_discovered,
                relations_collected: res.relations_collected,
                active_la_cols_before_sge: res.active_la_cols_before_sge,
                active_la_cols_after_sge: res.active_la_cols_after_sge,
                block_width_used: res.block_width_used,
                descent_jops: res.descent_ops.jops,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                descent_ops: res.descent_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArmR4::R5L2FusedBiGrayDcap3SgeSignSplit => {
            let r = r_opt?;
            let res = solve_r5_fused_bi_gray_dcap3_sge_sign_split_ic(curve, d1, d2, r, seed)?;
            Some(UnifiedSolveReportR4 {
                arm: arm.label(),
                p: curve.p(),
                r_used: r,
                order_discovered_via_crt: None,
                d_hat: res.d_hat,
                verified: res.verified,
                fb_size: res.fb_size,
                fb_over_sqrt_r: res.fb_over_sqrt_r,
                lp_discovered: res.lp_discovered,
                relations_collected: res.relations_collected,
                active_la_cols_before_sge: res.active_la_cols_before_sge,
                active_la_cols_after_sge: res.active_la_cols_after_sge,
                block_width_used: res.block_width_used,
                descent_jops: res.descent_ops.jops,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                descent_ops: res.descent_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArmR4::R5L3OddGrayDcap3SgeSignSplit => {
            let r = r_opt?;
            let res = solve_r5_odd_sieve_dcap3_sge_sign_split_ic(curve, d1, d2, r, seed)?;
            Some(UnifiedSolveReportR4 {
                arm: arm.label(),
                p: curve.p(),
                r_used: r,
                order_discovered_via_crt: None,
                d_hat: res.d_hat,
                verified: res.verified,
                fb_size: res.fb_size,
                fb_over_sqrt_r: res.fb_over_sqrt_r,
                lp_discovered: res.lp_discovered,
                relations_collected: res.relations_collected,
                active_la_cols_before_sge: res.active_la_cols_before_sge,
                active_la_cols_after_sge: res.active_la_cols_after_sge,
                block_width_used: res.block_width_used,
                descent_jops: res.descent_ops.jops,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                descent_ops: res.descent_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArmR4::R4L4OrderFreeUnimodularSge => {
            let _ = r_opt; // strictly order-free!
            let mt = solve_r4_order_free_unimodular_sge_multi_target_ic(curve, d1, &[*d2], seed)?;
            Some(UnifiedSolveReportR4 {
                arm: arm.label(),
                p: curve.p(),
                r_used: mt.order_discovered_via_crt,
                order_discovered_via_crt: Some(mt.order_discovered_via_crt),
                d_hat: mt.d_hats[0],
                verified: mt.all_verified,
                fb_size: mt.fb_size,
                fb_over_sqrt_r: mt.fb_over_sqrt_r,
                lp_discovered: 0,
                relations_collected: mt.mod_r_sge_bw.sge.rows_before,
                active_la_cols_before_sge: mt.mod_r_sge_bw.sge.active_cols_before,
                active_la_cols_after_sge: mt.mod_r_sge_bw.sge.cols_after,
                block_width_used: mt.mod_r_sge_bw.block_width_used,
                descent_jops: mt.zero_walk_descent_jops,
                setup_ops: mt.setup_ops,
                relation_ops: mt.cold_hom_harvest_ops,
                descent_ops: mt.target_descent_ops,
                la_ops: mt.cold_unimodular_crt_and_la_ops,
                verify_ops: mt.verify_ops,
                total_ops: mt.total_ops,
            })
        }
    }
}

/// Harvest a real `Jac(C_4)(F_p)` 2-core relation matrix (`0 JOPS`!) and run the 4-way identical-matrix
/// linear-algebra benchmark (`Scalar-b1`, `Frozen-R3-BW4`, `R4-DelayedBW8-Raw`, `R4-SGE+AdaptiveBW8`).
pub fn benchmark_four_way_la_on_real_jac(
    curve: &Curve4,
    d1: &Div4,
    r: u128,
    seed: u64,
) -> Option<FourWayLaComparison> {
    let mut ops = OpCounter::default();
    let tables = FieldTables::build(curve.p(), &mut ops);
    let nb = FactorBase::gttd_nb_g4(curve.p());
    let fb = FactorBase::build(curve, &tables, nb, true, &mut ops);
    let n_fb = fb.len();
    let _ = fb.assert_sub_sqrt_bound(r);
    let mr = ModR::new(r);

    let (_hom_rows, mut int_rels, mut lp_map, mut telem) =
        collect_homogeneous_z_relations(curve, &tables, &fb, n_fb + 24, seed, &mut ops);
    let mut dsu = LpGraphDsu::new();
    for ir in &int_rels {
        dsu.add_relation_lps(&ir.lps);
    }
    let mut scratch = SlopeSieveScratch::new(curve.p());
    let mut seen_wt = HashSet::new();
    let got = couple_divisor_zero_walk_into_dsu(
        curve,
        &tables,
        &fb,
        d1,
        1,
        0,
        3,
        &mut dsu,
        &mut int_rels,
        &mut scratch,
        &mut seen_wt,
        &mut lp_map,
        &mut telem,
        &mut ops,
    );
    assert_eq!(ops.jops, 0, "4-way LA matrix harvesting must use 0 JOPS");
    if got == 0 {
        return None;
    }

    let mod_rels: Vec<Relation> = int_rels
        .iter()
        .map(|ir| ir.to_mod_r(&mr, &mut ops))
        .collect();
    let raw_core =
        build_bounded_2core(&mod_rels, n_fb, lp_map.len(), true, false, 0, &mr, &mut ops);
    compare_four_way_la_on_system(&raw_core.rows, n_fb, raw_core.total_cols, n_fb, r, seed)
}

/// Harvest a real `Jac(C_4)(F_p)` 2-core relation matrix (`0 JOPS`!) and run the Round-5 5-way
/// identical-matrix LA benchmark (`Scalar-b1`, `Frozen-R4-SGE+BW8`, `R5-SignSplit-BW8-Raw`,
/// `R5-SignSplit-BW16-Raw`, `R5-SGE+SignSplit-AdaptiveBW`).
pub fn benchmark_five_way_r5_la_on_real_jac(
    curve: &Curve4,
    d1: &Div4,
    r: u128,
    seed: u64,
) -> Option<FiveWayR5LaComparison> {
    let mut ops = OpCounter::default();
    let tables = FieldTables::build(curve.p(), &mut ops);
    let nb = FactorBase::gttd_nb_g4(curve.p());
    let fb = FactorBase::build(curve, &tables, nb, true, &mut ops);
    let n_fb = fb.len();
    let _ = fb.assert_sub_sqrt_bound(r);
    let mr = ModR::new(r);

    let (_hom_rows, mut int_rels, mut lp_map, mut telem) =
        collect_homogeneous_z_relations(curve, &tables, &fb, n_fb + 24, seed, &mut ops);
    let mut dsu = LpGraphDsu::new();
    for ir in &int_rels {
        dsu.add_relation_lps(&ir.lps);
    }
    let mut scratch = SlopeSieveScratch::new(curve.p());
    let mut seen_wt = HashSet::new();
    let got = couple_divisor_zero_walk_into_dsu(
        curve,
        &tables,
        &fb,
        d1,
        1,
        0,
        3,
        &mut dsu,
        &mut int_rels,
        &mut scratch,
        &mut seen_wt,
        &mut lp_map,
        &mut telem,
        &mut ops,
    );
    assert_eq!(ops.jops, 0, "5-way LA matrix harvesting must use 0 JOPS");
    if got == 0 {
        return None;
    }

    let mod_rels: Vec<Relation> = int_rels
        .iter()
        .map(|ir| ir.to_mod_r(&mr, &mut ops))
        .collect();
    let raw_core =
        build_bounded_2core(&mod_rels, n_fb, lp_map.len(), true, false, 0, &mr, &mut ops);
    compare_five_way_r5_la_on_system(&raw_core.rows, n_fb, raw_core.total_cols, n_fb, r, seed)
}

/// Exact Ordinary Least Squares (OLS) log-log scaling fit `ln(FPM) = intercept + beta * ln(p)`
/// with `R^2` and two-sided 95% Student-`t` confidence interval.
#[derive(Clone, Copy, Debug)]
pub struct OlsLogLogFit {
    pub n_points: usize,
    pub beta: f64,
    pub intercept: f64,
    pub r_squared: f64,
    pub se_beta: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

pub fn fit_ols_log_log(xs_p: &[f64], ys_fpm: &[f64]) -> OlsLogLogFit {
    let n = xs_p.len();
    assert!(n >= 3 && n == ys_fpm.len());
    let lx: Vec<f64> = xs_p.iter().map(|&x| x.ln()).collect();
    let ly: Vec<f64> = ys_fpm.iter().map(|&y| y.max(1.0).ln()).collect();
    let nf = n as f64;
    let mx = lx.iter().sum::<f64>() / nf;
    let my = ly.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let beta = sxy / sxx.max(1e-18);
    let intercept = my - beta * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let res = ly[i] - (intercept + beta * lx[i]);
        sse += res * res;
    }
    let r_squared = if syy <= 1e-18 { 1.0 } else { 1.0 - sse / syy };
    let df = (n - 2) as f64;
    let se_beta = ((sse / df) / sxx.max(1e-18)).sqrt();
    let t_crit = match n - 2 {
        1 => 12.706205,
        2 => 4.302653,
        3 => 3.182446,
        4 => 2.776445,
        5 => 2.570582,
        6 => 2.446912,
        7 => 2.364624,
        _ => 2.306004,
    };
    OlsLogLogFit {
        n_points: n,
        beta,
        intercept,
        r_squared,
        se_beta,
        ci95_lo: beta - t_crit * se_beta,
        ci95_hi: beta + t_crit * se_beta,
    }
}

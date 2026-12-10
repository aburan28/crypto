//! Unified Coordinate-Only Pure Index Calculus HECDLP Solver Dispatch (`Jac(C_4)(F_p)`):
//! - Frozen Round-2 Pure-IC Baselines:
//!   1. `Frozen-R2-Schoolbook-RemTree-IC`: `W=32` batched Cantor + `M=32` Karatsuba/schoolbook remainder tree + Scalar Wiedemann
//!   2. `Frozen-R2-SplitEvenPade-IC`: Split-even `Y^2 = F_{10}(X)` point-by-point Half-GCD Pade + `D_cap=3` Scalar Wiedemann
//!   3. `Frozen-R2-OddGrayCodeSieve-IC`: Odd-model Rank-1 Gray-code quintic-residual `2LP` sieve + `D_cap=3` Scalar Wiedemann
//! - Round-3 Pure-IC Leads:
//!   4. `R3-L1-NTT-RemainderTree-IC`: 2-prime NTT + Newton-Reciprocal `div_rem_ntt` remainder tree + Block Wiedemann (`b=4`)
//!   5. `R3-L2-FusedSplitEvenGray-IC`: Fused Split-Even `Y^2 = F_{10}(X)` deg-`<= 4` binary-reflected Gray-code Pade sieve + Block Wiedemann (`b=4`)
//!   6. `R3-L3-Phi4-NodeAnchored-IC` (in `phi4_nodal_sieve.rs`): Node-Anchored (`deg 5 -> deg 3`) & Pointed-Line (`deg 5 -> deg 4`) `Phi_4` plane-quintic IC
//!   7. `R3-L4-OddGray-BlockWiedemann-IC`: Odd-model Gray-code sieve + `D_cap=3` Block Wiedemann (`b=4`)
//!   8. `R3-L4-OrderFree-MultiTarget-IC`: Order-Free (`r_opt = None`) Multi-Prime CRT order discovery + Block Wiedemann (`b=4`) full-kernel log table + `K in {1, 4, 16}` coordinate-only target descent!

use std::collections::HashSet;

use crate::block_wiedemann::{
    block_wiedemann_full_logs_b4, compare_block4_vs_scalar_on_system, BlockVsScalarComparison,
};
use crate::curve::{Curve4, Div4, GENUS};
use crate::even_gray_sieve::{
    solve_frozen_r2_split_even_pade_ic, solve_r3_l2_fused_split_even_gray_ic,
};
use crate::field::{is_prime_u128, BigUint, FieldTables, ModR, OpCounter, Rng64};
use crate::gray_sieve::{
    collect_homogeneous_z_relations, sieve_single_divisor_line, solve_odd_pencil_sieve_ic,
    FactorBase, SieveEvalMode, SieveTelemetry, SlopeSieveScratch,
};
use crate::linalg::{build_bounded_2core, certify_lattice_multiple_crt, LpGraphDsu, Relation};
use crate::ntt_rem_tree::solve_rem_tree_ic;
use crate::order::prime_factors_u128;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PureIcSolverArm {
    FrozenR2SchoolbookRemTree,
    FrozenR2SplitEvenPade,
    FrozenR2OddGrayCodeSieve,
    R3L1NttRemTree,
    R3L2FusedSplitEvenGray,
    R3L4OddGrayBlockWiedemann,
    R3L4OrderFreeFullKernel,
}

impl PureIcSolverArm {
    pub const fn label(self) -> &'static str {
        match self {
            Self::FrozenR2SchoolbookRemTree => "Frozen-R2-Schoolbook-RemTree-IC",
            Self::FrozenR2SplitEvenPade => "Frozen-R2-SplitEvenPade-IC",
            Self::FrozenR2OddGrayCodeSieve => "Frozen-R2-OddGrayCodeSieve-IC",
            Self::R3L1NttRemTree => "R3-L1-NTT-RemainderTree-IC",
            Self::R3L2FusedSplitEvenGray => "R3-L2-FusedSplitEvenGray-IC",
            Self::R3L4OddGrayBlockWiedemann => "R3-L4-OddGray-BlockWiedemann-IC",
            Self::R3L4OrderFreeFullKernel => "R3-L4-OrderFree-FullKernel-IC",
        }
    }
}

#[derive(Clone, Debug)]
pub struct UnifiedSolveReport {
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
    pub active_la_cols: usize,
    pub setup_ops: OpCounter,
    pub relation_ops: OpCounter,
    pub la_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
}

/// Scalar multiplication `[k] d` on `Jac(C_4)(F_p)` for arbitrary-precision `BigUint` `k`.
pub fn scalar_mul_biguint(curve: &Curve4, d: &Div4, k: &BigUint, ops: &mut OpCounter) -> Div4 {
    if k.is_zero() || d.is_identity() {
        return Div4::IDENTITY;
    }
    let mut acc = Div4::IDENTITY;
    let top_idx = k.limbs.len() - 1;
    let top_limb = k.limbs[top_idx];
    let top_bits = 64 - top_limb.leading_zeros();
    for bit in (0..top_bits).rev() {
        if !acc.is_identity() {
            acc = curve.double(&acc, ops);
        }
        if (top_limb >> bit) & 1 == 1 {
            acc = curve.add(&acc, d, ops);
        }
    }
    for limb_idx in (0..top_idx).rev() {
        let limb = k.limbs[limb_idx];
        for bit in (0..64).rev() {
            if !acc.is_identity() {
                acc = curve.double(&acc, ops);
            }
            if (limb >> bit) & 1 == 1 {
                acc = curve.add(&acc, d, ops);
            }
        }
    }
    acc
}

#[derive(Clone, Debug)]
pub struct MultiTargetOrderFreeReport {
    pub p: u64,
    pub num_targets_k: usize,
    pub order_discovered_via_crt: u128,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
    pub active_la_cols: usize,
    pub block4_spmv_passes: usize,
    pub fb_logs: Vec<u128>,
    pub d_hats: Vec<u128>,
    pub all_verified: bool,
    pub setup_ops: OpCounter,
    pub cold_hom_and_anchor_ops: OpCounter,
    pub cold_crt_and_block_la_ops: OpCounter,
    pub target_descent_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
    pub amortized_fpm_per_target: f64,
}

/// **Lead R3-L4**: Order-Free (`r_opt = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`)
/// Coordinate-Only Pure-IC HECDLP Solver!
///
/// 1. Discovers `r_disc = ord(D_1)` cold from homogeneous Gray-code sieve `Z`-relations via
///    Multi-Prime CRT determinant `gcd` (`certify_lattice_multiple_crt`, ZERO prior knowledge of `r`).
/// 2. Solves ONE `D_cap = 3` contracted 2-core system via `b = 4` Block Wiedemann + Matrix
///    Berlekamp-Massey to obtain the full normalized factor-base discrete-log vector
///    `ell in (Z/r_disc Z)^{|B|}` and reconstructed large-prime logs.
/// 3. Recovers `K` coordinate-only targets `Q_0, ..., Q_{K-1}` via 1 target-descent relation each
///    and verifies `[d_k] D_1 == Q_k` on `Jac(C_4)(F_p)` for all `k = 0..K-1`.
pub fn solve_r3_l4_order_free_multi_target_ic(
    curve: &Curve4,
    d1: &Div4,
    targets: &[Div4],
    r_opt: Option<u128>,
    seed: u64,
) -> Option<MultiTargetOrderFreeReport> {
    // Deliberately ignore any r_opt hint so order discovery is always 100% cold via Multi-Prime CRT!
    let _ = r_opt;
    if targets.is_empty() || d1.is_identity() {
        return None;
    }

    let mut setup_ops = OpCounter::default();
    let mut cold_rel_ops = OpCounter::default();
    let mut cold_la_ops = OpCounter::default();
    let mut descent_ops = OpCounter::default();
    let mut verify_ops = OpCounter::default();

    let tables = FieldTables::build(curve.p(), &mut setup_ops);
    if !curve.is_valid_divisor(d1, &mut setup_ops) {
        return None;
    }
    for qk in targets {
        if !curve.is_valid_divisor(qk, &mut setup_ops) {
            return None;
        }
    }

    let nb = FactorBase::gttd_nb_g4(curve.p()).clamp(8, 48);
    let fb = FactorBase::build(curve, &tables, nb, true, &mut setup_ops);
    let n_fb = fb.len();

    // Cold Stage A: Homogeneous Z-relation sieve + Multi-Prime CRT lattice determinant GCD!
    let min_pure_rows = n_fb + 34;
    let (hom_rows, mut int_rels, mut lp_map, mut telem) = collect_homogeneous_z_relations(
        curve,
        &tables,
        &fb,
        min_pure_rows,
        seed,
        &mut cold_rel_ops,
    );

    let mut rng = Rng64::new(seed ^ 0x4F52_4446_5245_4534);
    let upper_jac_bound = ((curve.p() as u128) + 24).pow(4) * 64;
    let (mut g_cand, _, _) =
        certify_lattice_multiple_crt(&hom_rows, n_fb, 10, &mut rng, &mut cold_la_ops)?;

    let mut annihilates = scalar_mul_biguint(curve, d1, &g_cand, &mut cold_la_ops).is_identity();
    for _ in 0..4 {
        if annihilates {
            break;
        }
        g_cand = g_cand.mul_u64(2);
        annihilates = scalar_mul_biguint(curve, d1, &g_cand, &mut cold_la_ops).is_identity();
    }
    if !annihilates {
        return None;
    }

    for small in [2u64, 3, 5] {
        loop {
            let (q, rem) = g_cand.div_rem_u64(small);
            if rem != 0 || q.is_zero() {
                break;
            }
            if scalar_mul_biguint(curve, d1, &q, &mut cold_la_ops).is_identity() {
                g_cand = q;
            } else {
                break;
            }
        }
    }
    let mut d = 7u64;
    let steps = [4u64, 2, 4, 2, 4, 6, 2, 6];
    let mut si = 0usize;
    while d <= 400_000 {
        if g_cand.rem_u64(d) == 0 {
            loop {
                let (q, rem) = g_cand.div_rem_u64(d);
                if rem != 0 || q.is_zero() {
                    break;
                }
                if scalar_mul_biguint(curve, d1, &q, &mut cold_la_ops).is_identity() {
                    g_cand = q;
                } else {
                    break;
                }
            }
        }
        d += steps[si];
        si = (si + 1) & 7;
    }

    if g_cand.to_u128().is_none_or(|v| v > upper_jac_bound) {
        if let Some((g_extra, _, _)) =
            certify_lattice_multiple_crt(&hom_rows, n_fb, 8, &mut rng, &mut cold_la_ops)
        {
            g_cand = BigUint::gcd(g_cand, g_extra.mul_u64(16));
        }
    }

    let mut r_disc = g_cand.to_u128()?;
    if r_disc <= 2 {
        return None;
    }
    let pfacs = prime_factors_u128(r_disc);
    for &(pf, _) in &pfacs {
        while r_disc.is_multiple_of(pf) {
            let q = r_disc / pf;
            if q > 0 && curve.scalar_mul(d1, q, &mut cold_la_ops).is_identity() {
                r_disc = q;
            } else {
                break;
            }
        }
    }
    if !is_prime_u128(r_disc) {
        return None;
    }
    for qk in targets {
        if !curve.scalar_mul(qk, r_disc, &mut cold_la_ops).is_identity() {
            return None;
        }
    }

    let fb_ratio = fb.fb_over_sqrt_r(r_disc);
    let mr = ModR::new(r_disc);

    // Cold Stage B: Anchor calibration (`D_1` only) + ONE Block Wiedemann (`b = 4`) Full-Kernel Solve!
    let mut dsu = LpGraphDsu::new();
    for rel in &int_rels {
        dsu.add_relation_lps(&rel.lps);
    }
    let mut scratch = SlopeSieveScratch::new(curve.p());
    let mut seen_q4: HashSet<[u64; 5]> = HashSet::new();

    {
        let mut alpha = 1 + rng.gen_range_u128(r_disc - 1);
        let mut cur = curve.scalar_mul(d1, alpha, &mut cold_rel_ops);
        let mut got_anchor = 0usize;
        for _step in 0..4096 {
            if cur.deg as usize == GENUS {
                let (u, v) = curve.unpack(&cur);
                let found = sieve_single_divisor_line(
                    curve,
                    &tables,
                    &fb,
                    &u,
                    &v,
                    &[],
                    alpha as i128,
                    0,
                    &mut scratch,
                    &mut seen_q4,
                    &mut lp_map,
                    &mut telem,
                    &mut cold_rel_ops,
                );
                for rel in found {
                    if !dsu.would_form_cycle(&rel.lps) {
                        continue;
                    }
                    dsu.add_relation_lps(&rel.lps);
                    int_rels.push(rel);
                    got_anchor += 1;
                    if got_anchor >= 2 {
                        break;
                    }
                }
                if got_anchor >= 2 {
                    break;
                }
            }
            cur = curve.add(&cur, d1, &mut cold_rel_ops);
            alpha = mr.add(alpha, 1, &mut cold_rel_ops);
        }
        if got_anchor == 0 {
            return None;
        }
    }

    let mod_rels: Vec<Relation> = int_rels
        .iter()
        .map(|ir| ir.to_mod_r(&mr, &mut cold_la_ops))
        .collect();
    let n_lp_cold = lp_map.len();
    let core = build_bounded_2core(
        &mod_rels,
        n_fb,
        n_lp_cold,
        true,
        false,
        3,
        &mr,
        &mut cold_la_ops,
    );
    let (v_full, bw_stats) = block_wiedemann_full_logs_b4(
        &core.rows,
        core.total_cols,
        n_fb,
        &mr,
        &mut rng,
        &mut cold_la_ops,
    )?;

    let fb_logs: Vec<u128> = v_full[..n_fb].to_vec();
    let mut lp_logs = core.reconstruct_lp_logs(&v_full, n_lp_cold, &mr, &mut cold_la_ops);

    // Fixed-point propagation across `mod_rels` to ensure every root-connected LP log is populated:
    loop {
        let mut newly_resolved = false;
        for rel in &mod_rels {
            if rel.lps.is_empty() || rel.lps.len() > 2 {
                continue;
            }
            let mut missing_idx = None;
            let mut bad = false;
            for (k, &(lp_id, _)) in rel.lps.iter().enumerate() {
                if lp_logs[lp_id].is_none() {
                    if missing_idx.is_some() {
                        bad = true;
                        break;
                    }
                    missing_idx = Some(k);
                }
            }
            if bad {
                continue;
            }
            let Some(m_k) = missing_idx else {
                continue;
            };
            let mut sum = rel.alpha; // since log(D_1) == 1 and beta == 0 in cold stage
            for &(col, w) in &rel.fb {
                let prod = mr.mul(w, fb_logs[col], &mut cold_la_ops);
                sum = mr.add(sum, prod, &mut cold_la_ops);
            }
            for (k, &(lp_id, s)) in rel.lps.iter().enumerate() {
                if k == m_k {
                    continue;
                }
                let lval = lp_logs[lp_id].unwrap();
                if s > 0 {
                    sum = mr.add(sum, lval, &mut cold_la_ops);
                } else if s < 0 {
                    sum = mr.sub(sum, lval, &mut cold_la_ops);
                }
            }
            let (target_lp, target_s) = rel.lps[m_k];
            let resolved = if target_s == 1 {
                mr.neg(sum, &mut cold_la_ops)
            } else if target_s == -1 {
                sum
            } else {
                continue;
            };
            lp_logs[target_lp] = Some(resolved);
            newly_resolved = true;
        }
        if !newly_resolved {
            break;
        }
    }

    // Stage C: Fast Per-Target Algebraic Descent across all `K` coordinate-only targets `Q_0 .. Q_{K-1}`!
    let mut d_hats = Vec::with_capacity(targets.len());
    for (t_idx, qk) in targets.iter().enumerate() {
        if qk.is_identity() {
            d_hats.push(0);
            continue;
        }
        if qk == d1 {
            d_hats.push(1);
            continue;
        }

        let mut t_rng = Rng64::new(seed ^ ((t_idx as u64 + 1).wrapping_mul(0x5447_5444_4553_4334)));
        let mut alpha = 1 + t_rng.gen_range_u128(r_disc - 1);
        let mut cur = curve.scalar_mul(d1, alpha, &mut descent_ops);
        cur = curve.add(&cur, qk, &mut descent_ops);

        let mut recovered_dk: Option<u128> = None;
        for _step in 0..4096 {
            if cur.deg as usize == GENUS {
                let (u, v) = curve.unpack(&cur);
                let prev_lp_len = lp_map.len();
                let found = sieve_single_divisor_line(
                    curve,
                    &tables,
                    &fb,
                    &u,
                    &v,
                    &[],
                    alpha as i128,
                    1,
                    &mut scratch,
                    &mut seen_q4,
                    &mut lp_map,
                    &mut telem,
                    &mut descent_ops,
                );
                if lp_map.len() > lp_logs.len() {
                    lp_logs.resize(lp_map.len(), None);
                }
                let _ = prev_lp_len;

                for irel in found {
                    if !irel
                        .lps
                        .iter()
                        .all(|&(lp_id, _)| lp_id < lp_logs.len() && lp_logs[lp_id].is_some())
                    {
                        continue;
                    }
                    let mrel = irel.to_mod_r(&mr, &mut descent_ops);
                    // mrel represents: sum c_j * ell_FB[j] + sum s_m * ell_LP[m] + alpha * 1 + 1 * d_k == 0 (mod r_disc)
                    let mut sum = mrel.alpha;
                    for &(col, w) in &mrel.fb {
                        let prod = mr.mul(w, fb_logs[col], &mut descent_ops);
                        sum = mr.add(sum, prod, &mut descent_ops);
                    }
                    for &(lp_id, s) in &mrel.lps {
                        let lv = lp_logs[lp_id].unwrap();
                        if s == 1 {
                            sum = mr.add(sum, lv, &mut descent_ops);
                        } else if s == -1 {
                            sum = mr.sub(sum, lv, &mut descent_ops);
                        } else if s > 0 {
                            let prod = mr.mul(s as u128, lv, &mut descent_ops);
                            sum = mr.add(sum, prod, &mut descent_ops);
                        } else if s < 0 {
                            let prod = mr.mul((-s) as u128, lv, &mut descent_ops);
                            sum = mr.sub(sum, prod, &mut descent_ops);
                        }
                    }
                    recovered_dk = Some(mr.neg(sum, &mut descent_ops));
                    break;
                }
                if recovered_dk.is_some() {
                    break;
                }
            }
            cur = curve.add(&cur, d1, &mut descent_ops);
            alpha = mr.add(alpha, 1, &mut descent_ops);
        }

        let dk = recovered_dk?;
        let chk = curve.scalar_mul(d1, dk, &mut verify_ops);
        if chk != *qk {
            return None;
        }
        d_hats.push(dk);
    }

    let total_ops = setup_ops + cold_rel_ops + cold_la_ops + descent_ops + verify_ops;
    let k_len = targets.len();
    Some(MultiTargetOrderFreeReport {
        p: curve.p(),
        num_targets_k: k_len,
        order_discovered_via_crt: r_disc,
        fb_size: n_fb,
        fb_over_sqrt_r: fb_ratio,
        active_la_cols: core.total_cols,
        block4_spmv_passes: bw_stats.total_spmv_passes,
        fb_logs,
        d_hats,
        all_verified: true,
        setup_ops,
        cold_hom_and_anchor_ops: cold_rel_ops,
        cold_crt_and_block_la_ops: cold_la_ops,
        target_descent_ops: descent_ops,
        verify_ops,
        total_ops,
        amortized_fpm_per_target: (total_ops.fpm() as f64) / (k_len as f64),
    })
}

/// Top-level single-target coordinate-only Pure-IC HECDLP dispatch (`r_opt` may be `None` for
/// `PureIcSolverArm::R3L4OrderFreeFullKernel`).
pub fn solve_pure_ic_r3(
    arm: PureIcSolverArm,
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r_opt: Option<u128>,
    seed: u64,
) -> Option<UnifiedSolveReport> {
    match arm {
        PureIcSolverArm::FrozenR2SchoolbookRemTree => {
            let r = r_opt?;
            let res = solve_rem_tree_ic(curve, d1, d2, r, seed, 32, 3, false)?;
            Some(UnifiedSolveReport {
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
                active_la_cols: res.core_stats.total_cols,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArm::FrozenR2SplitEvenPade => {
            let r = r_opt?;
            let res = solve_frozen_r2_split_even_pade_ic(curve, d1, d2, r, seed, 3)?;
            Some(UnifiedSolveReport {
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
                active_la_cols: res.core_stats.total_cols,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArm::FrozenR2OddGrayCodeSieve => {
            let r = r_opt?;
            let res = solve_odd_pencil_sieve_ic(
                curve,
                d1,
                d2,
                r,
                seed,
                SieveEvalMode::FrozenR2GrayCodeRank1,
                false,
                3,
                false,
            )?;
            let active_cols = res
                .core_stats
                .as_ref()
                .map_or(res.fb_size + 2, |c| c.total_cols);
            Some(UnifiedSolveReport {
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
                active_la_cols: active_cols,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArm::R3L1NttRemTree => {
            let r = r_opt?;
            let res = solve_rem_tree_ic(curve, d1, d2, r, seed, 64, 3, true)?;
            Some(UnifiedSolveReport {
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
                active_la_cols: res.core_stats.total_cols,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArm::R3L2FusedSplitEvenGray => {
            let r = r_opt?;
            let res = solve_r3_l2_fused_split_even_gray_ic(curve, d1, d2, r, seed, 3)?;
            Some(UnifiedSolveReport {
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
                active_la_cols: res.core_stats.total_cols,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArm::R3L4OddGrayBlockWiedemann => {
            let r = r_opt?;
            let res = solve_odd_pencil_sieve_ic(
                curve,
                d1,
                d2,
                r,
                seed,
                SieveEvalMode::FrozenR2GrayCodeRank1,
                false,
                3,
                true,
            )?;
            let active_cols = res
                .core_stats
                .as_ref()
                .map_or(res.fb_size + 2, |c| c.total_cols);
            Some(UnifiedSolveReport {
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
                active_la_cols: active_cols,
                setup_ops: res.setup_ops,
                relation_ops: res.relation_ops,
                la_ops: res.la_ops,
                verify_ops: res.verify_ops,
                total_ops: res.total_ops,
            })
        }
        PureIcSolverArm::R3L4OrderFreeFullKernel => {
            let mt = solve_r3_l4_order_free_multi_target_ic(curve, d1, &[*d2], None, seed)?;
            Some(UnifiedSolveReport {
                arm: arm.label(),
                p: curve.p(),
                r_used: mt.order_discovered_via_crt,
                order_discovered_via_crt: Some(mt.order_discovered_via_crt),
                d_hat: mt.d_hats[0],
                verified: mt.all_verified,
                fb_size: mt.fb_size,
                fb_over_sqrt_r: mt.fb_over_sqrt_r,
                lp_discovered: 0,
                relations_collected: 0,
                active_la_cols: mt.active_la_cols,
                setup_ops: mt.setup_ops,
                relation_ops: mt.cold_hom_and_anchor_ops + mt.target_descent_ops,
                la_ops: mt.cold_crt_and_block_la_ops,
                verify_ops: mt.verify_ops,
                total_ops: mt.total_ops,
            })
        }
    }
}

/// Harvest a real `Jac(C_4)(F_p)` `D_cap = 3` 2-core relation matrix and compare
/// `Frozen-R2-ScalarWiedemann-Dcap` vs `R3-L4-BlockWiedemann-b4` head-to-head.
pub fn benchmark_block4_vs_scalar_on_real_jac(
    curve: &Curve4,
    d1: &Div4,
    r: u128,
    seed: u64,
    d_cap: usize,
) -> Option<BlockVsScalarComparison> {
    let mut ops = OpCounter::default();
    let tables = FieldTables::build(curve.p(), &mut ops);
    let nb = FactorBase::gttd_nb_g4(curve.p());
    let fb = FactorBase::build(curve, &tables, nb, true, &mut ops);
    let n_fb = fb.len();
    let mr = ModR::new(r);

    let (_hom_rows, mut int_rels, mut lp_map, mut telem) =
        collect_homogeneous_z_relations(curve, &tables, &fb, n_fb + 24, seed, &mut ops);
    let mut dsu = LpGraphDsu::new();
    for ir in &int_rels {
        dsu.add_relation_lps(&ir.lps);
    }
    let mut scratch = SlopeSieveScratch::new(curve.p());
    let mut seen_q4 = HashSet::new();
    let mut rng = Rng64::new(seed ^ 0x4257_4245_4E43_4834);
    let mut alpha = 1 + rng.gen_range_u128(r - 1);
    let mut cur = curve.scalar_mul(d1, alpha, &mut ops);
    let mut got = 0usize;
    let mut dummy_telem = SieveTelemetry::default();
    let _ = &mut telem;

    for _step in 0..2048 {
        if cur.deg as usize == GENUS {
            let (u, v) = curve.unpack(&cur);
            let found = sieve_single_divisor_line(
                curve,
                &tables,
                &fb,
                &u,
                &v,
                &[],
                alpha as i128,
                0,
                &mut scratch,
                &mut seen_q4,
                &mut lp_map,
                &mut dummy_telem,
                &mut ops,
            );
            for rel in found {
                if dsu.would_form_cycle(&rel.lps) {
                    dsu.add_relation_lps(&rel.lps);
                    int_rels.push(rel);
                    got += 1;
                    if got >= 3 {
                        break;
                    }
                }
            }
            if got >= 3 {
                break;
            }
        }
        cur = curve.add(&cur, d1, &mut ops);
        alpha = mr.add(alpha, 1, &mut ops);
    }

    let mod_rels: Vec<Relation> = int_rels
        .iter()
        .map(|ir| ir.to_mod_r(&mr, &mut ops))
        .collect();
    let core = build_bounded_2core(
        &mod_rels,
        n_fb,
        lp_map.len(),
        true,
        false,
        d_cap,
        &mr,
        &mut ops,
    );
    compare_block4_vs_scalar_on_system(&core.rows, n_fb, core.total_cols, n_fb, r, seed)
}

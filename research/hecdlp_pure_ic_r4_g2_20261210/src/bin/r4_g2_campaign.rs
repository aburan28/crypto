#![forbid(unsafe_code)]
//! Deterministic Round-4 Pure Index Calculus Genus-2 Campaign Runner & JSON Receipt Emitter.
//!
//! Usage:
//!   r4_g2_campaign [--out <path>]
//!
//! Emits a timestamp-free, bitwise-reproducible JSON receipt covering:
//! 1. Disjoint Solve Accounting Ledger (`solve_accounting` with zero overlapping solves).
//! 2. 7-Rung General Ordinary Non-Special Curve Ladder (`p in {251, 521, 1031, 2081, 4099, 8209, 16411}`).
//! 3. Head-to-Head Single-Target IC-vs-IC Benchmark across all 7 Arms (`3` Frozen Round-3 + `4` Round-4).
//! 4. Lead `R4-L1a` Zero-Frobenius Pellet-Stickelberger vs Addition-Chain & Binary Frobenius Sweep.
//! 5. Lead `R4-L1b` Scaled 2-Prime/3-Prime NTT Remainder-Tree Crossover (`|B| in {1024, 2048, 4096}`, `M in {256, 512, 1024}`).
//! 6. Lead `R4-L3` 2D Bi-Gray Split-Even Stepper vs Frozen-R3 1D Gray Stepper Microbenchmark.
//! 7. Apples-to-Apples Identical-Matrix `(ReduceStrategy x WiedemannMode)` Linear Algebra Ablation.
//! 8. Lead `R4-L4` Multi-Target (`K in {1, 4, 16, 32}`) Known-Order & Order-Free (`r = None`) Sweep.
//! 9. Independent-Seed Paired A/A Control & Negative / Special-Curve Rejection Controls.

use std::env;
use std::fs;
use std::path::Path;

use hecdlp_pure_ic_r4_g2_20261210::bigray_even_sieve::{BiGray2dBenchTelemetry, SplitEvenModelG2};
use hecdlp_pure_ic_r4_g2_20261210::curve::{
    find_general_ordinary_g2_with_prime_subgroup, CurveG2, DivisorG2,
};
use hecdlp_pure_ic_r4_g2_20261210::field::{FieldTables, OpCount, Rng64};
use hecdlp_pure_ic_r4_g2_20261210::invariants::{
    validate_ordinary_non_special_elliptic, validate_subgroup_security_invariants,
};
use hecdlp_pure_ic_r4_g2_20261210::linalg::FactorBase;
use hecdlp_pure_ic_r4_g2_20261210::pellet_ntt::{
    benchmark_pellet_vs_frobenius_oracle, benchmark_scaled_ntt_crossover, PelletOracleBenchRow,
    ScaledNttCrossoverRow,
};
use hecdlp_pure_ic_r4_g2_20261210::solver::{
    benchmark_identical_matrix_la_ablation, solve_multi_target_pure_ic_r4, solve_pure_ic_r4,
    IdenticalMatrixLaAblationRow, PureIcArmR4,
};

fn median_u64(mut vals: Vec<u64>) -> u64 {
    if vals.is_empty() {
        return 0;
    }
    vals.sort_unstable();
    let mid = vals.len() / 2;
    if vals.len() % 2 == 1 {
        vals[mid]
    } else {
        (vals[mid - 1] + vals[mid]) / 2
    }
}

#[derive(Clone, Debug)]
struct RungCurveMeta {
    p: u64,
    f: [u64; 6],
    jacobian_order: u64,
    cofactor: u64,
    r: u64,
    a1: i64,
    a2: i64,
    det_hw: u64,
    seeds_run: usize,
}

#[derive(Clone, Debug)]
struct ArmRungSummary {
    p: u64,
    arm: &'static str,
    seeds: usize,
    verified: usize,
    fb_cols: usize,
    fb_over_sqrt_r_x1000: u64,
    median_total_fpm: u64,
    median_setup_fpm: u64,
    median_rel_fpm: u64,
    median_la_fpm: u64,
    median_verify_fpm: u64,
    median_two_core_cols: u64,
    median_reduced_cols: u64,
    median_sge_pivots: u64,
    block_width_used: usize,
    median_spmv_passes: u64,
    max_group_steps: u64,
}

#[derive(Clone, Debug)]
struct MultiTargetSummaryRow {
    p: u64,
    order_free: bool,
    k_targets: usize,
    batches: usize,
    total_targets_solved: usize,
    all_verified: bool,
    fb_cols: usize,
    fb_over_sqrt_r_x1000: u64,
    two_core_cols: usize,
    reduced_cols: usize,
    block_width_used: usize,
    median_batch_total_fpm: u64,
    median_fpm_per_target: u64,
    median_cold_la_fpm: u64,
    median_descent_fpm_per_target: u64,
    max_group_steps: u64,
}

#[derive(Clone, Debug)]
struct PairedAaSummaryRow {
    p: u64,
    pairs: usize,
    all_verified: bool,
    median_arm_a_fpm: u64,
    median_arm_b_fpm: u64,
    ratio_x1000: u64,
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("receipts/r4_genus2_campaign.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }

    let rungs: &[(u64, usize)] = &[
        (251, 6),
        (521, 6),
        (1031, 6),
        (2081, 6),
        (4099, 6),
        (8209, 4),
        (16411, 4),
    ];

    let arms = [
        PureIcArmR4::FrozenR3OddGraySpanningTreeIc,
        PureIcArmR4::FrozenR3FusedEvenGrayPadeBw4Ic,
        PureIcArmR4::FrozenR3Dcap3Bw4Ic,
        PureIcArmR4::LeadR4L2TwoLevelTreeDescentIc,
        PureIcArmR4::LeadR4L3BiGrayEvenPadeSgeIc,
        PureIcArmR4::LeadR4L4BiGraySgeBw8DelayedIc,
        PureIcArmR4::LeadR4L4OrderFreeUnimodSgeBw8Ic,
    ];

    let mut disjoint_known_order_solves: usize = 0;
    let mut disjoint_order_free_solves: usize = 0;
    let mut disjoint_control_solves: usize = 0;
    let mut non_dlp_benchmark_runs: usize = 0;

    let mut curve_metas: Vec<RungCurveMeta> = Vec::with_capacity(rungs.len());
    let mut arm_summaries: Vec<ArmRungSummary> = Vec::with_capacity(rungs.len() * arms.len());
    let mut pellet_rows: Vec<PelletOracleBenchRow> = Vec::with_capacity(rungs.len());
    let mut bigray_rows: Vec<BiGray2dBenchTelemetry> = Vec::with_capacity(rungs.len());
    let mut la_ablation_rows: Vec<IdenticalMatrixLaAblationRow> = Vec::with_capacity(rungs.len());

    let mut rung_curves: Vec<(CurveG2, u64, u64, DivisorG2)> = Vec::with_capacity(rungs.len());

    for &(p, num_seeds) in rungs {
        let max_cof = if p == 16411 { 2 } else { 4 };
        let (curve, order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(p, 0xA4_2026_0000 ^ p, max_cof)
                .unwrap_or_else(|e| panic!("curve generation failed at p={p}: {e}"));

        curve_metas.push(RungCurveMeta {
            p,
            f: curve.f,
            jacobian_order: order,
            cofactor: h,
            r,
            a1: curve.invariants.a1,
            a2: curve.invariants.a2,
            det_hw: curve.invariants.det_hasse_witt,
            seeds_run: num_seeds,
        });

        // Deterministic subgroup generator `d1` + `num_seeds` disjoint challenges:
        let mut ch_rng = Rng64::new(0xC4A1_1E46 ^ p.wrapping_mul(0x9E37_79B9));
        let mut gen_ops = OpCount::ZERO;
        let mut d1 = DivisorG2::IDENTITY;
        while d1.is_identity() {
            let raw = curve.random_divisor_uncounted(&mut ch_rng);
            d1 = curve.harley_scalar_mul(&raw, h, &mut gen_ops);
        }
        rung_curves.push((curve.clone(), h, r, d1));

        let mut challenges: Vec<(u64, DivisorG2, u64)> = Vec::with_capacity(num_seeds);
        for s_idx in 0..num_seeds {
            let secret = 2 + ch_rng.gen_range(r - 3);
            let d2 = curve.harley_scalar_mul(&d1, secret, &mut gen_ops);
            let solver_seed = 0x5017_E400 ^ (p << 8) ^ (s_idx as u64);
            challenges.push((secret, d2, solver_seed));
        }

        for arm in arms {
            let is_order_free = arm == PureIcArmR4::LeadR4L4OrderFreeUnimodSgeBw8Ic;
            let mut tot_fpms = Vec::with_capacity(num_seeds);
            let mut set_fpms = Vec::with_capacity(num_seeds);
            let mut rel_fpms = Vec::with_capacity(num_seeds);
            let mut la_fpms = Vec::with_capacity(num_seeds);
            let mut ver_fpms = Vec::with_capacity(num_seeds);
            let mut two_cores = Vec::with_capacity(num_seeds);
            let mut red_cols = Vec::with_capacity(num_seeds);
            let mut sge_pivs = Vec::with_capacity(num_seeds);
            let mut passes = Vec::with_capacity(num_seeds);
            let mut verified_cnt = 0usize;
            let mut fb_cols = 0usize;
            let mut fb_ratio = 0u64;
            let mut bw_used = 0usize;
            let mut max_gsteps = 0u64;

            for &(secret, ref d2, s_seed) in &challenges {
                let r_arg = if is_order_free { None } else { Some(r) };
                let res = solve_pure_ic_r4(&curve, &d1, d2, r_arg, s_seed, arm);
                assert!(
                    res.verified && res.recovered_d == Some(secret),
                    "Campaign solve failed: p={} arm={} seed={:#x}",
                    p,
                    arm.name(),
                    s_seed
                );
                assert!(res.fb_over_sqrt_r_x1000 < 500);
                verified_cnt += 1;
                if is_order_free {
                    assert_eq!(res.certified_r, Some(r));
                    disjoint_order_free_solves += 1;
                } else {
                    disjoint_known_order_solves += 1;
                }
                fb_cols = res.fb_cols;
                fb_ratio = res.fb_over_sqrt_r_x1000;
                bw_used = res.block_width_used;
                max_gsteps = max_gsteps.max(res.group_steps);
                tot_fpms.push(res.total_ops.fpm());
                set_fpms.push(res.setup_ops.fpm());
                rel_fpms.push(res.rel_ops.fpm());
                la_fpms.push(res.la_ops.fpm());
                ver_fpms.push(res.verify_ops.fpm());
                two_cores.push(res.two_core_cols as u64);
                red_cols.push(res.reduced_cols as u64);
                sge_pivs.push(res.sge_eliminated_pivots as u64);
                passes.push(res.seq_spmv_passes);
            }

            arm_summaries.push(ArmRungSummary {
                p,
                arm: arm.name(),
                seeds: num_seeds,
                verified: verified_cnt,
                fb_cols,
                fb_over_sqrt_r_x1000: fb_ratio,
                median_total_fpm: median_u64(tot_fpms),
                median_setup_fpm: median_u64(set_fpms),
                median_rel_fpm: median_u64(rel_fpms),
                median_la_fpm: median_u64(la_fpms),
                median_verify_fpm: median_u64(ver_fpms),
                median_two_core_cols: median_u64(two_cores),
                median_reduced_cols: median_u64(red_cols),
                median_sge_pivots: median_u64(sge_pivs),
                block_width_used: bw_used,
                median_spmv_passes: median_u64(passes),
                max_group_steps: max_gsteps,
            });
        }

        // Non-DLP Benchmark 1: R4-L1a Pellet-Stickelberger vs Addition-Chain & Binary Frobenius (3 oracles):
        let tables = FieldTables::new_uncounted(p);
        let fb_orc = (((p as f64).sqrt() * 2.4).ceil() as usize).max(16);
        let p_row = benchmark_pellet_vs_frobenius_oracle(&curve, &d1, fb_orc, &tables);
        assert!(p_row.parity_100pct);
        pellet_rows.push(p_row);
        non_dlp_benchmark_runs += 3;

        // Non-DLP Benchmark 2: R4-L3 2D Bi-Gray vs 1D Gray Stepper (`32 x 16 = 512` grid):
        let mut dummy = OpCount::ZERO;
        let even_model = SplitEvenModelG2::from_odd_curve(&curve, &tables, &mut dummy).unwrap();
        let fb_bg = FactorBase::new(
            &curve,
            fb_orc,
            Some((even_model.x0, even_model.y0)),
            &tables,
            &mut dummy,
        );
        let mut bg_ops = OpCount::ZERO;
        let bg_tel = even_model.bigray_2d_step_window(&fb_bg, 0, 5, 16, true, &mut bg_ops);
        assert_eq!(bg_tel.exact_norm_matches, 16);
        bigray_rows.push(bg_tel);
        non_dlp_benchmark_runs += 1;

        // Non-DLP Benchmark 3: Identical-Matrix 5-way LA Ablation (counted strictly as non-DLP benchmark runs!):
        let abl = benchmark_identical_matrix_la_ablation(
            &curve,
            &d1,
            &challenges[0].1,
            r,
            0xAB1A_0000 ^ p,
        );
        for v in &abl.variants {
            assert!(v.verified && v.recovered_d == Some(challenges[0].0));
        }
        non_dlp_benchmark_runs += abl.variants.len();
        la_ablation_rows.push(abl);
    }

    // Non-DLP Benchmark 4: Lead R4-L1b Scaled 2-Prime/3-Prime NTT Remainder-Tree Crossover
    // (`|B| in {1024, 2048, 4096}`, `M in {256, 512, 1024}`):
    let mut ntt_crossover_rows: Vec<ScaledNttCrossoverRow> = Vec::with_capacity(9);
    for &(target_p, fb_sz) in &[(8209u64, 1024usize), (16411, 2048), (16411, 4096)] {
        let &(ref curve, _h, r, ref d1) = rung_curves
            .iter()
            .find(|x| x.0.p == target_p)
            .expect("rung curve exists");
        let tables = FieldTables::new_uncounted(target_p);
        let rows = benchmark_scaled_ntt_crossover(curve, r, d1, fb_sz, &tables, &[256, 512, 1024]);
        for row in rows {
            assert!(row.parity_100pct);
            ntt_crossover_rows.push(row);
            non_dlp_benchmark_runs += 1;
        }
    }

    // Multi-Target (`K in {1, 4, 16, 32}`) Known-Order & Order-Free (`r = None`) Disjoint Sweeps:
    let mt_primes: &[u64] = &[521, 2081, 8209];
    let mt_ks: &[usize] = &[1, 4, 16, 32];
    let mut mt_rows: Vec<MultiTargetSummaryRow> = Vec::new();

    for &p in mt_primes {
        let &(ref curve, _h, r, ref d1) = rung_curves
            .iter()
            .find(|x| x.0.p == p)
            .expect("rung curve exists");
        for &order_free in &[false, true] {
            for &k_targets in mt_ks {
                let batches = 2usize;
                let mut tot_fpms = Vec::with_capacity(batches);
                let mut per_tgt_fpms = Vec::with_capacity(batches);
                let mut la_fpms = Vec::with_capacity(batches);
                let mut desc_per_tgt = Vec::with_capacity(batches);
                let mut all_ok = true;
                let mut fb_cols = 0usize;
                let mut fb_ratio = 0u64;
                let mut two_core = 0usize;
                let mut red_cols = 0usize;
                let mut bw_used = 0usize;
                let mut max_gs = 0u64;

                for b_idx in 0..batches {
                    let domain_tag = if order_free {
                        0x4454_4F46_0000_0000u64
                    } else {
                        0x4454_4B4E_0000_0000u64
                    };
                    let mut trng = Rng64::new(
                        domain_tag ^ (p << 16) ^ ((k_targets as u64) << 4) ^ (b_idx as u64),
                    );
                    let mut gops = OpCount::ZERO;
                    let mut secrets = Vec::with_capacity(k_targets);
                    let mut targets = Vec::with_capacity(k_targets);
                    for _ in 0..k_targets {
                        let s = 2 + trng.gen_range(r - 3);
                        secrets.push(s);
                        targets.push(curve.harley_scalar_mul(d1, s, &mut gops));
                    }
                    let r_arg = if order_free { None } else { Some(r) };
                    let s_seed = domain_tag ^ 0x5EED ^ (p << 8) ^ ((k_targets ^ b_idx) as u64);
                    let res = solve_multi_target_pure_ic_r4(curve, d1, &targets, r_arg, s_seed);
                    assert!(
                        res.all_verified,
                        "Multi-target failed: p={p} of={order_free} K={k_targets}"
                    );
                    assert_eq!(res.certified_r, Some(r));
                    assert_eq!(res.group_steps, 0);
                    for j in 0..k_targets {
                        assert_eq!(res.recovered_ds[j], Some(secrets[j]));
                    }
                    if order_free {
                        disjoint_order_free_solves += k_targets;
                    } else {
                        disjoint_known_order_solves += k_targets;
                    }
                    all_ok &= res.all_verified;
                    fb_cols = res.fb_cols;
                    fb_ratio = res.fb_over_sqrt_r_x1000;
                    two_core = res.two_core_cols;
                    red_cols = res.reduced_cols;
                    bw_used = res.block_width_used;
                    max_gs = max_gs.max(res.group_steps);
                    tot_fpms.push(res.total_ops.fpm());
                    per_tgt_fpms.push(res.total_ops.fpm() / (k_targets as u64));
                    la_fpms.push(res.la_ops.fpm());
                    desc_per_tgt.push(res.descent_ops.fpm() / (k_targets as u64));
                }

                mt_rows.push(MultiTargetSummaryRow {
                    p,
                    order_free,
                    k_targets,
                    batches,
                    total_targets_solved: batches * k_targets,
                    all_verified: all_ok,
                    fb_cols,
                    fb_over_sqrt_r_x1000: fb_ratio,
                    two_core_cols: two_core,
                    reduced_cols: red_cols,
                    block_width_used: bw_used,
                    median_batch_total_fpm: median_u64(tot_fpms),
                    median_fpm_per_target: median_u64(per_tgt_fpms),
                    median_cold_la_fpm: median_u64(la_fpms),
                    median_descent_fpm_per_target: median_u64(desc_per_tgt),
                    max_group_steps: max_gs,
                });
            }
        }
    }

    // Disjoint Paired A/A Control (`p in {521, 2081, 8209}`, `6` independent challenges x `2` paired runs = `36` control solves):
    let mut aa_rows: Vec<PairedAaSummaryRow> = Vec::new();
    for &p in &[521u64, 2081, 8209] {
        let &(ref curve, _h, r, ref d1) = rung_curves
            .iter()
            .find(|x| x.0.p == p)
            .expect("rung curve exists");
        let pairs = 6usize;
        let mut rng_aa = Rng64::new(0xAA00_C047_0000 ^ p);
        let mut gops = OpCount::ZERO;
        let mut a_fpms = Vec::with_capacity(pairs);
        let mut b_fpms = Vec::with_capacity(pairs);
        let mut all_ok = true;

        for idx in 0..pairs {
            let secret = 2 + rng_aa.gen_range(r - 3);
            let d2 = curve.harley_scalar_mul(d1, secret, &mut gops);
            let out_a = solve_pure_ic_r4(
                curve,
                d1,
                &d2,
                Some(r),
                0xAAA1_0000 ^ (p << 4) ^ (idx as u64),
                PureIcArmR4::LeadR4L4BiGraySgeBw8DelayedIc,
            );
            let out_b = solve_pure_ic_r4(
                curve,
                d1,
                &d2,
                Some(r),
                0xBBB2_0000 ^ (p << 4) ^ (idx as u64),
                PureIcArmR4::LeadR4L4BiGraySgeBw8DelayedIc,
            );
            assert!(out_a.verified && out_b.verified);
            assert_eq!(out_a.recovered_d, Some(secret));
            assert_eq!(out_b.recovered_d, Some(secret));
            disjoint_control_solves += 2;
            all_ok &= out_a.verified && out_b.verified;
            a_fpms.push(out_a.total_ops.fpm());
            b_fpms.push(out_b.total_ops.fpm());
        }
        let med_a = median_u64(a_fpms);
        let med_b = median_u64(b_fpms);
        aa_rows.push(PairedAaSummaryRow {
            p,
            pairs,
            all_verified: all_ok,
            median_arm_a_fpm: med_a,
            median_arm_b_fpm: med_b,
            ratio_x1000: (med_a * 1000) / med_b.max(1),
        });
    }

    // Negative & Special-Curve Rejection Controls (verified cleanly rejected, NOT counted as positive DLP solves!):
    let mut negative_rejections = 0usize;
    if validate_ordinary_non_special_elliptic(251, 0, 7).is_err() {
        negative_rejections += 1;
    }
    if validate_ordinary_non_special_elliptic(251, 5, 0).is_err() {
        negative_rejections += 1;
    }
    if CurveG2::new_general_ordinary(251, [7, 0, 0, 0, 0, 1]).is_err() {
        negative_rejections += 1;
    }
    if CurveG2::new_general_ordinary(251, [0, 9, 0, 4, 0, 1]).is_err() {
        negative_rejections += 1;
    }
    if CurveG2::new_general_ordinary(251, [0, 0, 0, 0, 0, 1]).is_err() {
        negative_rejections += 1;
    }
    if validate_subgroup_security_invariants(251, 251, 251).is_err() {
        negative_rejections += 1;
    }
    if validate_subgroup_security_invariants(251, 1_471, 1_471).is_err() {
        negative_rejections += 1;
    }
    {
        let (ref c0, _h0, r0, ref g0) = rung_curves[0];
        let mut bad = *g0;
        bad.v[0] = (bad.v[0] + 1) % c0.p;
        let rej1 = solve_pure_ic_r4(
            c0,
            g0,
            &bad,
            Some(r0),
            0xDEAD_0001,
            PureIcArmR4::LeadR4L4BiGraySgeBw8DelayedIc,
        );
        if !rej1.verified && rej1.recovered_d.is_none() {
            negative_rejections += 1;
        }
        let rej2 = solve_pure_ic_r4(
            c0,
            &DivisorG2::IDENTITY,
            g0,
            Some(r0),
            0xDEAD_0002,
            PureIcArmR4::LeadR4L4BiGraySgeBw8DelayedIc,
        );
        if !rej2.verified && rej2.recovered_d.is_none() {
            negative_rejections += 1;
        }
    }
    assert_eq!(negative_rejections, 9);

    let total_disjoint_dlp_solves =
        disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves;

    // Emit timestamp-free, deterministic JSON receipt:
    let mut js = String::with_capacity(96 * 1024);
    js.push_str("{\n");
    js.push_str("  \"campaign\": \"hecdlp_pure_ic_r4_g2_20261210\",\n");
    js.push_str("  \"genus\": 2,\n");
    js.push_str("  \"round\": 4,\n");
    js.push_str("  \"pure_index_calculus_only\": true,\n");
    js.push_str("  \"zero_non_ic_subroutines\": true,\n");
    js.push_str("  \"zero_group_walk_target_descent_r4\": true,\n");
    js.push_str("  \"sub_sqrt_gate_enforced\": \"|B| / sqrt(r) < 0.50\",\n");
    js.push_str("  \"cost_metric\": \"FPM = fmul + fsqr + 10 * finv (honest 1 mul = 1 fmul across F_p and auxiliary NTT/CRT primes)\",\n");
    js.push_str("  \"solve_accounting\": {\n");
    js.push_str(&format!(
        "    \"disjoint_known_order_solves\": {disjoint_known_order_solves},\n"
    ));
    js.push_str(&format!(
        "    \"disjoint_order_free_solves\": {disjoint_order_free_solves},\n"
    ));
    js.push_str(&format!(
        "    \"disjoint_control_solves\": {disjoint_control_solves},\n"
    ));
    js.push_str(&format!(
        "    \"total_disjoint_dlp_solves\": {total_disjoint_dlp_solves},\n"
    ));
    js.push_str(&format!(
        "    \"non_dlp_benchmark_runs\": {non_dlp_benchmark_runs},\n"
    ));
    js.push_str(&format!(
        "    \"negative_controls_rejected\": {negative_rejections}\n"
    ));
    js.push_str("  },\n");

    js.push_str("  \"rungs\": [\n");
    for (idx, m) in curve_metas.iter().enumerate() {
        let comma = if idx + 1 < curve_metas.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"p\": {}, \"quintic_f\": [{}, {}, {}, {}, {}, {}], \"jacobian_order\": {}, \"cofactor\": {}, \"prime_r\": {}, \"a1\": {}, \"a2\": {}, \"hasse_witt_det_mod_p\": {}, \"seeds_per_arm\": {}}}{comma}\n",
            m.p, m.f[0], m.f[1], m.f[2], m.f[3], m.f[4], m.f[5], m.jacobian_order, m.cofactor, m.r, m.a1, m.a2, m.det_hw, m.seeds_run
        ));
    }
    js.push_str("  ],\n");

    js.push_str("  \"single_target_ladder\": [\n");
    for (idx, s) in arm_summaries.iter().enumerate() {
        let comma = if idx + 1 < arm_summaries.len() {
            ","
        } else {
            ""
        };
        js.push_str(&format!(
            "    {{\"p\": {}, \"arm\": \"{}\", \"seeds\": {}, \"verified\": {}, \"fb_cols\": {}, \"fb_over_sqrt_r_x1000\": {}, \"median_total_fpm\": {}, \"median_setup_fpm\": {}, \"median_rel_fpm\": {}, \"median_la_fpm\": {}, \"median_verify_fpm\": {}, \"median_two_core_cols\": {}, \"median_reduced_cols\": {}, \"median_sge_pivots\": {}, \"block_width_used\": {}, \"median_spmv_passes\": {}, \"max_group_steps\": {}}}{comma}\n",
            s.p,
            s.arm,
            s.seeds,
            s.verified,
            s.fb_cols,
            s.fb_over_sqrt_r_x1000,
            s.median_total_fpm,
            s.median_setup_fpm,
            s.median_rel_fpm,
            s.median_la_fpm,
            s.median_verify_fpm,
            s.median_two_core_cols,
            s.median_reduced_cols,
            s.median_sge_pivots,
            s.block_width_used,
            s.median_spmv_passes,
            s.max_group_steps
        ));
    }
    js.push_str("  ],\n");

    js.push_str("  \"r4_l1a_pellet_vs_frobenius\": [\n");
    for (idx, r) in pellet_rows.iter().enumerate() {
        let comma = if idx + 1 < pellet_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"p\": {}, \"num_candidates\": {}, \"frozen_r3_frob_fpm_x100\": {}, \"pellet_addchain_frob_fpm_x100\": {}, \"r4_l1a_pellet_zero_frob_fpm_x100\": {}, \"parity_100pct\": {}, \"split_count\": {}, \"quad_irred_count\": {}}}{comma}\n",
            r.p,
            r.num_candidates,
            r.frozen_r3_frob_fpm_x100,
            r.pellet_addchain_frob_fpm_x100,
            r.r4_l1a_pellet_zero_frob_fpm_x100,
            r.parity_100pct,
            r.split_count,
            r.quad_irred_count
        ));
    }
    js.push_str("  ],\n");

    js.push_str("  \"r4_l1b_scaled_ntt_crossover\": [\n");
    for (idx, r) in ntt_crossover_rows.iter().enumerate() {
        let comma = if idx + 1 < ntt_crossover_rows.len() {
            ","
        } else {
            ""
        };
        js.push_str(&format!(
            "    {{\"p\": {}, \"fb_cols\": {}, \"fb_over_sqrt_r_x1000\": {}, \"batch_m\": {}, \"num_candidates\": {}, \"schoolbook_steady_fpm_x100\": {}, \"karatsuba_steady_fpm_x100\": {}, \"ntt_2prime_steady_fpm_x100\": {}, \"ntt_3prime_steady_fpm_x100\": {}, \"schoolbook_cold_fpm_x100\": {}, \"ntt_2prime_cold_fpm_x100\": {}, \"pellet_zero_frob_fpm_x100\": {}, \"frob_r3_fpm_x100\": {}, \"parity_100pct\": {}, \"zero_lp\": {}, \"deg1_1lp\": {}, \"deg1_2lp\": {}, \"quad_1lp\": {}}}{comma}\n",
            r.p,
            r.fb_cols,
            r.fb_over_sqrt_r_x1000,
            r.batch_m,
            r.num_candidates,
            r.schoolbook_steady_fpm_x100,
            r.karatsuba_steady_fpm_x100,
            r.ntt_2prime_steady_fpm_x100,
            r.ntt_3prime_steady_fpm_x100,
            r.schoolbook_cold_fpm_x100,
            r.ntt_2prime_cold_fpm_x100,
            r.pellet_zero_frob_fpm_x100,
            r.frob_r3_fpm_x100,
            r.parity_100pct,
            r.zero_lp,
            r.deg1_1lp,
            r.deg1_2lp,
            r.quad_1lp
        ));
    }
    js.push_str("  ],\n");

    js.push_str("  \"r4_l3_bigray_2d_stepper_bench\": [\n");
    for (idx, b) in bigray_rows.iter().enumerate() {
        let comma = if idx + 1 < bigray_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"p\": {}, \"fb_size\": {}, \"sign_bits\": {}, \"shift_steps\": {}, \"grid_points\": {}, \"zero_hits\": {}, \"splitting_quad_norms\": {}, \"exact_norm_matches\": {}, \"r3_1d_gray_fpm\": {}, \"r4_2d_bigray_fpm\": {}}}{comma}\n",
            b.p,
            b.fb_size,
            b.sign_bits,
            b.shift_steps,
            b.grid_points,
            b.zero_hits,
            b.splitting_quad_norms,
            b.exact_norm_matches,
            b.r3_1d_gray_ops.fpm(),
            b.r4_2d_bigray_ops.fpm()
        ));
    }
    js.push_str("  ],\n");

    js.push_str("  \"identical_matrix_la_ablation\": [\n");
    for (idx, row) in la_ablation_rows.iter().enumerate() {
        let comma = if idx + 1 < la_ablation_rows.len() {
            ","
        } else {
            ""
        };
        js.push_str(&format!(
            "    {{\"p\": {}, \"r\": {}, \"fb_cols\": {}, \"raw_relations\": {}, \"variants\": [",
            row.p, row.r, row.fb_cols, row.raw_relations
        ));
        for (vi, v) in row.variants.iter().enumerate() {
            let vc = if vi + 1 < row.variants.len() {
                ", "
            } else {
                ""
            };
            js.push_str(&format!(
                "{{\"label\": \"{}\", \"verified\": {}, \"two_core_cols\": {}, \"reduced_cols\": {}, \"sge_pivots\": {}, \"block_width\": {}, \"nnz\": {}, \"spmv_passes\": {}, \"reduce_fpm\": {}, \"wiedemann_fpm\": {}, \"total_la_fpm\": {}}}{vc}",
                v.label,
                v.verified,
                v.two_core_cols,
                v.reduced_cols,
                v.sge_eliminated_pivots,
                v.block_width_used,
                v.matrix_nnz,
                v.seq_spmv_passes,
                v.reduce_ops.fpm(),
                v.wiedemann_ops.fpm(),
                v.total_la_ops.fpm()
            ));
        }
        js.push_str(&format!("]}}{comma}\n"));
    }
    js.push_str("  ],\n");

    js.push_str("  \"multi_target_amortization\": [\n");
    for (idx, m) in mt_rows.iter().enumerate() {
        let comma = if idx + 1 < mt_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"p\": {}, \"order_free\": {}, \"k_targets\": {}, \"batches\": {}, \"total_targets_solved\": {}, \"all_verified\": {}, \"fb_cols\": {}, \"fb_over_sqrt_r_x1000\": {}, \"two_core_cols\": {}, \"reduced_cols\": {}, \"block_width_used\": {}, \"median_batch_total_fpm\": {}, \"median_fpm_per_target\": {}, \"median_cold_la_fpm\": {}, \"median_descent_fpm_per_target\": {}, \"max_group_steps\": {}}}{comma}\n",
            m.p,
            m.order_free,
            m.k_targets,
            m.batches,
            m.total_targets_solved,
            m.all_verified,
            m.fb_cols,
            m.fb_over_sqrt_r_x1000,
            m.two_core_cols,
            m.reduced_cols,
            m.block_width_used,
            m.median_batch_total_fpm,
            m.median_fpm_per_target,
            m.median_cold_la_fpm,
            m.median_descent_fpm_per_target,
            m.max_group_steps
        ));
    }
    js.push_str("  ],\n");

    js.push_str("  \"paired_aa_controls\": [\n");
    for (idx, a) in aa_rows.iter().enumerate() {
        let comma = if idx + 1 < aa_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"p\": {}, \"pairs\": {}, \"all_verified\": {}, \"median_arm_a_fpm\": {}, \"median_arm_b_fpm\": {}, \"ratio_x1000\": {}}}{comma}\n",
            a.p,
            a.pairs,
            a.all_verified,
            a.median_arm_a_fpm,
            a.median_arm_b_fpm,
            a.ratio_x1000
        ));
    }
    js.push_str("  ]\n");
    js.push_str("}\n");

    let out_p = Path::new(&out_path);
    if let Some(parent) = out_p.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output parent directory");
        }
    }
    fs::write(out_p, js.as_bytes()).expect("write deterministic campaign JSON");
    println!(
        "Wrote {} ({} bytes): total_disjoint_dlp_solves={} (known={} + order_free={} + control={}), non_dlp_benchmark_runs={}, negative_controls_rejected={}",
        out_path,
        js.len(),
        total_disjoint_dlp_solves,
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        non_dlp_benchmark_runs,
        negative_rejections
    );
}

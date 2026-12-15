#![forbid(unsafe_code)]
//! Deterministic Round-5 Pure Index Calculus Genus-2 Campaign Runner & JSON Receipt Emitter.
//!
//! Usage:
//!   r5_g2_campaign [--out <path>]
//!
//! Emits a timestamp-free, bitwise-reproducible JSON receipt covering:
//! 1. Explicit Disjoint Solve Accounting (`solve_accounting`).
//! 2. 8-Rung General Ordinary Non-Special Curve Ladder (`p in {251..32771}`, `>30`-bit `r`).
//! 3. Head-to-Head Single-Target IC-vs-IC Ladder (`2` Frozen Round-4 + `4` Round-5 Arms).
//! 4. OLS Log-Log Empirical FPM Exponent Fits (`beta_R5` vs `beta_R4` vs `p` and `r`, `R^2`, 95% CI).
//! 5. Apples-to-Apples Identical-Matrix 5-Way LA & Branchless Sign-Split `+-1` `SpMV` Ablation.
//! 6. Multi-Target (`K in {1, 4, 16, 32}`) Known-Order & Order-Free (`r = None`) Sweep up to `p = 16411`.
//! 7. Independent-Seed Paired A/A Control & Negative / Special-Curve Rejection Controls.

use std::env;
use std::fs;
use std::path::Path;

use hecdlp_pure_ic_r5_g2_20261213::curve::{
    find_general_ordinary_g2_with_prime_subgroup, CurveG2, DivisorG2,
};
use hecdlp_pure_ic_r5_g2_20261213::field::{ols_log_log_exponent, OlsLogLogFit, OpCount, Rng64};
use hecdlp_pure_ic_r5_g2_20261213::invariants::{
    validate_ordinary_non_special_elliptic, validate_subgroup_security_invariants,
};
use hecdlp_pure_ic_r5_g2_20261213::solver::{
    benchmark_identical_matrix_r5_la_ablation, solve_multi_target_pure_ic_r5, solve_pure_ic_r5,
    IdenticalMatrixR5AblationRow, PureIcArmR5,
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
    r_bits: u32,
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
    median_one_lp_contracted: u64,
    median_reduced_cols: u64,
    median_sge_pivots: u64,
    block_width_used: usize,
    median_spmv_passes: u64,
    median_spmv_fmul_saved: u64,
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
    one_lp_contracted: usize,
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
    let mut out_path = String::from("receipts/r5_g2_campaign.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }

    // 8-rung ladder extending up to `p = 32771` (`>30`-bit prime `r`, kept fast `< 45s`!):
    let rungs: &[(u64, usize, u64)] = &[
        (251, 4, 4),
        (521, 4, 4),
        (1031, 4, 4),
        (2081, 4, 4),
        (4099, 4, 4),
        (8209, 3, 4),
        (16411, 3, 2),
        (32771, 2, 1),
    ];

    let arms = [
        PureIcArmR5::FrozenR4BiGraySgeDelayedB4Ic,
        PureIcArmR5::FrozenR4BiGraySgeDelayedB8Ic,
        PureIcArmR5::LeadR5L2TwoHit1LpContractSignSplitB4Ic,
        PureIcArmR5::LeadR5L1L3SignSplitDelayedBw8Ic,
        PureIcArmR5::LeadR5L1L3SignSplitDelayedBw16Ic,
        PureIcArmR5::LeadR5L4OrderFreeUnimodSgeSignSplitIc,
    ];

    let mut disjoint_known_order_solves: usize = 0;
    let mut disjoint_order_free_solves: usize = 0;
    let mut disjoint_control_solves: usize = 0;
    let mut non_dlp_benchmark_runs: usize = 0;

    let mut curve_metas: Vec<RungCurveMeta> = Vec::with_capacity(rungs.len());
    let mut arm_summaries: Vec<ArmRungSummary> = Vec::with_capacity(rungs.len() * arms.len());
    let mut la_ablation_rows: Vec<IdenticalMatrixR5AblationRow> = Vec::with_capacity(rungs.len());
    let mut rung_curves: Vec<(CurveG2, u64, u64, DivisorG2)> = Vec::with_capacity(rungs.len());

    for &(p, num_seeds, max_cof) in rungs {
        let (curve, order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(p, 0xA5_2026_0000 ^ p, max_cof)
                .unwrap_or_else(|e| panic!("curve generation failed at p={p}: {e}"));
        let r_bits = 64 - r.leading_zeros();
        if p == 32771 {
            assert!(r > (1u64 << 30), "Rung 8 prime r must exceed 30 bits");
        }

        curve_metas.push(RungCurveMeta {
            p,
            f: curve.f,
            jacobian_order: order,
            cofactor: h,
            r,
            r_bits,
            a1: curve.invariants.a1,
            a2: curve.invariants.a2,
            det_hw: curve.invariants.det_hasse_witt,
            seeds_run: num_seeds,
        });

        let mut ch_rng = Rng64::new(0xC5A1_1E46 ^ p.wrapping_mul(0x9E37_79B9));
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
            let solver_seed = 0x5017_E500 ^ (p << 8) ^ (s_idx as u64);
            challenges.push((secret, d2, solver_seed));
        }

        for arm in arms {
            let is_order_free = arm == PureIcArmR5::LeadR5L4OrderFreeUnimodSgeSignSplitIc;
            // On Rung 8 (`p = 32771`), run 1 Order-Free seed to stay cleanly `< 45s` total!
            let active_challenges = if is_order_free && p == 32771 {
                &challenges[..1]
            } else {
                &challenges[..]
            };
            let mut tot_fpms = Vec::with_capacity(active_challenges.len());
            let mut set_fpms = Vec::with_capacity(active_challenges.len());
            let mut rel_fpms = Vec::with_capacity(active_challenges.len());
            let mut la_fpms = Vec::with_capacity(active_challenges.len());
            let mut ver_fpms = Vec::with_capacity(active_challenges.len());
            let mut two_cores = Vec::with_capacity(active_challenges.len());
            let mut one_lps = Vec::with_capacity(active_challenges.len());
            let mut red_cols = Vec::with_capacity(active_challenges.len());
            let mut sge_pivs = Vec::with_capacity(active_challenges.len());
            let mut passes = Vec::with_capacity(active_challenges.len());
            let mut fmul_saved = Vec::with_capacity(active_challenges.len());
            let mut verified_cnt = 0usize;
            let mut fb_cols = 0usize;
            let mut fb_ratio = 0u64;
            let mut bw_used = 0usize;
            let mut max_gsteps = 0u64;

            for &(secret, ref d2, s_seed) in active_challenges {
                let r_arg = if is_order_free { None } else { Some(r) };
                let res = solve_pure_ic_r5(&curve, &d1, d2, r_arg, s_seed, arm);
                assert!(
                    res.verified && res.recovered_d == Some(secret),
                    "Campaign solve failed: p={} arm={} seed={:#x}",
                    p,
                    arm.name(),
                    s_seed
                );
                assert!(res.fb_over_sqrt_r_x1000 < 500);
                assert_eq!(res.group_steps, 0);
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
                one_lps.push(res.one_lp_contracted as u64);
                red_cols.push(res.reduced_cols as u64);
                sge_pivs.push(res.sge_eliminated_pivots as u64);
                passes.push(res.seq_spmv_passes);
                fmul_saved.push(res.spmv_fmul_saved);
            }

            arm_summaries.push(ArmRungSummary {
                p,
                arm: arm.name(),
                seeds: active_challenges.len(),
                verified: verified_cnt,
                fb_cols,
                fb_over_sqrt_r_x1000: fb_ratio,
                median_total_fpm: median_u64(tot_fpms),
                median_setup_fpm: median_u64(set_fpms),
                median_rel_fpm: median_u64(rel_fpms),
                median_la_fpm: median_u64(la_fpms),
                median_verify_fpm: median_u64(ver_fpms),
                median_two_core_cols: median_u64(two_cores),
                median_one_lp_contracted: median_u64(one_lps),
                median_reduced_cols: median_u64(red_cols),
                median_sge_pivots: median_u64(sge_pivs),
                block_width_used: bw_used,
                median_spmv_passes: median_u64(passes),
                median_spmv_fmul_saved: median_u64(fmul_saved),
                max_group_steps: max_gsteps,
            });
        }

        // Non-DLP Benchmark: Identical-Matrix 5-way LA + Sign-Split `SpMV` Ablation:
        let abl = benchmark_identical_matrix_r5_la_ablation(
            &curve,
            &d1,
            &challenges[0].1,
            r,
            0xAB1A_0005 ^ p,
        );
        assert!(abl.spmv_bench.parity_100pct);
        for v in &abl.variants {
            assert!(v.verified && v.recovered_d == Some(challenges[0].0));
        }
        non_dlp_benchmark_runs += abl.variants.len() + 1;
        la_ablation_rows.push(abl);
    }

    // Compute exact OLS log-log empirical FPM exponent fits (`beta` vs `p` and `r`, `R^2`, 95% CI):
    let ps_f64: Vec<f64> = curve_metas.iter().map(|m| m.p as f64).collect();
    let rs_f64: Vec<f64> = curve_metas.iter().map(|m| m.r as f64).collect();
    let mut ols_fits: Vec<(&'static str, OlsLogLogFit, OlsLogLogFit)> = Vec::new();
    for arm in [
        PureIcArmR5::FrozenR4BiGraySgeDelayedB4Ic,
        PureIcArmR5::FrozenR4BiGraySgeDelayedB8Ic,
        PureIcArmR5::LeadR5L2TwoHit1LpContractSignSplitB4Ic,
        PureIcArmR5::LeadR5L1L3SignSplitDelayedBw8Ic,
        PureIcArmR5::LeadR5L1L3SignSplitDelayedBw16Ic,
    ] {
        let ys: Vec<f64> = curve_metas
            .iter()
            .map(|m| {
                arm_summaries
                    .iter()
                    .find(|s| s.p == m.p && s.arm == arm.name())
                    .unwrap()
                    .median_total_fpm as f64
            })
            .collect();
        ols_fits.push((
            arm.name(),
            ols_log_log_exponent(&ps_f64, &ys),
            ols_log_log_exponent(&rs_f64, &ys),
        ));
    }

    // Multi-Target (`K in {1, 4, 16, 32}`) Known-Order & Order-Free (`r = None`) Disjoint Sweeps
    // across `p in {2081, 8209, 16411}` (including `K = 32` Order-Free at `p = 16411`!):
    let mt_primes: &[(u64, usize)] = &[(2081, 2), (8209, 1), (16411, 1)];
    let mt_ks: &[usize] = &[1, 4, 16, 32];
    let mut mt_rows: Vec<MultiTargetSummaryRow> = Vec::new();

    for &(p, batches) in mt_primes {
        let &(ref curve, _h, r, ref d1) = rung_curves
            .iter()
            .find(|x| x.0.p == p)
            .expect("rung curve exists");
        for &order_free in &[false, true] {
            for &k_targets in mt_ks {
                let mut tot_fpms = Vec::with_capacity(batches);
                let mut per_tgt_fpms = Vec::with_capacity(batches);
                let mut la_fpms = Vec::with_capacity(batches);
                let mut desc_per_tgt = Vec::with_capacity(batches);
                let mut all_ok = true;
                let mut fb_cols = 0usize;
                let mut fb_ratio = 0u64;
                let mut two_core = 0usize;
                let mut one_lp = 0usize;
                let mut red_cols = 0usize;
                let mut bw_used = 0usize;
                let mut max_gs = 0u64;

                for b_idx in 0..batches {
                    let domain_tag = if order_free {
                        0x5554_4F46_0000_0000u64
                    } else {
                        0x5554_4B4E_0000_0000u64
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
                    let res = solve_multi_target_pure_ic_r5(curve, d1, &targets, r_arg, s_seed);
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
                    one_lp = res.one_lp_contracted;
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
                    one_lp_contracted: one_lp,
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

    // Disjoint Paired A/A Control (`p in {1031, 4099, 16411}`, `4` pairs x `2` = `24` control solves):
    let mut aa_rows: Vec<PairedAaSummaryRow> = Vec::new();
    for &p in &[1031u64, 4099, 16411] {
        let &(ref curve, _h, r, ref d1) = rung_curves
            .iter()
            .find(|x| x.0.p == p)
            .expect("rung curve exists");
        let pairs = 4usize;
        let mut rng_aa = Rng64::new(0xAA05_C047_0000 ^ p);
        let mut gops = OpCount::ZERO;
        let mut a_fpms = Vec::with_capacity(pairs);
        let mut b_fpms = Vec::with_capacity(pairs);
        let mut all_ok = true;

        for idx in 0..pairs {
            let secret = 2 + rng_aa.gen_range(r - 3);
            let d2 = curve.harley_scalar_mul(d1, secret, &mut gops);
            let out_a = solve_pure_ic_r5(
                curve,
                d1,
                &d2,
                Some(r),
                0xAAA5_0000 ^ (p << 4) ^ (idx as u64),
                PureIcArmR5::LeadR5L2TwoHit1LpContractSignSplitB4Ic,
            );
            let out_b = solve_pure_ic_r5(
                curve,
                d1,
                &d2,
                Some(r),
                0xBBB5_0000 ^ (p << 4) ^ (idx as u64),
                PureIcArmR5::LeadR5L2TwoHit1LpContractSignSplitB4Ic,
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

    // Negative & Special-Curve Rejections (`9/9`):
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
        if !solve_pure_ic_r5(
            c0,
            g0,
            &bad,
            Some(r0),
            0xDEAD_0001,
            PureIcArmR5::LeadR5L2TwoHit1LpContractSignSplitB4Ic,
        )
        .verified
        {
            negative_rejections += 1;
        }
        if !solve_pure_ic_r5(
            c0,
            &DivisorG2::IDENTITY,
            g0,
            Some(r0),
            0xDEAD_0002,
            PureIcArmR5::LeadR5L2TwoHit1LpContractSignSplitB4Ic,
        )
        .verified
        {
            negative_rejections += 1;
        }
    }
    assert_eq!(negative_rejections, 9);

    let total_disjoint_dlp_solves =
        disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves;

    let mut js = String::with_capacity(96 * 1024);
    js.push_str("{\n");
    js.push_str("  \"campaign\": \"hecdlp_pure_ic_r5_g2_20261213\",\n");
    js.push_str("  \"genus\": 2,\n");
    js.push_str("  \"round\": 5,\n");
    js.push_str("  \"pure_index_calculus_only\": true,\n");
    js.push_str("  \"zero_non_ic_subroutines\": true,\n");
    js.push_str("  \"zero_group_walk_target_descent\": true,\n");
    js.push_str("  \"sub_sqrt_gate_enforced\": \"|B| / sqrt(r) < 0.50\",\n");
    js.push_str("  \"cost_metric\": \"FPM = fmul + fsqr + 10 * finv\",\n");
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
            "    {{\"p\": {}, \"quintic_f\": [{}, {}, {}, {}, {}, {}], \"jacobian_order\": {}, \"cofactor\": {}, \"prime_r\": {}, \"r_bits\": {}, \"a1\": {}, \"a2\": {}, \"hasse_witt_det_mod_p\": {}, \"seeds_per_arm\": {}}}{comma}\n",
            m.p, m.f[0], m.f[1], m.f[2], m.f[3], m.f[4], m.f[5], m.jacobian_order, m.cofactor, m.r, m.r_bits, m.a1, m.a2, m.det_hw, m.seeds_run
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
            "    {{\"p\": {}, \"arm\": \"{}\", \"seeds\": {}, \"verified\": {}, \"fb_cols\": {}, \"fb_over_sqrt_r_x1000\": {}, \"median_total_fpm\": {}, \"median_setup_fpm\": {}, \"median_rel_fpm\": {}, \"median_la_fpm\": {}, \"median_verify_fpm\": {}, \"median_two_core_cols\": {}, \"median_one_lp_contracted\": {}, \"median_reduced_cols\": {}, \"median_sge_pivots\": {}, \"block_width_used\": {}, \"median_spmv_passes\": {}, \"median_spmv_fmul_saved\": {}, \"max_group_steps\": {}}}{comma}\n",
            s.p, s.arm, s.seeds, s.verified, s.fb_cols, s.fb_over_sqrt_r_x1000, s.median_total_fpm, s.median_setup_fpm, s.median_rel_fpm, s.median_la_fpm, s.median_verify_fpm, s.median_two_core_cols, s.median_one_lp_contracted, s.median_reduced_cols, s.median_sge_pivots, s.block_width_used, s.median_spmv_passes, s.median_spmv_fmul_saved, s.max_group_steps
        ));
    }
    js.push_str("  ],\n");

    js.push_str("  \"ols_log_log_exponent_fits\": [\n");
    for (idx, (arm_name, fit_p, fit_r)) in ols_fits.iter().enumerate() {
        let comma = if idx + 1 < ols_fits.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"arm\": \"{arm_name}\", \"n_rungs\": {}, \"beta_vs_p\": {:.6}, \"r2_vs_p\": {:.6}, \"ci95_low_p\": {:.6}, \"ci95_high_p\": {:.6}, \"beta_vs_r\": {:.6}, \"r2_vs_r\": {:.6}, \"ci95_low_r\": {:.6}, \"ci95_high_r\": {:.6}}}{comma}\n",
            fit_p.n_points, fit_p.beta, fit_p.r_squared, fit_p.ci95_low, fit_p.ci95_high, fit_r.beta, fit_r.r_squared, fit_r.ci95_low, fit_r.ci95_high
        ));
    }
    js.push_str("  ],\n");

    js.push_str("  \"identical_matrix_r5_la_ablation\": [\n");
    for (idx, row) in la_ablation_rows.iter().enumerate() {
        let comma = if idx + 1 < la_ablation_rows.len() {
            ","
        } else {
            ""
        };
        js.push_str(&format!(
            "    {{\"p\": {}, \"r\": {}, \"fb_cols\": {}, \"raw_relations\": {}, \"sign_split_spmv_b16\": {{\"nnz\": {}, \"unit_nnz\": {}, \"heavy_nnz\": {}, \"unit_fraction_x1000\": {}, \"generic_fmul_per_pass\": {}, \"sign_split_fmul_per_pass\": {}, \"fmul_reduction_x100\": {}, \"parity_100pct\": {}}}, \"variants\": [",
            row.p,
            row.r,
            row.fb_cols,
            row.raw_relations,
            row.spmv_bench.nnz,
            row.spmv_bench.unit_nnz,
            row.spmv_bench.heavy_nnz,
            row.spmv_bench.unit_fraction_x1000,
            row.spmv_bench.generic_spmv_fmul_per_pass_b16,
            row.spmv_bench.sign_split_spmv_fmul_per_pass_b16,
            row.spmv_bench.fmul_reduction_x100,
            row.spmv_bench.parity_100pct
        ));
        for (vi, v) in row.variants.iter().enumerate() {
            let vc = if vi + 1 < row.variants.len() {
                ", "
            } else {
                ""
            };
            js.push_str(&format!(
                "{{\"label\": \"{}\", \"verified\": {}, \"two_core_cols\": {}, \"one_lp_contracted\": {}, \"reduced_cols\": {}, \"sge_pivots\": {}, \"block_width\": {}, \"nnz\": {}, \"unit_nnz\": {}, \"spmv_passes\": {}, \"spmv_fmul_saved\": {}, \"mod_reductions_saved\": {}, \"reduce_fpm\": {}, \"wiedemann_fpm\": {}, \"total_la_fpm\": {}}}{vc}",
                v.label, v.verified, v.two_core_cols, v.one_lp_contracted, v.reduced_cols, v.sge_pivots, v.block_width, v.nnz, v.unit_nnz, v.spmv_passes, v.spmv_fmul_saved, v.mod_reductions_saved, v.reduce_ops.fpm(), v.wiedemann_ops.fpm(), v.total_la_ops.fpm()
            ));
        }
        js.push_str(&format!("]}}{comma}\n"));
    }
    js.push_str("  ],\n");

    js.push_str("  \"multi_target_amortization\": [\n");
    for (idx, m) in mt_rows.iter().enumerate() {
        let comma = if idx + 1 < mt_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"p\": {}, \"order_free\": {}, \"k_targets\": {}, \"batches\": {}, \"total_targets_solved\": {}, \"all_verified\": {}, \"fb_cols\": {}, \"fb_over_sqrt_r_x1000\": {}, \"two_core_cols\": {}, \"one_lp_contracted\": {}, \"reduced_cols\": {}, \"block_width_used\": {}, \"median_batch_total_fpm\": {}, \"median_fpm_per_target\": {}, \"median_cold_la_fpm\": {}, \"median_descent_fpm_per_target\": {}, \"max_group_steps\": {}}}{comma}\n",
            m.p, m.order_free, m.k_targets, m.batches, m.total_targets_solved, m.all_verified, m.fb_cols, m.fb_over_sqrt_r_x1000, m.two_core_cols, m.one_lp_contracted, m.reduced_cols, m.block_width_used, m.median_batch_total_fpm, m.median_fpm_per_target, m.median_cold_la_fpm, m.median_descent_fpm_per_target, m.max_group_steps
        ));
    }
    js.push_str("  ],\n");

    js.push_str("  \"paired_aa_controls\": [\n");
    for (idx, a) in aa_rows.iter().enumerate() {
        let comma = if idx + 1 < aa_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"p\": {}, \"pairs\": {}, \"all_verified\": {}, \"median_arm_a_fpm\": {}, \"median_arm_b_fpm\": {}, \"ratio_x1000\": {}}}{comma}\n",
            a.p, a.pairs, a.all_verified, a.median_arm_a_fpm, a.median_arm_b_fpm, a.ratio_x1000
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

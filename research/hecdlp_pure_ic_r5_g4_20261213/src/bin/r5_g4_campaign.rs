//! Round-5 Pure-IC Genus-4 (`g = 4`) Master Benchmark & Campaign Receipt Emitter (`r5_g4_campaign`).

#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;

use hecdlp_pure_ic_r5_g4::curve::{
    validate_nonspecial_depressed_cubic, validate_subgroup_order_nonspecial, Curve4, Div4,
};
use hecdlp_pure_ic_r5_g4::field::{FieldTables, OpCounter, Rng64};
use hecdlp_pure_ic_r5_g4::odd_sieve_zerowalk::{
    solve_r4_order_free_unimodular_sge_multi_target_ic, FactorBase,
};
use hecdlp_pure_ic_r5_g4::order::{
    exact_jacobian_order_newton_girard_small_p, exact_jacobian_order_pure_ic,
    select_general_ordinary_rung,
};
use hecdlp_pure_ic_r5_g4::phi4_cremona_conic::{
    profile_cremona_2node_conic_smoothness, select_phi4_2node_rung,
    solve_r4_l2_phi4_cremona_conic_ic, solve_r5_phi4_cremona_dcap3_sge_sign_split_ic,
};
use hecdlp_pure_ic_r5_g4::solvers::{
    benchmark_five_way_r5_la_on_real_jac, fit_ols_log_log, solve_pure_ic_r4, OlsLogLogFit,
    PureIcSolverArmR4,
};

fn median_u64(vals: &[u64]) -> u64 {
    let mut s = vals.to_vec();
    s.sort_unstable();
    s[s.len() / 2]
}

fn mean_f64(vals: &[u64]) -> f64 {
    (vals.iter().sum::<u64>() as f64) / (vals.len().max(1) as f64)
}

fn fmt_u64_arr(xs: &[u64]) -> String {
    let inner: Vec<String> = xs.iter().map(|x| x.to_string()).collect();
    format!("[{}]", inner.join(", "))
}

fn fmt_ols(fit: &OlsLogLogFit) -> String {
    format!(
        "{{\"n_points\": {}, \"beta\": {:.4}, \"intercept\": {:.4}, \"r_squared\": {:.6}, \"se_beta\": {:.4}, \"ci95_lo\": {:.4}, \"ci95_hi\": {:.4}}}",
        fit.n_points, fit.beta, fit.intercept, fit.r_squared, fit.se_beta, fit.ci95_lo, fit.ci95_hi
    )
}

fn parse_out_path() -> PathBuf {
    let args: Vec<String> = env::args().collect();
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            return PathBuf::from(&args[i + 1]);
        }
        i += 1;
    }
    PathBuf::from("research/hecdlp_pure_ic_r5_g4_20261213/receipts/r5_genus4_campaign.json")
}

fn run_exclusion_and_guard_checks() -> (usize, usize, usize) {
    let mut passed = 0usize;
    let total = 12usize;
    if Curve4::new_general_ordinary(131, &[5, 0, 0, 0, 0, 0, 0, 0, 0, 1]).is_err() {
        passed += 1;
    }
    if Curve4::new_general_ordinary(131, &[5, 7, 0, 0, 0, 0, 0, 0, 0, 1]).is_err() {
        passed += 1;
    }
    if Curve4::new_general_ordinary(131, &[0, 3, 0, 5, 0, 7, 0, 11, 0, 1]).is_err() {
        passed += 1;
    }
    if Curve4::new_general_ordinary(131, &[1, 2, 3, 0, 0, 0, 0, 0, 0, 1]).is_err() {
        passed += 1;
    }
    if validate_nonspecial_depressed_cubic(131, 0, 9).is_err() {
        passed += 1;
    }
    if validate_nonspecial_depressed_cubic(131, 9, 0).is_err() {
        passed += 1;
    }
    if validate_nonspecial_depressed_cubic(131, 0, 0).is_err() {
        passed += 1;
    }
    if validate_subgroup_order_nonspecial(131, 131u128.pow(4), 131).is_err() {
        passed += 1;
    }
    if validate_subgroup_order_nonspecial(131, 131 * 1000, 131).is_err() {
        passed += 1;
    }
    if validate_subgroup_order_nonspecial(131, 130 * 7, 130).is_err() {
        passed += 1;
    }
    if validate_subgroup_order_nonspecial(131, (131u128 * 131 - 1) * 5, 131 * 131 - 1).is_err() {
        passed += 1;
    }
    let sub_sqrt_caught = std::panic::catch_unwind(|| {
        let rung = select_general_ordinary_rung(83, 0x5234_0001 ^ 83, 1_000_000);
        let mut ops = OpCounter::default();
        let tables = FieldTables::build(83, &mut ops);
        let fb = FactorBase::build(&rung.curve, &tables, 19, true, &mut ops);
        let _ = fb.assert_sub_sqrt_bound(100);
    })
    .is_err();
    if sub_sqrt_caught {
        passed += 1;
    }

    let mut ops = OpCounter::default();
    let p_sm = 23u64;
    let tables = FieldTables::build(p_sm, &mut ops);
    let mut rng = Rng64::new(0x5235_4E47_0023);
    let mut ng_parity = 0usize;
    for _ in 0..256 {
        let mut c = [0u64; 10];
        c[9] = 1;
        for slot in c.iter_mut().take(9) {
            *slot = rng.gen_range_u64(p_sm);
        }
        let Ok(curve) = Curve4::new_general_ordinary(p_sm, &c) else {
            continue;
        };
        let (ng_ord, _) = exact_jacobian_order_newton_girard_small_p(&curve, &tables);
        if let Some((ic_ord, _)) =
            exact_jacobian_order_pure_ic(&curve, &tables, 0x5235_0023 + ng_parity as u64, &mut ops)
        {
            assert_eq!(ng_ord, ic_ord);
            ng_parity += 1;
            if ng_parity >= 2 {
                break;
            }
        }
    }
    (passed, total, ng_parity)
}

fn main() {
    let out_path = parse_out_path();
    let (guards_passed, guards_total, ng_parity) = run_exclusion_and_guard_checks();
    assert_eq!(guards_passed, guards_total);
    assert_eq!(ng_parity, 2);

    let mut disjoint_known_order_solves = 0usize;
    let mut disjoint_order_free_solves = 0usize;
    let mut disjoint_control_solves = 0usize;
    let mut non_dlp_benchmark_runs = 0usize;

    // =========================================================================
    // TRACK 1: 6-Rung General Ordinary `Jac(C_4)` Scaling Ladder (`p = 83..2053`)
    // =========================================================================
    let t1_specs: [(u64, u64, u128); 6] = [
        (83, 0x5234_0001 ^ 83, 1_000_000),
        (131, 0x5234_0001 ^ 131, 2_000_000),
        (257, 0x5234_0001 ^ 257, 20_000_000),
        (509, 0x5234_0001 ^ 509, 500_000_000),
        (1031, 0x5234_0001 ^ 1031, 50_000_000_000),
        (2053, 0x5235_2053, 1_000_000_000_000),
    ];
    let t1_arms = [
        PureIcSolverArmR4::R4L3BiGraySplitEven,
        PureIcSolverArmR4::R4L4OddGrayZeroWalkSgeBw8,
        PureIcSolverArmR4::R5L2FusedBiGrayDcap3SgeSignSplit,
        PureIcSolverArmR4::R5L3OddGrayDcap3SgeSignSplit,
    ];
    let t1_seeds = 3usize;
    let mut certified_rungs = Vec::with_capacity(t1_specs.len());
    let mut track1_json = Vec::new();
    let mut t1_ps_f64 = Vec::new();
    let mut t1_med_r4_bigray = Vec::new();
    let mut t1_med_r4_odd = Vec::new();
    let mut t1_med_r5_bigray = Vec::new();
    let mut t1_med_r5_odd = Vec::new();

    for &(p, seed_base, min_r) in &t1_specs {
        let rung = select_general_ordinary_rung(p, seed_base, min_r);
        let mut target_ops = OpCounter::default();
        let mut targets = Vec::with_capacity(t1_seeds);
        let mut secrets = Vec::with_capacity(t1_seeds);
        for s in 0..t1_seeds {
            let mut rng = Rng64::new(0x5235_4734_5431_0000 ^ (p << 20) ^ (s as u64));
            let sec = 2 + rng.gen_range_u128(rung.r - 3);
            let d2 = rung.curve.scalar_mul(&rung.generator, sec, &mut target_ops);
            secrets.push(sec);
            targets.push(d2);
        }

        let mut arm_meds = [0u64; 4];
        let mut arm_jsons = Vec::new();
        for (ai, &arm) in t1_arms.iter().enumerate() {
            let mut totals = Vec::with_capacity(t1_seeds);
            let mut harvests = Vec::with_capacity(t1_seeds);
            let mut descents = Vec::with_capacity(t1_seeds);
            let mut las = Vec::with_capacity(t1_seeds);
            let mut cols_bef = Vec::with_capacity(t1_seeds);
            let mut cols_aft = Vec::with_capacity(t1_seeds);
            let mut max_bw = 0usize;
            for s in 0..t1_seeds {
                let rep = solve_pure_ic_r4(
                    arm,
                    &rung.curve,
                    &rung.generator,
                    &targets[s],
                    Some(rung.r),
                    0x5235_1111_0000 ^ (p << 12) ^ (s as u64),
                )
                .expect("Track-1 coordinate-only solve must succeed");
                assert!(rep.verified && rep.d_hat == secrets[s]);
                assert_eq!(rep.relation_ops.jops, 0);
                assert_eq!(rep.descent_jops, 0);
                totals.push(rep.total_ops.fpm());
                harvests.push(rep.relation_ops.fpm());
                descents.push(rep.descent_ops.fpm());
                las.push(rep.la_ops.fpm());
                cols_bef.push(rep.active_la_cols_before_sge as u64);
                cols_aft.push(rep.active_la_cols_after_sge as u64);
                max_bw = max_bw.max(rep.block_width_used);
                disjoint_known_order_solves += 1;
            }
            let med = median_u64(&totals);
            arm_meds[ai] = med;
            let sp_vs_r4_bi = (arm_meds[0] as f64) / (med.max(1) as f64);
            let sp_vs_r4_odd = if ai == 0 {
                0.0
            } else {
                (arm_meds[1] as f64) / (med.max(1) as f64)
            };
            arm_jsons.push(format!(
                "        {{\"arm\": \"{}\", \"verified\": \"{}/{}\", \"mean_total_fpm\": {:.1}, \"median_total_fpm\": {}, \"mean_harvest_fpm\": {:.1}, \"mean_zerowalk_descent_fpm\": {:.1}, \"mean_la_fpm\": {:.1}, \"mean_cols_before_sge\": {:.1}, \"mean_cols_after_sge\": {:.1}, \"max_block_width\": {}, \"descent_jops\": 0, \"speedup_vs_frozen_r4_bigray\": {:.3}, \"speedup_vs_frozen_r4_oddgray\": {:.3}}}",
                arm.label(),
                t1_seeds,
                t1_seeds,
                mean_f64(&totals),
                med,
                mean_f64(&harvests),
                mean_f64(&descents),
                mean_f64(&las),
                mean_f64(&cols_bef),
                mean_f64(&cols_aft),
                max_bw,
                sp_vs_r4_bi,
                sp_vs_r4_odd
            ));
        }
        let sp0_odd = (arm_meds[1] as f64) / (arm_meds[0].max(1) as f64);
        arm_jsons[0] = arm_jsons[0].replace(
            "\"speedup_vs_frozen_r4_oddgray\": 0.000",
            &format!("\"speedup_vs_frozen_r4_oddgray\": {:.3}", sp0_odd),
        );

        t1_ps_f64.push(p as f64);
        t1_med_r4_bigray.push(arm_meds[0] as f64);
        t1_med_r4_odd.push(arm_meds[1] as f64);
        t1_med_r5_bigray.push(arm_meds[2] as f64);
        t1_med_r5_odd.push(arm_meds[3] as f64);

        let r_bits = 128 - rung.r.leading_zeros();
        track1_json.push(format!(
            "    {{\n      \"p\": {},\n      \"f9_coeffs\": {},\n      \"lpoly_mod_p\": {},\n      \"jacobian_order\": \"{}\",\n      \"subgroup_r\": \"{}\",\n      \"r_bits\": {},\n      \"fb_size\": {},\n      \"fb_over_sqrt_r\": {:.6},\n      \"seeds\": {},\n      \"arms\": [\n{}\n      ]\n    }}",
            p,
            fmt_u64_arr(&rung.coeffs),
            fmt_u64_arr(&rung.curve.lpoly_mod_p),
            rung.jacobian_order,
            rung.r,
            r_bits,
            rung.fb_size,
            rung.fb_over_sqrt_r,
            t1_seeds,
            arm_jsons.join(",\n")
        ));
        certified_rungs.push(rung);
    }

    let ols_r4_bigray = fit_ols_log_log(&t1_ps_f64, &t1_med_r4_bigray);
    let ols_r4_odd = fit_ols_log_log(&t1_ps_f64, &t1_med_r4_odd);
    let ols_r5_bigray = fit_ols_log_log(&t1_ps_f64, &t1_med_r5_bigray);
    let ols_r5_odd = fit_ols_log_log(&t1_ps_f64, &t1_med_r5_odd);

    // =========================================================================
    // TRACK 2: 6-Rung Scaled `Phi_4` Zero-Mul Cremona 2-Node Conic Ladder (`p = 131..2053`)
    // =========================================================================
    let phi_specs: [(u64, u64, u128, usize); 6] = [
        (131, 0x5234_5048 ^ 131, 2_000_000, 3),
        (181, 0x5234_5048 ^ 181, 5_000_000, 3),
        (257, 0x5234_5048 ^ 257, 10_000_000, 3),
        (509, 0x5234_5048 ^ 509, 10_000_000, 3),
        (1031, 0x5234_5048 ^ 1031, 100_000_000, 3),
        (2053, 0x5235_5048 ^ 2053, 1_000_000_000, 2),
    ];
    let mut track2_json = Vec::new();
    let mut phi_ps_f64 = Vec::new();
    let mut phi_med_r4 = Vec::new();
    let mut phi_med_r5 = Vec::new();
    let mut phi_med_nat = Vec::new();

    for &(p, seed_base, min_r, n_seeds) in &phi_specs {
        let rung = select_phi4_2node_rung(p, seed_base, min_r);
        let prof = profile_cremona_2node_conic_smoothness(&rung.model).expect("Cremona profile");
        non_dlp_benchmark_runs += 1;

        let mut target_ops = OpCounter::default();
        let mut r4_fpms = Vec::with_capacity(n_seeds);
        let mut r5_fpms = Vec::with_capacity(n_seeds);
        let mut r4_la_fpms = Vec::with_capacity(n_seeds);
        let mut r5_la_fpms = Vec::with_capacity(n_seeds);
        let mut nat_fpms = Vec::with_capacity(n_seeds);
        let mut r5_cols_bef = Vec::with_capacity(n_seeds);
        let mut r5_cols_aft = Vec::with_capacity(n_seeds);
        let mut r5_max_bw = 0usize;
        let mut plane_fb = 0usize;
        let mut plane_ratio = 0.0f64;
        let mut deg2_rels_sum = 0usize;

        for s in 0..n_seeds {
            let mut rng = Rng64::new(0x5235_5048_4934_0000 ^ (p << 20) ^ (s as u64));
            let sec = 2 + rng.gen_range_u128(rung.r - 3);
            let d2 = rung
                .model
                .odd_curve
                .scalar_mul(&rung.generator, sec, &mut target_ops);

            let res_r4 = solve_r4_l2_phi4_cremona_conic_ic(
                &rung.model,
                &rung.generator,
                &d2,
                rung.r,
                0x5235_A000 ^ (p << 8) ^ (s as u64),
            )
            .expect("Frozen-R4 Phi4 solve");
            assert!(res_r4.verified && res_r4.d_hat == sec);
            assert_eq!(res_r4.descent_ops.jops, 0);
            disjoint_known_order_solves += 1;

            let res_r5 = solve_r5_phi4_cremona_dcap3_sge_sign_split_ic(
                &rung.model,
                &rung.generator,
                &d2,
                rung.r,
                0x5235_A000 ^ (p << 8) ^ (s as u64),
            )
            .expect("R5 Phi4 solve");
            assert!(res_r5.verified && res_r5.d_hat == sec);
            assert_eq!(res_r5.descent_ops.jops, 0);
            disjoint_known_order_solves += 1;

            let res_nat = solve_pure_ic_r4(
                PureIcSolverArmR4::R5L2FusedBiGrayDcap3SgeSignSplit,
                &rung.model.odd_curve,
                &rung.generator,
                &d2,
                Some(rung.r),
                0x5235_C000 ^ (p << 8) ^ (s as u64),
            )
            .expect("R5 Native BiGray on Phi4 curve");
            assert!(res_nat.verified && res_nat.d_hat == sec);
            assert_eq!(res_nat.descent_jops, 0);
            disjoint_known_order_solves += 1;

            plane_fb = res_r5.plane_fb_size;
            plane_ratio = res_r5.fb_over_sqrt_r;
            deg2_rels_sum += res_r5.cremona_conic_deg2_rels;
            r4_fpms.push(res_r4.total_ops.fpm());
            r5_fpms.push(res_r5.total_ops.fpm());
            r4_la_fpms.push(res_r4.la_ops.fpm());
            r5_la_fpms.push(res_r5.la_ops.fpm());
            nat_fpms.push(res_nat.total_ops.fpm());
            r5_cols_bef.push(res_r5.active_la_cols_before_sge as u64);
            r5_cols_aft.push(res_r5.active_la_cols_after_sge as u64);
            r5_max_bw = r5_max_bw.max(res_r5.block_width_used);
        }

        let med_r4 = median_u64(&r4_fpms);
        let med_r5 = median_u64(&r5_fpms);
        let med_r4_la = median_u64(&r4_la_fpms);
        let med_r5_la = median_u64(&r5_la_fpms);
        let med_nat = median_u64(&nat_fpms);
        let sp_tot = (med_r4 as f64) / (med_r5.max(1) as f64);
        let sp_la = (med_r4_la as f64) / (med_r5_la.max(1) as f64);
        let r_bits = 128 - rung.r.leading_zeros();

        phi_ps_f64.push(p as f64);
        phi_med_r4.push(med_r4 as f64);
        phi_med_r5.push(med_r5 as f64);
        phi_med_nat.push(med_nat as f64);

        track2_json.push(format!(
            "    {{\"p\": {}, \"seeds\": {}, \"cubic_j_invariant\": {}, \"rational_nodes\": {}, \"jacobian_order\": \"{}\", \"subgroup_r\": \"{}\", \"r_bits\": {}, \"plane_fb_size\": {}, \"fb_over_sqrt_r\": {:.6}, \"single_node_deg3_split_rate\": {:.4}, \"cremona_2node_deg2_split_rate\": {:.4}, \"deg2_vs_single_node_yield_ratio\": {:.2}, \"total_cremona_deg2_rels_harvested\": {}, \"frozen_r4_phi4_median_fpm\": {}, \"r5_phi4_median_fpm\": {}, \"frozen_r4_phi4_la_median_fpm\": {}, \"r5_phi4_la_median_fpm\": {}, \"r5_cols_before_sge\": {:.1}, \"r5_cols_after_sge\": {:.1}, \"r5_max_block_width\": {}, \"r5_native_bigray_median_fpm\": {}, \"r5_speedup_vs_frozen_r4_phi4\": {:.3}, \"r5_la_speedup_vs_frozen_r4_phi4\": {:.3}, \"descent_jops\": 0}}",
            p,
            n_seeds,
            rung.model.cubic_j_invariant,
            rung.rational_nodes,
            rung.jacobian_order,
            rung.r,
            r_bits,
            plane_fb,
            plane_ratio,
            prof.single_node_deg3_rate,
            prof.cremona_2node_deg2_rate,
            prof.deg2_vs_single_node_yield_ratio,
            deg2_rels_sum,
            med_r4,
            med_r5,
            med_r4_la,
            med_r5_la,
            mean_f64(&r5_cols_bef),
            mean_f64(&r5_cols_aft),
            r5_max_bw,
            med_nat,
            sp_tot,
            sp_la
        ));
    }

    let ols_phi4_r4 = fit_ols_log_log(&phi_ps_f64, &phi_med_r4);
    let ols_phi4_r5 = fit_ols_log_log(&phi_ps_f64, &phi_med_r5);
    let ols_phi4_nat = fit_ols_log_log(&phi_ps_f64, &phi_med_nat);

    // =========================================================================
    // TRACK 3: 5-Way Identical-Matrix LA Sweep (`p in {83, 131, 257, 509, 1031, 2053}`)
    // =========================================================================
    let mut track3_la_json = Vec::new();
    for rung in &certified_rungs {
        let p = rung.curve.p();
        let cmp = benchmark_five_way_r5_la_on_real_jac(
            &rung.curve,
            &rung.generator,
            rung.r,
            0x5235_4C41_0000 ^ p,
        )
        .expect("5-way LA sweep");
        assert!(cmp.exact_fb_log_parity_all5);
        non_dlp_benchmark_runs += 1;
        track3_la_json.push(format!(
            "    {{\"p\": {}, \"cols_before_sge\": {}, \"rows_before_sge\": {}, \"nnz_before_sge\": {}, \"unit_incidence_pct\": {:.2}, \"sge_cols_after\": {}, \"sge_rows_after\": {}, \"sge_col_shrink_pct\": {:.2}, \"r5_adaptive_block_width\": {}, \"scalar_b1_passes\": {}, \"scalar_b1_fpm\": {}, \"frozen_r4_sge_bw_passes\": {}, \"frozen_r4_sge_bw_fpm\": {}, \"r5_sign_split_bw8_raw_passes\": {}, \"r5_sign_split_bw8_raw_fpm\": {}, \"r5_sign_split_bw16_raw_passes\": {}, \"r5_sign_split_bw16_raw_fpm\": {}, \"r5_sge_sign_split_bw_passes\": {}, \"r5_sge_sign_split_bw_fpm\": {}, \"fpm_speedup_vs_frozen_r4\": {:.3}, \"fpm_speedup_vs_scalar\": {:.3}, \"bw16_pass_reduction_vs_scalar\": {:.3}, \"exact_5way_fb_log_parity\": {}}}",
            p,
            cmp.active_cols_before,
            cmp.active_rows_before,
            cmp.total_nnz_before,
            cmp.unit_incidence_pct,
            cmp.sge_cols_after,
            cmp.sge_rows_after,
            cmp.sge_col_shrink_pct,
            cmp.r5_adaptive_block_width,
            cmp.scalar_total_passes,
            cmp.scalar_fpm,
            cmp.frozen_r4_sge_bw_passes,
            cmp.frozen_r4_sge_bw_fpm,
            cmp.r5_sign_split_bw8_raw_passes,
            cmp.r5_sign_split_bw8_raw_fpm,
            cmp.r5_sign_split_bw16_raw_passes,
            cmp.r5_sign_split_bw16_raw_fpm,
            cmp.r5_sge_sign_split_bw_passes,
            cmp.r5_sge_sign_split_bw_fpm,
            cmp.fpm_speedup_vs_frozen_r4,
            cmp.fpm_speedup_vs_scalar,
            cmp.bw16_pass_reduction_vs_scalar,
            cmp.exact_fb_log_parity_all5
        ));
    }

    // =========================================================================
    // TRACK 4: Order-Free (`r = None`) Unimodular `+-1` `Z`-SGE + Sign-Split BW Multi-Target
    // =========================================================================
    let mut track4_of_json = Vec::new();
    for rung in certified_rungs.iter().take(5) {
        let p = rung.curve.p();
        let ks: &[usize] = if p == 1031 { &[1, 32] } else { &[1, 4, 16, 32] };
        let mut target_ops = OpCounter::default();
        let mut k1_fpm = 0.0f64;
        for &k_num in ks {
            let mut rng = Rng64::new(0x5235_4F46_0000 ^ (p << 16) ^ (k_num as u64));
            let mut secs = Vec::with_capacity(k_num);
            let mut targets = Vec::with_capacity(k_num);
            for _ in 0..k_num {
                let sec = 2 + rng.gen_range_u128(rung.r - 3);
                secs.push(sec);
                targets.push(rung.curve.scalar_mul(&rung.generator, sec, &mut target_ops));
            }
            let rep = solve_r4_order_free_unimodular_sge_multi_target_ic(
                &rung.curve,
                &rung.generator,
                &targets,
                0x2026_1210_4000 ^ (p << 12) ^ (k_num as u64),
            )
            .unwrap_or_else(|| panic!("R5 Order-Free failed at p={p}, k={k_num}"));
            assert!(rep.all_verified);
            assert_eq!(rep.order_discovered_via_crt, rung.r);
            assert_eq!(rep.d_hats, secs);
            assert_eq!(rep.zero_walk_descent_jops, 0);
            disjoint_order_free_solves += k_num;
            if k_num == 1 {
                k1_fpm = rep.amortized_fpm_per_target;
            }
            let amort = k1_fpm / rep.amortized_fpm_per_target.max(1.0);
            track4_of_json.push(format!(
                "    {{\"p\": {}, \"num_targets_k\": {}, \"order_discovered_via_crt\": \"{}\", \"r_bits\": {}, \"fb_size\": {}, \"fb_over_sqrt_r\": {:.6}, \"unimodular_z_cols_before\": {}, \"unimodular_z_cols_after\": {}, \"unimodular_z_shrink_pct\": {:.2}, \"crt_primes_used\": {}, \"mod_r_sge_cols_after\": {}, \"block_width_used\": {}, \"zero_walk_descent_jops\": 0, \"total_fpm\": {}, \"amortized_fpm_per_target\": {:.2}, \"amortization_speedup_vs_k1\": {:.2}}}",
                p,
                k_num,
                rep.order_discovered_via_crt,
                rep.order_bits,
                rep.fb_size,
                rep.fb_over_sqrt_r,
                rep.unimodular_z_sge.active_cols_before,
                rep.unimodular_z_sge.cols_after,
                rep.unimodular_z_sge.col_shrink_pct,
                rep.crt_primes_used,
                rep.mod_r_sge_bw.sge.cols_after,
                rep.mod_r_sge_bw.block_width_used,
                rep.total_ops.fpm(),
                rep.amortized_fpm_per_target,
                amort
            ));
        }
    }

    // =========================================================================
    // TRACK 5: Controls, Negative Rejections, & Bitwise Determinism
    // =========================================================================
    let rung_ctrl = &certified_rungs[1]; // p = 131
    let mut ctrl_ops = OpCounter::default();
    let mut aa_a = Vec::with_capacity(5);
    let mut aa_b = Vec::with_capacity(5);
    for s in 0..5usize {
        let mut rng = Rng64::new(0x5235_4141_0000 ^ (131u64 << 16) ^ (s as u64));
        let sec = 2 + rng.gen_range_u128(rung_ctrl.r - 3);
        let d2 = rung_ctrl
            .curve
            .scalar_mul(&rung_ctrl.generator, sec, &mut ctrl_ops);
        let ra = solve_pure_ic_r4(
            PureIcSolverArmR4::R5L2FusedBiGrayDcap3SgeSignSplit,
            &rung_ctrl.curve,
            &rung_ctrl.generator,
            &d2,
            Some(rung_ctrl.r),
            0xAA55_0000 ^ (s as u64),
        )
        .expect("A/A Stream-Alpha");
        let rb = solve_pure_ic_r4(
            PureIcSolverArmR4::R5L2FusedBiGrayDcap3SgeSignSplit,
            &rung_ctrl.curve,
            &rung_ctrl.generator,
            &d2,
            Some(rung_ctrl.r),
            0xBB66_7777 ^ (s as u64),
        )
        .expect("A/A Stream-Beta");
        assert!(ra.verified && rb.verified && ra.d_hat == sec && rb.d_hat == sec);
        assert_eq!(ra.descent_jops, 0);
        assert_eq!(rb.descent_jops, 0);
        aa_a.push(ra.total_ops.fpm());
        aa_b.push(rb.total_ops.fpm());
        disjoint_control_solves += 2;
    }
    let aa_med_a = median_u64(&aa_a);
    let aa_med_b = median_u64(&aa_b);
    let aa_ratio = (aa_med_a as f64) / (aa_med_b.max(1) as f64);

    let d2_neg = rung_ctrl
        .curve
        .scalar_mul(&rung_ctrl.generator, 42, &mut ctrl_ops);
    let neg_checks = [
        solve_pure_ic_r4(
            PureIcSolverArmR4::R5L2FusedBiGrayDcap3SgeSignSplit,
            &rung_ctrl.curve,
            &Div4::IDENTITY,
            &d2_neg,
            Some(rung_ctrl.r),
            1,
        )
        .is_none(),
        solve_pure_ic_r4(
            PureIcSolverArmR4::R5L3OddGrayDcap3SgeSignSplit,
            &rung_ctrl.curve,
            &Div4::IDENTITY,
            &d2_neg,
            Some(rung_ctrl.r),
            2,
        )
        .is_none(),
        solve_pure_ic_r4(
            PureIcSolverArmR4::R5L2FusedBiGrayDcap3SgeSignSplit,
            &rung_ctrl.curve,
            &rung_ctrl.generator,
            &d2_neg,
            Some(rung_ctrl.r + 2),
            3,
        )
        .is_none(),
        solve_pure_ic_r4(
            PureIcSolverArmR4::R5L3OddGrayDcap3SgeSignSplit,
            &rung_ctrl.curve,
            &rung_ctrl.generator,
            &d2_neg,
            Some(rung_ctrl.r + 2),
            4,
        )
        .is_none(),
        solve_r4_order_free_unimodular_sge_multi_target_ic(
            &rung_ctrl.curve,
            &Div4::IDENTITY,
            &[d2_neg],
            5,
        )
        .is_none(),
    ];
    let neg_rejected = neg_checks.iter().filter(|&&b| b).count();
    assert_eq!(neg_rejected, neg_checks.len());

    let rep_a = solve_pure_ic_r4(
        PureIcSolverArmR4::R5L2FusedBiGrayDcap3SgeSignSplit,
        &rung_ctrl.curve,
        &rung_ctrl.generator,
        &d2_neg,
        Some(rung_ctrl.r),
        0x5235_5245_5000,
    )
    .expect("replay a");
    let rep_b = solve_pure_ic_r4(
        PureIcSolverArmR4::R5L2FusedBiGrayDcap3SgeSignSplit,
        &rung_ctrl.curve,
        &rung_ctrl.generator,
        &d2_neg,
        Some(rung_ctrl.r),
        0x5235_5245_5000,
    )
    .expect("replay b");
    let replay_exact = rep_a.d_hat == rep_b.d_hat && rep_a.total_ops == rep_b.total_ops;
    assert!(replay_exact);

    let total_disjoint_dlp_solves =
        disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves;

    let json = format!(
        "{{\n\
  \"package\": \"hecdlp_pure_ic_r5_g4_20261213\",\n\
  \"round\": 5,\n\
  \"genus\": 4,\n\
  \"frozen_baseline_pr\": 8103,\n\
  \"curve_regime\": \"strictly_ordinary_nonspecial_asymmetric_general_genus4_j_ne_0_1728_aut_pm1_hasse_witt_rank_4\",\n\
  \"cost_metric\": \"FPM = fmul + fsqr + 10*finv (all F_p muls charged 1 mul = 1 fmul; JOPS = Jacobian group additions/doublings)\",\n\
  \"solve_accounting\": {{\n\
    \"disjoint_known_order_solves\": {},\n\
    \"disjoint_order_free_solves\": {},\n\
    \"disjoint_control_solves\": {},\n\
    \"total_disjoint_dlp_solves\": {},\n\
    \"non_dlp_benchmark_runs\": {}\n\
  }},\n\
  \"validation_and_guards\": {{\n\
    \"exclusion_and_subsqrt_guards_passed\": {},\n\
    \"exclusion_and_subsqrt_guards_total\": {},\n\
    \"small_p_newton_girard_order_parity_checks\": {},\n\
    \"zero_non_ic_subroutines\": true,\n\
    \"zero_group_walk_target_descent\": true,\n\
    \"max_fb_over_sqrt_r_threshold\": 0.50\n\
  }},\n\
  \"track1_known_order_6rung_scaling_ladder\": [\n{}\n  ],\n\
  \"track1_ols_log_log_fpm_exponents\": {{\n\
    \"frozen_r4_bigray_vs_p\": {},\n\
    \"frozen_r4_oddgray_vs_p\": {},\n\
    \"r5_fused_bigray_dcap3_sge_signsplit_vs_p\": {},\n\
    \"r5_oddgray_dcap3_sge_signsplit_vs_p\": {}\n\
  }},\n\
  \"track2_phi4_cremona_6rung_scaling_ladder\": [\n{}\n  ],\n\
  \"track2_phi4_ols_log_log_fpm_exponents\": {{\n\
    \"frozen_r4_phi4_vs_p\": {},\n\
    \"r5_phi4_dcap3_sge_signsplit_vs_p\": {},\n\
    \"r5_native_bigray_on_phi4_curves_vs_p\": {}\n\
  }},\n\
  \"track3_five_way_identical_matrix_la_sweep\": [\n{}\n  ],\n\
  \"track4_order_free_unimodular_sge_signsplit_multi_target\": [\n{}\n  ],\n\
  \"track5_controls_and_determinism\": {{\n\
    \"aa_paired_control_p131\": {{\"seeds\": 5, \"disjoint_solves\": 10, \"stream_alpha_median_fpm\": {}, \"stream_beta_median_fpm\": {}, \"alpha_over_beta_ratio\": {:.4}}},\n\
    \"negative_controls_rejected\": {{\"rejected\": {}, \"total\": {}}},\n\
    \"in_process_bitwise_replay_exact\": {}\n\
  }}\n\
}}\n",
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        total_disjoint_dlp_solves,
        non_dlp_benchmark_runs,
        guards_passed,
        guards_total,
        ng_parity,
        track1_json.join(",\n"),
        fmt_ols(&ols_r4_bigray),
        fmt_ols(&ols_r4_odd),
        fmt_ols(&ols_r5_bigray),
        fmt_ols(&ols_r5_odd),
        track2_json.join(",\n"),
        fmt_ols(&ols_phi4_r4),
        fmt_ols(&ols_phi4_r5),
        fmt_ols(&ols_phi4_nat),
        track3_la_json.join(",\n"),
        track4_of_json.join(",\n"),
        aa_med_a,
        aa_med_b,
        aa_ratio,
        neg_rejected,
        neg_checks.len(),
        replay_exact
    );

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create receipt dir");
    }
    fs::write(&out_path, &json).expect("write campaign json");
    println!(
        "Wrote Round-5 Genus-4 Pure-IC campaign receipt ({} bytes) to {}",
        json.len(),
        out_path.display()
    );
}

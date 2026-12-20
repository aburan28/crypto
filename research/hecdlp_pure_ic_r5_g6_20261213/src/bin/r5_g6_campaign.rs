#![forbid(unsafe_code)]
//! Pure-Rust Round-5 Genus-6 (`g = 6`) Campaign Runner & Deterministic Timestamp-Free JSON Receipt Emitter.
//! Strictly Pure-IC (IC-vs-IC vs Frozen Round-4 PR `#8105` champions), with top-level disjoint
//! `solve_accounting` ledger and `--out <path>` 0-byte exact bitwise replay.

use hecdlp_pure_ic_r5_g6::curve::{assert_nonspecial_elliptic, HypCurve6};
use hecdlp_pure_ic_r5_g6::field::{OpCounter, Rng64};
use hecdlp_pure_ic_r5_g6::phi6::{
    solve_r4_l2_phi6_4node_conic_sge_bw8, solve_r5_l2_phi6_2hit_deg2_signsplit_bw,
};
use hecdlp_pure_ic_r5_g6::poly::Poly;
use hecdlp_pure_ic_r5_g6::solvers::{
    benchmark_r5_l4_la_6way_ablation, solve_frozen_r2_odd_gray_sieve, solve_r4_l3_bigray_sge_bw8,
    solve_r4_l4_order_free_unimodular_sge_multitarget, solve_r5_l3_bigray_sge_signsplit_bw,
    SolveOutcome,
};
use hecdlp_pure_ic_r5_g6::{
    fit_log_log_exponent, sample_multi_targets, sample_target_pair, select_general_ordinary_curve,
    select_phi6_4node_curve_r5, select_phi6_curve_r5,
};
use std::env;
use std::fs::{self, File};
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

fn median_u64(vals: &[u64]) -> u64 {
    if vals.is_empty() {
        return 0;
    }
    let mut s = vals.to_vec();
    s.sort_unstable();
    let mid = s.len() / 2;
    if s.len().is_multiple_of(2) {
        (s[mid - 1] + s[mid]) / 2
    } else {
        s[mid]
    }
}

fn outcome_json(o: &SolveOutcome) -> String {
    format!(
        "{{\"arm\":\"{}\",\"verified\":{},\"fpm\":{},\"fmul\":{},\"fsqr\":{},\"fadd\":{},\"finv\":{},\"group_ops\":{},\"la_fmul\":{},\"la_mods\":{},\"spmv_passes\":{},\"trials\":{},\"rel_0lp\":{},\"rel_1lp\":{},\"rel_2lp\":{},\"active_cols\":{},\"active_nnz\":{},\"max_row_weight\":{},\"fb_size\":{},\"fb_over_sqrt_r\":{:.6},\"recovered_order\":\"{}\",\"fmul_per_fb_step\":{:.4}}}",
        o.arm,
        o.verified,
        o.ops.fpm(),
        o.ops.fmul,
        o.ops.fsqr,
        o.ops.fadd,
        o.ops.finv,
        o.ops.group_ops,
        o.ops.la_fmul,
        o.ops.la_mods,
        o.spmv_passes,
        o.trials,
        o.rel_0lp,
        o.rel_1lp,
        o.rel_2lp,
        o.active_cols,
        o.active_nnz,
        o.max_row_weight,
        o.fb_size,
        o.fb_over_sqrt_r,
        o.recovered_order,
        o.fmul_per_fb_step,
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
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("receipts")
        .join("r5_genus6_campaign.json")
}

fn main() {
    let t_all = Instant::now();
    let out_path = parse_out_path();
    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create output parent dir");
    }

    // Strictly disjoint solve accounting counters
    let mut disjoint_known_order_solves = 0u64;
    let mut disjoint_order_free_solves = 0u64;
    let mut disjoint_control_solves = 0u64;
    let mut non_dlp_benchmark_runs = 0u64;
    let mut aa_ratios: Vec<f64> = Vec::new();

    println!("=== Suite 1: R5-L2 6-Rung High-Prime Phi_6 Crossover Ladder (p in {{251, 509, 733, 997, 1277, 1543}}, up to ~64b #J) ===");
    let phi6_primes: [u64; 6] = [251, 509, 733, 997, 1277, 1543];
    // Deterministic parallel execution of the 6 independent prime rungs (0-byte replay identical)
    let suite1_results: Vec<(u64, u64, u64, u64, u64, String, String)> = std::thread::scope(|sc| {
        let handles: Vec<_> = phi6_primes
            .iter()
            .map(|&p| {
                sc.spawn(move || {
                    let (fam, crv, ord, r) = select_phi6_curve_r5(p, 1);
                    let n_seeds: u64 = if p <= 509 { 2 } else { 1 };
                    let mut r5_fpms = Vec::new();
                    let mut r4_fpms = Vec::new();
                    let mut gray_fpms = Vec::new();
                    let mut seed_rows = Vec::new();
                    let mut last_smooth = 0usize;
                    let mut last_nodes = 0usize;
                    let mut b16_json = String::from("null");
                    let mut local_solves = 0u64;

                    for s in 1..=n_seeds {
                        let (d1, d2, d_secret) =
                            sample_target_pair(&crv, ord, r, s, "r4_suite3_phi6");
                        let o_r5 = solve_r5_l2_phi6_2hit_deg2_signsplit_bw(
                            &fam, &crv, &d1, &d2, r, s, false,
                        )
                        .unwrap_or_else(|| panic!("R5-L2 Phi6 b=8 failed at p={p} s={s}"));
                        assert_eq!(o_r5.outcome.d_hat, d_secret);
                        assert_eq!(o_r5.descent_group_ops, 0);

                        let o_r4 =
                            solve_r4_l2_phi6_4node_conic_sge_bw8(&fam, &crv, &d1, &d2, r, s)
                                .unwrap_or_else(|| panic!("Frozen-R4 Phi6 failed at p={p} s={s}"));
                        assert_eq!(o_r4.outcome.d_hat, d_secret);

                        let o_gray = solve_frozen_r2_odd_gray_sieve(&crv, &d1, &d2, r, s)
                            .unwrap_or_else(|| {
                                panic!("Frozen-R4 OddGray failed at p={p} s={s}")
                            });
                        assert_eq!(o_gray.d_hat, d_secret);
                        local_solves += 3;

                        r5_fpms.push(o_r5.outcome.ops.fpm());
                        r4_fpms.push(o_r4.outcome.ops.fpm());
                        gray_fpms.push(o_gray.ops.fpm());
                        last_smooth = o_r5.smooth_sextic_points;
                        last_nodes = o_r5.rational_nodes_found;

                        if s == 1 && p >= 997 {
                            let o_b16 = solve_r5_l2_phi6_2hit_deg2_signsplit_bw(
                                &fam, &crv, &d1, &d2, r, s, true,
                            )
                            .unwrap_or_else(|| panic!("R5-L2 Phi6 b=16 failed at p={p}"));
                            assert_eq!(o_b16.outcome.d_hat, d_secret);
                            assert_eq!(o_b16.descent_group_ops, 0);
                            assert_eq!(o_b16.bw_block_size, 16);
                            local_solves += 1;
                            b16_json = format!(
                                "{{\"block_size\":{},\"spmv_passes\":{},\"total_fpm\":{},\"la_fpm\":{},\"la_mods\":{},\"zero_mul_ops\":{},\"pass_red_vs_b8\":{:.4}}}",
                                o_b16.bw_block_size,
                                o_b16.bw_spmv_passes,
                                o_b16.outcome.ops.fpm(),
                                o_b16.la_fpm,
                                o_b16.bw_la_mods,
                                o_b16.bw_zero_mul_ops,
                                (o_r5.bw_spmv_passes as f64)
                                    / (o_b16.bw_spmv_passes.max(1) as f64)
                            );
                        }

                        seed_rows.push(format!(
                            "{{\"seed\":{},\"r5_l2_phi6\":{{\"outcome\":{},\"conic_4hit_0lp_rels\":{},\"conic_3hit_1lp_rels\":{},\"conic_2hit_deg2_tested\":{},\"conic_2hit_deg2_pellet_splits\":{},\"conic_2hit_deg2_rels\":{},\"conic_1hit_deg3_tested\":{},\"conic_1hit_deg3_splits\":{},\"conic_3node_rels\":{},\"node_line_deg4_rels\":{},\"pointed_deg5_rels\":{},\"sge_orig_cols\":{},\"sge_core_cols\":{},\"sge_orig_nnz\":{},\"sge_core_nnz\":{},\"bw_block_size\":{},\"bw_spmv_passes\":{},\"bw_la_mods\":{},\"bw_zero_mul_ops\":{},\"descent_group_ops\":{},\"s_phi_points\":{},\"relation_fpm\":{},\"sge_fpm\":{},\"la_fpm\":{},\"descent_fpm\":{}}},\"frozen_r4_phi6\":{{\"total_fpm\":{},\"relation_fpm\":{},\"la_fpm\":{},\"descent_fpm\":{},\"spmv_passes\":{},\"sge_orig_cols\":{},\"sge_core_cols\":{}}},\"frozen_r4_odd_gray\":{}}}",
                            s,
                            outcome_json(&o_r5.outcome),
                            o_r5.conic_4hit_0lp_rels,
                            o_r5.conic_3hit_1lp_rels,
                            o_r5.conic_2hit_deg2_tested,
                            o_r5.conic_2hit_deg2_pellet_splits,
                            o_r5.conic_2hit_deg2_rels,
                            o_r5.conic_1hit_deg3_tested,
                            o_r5.conic_1hit_deg3_splits,
                            o_r5.conic_3node_rels,
                            o_r5.node_line_deg4_rels,
                            o_r5.pointed_deg5_rels,
                            o_r5.sge_orig_cols,
                            o_r5.sge_core_cols,
                            o_r5.sge_orig_nnz,
                            o_r5.sge_core_nnz,
                            o_r5.bw_block_size,
                            o_r5.bw_spmv_passes,
                            o_r5.bw_la_mods,
                            o_r5.bw_zero_mul_ops,
                            o_r5.descent_group_ops,
                            o_r5.s_phi_points,
                            o_r5.relation_fpm,
                            o_r5.sge_fpm,
                            o_r5.la_fpm,
                            o_r5.descent_fpm,
                            o_r4.outcome.ops.fpm(),
                            o_r4.relation_fpm,
                            o_r4.la_fpm,
                            o_r4.descent_fpm,
                            o_r4.bw_spmv_passes,
                            o_r4.sge_orig_cols,
                            o_r4.sge_core_cols,
                            outcome_json(&o_gray)
                        ));
                    }

                    let m_r5 = median_u64(&r5_fpms);
                    let m_r4 = median_u64(&r4_fpms);
                    let m_gray = median_u64(&gray_fpms);
                    let log_line = format!(
                        "Phi6 p={:>4} #J={:<20} ({:>2}b) |D'_6|={:>4} nodes={} | R5-L2={:>9} vs Frozen-R4={:>9} ({:.4}x) vs OddGray={:>9} ({:.4}x)",
                        p, ord, 128 - ord.leading_zeros(), last_smooth, last_nodes,
                        m_r5, m_r4, (m_r4 as f64) / (m_r5 as f64),
                        m_gray, (m_gray as f64) / (m_r5 as f64)
                    );
                    let row_json = format!(
                        "{{\"p\":{},\"a\":{},\"b\":{},\"jacobian_order\":\"{}\",\"jacobian_bits\":{},\"subgroup_r\":\"{}\",\"deg5_null_dim\":0,\"deg6_null_dim\":1,\"smooth_sextic_points\":{},\"rational_nodes_found\":{},\"median_fpm\":{{\"r5_l2_phi6\":{},\"frozen_r4_phi6\":{},\"frozen_r4_odd_gray\":{}}},\"speedups\":{{\"r5_vs_r4_phi6\":{:.4},\"r5_vs_odd_gray\":{:.4},\"r4_vs_odd_gray\":{:.4}}},\"b16_comparison\":{},\"seeds\":[{}]}}",
                        p, fam.a, fam.b, ord, 128 - ord.leading_zeros(), r, last_smooth, last_nodes,
                        m_r5, m_r4, m_gray,
                        (m_r4 as f64) / (m_r5 as f64),
                        (m_gray as f64) / (m_r5 as f64),
                        (m_gray as f64) / (m_r4 as f64),
                        b16_json,
                        seed_rows.join(",")
                    );
                    (p, m_r5, m_r4, m_gray, local_solves, log_line, row_json)
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut suite1_json = Vec::new();
    let mut fit_ps = Vec::new();
    let mut fit_r5_phi6 = Vec::new();
    let mut fit_r4_phi6 = Vec::new();
    let mut fit_hyp_gray = Vec::new();
    for (p, m_r5, m_r4, m_gray, local_solves, log_line, row_json) in suite1_results {
        disjoint_known_order_solves += local_solves;
        fit_ps.push(p);
        fit_r5_phi6.push(m_r5);
        fit_r4_phi6.push(m_r4);
        fit_hyp_gray.push(m_gray);
        println!("{log_line}");
        suite1_json.push(row_json);
    }

    let (beta_r5, r2_r5) = fit_log_log_exponent(&fit_ps, &fit_r5_phi6);
    let (beta_r4, r2_r4) = fit_log_log_exponent(&fit_ps, &fit_r4_phi6);
    let (beta_hyp, r2_hyp) = fit_log_log_exponent(&fit_ps, &fit_hyp_gray);
    // Above-threshold 5-rung fit `p in {509, 733, 997, 1277, 1543}` (excluding sub-crossover `p = 251`)
    let (beta_r5_hi, r2_r5_hi) = fit_log_log_exponent(&fit_ps[1..], &fit_r5_phi6[1..]);
    let (beta_hyp_hi, r2_hyp_hi) = fit_log_log_exponent(&fit_ps[1..], &fit_hyp_gray[1..]);
    println!(
        "Asymptotic Log-Log Fits (6 rungs p=251..1543): beta_Phi6_R5={:.4} (R2={:.4}), beta_Phi6_R4={:.4} (R2={:.4}), beta_Hyp={:.4} (R2={:.4}), Delta_beta={:.4} | High-5 (p=509..1543): beta_R5={:.4} vs beta_Hyp={:.4} (Delta={:.4})",
        beta_r5, r2_r5, beta_r4, r2_r4, beta_hyp, r2_hyp, beta_hyp - beta_r5,
        beta_r5_hi, beta_hyp_hi, beta_hyp_hi - beta_r5_hi
    );

    // 4-Rational-Node Showcase (`p = 251`, `4` rational nodes)
    let (fam_4n, crv_4n, ord_4n, r_4n, n_rat_4n) = select_phi6_4node_curve_r5(251, 4, 1);
    let (d1_4n, d2_4n, ds_4n) = sample_target_pair(&crv_4n, ord_4n, r_4n, 1, "r4_phi6_4node_show");
    let o_4n =
        solve_r5_l2_phi6_2hit_deg2_signsplit_bw(&fam_4n, &crv_4n, &d1_4n, &d2_4n, r_4n, 1, false)
            .expect("R5-L2 4-node showcase");
    assert_eq!(o_4n.outcome.d_hat, ds_4n);
    assert_eq!(o_4n.descent_group_ops, 0);
    disjoint_known_order_solves += 1;
    println!(
        "Phi6 4-Node Showcase p=251 (a={}, b={}) rat_nodes={} | R5-L2={} (4h={}, 3h={}, 2h_deg2={}/{} rels={}, 3n={}, 1n={}, sge={}->{}, desc_gops=0)",
        fam_4n.a, fam_4n.b, n_rat_4n, o_4n.outcome.ops.fpm(),
        o_4n.conic_4hit_0lp_rels, o_4n.conic_3hit_1lp_rels,
        o_4n.conic_2hit_deg2_pellet_splits, o_4n.conic_2hit_deg2_tested,
        o_4n.conic_2hit_deg2_rels, o_4n.conic_3node_rels, o_4n.node_line_deg4_rels,
        o_4n.sge_orig_cols, o_4n.sge_core_cols
    );
    let showcase_4n_json = format!(
        "{{\"p\":251,\"a\":{},\"b\":{},\"jacobian_order\":\"{}\",\"subgroup_r\":\"{}\",\"rational_nodes_found\":{},\"conic_4hit_0lp_rels\":{},\"conic_3hit_1lp_rels\":{},\"conic_2hit_deg2_tested\":{},\"conic_2hit_deg2_pellet_splits\":{},\"conic_2hit_deg2_rels\":{},\"conic_3node_rels\":{},\"node_line_deg4_rels\":{},\"pointed_deg5_rels\":{},\"sge_orig_cols\":{},\"sge_core_cols\":{},\"bw_spmv_passes\":{},\"bw_zero_mul_ops\":{},\"descent_group_ops\":{},\"total_fpm\":{},\"relation_fpm\":{},\"la_fpm\":{},\"descent_fpm\":{}}}",
        fam_4n.a, fam_4n.b, ord_4n, r_4n, o_4n.rational_nodes_found,
        o_4n.conic_4hit_0lp_rels, o_4n.conic_3hit_1lp_rels,
        o_4n.conic_2hit_deg2_tested, o_4n.conic_2hit_deg2_pellet_splits,
        o_4n.conic_2hit_deg2_rels, o_4n.conic_3node_rels, o_4n.node_line_deg4_rels,
        o_4n.pointed_deg5_rels, o_4n.sge_orig_cols, o_4n.sge_core_cols,
        o_4n.bw_spmv_passes, o_4n.bw_zero_mul_ops, o_4n.descent_group_ops,
        o_4n.outcome.ops.fpm(), o_4n.relation_fpm, o_4n.la_fpm, o_4n.descent_fpm
    );

    println!("\n=== Suite 2: R5-L3 2D Bi-Gray + Sign-Split Zero-Mul CSR BW8 & 6-Way LA Ablation (p in {{73, 131, 251}}) ===");
    let mut suite2_json = Vec::new();
    for &p in &[73u64, 131, 251] {
        let (crv, ord, r) = select_general_ordinary_curve(p, 1);
        let mut ops_fb = OpCounter::new();
        let (fb, _) = crv.enumerate_points(&mut ops_fb);
        let fb_size = fb.len();

        let mut f_r2_gray = Vec::new();
        let mut f_r4_l3 = Vec::new();
        let mut f_r5_l3 = Vec::new();
        let mut f_r5_aa = Vec::new();
        let mut r5_fmul_steps = Vec::new();
        let mut seed_rows = Vec::new();

        for s in 1..=3u64 {
            let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, s, "r4_suite2");
            let o_gray =
                solve_frozen_r2_odd_gray_sieve(&crv, &d1, &d2, r, s).expect("Frozen-R2 OddGray");
            assert_eq!(o_gray.d_hat, d_secret);
            let o_r4 = solve_r4_l3_bigray_sge_bw8(&crv, &d1, &d2, r, s).expect("Frozen-R4 BiGray");
            assert_eq!(o_r4.outcome.d_hat, d_secret);
            let o_r5 = solve_r5_l3_bigray_sge_signsplit_bw(&crv, &d1, &d2, r, s)
                .expect("R5-L3 BiGray SignSplit");
            assert_eq!(o_r5.outcome.d_hat, d_secret);
            assert_eq!(o_r5.descent_group_ops, 0);
            disjoint_known_order_solves += 3;

            let o_aa = solve_r5_l3_bigray_sge_signsplit_bw(&crv, &d1, &d2, r, s + 10_000)
                .expect("R5-L3 AA");
            assert_eq!(o_aa.outcome.d_hat, d_secret);
            assert_eq!(o_aa.descent_group_ops, 0);
            disjoint_control_solves += 1;
            aa_ratios.push((o_aa.outcome.ops.fpm() as f64) / (o_r5.outcome.ops.fpm() as f64));

            f_r2_gray.push(o_gray.ops.fpm());
            f_r4_l3.push(o_r4.outcome.ops.fpm());
            f_r5_l3.push(o_r5.outcome.ops.fpm());
            f_r5_aa.push(o_aa.outcome.ops.fpm());
            r5_fmul_steps.push(o_r5.outcome.fmul_per_fb_step);

            seed_rows.push(format!(
                "{{\"seed\":{},\"frozen_r2_odd_gray\":{},\"frozen_r4_bigray\":{{\"total_fpm\":{},\"la_fpm\":{},\"relation_fpm\":{},\"descent_fpm\":{}}},\"r5_l3_bigray_signsplit\":{{\"outcome\":{},\"rel_deg6_pade\":{},\"rel_deg7_shift\":{},\"sge_orig_cols\":{},\"sge_core_cols\":{},\"bw_block_size\":{},\"bw_la_mods\":{},\"bw_zero_mul_ops\":{},\"descent_group_ops\":{},\"relation_fpm\":{},\"la_fpm\":{},\"descent_fpm\":{}}},\"r5_l3_aa_fpm\":{}}}",
                s,
                outcome_json(&o_gray),
                o_r4.outcome.ops.fpm(), o_r4.la_fpm, o_r4.relation_fpm, o_r4.descent_fpm,
                outcome_json(&o_r5.outcome),
                o_r5.rel_deg6_pade, o_r5.rel_deg7_shift,
                o_r5.sge_orig_cols, o_r5.sge_core_cols,
                o_r5.bw_block_size, o_r5.bw_la_mods, o_r5.bw_zero_mul_ops,
                o_r5.descent_group_ops, o_r5.relation_fpm, o_r5.la_fpm, o_r5.descent_fpm,
                o_aa.outcome.ops.fpm()
            ));
        }

        let ab = benchmark_r5_l4_la_6way_ablation(&crv, r, 1).expect("R5-L4 6-way LA ablation");
        assert!(ab.all_six_proportional);
        non_dlp_benchmark_runs += 1;

        let m_gray = median_u64(&f_r2_gray);
        let m_r4 = median_u64(&f_r4_l3);
        let m_r5 = median_u64(&f_r5_l3);
        let mean_fmul = r5_fmul_steps.iter().sum::<f64>() / (r5_fmul_steps.len() as f64);

        println!(
            "p={:>3} |FB|={:>3} | OddGray={:>8} R4-L3={:>8} R5-L3={:>8} ({:.4}x vs R4, {:.4}x vs OddGray) | 6-way LA: b1={}p/{} R4b8={}p/{} R5ssb4={}p/{} R5ssb8={}p/{} ({:.2}x vs R4b8) R5ssb16={}p/{} ({:.2}x passes vs b1)",
            p, fb_size, m_gray, m_r4, m_r5,
            (m_r4 as f64) / (m_r5 as f64),
            (m_gray as f64) / (m_r5 as f64),
            ab.scalar_b1_passes, ab.scalar_b1_fpm,
            ab.r4_del_bw8_passes, ab.r4_del_bw8_fpm,
            ab.r5_ss_bw4_passes, ab.r5_ss_bw4_fpm,
            ab.r5_ss_bw8_passes, ab.r5_ss_bw8_fpm,
            ab.bw8_ss_vs_r4_bw8_fpm_speedup,
            ab.r5_ss_bw16_passes, ab.r5_ss_bw16_fpm,
            ab.bw16_vs_b1_pass_red
        );

        suite2_json.push(format!(
            "{{\"p\":{},\"jacobian_order\":\"{}\",\"subgroup_r\":\"{}\",\"fb_size\":{},\"fb_over_sqrt_r\":{:.6},\"median_fpm\":{{\"frozen_r2_odd_gray\":{},\"frozen_r4_bigray\":{},\"r5_l3_bigray_signsplit\":{},\"r5_l3_aa\":{}}},\"speedups\":{{\"r5_vs_r4_bigray\":{:.4},\"r5_vs_odd_gray\":{:.4}}},\"r5_l3_mean_fmul_per_fb_step\":{:.4},\"la_6way_ablation\":{{\"orig_cols\":{},\"orig_rows\":{},\"orig_nnz\":{},\"nnz_unit\":{},\"scalar_b1_passes\":{},\"scalar_b1_fpm\":{},\"scalar_b1_mods\":{},\"r4_del_bw4_passes\":{},\"r4_del_bw4_fpm\":{},\"r4_del_bw4_mods\":{},\"r4_del_bw8_passes\":{},\"r4_del_bw8_fpm\":{},\"r4_del_bw8_mods\":{},\"r5_ss_bw4_passes\":{},\"r5_ss_bw4_fpm\":{},\"r5_ss_bw4_mods\":{},\"r5_ss_bw4_zero_mul\":{},\"r5_ss_bw8_passes\":{},\"r5_ss_bw8_fpm\":{},\"r5_ss_bw8_mods\":{},\"r5_ss_bw8_zero_mul\":{},\"r5_ss_bw16_passes\":{},\"r5_ss_bw16_fpm\":{},\"r5_ss_bw16_mods\":{},\"r5_ss_bw16_zero_mul\":{},\"bw8_ss_vs_r4_bw8_fpm_speedup\":{:.4},\"bw16_vs_b1_pass_red\":{:.4},\"bw16_vs_bw8_pass_red\":{:.4},\"all_six_proportional\":{}}},\"seeds\":[{}]}}",
            p, ord, r, fb_size, (fb_size as f64) / (r as f64).sqrt(),
            m_gray, m_r4, m_r5, median_u64(&f_r5_aa),
            (m_r4 as f64) / (m_r5 as f64),
            (m_gray as f64) / (m_r5 as f64),
            mean_fmul,
            ab.orig_cols, ab.orig_rows, ab.orig_nnz, ab.nnz_unit,
            ab.scalar_b1_passes, ab.scalar_b1_fpm, ab.scalar_b1_mods,
            ab.r4_del_bw4_passes, ab.r4_del_bw4_fpm, ab.r4_del_bw4_mods,
            ab.r4_del_bw8_passes, ab.r4_del_bw8_fpm, ab.r4_del_bw8_mods,
            ab.r5_ss_bw4_passes, ab.r5_ss_bw4_fpm, ab.r5_ss_bw4_mods, ab.r5_ss_bw4_zero_mul,
            ab.r5_ss_bw8_passes, ab.r5_ss_bw8_fpm, ab.r5_ss_bw8_mods, ab.r5_ss_bw8_zero_mul,
            ab.r5_ss_bw16_passes, ab.r5_ss_bw16_fpm, ab.r5_ss_bw16_mods, ab.r5_ss_bw16_zero_mul,
            ab.bw8_ss_vs_r4_bw8_fpm_speedup, ab.bw16_vs_b1_pass_red, ab.bw16_vs_bw8_pass_red,
            ab.all_six_proportional,
            seed_rows.join(",")
        ));
    }

    println!("\n=== Suite 3: R5-L4 Order-Free (r = None) Unimodular Z-SGE Multi-Target (K in {{1, 4, 16, 32}}) Zero-Walk Descent ===");
    let mut suite3_json = Vec::new();
    for &p in &[29u64, 31, 37] {
        let (crv, ord, r) = select_general_ordinary_curve(p, 1);
        let mut k_rows = Vec::new();
        for &k in &[1usize, 4, 16, 32] {
            let (d1, targets, secrets) = sample_multi_targets(&crv, ord, r, k, 1, "r4_suite4_mt");
            let res = solve_r4_l4_order_free_unimodular_sge_multitarget(&crv, &d1, &targets, 1)
                .expect("R5 OrderFree MultiTarget");
            assert_eq!(res.recovered_order, r);
            assert_eq!(res.d_hats, secrets);
            assert_eq!(res.descent_group_ops, 0);
            disjoint_order_free_solves += k as u64;
            println!(
                "OrderFree-UniSGE p={:>2} r={:<10} K={:>2} | CRT_p={} | total={:>9} fpm/target={:>10.2} desc_gops=0",
                p, r, k, res.crt_primes_used, res.total_fpm, res.amortized_fpm_per_target
            );
            k_rows.push(format!(
                "{{\"k_targets\":{},\"crt_primes_used\":{},\"sge_orig_cols\":{},\"sge_core_cols\":{},\"block_spmv_passes\":{},\"descent_group_ops\":{},\"cold_kernel_fpm\":{},\"total_descent_fpm\":{},\"total_fpm\":{},\"amortized_fpm_per_target\":{:.2},\"fb_size\":{}}}",
                k, res.crt_primes_used, res.sge_orig_cols, res.sge_core_cols,
                res.block_spmv_passes, res.descent_group_ops, res.cold_kernel_fpm,
                res.total_descent_fpm, res.total_fpm, res.amortized_fpm_per_target, res.fb_size
            ));
        }
        suite3_json.push(format!(
            "{{\"p\":{},\"true_r\":\"{}\",\"k_sweep\":[{}]}}",
            p,
            r,
            k_rows.join(",")
        ));
    }

    println!("\n=== Suite 4: Scientific Controls (Paired A/A, Negative, Special-Curve Guards, Bitwise Replay) ===");
    aa_ratios.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let aa_med = aa_ratios[aa_ratios.len() / 2];
    let aa_min = aa_ratios[0];
    let aa_max = *aa_ratios.last().unwrap();

    let (crv_c, ord_c, r_c) = select_general_ordinary_curve(73, 1);
    let (d1_c, d2_c, _) = sample_target_pair(&crv_c, ord_c, r_c, 7, "r5_ctrl");
    let mut bad_d2 = d2_c.clone();
    bad_d2.v = Poly::from_vec(vec![(d2_c.v.coeff(0) + 1) % crv_c.p], crv_c.p);
    let mut neg_rejected = 0u64;
    if solve_r5_l3_bigray_sge_signsplit_bw(&crv_c, &d1_c, &bad_d2, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r4_l3_bigray_sge_bw8(&crv_c, &d1_c, &bad_d2, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r4_l4_order_free_unimodular_sge_multitarget(&crv_c, &d1_c, &[bad_d2], 1).is_none() {
        neg_rejected += 1;
    }
    let mut ops_ns = OpCounter::new();
    let mut rng_ns = Rng64::new(5555);
    let non_sub = loop {
        let cand = crv_c.random_divisor(&mut rng_ns, &mut ops_ns);
        if !crv_c.is_zero(&crv_c.scalar_mul(r_c, &cand, &mut ops_ns)) {
            break cand;
        }
    };
    if solve_r5_l3_bigray_sge_signsplit_bw(&crv_c, &d1_c, &non_sub, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r4_l3_bigray_sge_bw8(&crv_c, &d1_c, &non_sub, r_c, 1).is_none() {
        neg_rejected += 1;
    }

    let mut special_rejected = 0u64;
    if assert_nonspecial_elliptic(73, 0, 7).is_err() {
        special_rejected += 1;
    }
    if assert_nonspecial_elliptic(73, 5, 0).is_err() {
        special_rejected += 1;
    }
    let mut c_cyc = vec![0u64; 14];
    c_cyc[13] = 1;
    c_cyc[0] = 5;
    if HypCurve6::new_general_ordinary(Poly::from_vec(c_cyc, 73)).is_err() {
        special_rejected += 1;
    }
    let mut c_ax = vec![0u64; 14];
    c_ax[13] = 1;
    c_ax[1] = 5;
    if HypCurve6::new_general_ordinary(Poly::from_vec(c_ax, 73)).is_err() {
        special_rejected += 1;
    }

    let mut replays_passed = 0u64;
    {
        let a = solve_r5_l3_bigray_sge_signsplit_bw(&crv_c, &d1_c, &d2_c, r_c, 9).unwrap();
        let b = solve_r5_l3_bigray_sge_signsplit_bw(&crv_c, &d1_c, &d2_c, r_c, 9).unwrap();
        if a.outcome.d_hat == b.outcome.d_hat && a.outcome.ops == b.outcome.ops {
            replays_passed += 1;
        }
        disjoint_control_solves += 2;
    }

    let total_disjoint_dlp_solves =
        disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves;

    let json = format!(
        "{{\n  \"schema\": \"hecdlp.pure_ic.r5.genus6.campaign/v1\",\n  \"genus\": 6,\n  \"standing\": \"pcc:unverified\",\n  \"kb_sources\": [\"source:4b5890d7ce9410cf4c1f9a5b264e617d\", \"source:7941c3f458dce0001ddcd14423fa8e84\", \"source:4daa0de1a067796c4272d7d48ddb30f4\", \"source:0550a958dcd2a68327a2ef3fb26ad575\"],\n  \"prior_round_refs\": [\"PR#6928\", \"PR#7420\", \"PR#7590\", \"PR#8105\"],\n  \"solve_accounting\": {{\n    \"disjoint_known_order_solves\": {},\n    \"disjoint_order_free_solves\": {},\n    \"disjoint_control_solves\": {},\n    \"total_disjoint_dlp_solves\": {},\n    \"non_dlp_benchmark_runs\": {}\n  }},\n  \"asymptotic_fits\": {{\n    \"all_6_rungs_p251_to_1543\": {{\"beta_phi6_r5\":{:.4},\"r2_phi6_r5\":{:.4},\"beta_phi6_r4\":{:.4},\"r2_phi6_r4\":{:.4},\"beta_hyp_oddgray\":{:.4},\"r2_hyp_oddgray\":{:.4},\"delta_beta_hyp_minus_r5\":{:.4}}},\n    \"high_5_rungs_p509_to_1543\": {{\"beta_phi6_r5\":{:.4},\"r2_phi6_r5\":{:.4},\"beta_hyp_oddgray\":{:.4},\"r2_hyp_oddgray\":{:.4},\"delta_beta_hyp_minus_r5\":{:.4}}}\n  }},\n  \"controls\": {{\"aa_n_pairs\":{},\"aa_median_ratio\":{:.4},\"aa_min_ratio\":{:.4},\"aa_max_ratio\":{:.4},\"negative_controls_rejected\":{},\"special_curves_rejected\":{},\"deterministic_replays_passed\":{}}},\n  \"suite1_r5_l2_phi6_6rung_crossover\": [{}],\n  \"suite1_phi6_4node_showcase\": {},\n  \"suite2_r5_l3_bigray_and_6way_la\": [{}],\n  \"suite3_r5_l4_order_free_unimodular_sge\": [{}]\n}}\n",
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        total_disjoint_dlp_solves,
        non_dlp_benchmark_runs,
        beta_r5, r2_r5, beta_r4, r2_r4, beta_hyp, r2_hyp, beta_hyp - beta_r5,
        beta_r5_hi, r2_r5_hi, beta_hyp_hi, r2_hyp_hi, beta_hyp_hi - beta_r5_hi,
        aa_ratios.len(), aa_med, aa_min, aa_max,
        neg_rejected, special_rejected, replays_passed,
        suite1_json.join(","),
        showcase_4n_json,
        suite2_json.join(","),
        suite3_json.join(",")
    );

    let mut f = File::create(&out_path).expect("create receipt json");
    f.write_all(json.as_bytes()).expect("write receipt json");
    println!(
        "\nWrote {} ({} disjoint DLP solves [{} known-order + {} order-free + {} control], {} non-DLP runs, {} ms wall).",
        out_path.display(),
        total_disjoint_dlp_solves,
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        non_dlp_benchmark_runs,
        t_all.elapsed().as_millis()
    );
}

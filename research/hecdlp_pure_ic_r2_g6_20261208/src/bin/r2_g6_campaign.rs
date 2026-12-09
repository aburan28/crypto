//! Pure-Rust Round-2 Genus-6 (`g = 6`) Campaign Runner & JSON Receipt Emitter.
//! Strictly Pure Index Calculus (IC-vs-IC) on general ordinary asymmetric curves (`Aut = {+-1}`,
//! `j != 0, 1728` on covers, ordinary Cartier-Manin rank 6, non-anomalous, high embedding degree).
//! Emits `receipts/r2_genus6_campaign.json`.

use hecdlp_pure_ic_r2_g6::curve::{assert_nonspecial_elliptic, HypCurve6};
use hecdlp_pure_ic_r2_g6::field::{OpCounter, Rng64};
use hecdlp_pure_ic_r2_g6::phi6::solve_r2_l3_phi6_plane_sextic_diem;
use hecdlp_pure_ic_r2_g6::poly::Poly;
use hecdlp_pure_ic_r2_g6::solvers::{
    benchmark_r2_l2_batch_crossover, benchmark_r2_l4_dcap_contraction, solve_frozen_r1_cantor_ic,
    solve_frozen_r1_odd_pencil_sieve_ic, solve_frozen_r1_quad2lp_ic, solve_r2_l1_split_even_pade,
    solve_r2_l2_remainder_tree_ic, solve_r2_l3_gray_sieve, solve_r2_l4_order_free, SolveOutcome,
};
use hecdlp_pure_ic_r2_g6::{
    sample_target_pair, select_above_threshold_phi6_curve, select_general_ordinary_curve,
};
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
        "{{\"arm\":\"{}\",\"verified\":{},\"fpm\":{},\"fmul\":{},\"fsqr\":{},\"fadd\":{},\"finv\":{},\"group_ops\":{},\"la_fmul\":{},\"la_finv\":{},\"trials\":{},\"rel_0lp\":{},\"rel_1lp\":{},\"rel_2lp\":{},\"active_cols\":{},\"active_nnz\":{},\"max_row_weight\":{},\"fb_size\":{},\"fb_over_sqrt_r\":{:.6},\"recovered_order\":\"{}\",\"fmul_per_fb_step\":{:.4},\"wall_us\":{}}}",
        o.arm,
        o.verified,
        o.ops.fpm(),
        o.ops.fmul,
        o.ops.fsqr,
        o.ops.fadd,
        o.ops.finv,
        o.ops.group_ops,
        o.ops.la_fmul,
        o.ops.la_finv,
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
        o.wall_us
    )
}

fn main() {
    let t_all = Instant::now();
    let crate_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let receipts_dir = crate_dir.join("receipts");
    fs::create_dir_all(&receipts_dir).expect("create receipts dir");

    let mut total_verified_solves = 0u64;
    let mut aa_ratios: Vec<f64> = Vec::new();

    println!("=== Suite 1: 5-Rung General Ordinary Asymmetric Genus-6 IC-vs-IC Ladder ===");
    let suite1_primes = [53u64, 67, 79, 101, 131];
    let n_seeds = 5u64;
    let mut suite1_json = Vec::new();

    for &p in &suite1_primes {
        let (crv, ord, r) = select_general_ordinary_curve(p, 1);
        let mut ops_fb = OpCounter::new();
        let (fb, _) = crv.enumerate_points(&mut ops_fb);
        let fb_size = fb.len();

        let mut f_cantor = Vec::new();
        let mut f_quad = Vec::new();
        let mut f_odd = Vec::new();
        let mut f_odd_aa = Vec::new();
        let mut f_l1 = Vec::new();
        let mut f_l2 = Vec::new();
        let mut f_l3 = Vec::new();
        let mut l3_fmul_steps = Vec::new();
        let mut seed_rows = Vec::new();

        for s in 1..=n_seeds {
            let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, s, "r2_suite1");

            let o_cantor = solve_frozen_r1_cantor_ic(&crv, &d1, &d2, r, s).expect("R1-Cantor");
            assert_eq!(o_cantor.d_hat, d_secret);
            let o_quad = solve_frozen_r1_quad2lp_ic(&crv, &d1, &d2, r, s).expect("R1-Quad2LP");
            assert_eq!(o_quad.d_hat, d_secret);
            let o_odd =
                solve_frozen_r1_odd_pencil_sieve_ic(&crv, &d1, &d2, r, s).expect("R1-OddSieve");
            assert_eq!(o_odd.d_hat, d_secret);
            let o_odd_aa = solve_frozen_r1_odd_pencil_sieve_ic(&crv, &d1, &d2, r, s + 10_000)
                .expect("R1-OddSieve-AA");
            assert_eq!(o_odd_aa.d_hat, d_secret);
            let o_l1 = solve_r2_l1_split_even_pade(&crv, &d1, &d2, r, s).expect("R2-L1");
            assert_eq!(o_l1.d_hat, d_secret);
            let o_l2 = solve_r2_l2_remainder_tree_ic(&crv, &d1, &d2, r, 32, s).expect("R2-L2");
            assert_eq!(o_l2.d_hat, d_secret);
            let o_l3 = solve_r2_l3_gray_sieve(&crv, &d1, &d2, r, s).expect("R2-L3");
            assert_eq!(o_l3.d_hat, d_secret);

            total_verified_solves += 7;
            aa_ratios.push((o_odd_aa.ops.fpm() as f64) / (o_odd.ops.fpm() as f64));

            f_cantor.push(o_cantor.ops.fpm());
            f_quad.push(o_quad.ops.fpm());
            f_odd.push(o_odd.ops.fpm());
            f_odd_aa.push(o_odd_aa.ops.fpm());
            f_l1.push(o_l1.ops.fpm());
            f_l2.push(o_l2.ops.fpm());
            f_l3.push(o_l3.ops.fpm());
            l3_fmul_steps.push(o_l3.fmul_per_fb_step);

            seed_rows.push(format!(
                "{{\"seed\":{},\"frozen_r1_cantor\":{},\"frozen_r1_quad2lp\":{},\"frozen_r1_odd_sieve\":{},\"frozen_r1_odd_sieve_aa\":{},\"r2_l1_split_even_pade\":{},\"r2_l2_remainder_tree\":{},\"r2_l3_gray_sieve\":{}}}",
                s,
                outcome_json(&o_cantor),
                outcome_json(&o_quad),
                outcome_json(&o_odd),
                outcome_json(&o_odd_aa),
                outcome_json(&o_l1),
                outcome_json(&o_l2),
                outcome_json(&o_l3)
            ));
        }

        // Also run R2-L4 D_cap in {2, 3, 4} vs Spanning-Forest benchmark on this curve
        let (dcap_rows, tree_nnz, tree_max_w, tree_la_fpm) =
            benchmark_r2_l4_dcap_contraction(&crv, r, 1).expect("D_cap bench");
        let dcap_json: Vec<String> = dcap_rows
            .iter()
            .map(|d| {
                format!(
                    "{{\"d_cap\":{},\"initial_lp_cols\":{},\"remaining_lp_cols\":{},\"active_cols\":{},\"active_rows\":{},\"active_nnz\":{},\"max_row_weight\":{},\"contraction_fpm\":{},\"wiedemann_fpm\":{},\"total_la_fpm\":{}}}",
                    d.d_cap, d.initial_lp_cols, d.remaining_lp_cols, d.active_cols, d.active_rows,
                    d.active_nnz, d.max_row_weight, d.contraction_fpm, d.wiedemann_fpm, d.total_la_fpm
                )
            })
            .collect();

        let mc = median_u64(&f_cantor);
        let mq = median_u64(&f_quad);
        let mo = median_u64(&f_odd);
        let m1 = median_u64(&f_l1);
        let m2 = median_u64(&f_l2);
        let m3 = median_u64(&f_l3);
        let mean_fmul_step = l3_fmul_steps.iter().sum::<f64>() / (l3_fmul_steps.len() as f64);

        println!(
            "p={:>3} #J={:<15} r={:<12} |FB|={:>2} | R1-Cantor={:>10} R1-Quad2LP={:>10} R1-OddSieve={:>9} | R2-L1={:>10} ({:.2}x vs Q2LP) R2-L2={:>10} R2-L3={:>9} ({:.2}x vs OddSieve, {:.2}x vs Cantor, {:.2} fmul/FB)",
            p,
            ord,
            r,
            fb_size,
            mc,
            mq,
            mo,
            m1,
            (mq as f64) / (m1 as f64),
            m2,
            m3,
            (mo as f64) / (m3 as f64),
            (mc as f64) / (m3 as f64),
            mean_fmul_step,
        );

        suite1_json.push(format!(
            "{{\"p\":{},\"jacobian_order\":\"{}\",\"subgroup_r\":\"{}\",\"fb_size\":{},\"fb_over_sqrt_r\":{:.6},\"median_fpm\":{{\"frozen_r1_cantor\":{},\"frozen_r1_quad2lp\":{},\"frozen_r1_odd_sieve\":{},\"frozen_r1_odd_sieve_aa\":{},\"r2_l1_split_even_pade\":{},\"r2_l2_remainder_tree\":{},\"r2_l3_gray_sieve\":{}}},\"speedups\":{{\"r2_l1_vs_r1_cantor\":{:.4},\"r2_l1_vs_r1_quad2lp\":{:.4},\"r2_l2_vs_r1_cantor\":{:.4},\"r2_l3_vs_r1_cantor\":{:.4},\"r2_l3_vs_r1_odd_sieve\":{:.4}}},\"r2_l3_mean_fmul_per_fb_step\":{:.4},\"dcap_contraction\":{{\"spanning_forest_nnz\":{},\"spanning_forest_max_weight\":{},\"spanning_forest_la_fpm\":{},\"dcap_rows\":[{}]}},\"seeds\":[{}]}}",
            p,
            ord,
            r,
            fb_size,
            (fb_size as f64) / (r as f64).sqrt(),
            mc,
            mq,
            mo,
            median_u64(&f_odd_aa),
            m1,
            m2,
            m3,
            (mc as f64) / (m1 as f64),
            (mq as f64) / (m1 as f64),
            (mc as f64) / (m2 as f64),
            (mc as f64) / (m3 as f64),
            (mo as f64) / (m3 as f64),
            mean_fmul_step,
            tree_nnz,
            tree_max_w,
            tree_la_fpm,
            dcap_json.join(","),
            seed_rows.join(",")
        ));
    }

    println!("\n=== Suite 2: R2-L2 Bernstein Remainder-Tree Batch Crossover (M in {{8..256}}) ===");
    let mut suite2_json = Vec::new();
    for &p in &[53u64, 101, 197] {
        let (crv, _, _) = select_general_ordinary_curve(p, 2);
        let rows = benchmark_r2_l2_batch_crossover(&crv, &[8, 16, 32, 64, 128, 256], 512, 1);
        for row in &rows {
            println!(
                "p={:>3} M={:>3} | setup={:>7} total={:>9} fpm/cand={:>7.1} fpm/rel={:>9.1} (0LP={} 1LP={} 2LP={} Q1={} Q2={}) | R1-Quad2LP={} ({} rels)",
                row.p,
                row.batch_size,
                row.setup_fpm,
                row.total_fpm,
                row.fpm_per_candidate,
                row.fpm_per_relation,
                row.rel_0lp,
                row.rel_deg1_1lp,
                row.rel_deg1_2lp,
                row.rel_quad_1lp,
                row.rel_quad_2lp,
                row.frozen_r1_quad2lp_fpm,
                row.frozen_r1_rels,
            );
            suite2_json.push(format!(
                "{{\"p\":{},\"batch_size\":{},\"n_candidates\":{},\"fb_size\":{},\"setup_fpm\":{},\"total_fpm\":{},\"fpm_per_candidate\":{:.2},\"fpm_per_relation\":{:.2},\"rel_0lp\":{},\"rel_deg1_1lp\":{},\"rel_deg1_2lp\":{},\"rel_quad_1lp\":{},\"rel_quad_2lp\":{},\"frozen_r1_quad2lp_fpm\":{},\"frozen_r1_rels\":{}}}",
                row.p, row.batch_size, row.n_candidates, row.fb_size, row.setup_fpm, row.total_fpm,
                row.fpm_per_candidate, row.fpm_per_relation, row.rel_0lp, row.rel_deg1_1lp,
                row.rel_deg1_2lp, row.rel_quad_1lp, row.rel_quad_2lp, row.frozen_r1_quad2lp_fpm,
                row.frozen_r1_rels
            ));
        }
    }

    println!("\n=== Suite 3: R2-L3 Above-Threshold (p in {{733, 853, 997}} > 720) Phi_6 Plane-Sextic (d(6)=6) Diem 2LP + Sparse Wiedemann E2E ===");
    let mut suite3_json = Vec::new();
    for &p in &[733u64, 853, 997] {
        let (fam, crv, ord, r) = select_above_threshold_phi6_curve(p, 1);
        let mut phi6_fpms = Vec::new();
        let mut gray_fpms = Vec::new();
        let mut odd_fpms = Vec::new();
        let mut seed_rows = Vec::new();
        let mut last_smooth = 0usize;
        let mut last_split_lines = 0u64;
        let mut last_s_phi = 0usize;

        for s in 1..=2u64 {
            let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, s, "r2_suite3_phi6");
            let o_phi6 =
                solve_r2_l3_phi6_plane_sextic_diem(&fam, &crv, &d1, &d2, r, s).expect("Phi6 Diem");
            assert_eq!(o_phi6.outcome.d_hat, d_secret);
            let o_gray = solve_r2_l3_gray_sieve(&crv, &d1, &d2, r, s).expect("Phi6 GraySieve");
            assert_eq!(o_gray.d_hat, d_secret);
            let o_odd =
                solve_frozen_r1_odd_pencil_sieve_ic(&crv, &d1, &d2, r, s).expect("Phi6 OddSieve");
            assert_eq!(o_odd.d_hat, d_secret);
            total_verified_solves += 3;

            phi6_fpms.push(o_phi6.outcome.ops.fpm());
            gray_fpms.push(o_gray.ops.fpm());
            odd_fpms.push(o_odd.ops.fpm());
            last_smooth = o_phi6.smooth_sextic_points;
            last_split_lines = o_phi6.split_lines_deg4;
            last_s_phi = o_phi6.s_phi_points;

            seed_rows.push(format!(
                "{{\"seed\":{},\"deg5_null_dim\":{},\"deg6_null_dim\":{},\"smooth_sextic_points\":{},\"line_trials\":{},\"split_lines_deg4\":{},\"s_phi_points\":{},\"relation_fpm\":{},\"la_fpm\":{},\"descent_fpm\":{},\"phi6_plane_sextic\":{},\"r2_l3_gray_sieve\":{},\"frozen_r1_odd_sieve\":{}}}",
                s,
                o_phi6.deg5_null_dim,
                o_phi6.deg6_null_dim,
                o_phi6.smooth_sextic_points,
                o_phi6.line_trials,
                o_phi6.split_lines_deg4,
                o_phi6.s_phi_points,
                o_phi6.relation_fpm,
                o_phi6.la_fpm,
                o_phi6.descent_fpm,
                outcome_json(&o_phi6.outcome),
                outcome_json(&o_gray),
                outcome_json(&o_odd)
            ));
        }

        let mp = median_u64(&phi6_fpms);
        let mg = median_u64(&gray_fpms);
        let mo = median_u64(&odd_fpms);
        println!(
            "Phi6 p={:>3} #J={:<18} r={:<15} |D'_6|={:>3} lines_deg4={:>4} |S_Phi|={:>3} | Phi6-Diem={:>10} R2-GraySieve={:>10} ({:.2}x vs Odd) R1-OddSieve={:>10}",
            p,
            ord,
            r,
            last_smooth,
            last_split_lines,
            last_s_phi,
            mp,
            mg,
            (mo as f64) / (mg as f64),
            mo
        );

        suite3_json.push(format!(
            "{{\"p\":{},\"a\":{},\"b\":{},\"jacobian_order\":\"{}\",\"subgroup_r\":\"{}\",\"deg5_null_dim\":0,\"deg6_null_dim\":1,\"smooth_sextic_points\":{},\"median_fpm\":{{\"phi6_plane_sextic_diem\":{},\"r2_l3_gray_sieve\":{},\"frozen_r1_odd_sieve\":{}}},\"speedup_gray_vs_odd\":{:.4},\"seeds\":[{}]}}",
            p,
            fam.a,
            fam.b,
            ord,
            r,
            last_smooth,
            mp,
            mg,
            mo,
            (mo as f64) / (mg as f64),
            seed_rows.join(",")
        ));
    }

    println!("\n=== Suite 4: R2-L4 Order-Free Multi-Prime CRT Sparse Wiedemann E2E (r = None) ===");
    let mut suite4_json = Vec::new();
    for &p in &[29u64, 31, 37] {
        let (crv, ord, r) = select_general_ordinary_curve(p, 1);
        let mut fpms = Vec::new();
        let mut seed_rows = Vec::new();
        for s in 1..=3u64 {
            let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, s, "r2_suite4_ordfree");
            let (out, crt_primes) =
                solve_r2_l4_order_free(&crv, &d1, &d2, s).expect("Order-Free CRT");
            assert_eq!(out.recovered_order, r);
            assert_eq!(out.d_hat, d_secret);
            total_verified_solves += 1;
            fpms.push(out.ops.fpm());
            seed_rows.push(format!(
                "{{\"seed\":{},\"crt_primes_used\":{},\"outcome\":{}}}",
                s,
                crt_primes,
                outcome_json(&out)
            ));
        }
        println!(
            "Order-Free p={:>2} true_r={:<11} recovered_exact=3/3 median_fpm={}",
            p,
            r,
            median_u64(&fpms)
        );
        suite4_json.push(format!(
            "{{\"p\":{},\"true_r\":\"{}\",\"median_fpm\":{},\"seeds\":[{}]}}",
            p,
            r,
            median_u64(&fpms),
            seed_rows.join(",")
        ));
    }

    println!("\n=== Suite 5: Controls (A/A, Negative, Bitwise Replay, Non-Special Rejection) ===");
    aa_ratios.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let aa_med = aa_ratios[aa_ratios.len() / 2];
    let aa_min = aa_ratios[0];
    let aa_max = *aa_ratios.last().unwrap();

    // Negative controls & bitwise replays at p = 53
    let (crv_c, ord_c, r_c) = select_general_ordinary_curve(53, 1);
    let (d1_c, d2_c, _) = sample_target_pair(&crv_c, ord_c, r_c, 1, "r2_ctrl");
    let mut bad_d2 = d2_c.clone();
    bad_d2.v = Poly::from_vec(vec![(d2_c.v.coeff(0) + 1) % crv_c.p], crv_c.p);
    let mut neg_rejected = 0u64;
    if solve_frozen_r1_cantor_ic(&crv_c, &d1_c, &bad_d2, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_frozen_r1_quad2lp_ic(&crv_c, &d1_c, &bad_d2, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_frozen_r1_odd_pencil_sieve_ic(&crv_c, &d1_c, &bad_d2, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r2_l1_split_even_pade(&crv_c, &d1_c, &bad_d2, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r2_l2_remainder_tree_ic(&crv_c, &d1_c, &bad_d2, r_c, 32, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r2_l3_gray_sieve(&crv_c, &d1_c, &bad_d2, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r2_l4_order_free(&crv_c, &d1_c, &bad_d2, 1).is_none() {
        neg_rejected += 1;
    }
    let mut ops_ns = OpCounter::new();
    let mut rng_ns = Rng64::new(888);
    let non_sub = loop {
        let cand = crv_c.random_divisor(&mut rng_ns, &mut ops_ns);
        if !crv_c.is_zero(&crv_c.scalar_mul(r_c, &cand, &mut ops_ns)) {
            break cand;
        }
    };
    if solve_r2_l1_split_even_pade(&crv_c, &d1_c, &non_sub, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r2_l2_remainder_tree_ic(&crv_c, &d1_c, &non_sub, r_c, 32, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r2_l3_gray_sieve(&crv_c, &d1_c, &non_sub, r_c, 1).is_none() {
        neg_rejected += 1;
    }

    // Non-special / degenerate curve rejection count
    let mut special_rejected = 0u64;
    if assert_nonspecial_elliptic(53, 0, 7).is_err() {
        special_rejected += 1;
    }
    if assert_nonspecial_elliptic(53, 5, 0).is_err() {
        special_rejected += 1;
    }
    let mut c_cyc = vec![0u64; 14];
    c_cyc[13] = 1;
    c_cyc[0] = 5;
    if HypCurve6::new_general_ordinary(Poly::from_vec(c_cyc, 53)).is_err() {
        special_rejected += 1;
    }
    let mut c_ax = vec![0u64; 14];
    c_ax[13] = 1;
    c_ax[1] = 5;
    if HypCurve6::new_general_ordinary(Poly::from_vec(c_ax, 53)).is_err() {
        special_rejected += 1;
    }

    // Bitwise deterministic replays across all 7 solver arms
    let mut replays_passed = 0u64;
    {
        let a = solve_frozen_r1_cantor_ic(&crv_c, &d1_c, &d2_c, r_c, 5).unwrap();
        let b = solve_frozen_r1_cantor_ic(&crv_c, &d1_c, &d2_c, r_c, 5).unwrap();
        if a.d_hat == b.d_hat && a.ops == b.ops && a.trials == b.trials {
            replays_passed += 1;
        }
        let a = solve_frozen_r1_quad2lp_ic(&crv_c, &d1_c, &d2_c, r_c, 5).unwrap();
        let b = solve_frozen_r1_quad2lp_ic(&crv_c, &d1_c, &d2_c, r_c, 5).unwrap();
        if a.d_hat == b.d_hat && a.ops == b.ops && a.trials == b.trials {
            replays_passed += 1;
        }
        let a = solve_frozen_r1_odd_pencil_sieve_ic(&crv_c, &d1_c, &d2_c, r_c, 5).unwrap();
        let b = solve_frozen_r1_odd_pencil_sieve_ic(&crv_c, &d1_c, &d2_c, r_c, 5).unwrap();
        if a.d_hat == b.d_hat && a.ops == b.ops && a.trials == b.trials {
            replays_passed += 1;
        }
        let a = solve_r2_l1_split_even_pade(&crv_c, &d1_c, &d2_c, r_c, 5).unwrap();
        let b = solve_r2_l1_split_even_pade(&crv_c, &d1_c, &d2_c, r_c, 5).unwrap();
        if a.d_hat == b.d_hat && a.ops == b.ops && a.trials == b.trials {
            replays_passed += 1;
        }
        let a = solve_r2_l2_remainder_tree_ic(&crv_c, &d1_c, &d2_c, r_c, 32, 5).unwrap();
        let b = solve_r2_l2_remainder_tree_ic(&crv_c, &d1_c, &d2_c, r_c, 32, 5).unwrap();
        if a.d_hat == b.d_hat && a.ops == b.ops && a.trials == b.trials {
            replays_passed += 1;
        }
        let a = solve_r2_l3_gray_sieve(&crv_c, &d1_c, &d2_c, r_c, 5).unwrap();
        let b = solve_r2_l3_gray_sieve(&crv_c, &d1_c, &d2_c, r_c, 5).unwrap();
        if a.d_hat == b.d_hat && a.ops == b.ops && a.trials == b.trials {
            replays_passed += 1;
        }
        let (crv_of, ord_of, r_of) = select_general_ordinary_curve(31, 1);
        let (d1_of, d2_of, _) = sample_target_pair(&crv_of, ord_of, r_of, 1, "r2_ctrl_of");
        let (a, _) = solve_r2_l4_order_free(&crv_of, &d1_of, &d2_of, 5).unwrap();
        let (b, _) = solve_r2_l4_order_free(&crv_of, &d1_of, &d2_of, 5).unwrap();
        if a.d_hat == b.d_hat && a.ops == b.ops && a.recovered_order == b.recovered_order {
            replays_passed += 1;
        }
    }

    let wall_ms = t_all.elapsed().as_millis() as u64;
    let json = format!(
        "{{\n  \"schema\": \"hecdlp.pure_ic.r2.genus6.campaign/v1\",\n  \"genus\": 6,\n  \"standing\": \"pcc:unverified\",\n  \"total_verified_solves\": {},\n  \"wall_ms\": {},\n  \"kb_sources\": [\"source:4b5890d7ce9410cf4c1f9a5b264e617d\", \"source:7941c3f458dce0001ddcd14423fa8e84\", \"source:4daa0de1a067796c4272d7d48ddb30f4\", \"source:0550a958dcd2a68327a2ef3fb26ad575\"],\n  \"round1_refs\": [\"crypto#7208\", \"crypto#7314\", \"PR#6928\"],\n  \"controls\": {{\"aa_n_pairs\":{},\"aa_median_ratio\":{:.4},\"aa_min_ratio\":{:.4},\"aa_max_ratio\":{:.4},\"negative_controls_rejected\":{},\"special_curves_rejected\":{},\"deterministic_replays_passed\":{}}},\n  \"suite1_general_ordinary_ladder\": [{}],\n  \"suite2_remainder_tree_crossover\": [{}],\n  \"suite3_phi6_plane_sextic_gt720\": [{}],\n  \"suite4_order_free_crt_wiedemann\": [{}]\n}}\n",
        total_verified_solves,
        wall_ms,
        aa_ratios.len(),
        aa_med,
        aa_min,
        aa_max,
        neg_rejected,
        special_rejected,
        replays_passed,
        suite1_json.join(","),
        suite2_json.join(","),
        suite3_json.join(","),
        suite4_json.join(",")
    );

    let out_path = receipts_dir.join("r2_genus6_campaign.json");
    let mut f = File::create(&out_path).expect("create receipt json");
    f.write_all(json.as_bytes()).expect("write receipt json");
    println!(
        "\nWrote {} ({} verified solves, {} ms wall).",
        out_path.display(),
        total_verified_solves,
        wall_ms
    );
}

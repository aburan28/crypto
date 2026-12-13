//! Pure-Rust Round-3 Genus-6 (`g = 6`, PR `#7590`) Campaign Runner & Deterministic JSON Receipt Emitter.
//! Supports `--out <path>` (defaults to `receipts/r3_genus6_campaign.json`) and emits strictly
//! deterministic timestamp-free JSON for exact bitwise replay verification.

use hecdlp_pure_ic_r3_g6::curve::{assert_nonspecial_elliptic, HypCurve6};
use hecdlp_pure_ic_r3_g6::field::{OpCounter, Rng64};
use hecdlp_pure_ic_r3_g6::phi6::{
    solve_frozen_r2_phi6_chord_scan, solve_r3_l3_phi6_node_pointed_sieve,
};
use hecdlp_pure_ic_r3_g6::poly::Poly;
use hecdlp_pure_ic_r3_g6::solvers::{
    benchmark_r3_l1_ntt_crossover, benchmark_r3_l4_block_vs_scalar_wiedemann,
    solve_frozen_r2_odd_gray_sieve, solve_frozen_r2_split_even_pade,
    solve_r3_l1_ntt_remainder_tree_ic, solve_r3_l2_fused_gray_pade6,
    solve_r3_l4_order_free_multitarget, SolveOutcome,
};
use hecdlp_pure_ic_r3_g6::{
    sample_multi_targets, sample_target_pair, select_general_ordinary_curve, select_phi6_curve_r3,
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
        "{{\"arm\":\"{}\",\"verified\":{},\"fpm\":{},\"fmul\":{},\"fsqr\":{},\"fadd\":{},\"finv\":{},\"group_ops\":{},\"la_fmul\":{},\"la_finv\":{},\"spmv_passes\":{},\"trials\":{},\"rel_0lp\":{},\"rel_1lp\":{},\"rel_2lp\":{},\"active_cols\":{},\"active_nnz\":{},\"max_row_weight\":{},\"fb_size\":{},\"fb_over_sqrt_r\":{:.6},\"recovered_order\":\"{}\",\"fmul_per_fb_step\":{:.4}}}",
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
        .join("r3_genus6_campaign.json")
}

fn main() {
    let t_all = Instant::now();
    let out_path = parse_out_path();
    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create output parent dir");
    }

    let mut total_verified_solves = 0u64;
    let mut aa_ratios: Vec<f64> = Vec::new();

    println!("=== Suite 1: R3-L1 Multi-Prime NTT vs Schoolbook vs Frobenius Crossover (M in {{16, 64, 256, 512}}) ===");
    let mut suite1_json = Vec::new();
    let mut ntt_parity_all_ok = true;
    for &p in &[101u64, 251, 509, 997] {
        // Select a general ordinary curve without needing Kedlaya at p=509,997 (only polynomial splitting!)
        let mut rng_c = Rng64::from_tagged("R3-L1-CurveGen", p, 1);
        let crv = loop {
            let mut coeffs = vec![0u64; 14];
            coeffs[13] = 1;
            for slot in coeffs.iter_mut().take(12) {
                *slot = rng_c.next_u64() % p;
            }
            coeffs[1] = 1 + (rng_c.next_u64() % (p - 1));
            coeffs[2] = 1 + (rng_c.next_u64() % (p - 1));
            coeffs[3] = 1 + (rng_c.next_u64() % (p - 1));
            if let Ok(c) = HypCurve6::new_general_ordinary(Poly::from_vec(coeffs, p)) {
                break c;
            }
        };
        let rows = benchmark_r3_l1_ntt_crossover(&crv, &[16, 64, 256, 512], 512, 1);
        for row in &rows {
            ntt_parity_all_ok &= row.parity_exact;
            println!(
                "p={:>3} |FB|={:>3} M={:>3} | NTT={:>9} ({:>7.1}/c) SB={:>10} ({:>7.1}/c) Frob={:>7} ({:>6.1}/c) | NTT/SB={:>5.2}x Frob/NTT={:>4.2}x parity={}",
                row.p,
                row.fb_size,
                row.batch_size,
                row.ntt_total_fpm,
                row.ntt_fpm_per_cand,
                row.schoolbook_total_fpm,
                row.schoolbook_fpm_per_cand,
                row.frobenius_quad2lp_fpm,
                row.frobenius_fpm_per_cand,
                row.ntt_vs_schoolbook_speedup,
                row.ntt_vs_frobenius_ratio,
                row.parity_exact
            );
            suite1_json.push(format!(
                "{{\"p\":{},\"fb_size\":{},\"batch_size\":{},\"n_candidates\":{},\"ntt_setup_fpm\":{},\"ntt_total_fpm\":{},\"ntt_fpm_per_cand\":{:.2},\"schoolbook_setup_fpm\":{},\"schoolbook_total_fpm\":{},\"schoolbook_fpm_per_cand\":{:.2},\"frobenius_quad2lp_fpm\":{},\"frobenius_fpm_per_cand\":{:.2},\"ntt_vs_schoolbook_speedup\":{:.4},\"ntt_vs_frobenius_ratio\":{:.4},\"parity_exact\":{},\"rel_0lp\":{},\"rel_deg1_1lp\":{},\"rel_deg1_2lp\":{},\"rel_quad_1lp\":{},\"rel_quad_2lp\":{},\"frobenius_rels\":{}}}",
                row.p, row.fb_size, row.batch_size, row.n_candidates, row.ntt_setup_fpm,
                row.ntt_total_fpm, row.ntt_fpm_per_cand, row.schoolbook_setup_fpm,
                row.schoolbook_total_fpm, row.schoolbook_fpm_per_cand, row.frobenius_quad2lp_fpm,
                row.frobenius_fpm_per_cand, row.ntt_vs_schoolbook_speedup, row.ntt_vs_frobenius_ratio,
                row.parity_exact, row.rel_0lp, row.rel_deg1_1lp, row.rel_deg1_2lp,
                row.rel_quad_1lp, row.rel_quad_2lp, row.frobenius_rels
            ));
        }
    }

    println!("\n=== Suite 2: R3-L2 Fused Split-Even Deg-6 Gray-Code Pade Sieve & R3-L4 Block Wiedemann (p in {{53..131}}) ===");
    let mut suite2_json = Vec::new();
    for &p in &[53u64, 67, 79, 101, 131] {
        let (crv, ord, r) = select_general_ordinary_curve(p, 1);
        let mut ops_fb = OpCounter::new();
        let (fb, _) = crv.enumerate_points(&mut ops_fb);
        let fb_size = fb.len();

        let mut f_pade = Vec::new();
        let mut f_r2_gray = Vec::new();
        let mut f_r2_gray_aa = Vec::new();
        let mut f_r3_l2 = Vec::new();
        let mut l2_fmul_steps = Vec::new();
        let mut seed_rows = Vec::new();

        for s in 1..=5u64 {
            let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, s, "r3_suite2");
            let o_pade = solve_frozen_r2_split_even_pade(&crv, &d1, &d2, r, s).expect("R2-Pade");
            assert_eq!(o_pade.d_hat, d_secret);
            let o_r2_gray = solve_frozen_r2_odd_gray_sieve(&crv, &d1, &d2, r, s).expect("R2-Gray");
            assert_eq!(o_r2_gray.d_hat, d_secret);
            let o_r2_gray_aa =
                solve_frozen_r2_odd_gray_sieve(&crv, &d1, &d2, r, s + 10_000).expect("R2-Gray-AA");
            assert_eq!(o_r2_gray_aa.d_hat, d_secret);
            let o_r3_l2 = solve_r3_l2_fused_gray_pade6(&crv, &d1, &d2, r, s).expect("R3-L2");
            assert_eq!(o_r3_l2.d_hat, d_secret);

            total_verified_solves += 4;
            aa_ratios.push((o_r2_gray_aa.ops.fpm() as f64) / (o_r2_gray.ops.fpm() as f64));

            f_pade.push(o_pade.ops.fpm());
            f_r2_gray.push(o_r2_gray.ops.fpm());
            f_r2_gray_aa.push(o_r2_gray_aa.ops.fpm());
            f_r3_l2.push(o_r3_l2.ops.fpm());
            l2_fmul_steps.push(o_r3_l2.fmul_per_fb_step);

            seed_rows.push(format!(
                "{{\"seed\":{},\"frozen_r2_split_even_pade\":{},\"frozen_r2_odd_gray_sieve\":{},\"frozen_r2_odd_gray_sieve_aa\":{},\"r3_l2_fused_gray_pade6\":{}}}",
                s,
                outcome_json(&o_pade),
                outcome_json(&o_r2_gray),
                outcome_json(&o_r2_gray_aa),
                outcome_json(&o_r3_l2)
            ));
        }

        // Also benchmark R3-L4 Block Wiedemann (b = 4) vs Frozen-R2 Scalar Wiedemann (b = 1) on real D_cap matrix!
        let bvs = benchmark_r3_l4_block_vs_scalar_wiedemann(&crv, r, 1).expect("Block vs Scalar");
        assert!(bvs.proportional_exact);

        let mp = median_u64(&f_pade);
        let mg = median_u64(&f_r2_gray);
        let m3 = median_u64(&f_r3_l2);
        let mean_fmul = l2_fmul_steps.iter().sum::<f64>() / (l2_fmul_steps.len() as f64);

        println!(
            "p={:>3} #J={:<14} r={:<11} |FB|={:>2} | R2-Pade={:>9} R2-Gray={:>8} R3-L2={:>8} ({:.2}x vs R2-Gray, {:.2}x vs R2-Pade, {:.4} fmul/FB) | Block4/Scalar: passes {}->{} ({:.2}x), LA_FPM {}->{} ({:.2}x)",
            p, ord, r, fb_size, mp, mg, m3,
            (mg as f64) / (m3 as f64),
            (mp as f64) / (m3 as f64),
            mean_fmul,
            bvs.scalar.total_spmv_passes,
            bvs.block4.total_spmv_passes,
            bvs.spmv_pass_reduction,
            bvs.scalar.fpm,
            bvs.block4.fpm,
            bvs.fpm_speedup
        );

        suite2_json.push(format!(
            "{{\"p\":{},\"jacobian_order\":\"{}\",\"subgroup_r\":\"{}\",\"fb_size\":{},\"fb_over_sqrt_r\":{:.6},\"median_fpm\":{{\"frozen_r2_split_even_pade\":{},\"frozen_r2_odd_gray_sieve\":{},\"frozen_r2_odd_gray_sieve_aa\":{},\"r3_l2_fused_gray_pade6\":{}}},\"speedups\":{{\"r3_l2_vs_r2_gray\":{:.4},\"r3_l2_vs_r2_pade\":{:.4}}},\"r3_l2_mean_fmul_per_fb_step\":{:.4},\"block_vs_scalar\":{{\"contracted_cols\":{},\"contracted_rows\":{},\"contracted_nnz\":{},\"max_row_weight\":{},\"scalar_spmv_passes\":{},\"scalar_seq_passes\":{},\"scalar_eval_passes\":{},\"scalar_fpm\":{},\"block4_spmv_passes\":{},\"block4_seq_passes\":{},\"block4_eval_passes\":{},\"block4_fpm\":{},\"spmv_pass_reduction\":{:.4},\"fpm_speedup\":{:.4},\"proportional_exact\":{}}},\"seeds\":[{}]}}",
            p, ord, r, fb_size, (fb_size as f64) / (r as f64).sqrt(),
            mp, mg, median_u64(&f_r2_gray_aa), m3,
            (mg as f64) / (m3 as f64),
            (mp as f64) / (m3 as f64),
            mean_fmul,
            bvs.contracted_cols, bvs.contracted_rows, bvs.contracted_nnz, bvs.max_row_weight,
            bvs.scalar.total_spmv_passes, bvs.scalar.spmv_passes_seq, bvs.scalar.spmv_passes_eval, bvs.scalar.fpm,
            bvs.block4.total_spmv_passes, bvs.block4.spmv_passes_seq, bvs.block4.spmv_passes_eval, bvs.block4.fpm,
            bvs.spmv_pass_reduction, bvs.fpm_speedup, bvs.proportional_exact,
            seed_rows.join(",")
        ));
    }

    println!("\n=== Suite 3: R3-L3 Node-Anchored (deg 6->4) & Pointed-Line (deg 6->5) Phi_6 Plane-Sextic Sieve (p in {{251, 509, 733, 853, 997}}) ===");
    let mut suite3_json = Vec::new();
    for &p in &[251u64, 509, 733, 853, 997] {
        let (fam, crv, ord, r) = select_phi6_curve_r3(p, 1);
        let mut phi6_r3_fpms = Vec::new();
        let mut phi6_r3_rel_fpms = Vec::new();
        let mut phi6_r2_fpms = Vec::new();
        let mut r2_gray_fpms = Vec::new();
        let mut r3_l2_fpms = Vec::new();
        let mut seed_rows = Vec::new();
        let mut last_smooth = 0usize;
        let mut last_nodes = 0usize;
        let mut last_node_lines = 0u64;
        let mut last_pointed_lines = 0u64;
        let mut last_s_phi = 0usize;

        for s in 1..=2u64 {
            let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, s, "r3_suite3_phi6");
            let o_phi3 = solve_r3_l3_phi6_node_pointed_sieve(&fam, &crv, &d1, &d2, r, s)
                .expect("R3-L3 Phi6");
            assert_eq!(o_phi3.outcome.d_hat, d_secret);
            let o_r2_gray =
                solve_frozen_r2_odd_gray_sieve(&crv, &d1, &d2, r, s).expect("Phi6 R2-Gray");
            assert_eq!(o_r2_gray.d_hat, d_secret);
            let o_r3_l2 = solve_r3_l2_fused_gray_pade6(&crv, &d1, &d2, r, s).expect("Phi6 R3-L2");
            assert_eq!(o_r3_l2.d_hat, d_secret);
            total_verified_solves += 3;

            // Run Frozen-R2-Phi6-ChordScan directly on above-threshold primes (p >= 733) seed 1 for exact speedup
            let chord_json = if p >= 733 && s == 1 {
                let o_chord = solve_frozen_r2_phi6_chord_scan(&fam, &crv, &d1, &d2, r, s)
                    .expect("Frozen-R2 Phi6 ChordScan");
                assert_eq!(o_chord.outcome.d_hat, d_secret);
                total_verified_solves += 1;
                phi6_r2_fpms.push(o_chord.outcome.ops.fpm());
                format!(
                    "{{\"relation_fpm\":{},\"la_fpm\":{},\"descent_fpm\":{},\"total_fpm\":{},\"spmv_passes\":{},\"line_trials\":{}}}",
                    o_chord.relation_fpm, o_chord.la_fpm, o_chord.descent_fpm,
                    o_chord.outcome.ops.fpm(), o_chord.spmv_passes, o_chord.pencils_swept
                )
            } else {
                "null".to_string()
            };

            phi6_r3_fpms.push(o_phi3.outcome.ops.fpm());
            phi6_r3_rel_fpms.push(o_phi3.relation_fpm);
            r2_gray_fpms.push(o_r2_gray.ops.fpm());
            r3_l2_fpms.push(o_r3_l2.ops.fpm());
            last_smooth = o_phi3.smooth_sextic_points;
            last_nodes = o_phi3.rational_nodes_found;
            last_node_lines = o_phi3.node_anchored_deg4_lines;
            last_pointed_lines = o_phi3.pointed_deg5_lines;
            last_s_phi = o_phi3.s_phi_points;

            seed_rows.push(format!(
                "{{\"seed\":{},\"deg5_null_dim\":{},\"deg6_null_dim\":{},\"smooth_sextic_points\":{},\"rational_nodes_found\":{},\"node_anchored_deg4_lines\":{},\"pointed_deg5_lines\":{},\"pencils_swept\":{},\"s_phi_points\":{},\"relation_fpm\":{},\"la_fpm\":{},\"descent_fpm\":{},\"spmv_passes\":{},\"phi6_r3_node_pointed\":{},\"frozen_r2_phi6_chord\":{},\"frozen_r2_odd_gray_sieve\":{},\"r3_l2_fused_gray_pade6\":{}}}",
                s, o_phi3.deg5_null_dim, o_phi3.deg6_null_dim, o_phi3.smooth_sextic_points,
                o_phi3.rational_nodes_found, o_phi3.node_anchored_deg4_lines,
                o_phi3.pointed_deg5_lines, o_phi3.pencils_swept, o_phi3.s_phi_points,
                o_phi3.relation_fpm, o_phi3.la_fpm, o_phi3.descent_fpm, o_phi3.spmv_passes,
                outcome_json(&o_phi3.outcome), chord_json, outcome_json(&o_r2_gray), outcome_json(&o_r3_l2)
            ));
        }

        let mp3 = median_u64(&phi6_r3_fpms);
        let mrel = median_u64(&phi6_r3_rel_fpms);
        let mg2 = median_u64(&r2_gray_fpms);
        let ml2 = median_u64(&r3_l2_fpms);
        let mp2_chord = if phi6_r2_fpms.is_empty() {
            0
        } else {
            phi6_r2_fpms[0]
        };
        println!(
            "Phi6 p={:>3} #J={:<19} |D'_6|={:>4} nodes={} (deg4={}, deg5={}) |S_Phi|={:>3} | R3-Phi6={:>9} (rel={:>7}) vs R2-Gray={:>9} ({:.2}x) vs R3-L2={:>9} | R2-Chord={}",
            p, ord, last_smooth, last_nodes, last_node_lines, last_pointed_lines, last_s_phi,
            mp3, mrel, mg2, (mg2 as f64) / (mp3 as f64), ml2, mp2_chord
        );

        suite3_json.push(format!(
            "{{\"p\":{},\"a\":{},\"b\":{},\"jacobian_order\":\"{}\",\"subgroup_r\":\"{}\",\"deg5_null_dim\":0,\"deg6_null_dim\":1,\"smooth_sextic_points\":{},\"rational_nodes_found\":{},\"median_fpm\":{{\"r3_l3_phi6_node_pointed\":{},\"r3_l3_phi6_relation_only\":{},\"frozen_r2_phi6_chord_s1\":{},\"frozen_r2_odd_gray_sieve\":{},\"r3_l2_fused_gray_pade6\":{}}},\"speedup_r3_phi6_vs_r2_gray\":{:.4},\"seeds\":[{}]}}",
            p, fam.a, fam.b, ord, r, last_smooth, last_nodes,
            mp3, mrel, mp2_chord, mg2, ml2,
            (mg2 as f64) / (mp3 as f64),
            seed_rows.join(",")
        ));
    }

    println!("\n=== Suite 4: R3-L4 Order-Free (r = None) Full-Kernel Multi-Target (K in {{1, 4, 16}}) Algebraic Descent ===");
    let mut suite4_json = Vec::new();
    for &p in &[29u64, 31, 37] {
        let (crv, ord, r) = select_general_ordinary_curve(p, 1);
        let mut k_rows = Vec::new();
        for &k in &[1usize, 4, 16] {
            let mut tot_fpms = Vec::new();
            let mut kern_fpms = Vec::new();
            let mut desc_fpms = Vec::new();
            let mut amort_fpms = Vec::new();
            let mut seed_json = Vec::new();
            for s in 1..=2u64 {
                let (d1, targets, secrets) =
                    sample_multi_targets(&crv, ord, r, k, s, "r3_suite4_mt");
                let res = solve_r3_l4_order_free_multitarget(&crv, &d1, &targets, s)
                    .expect("R3-L4 OrderFree MultiTarget");
                assert_eq!(res.recovered_order, r);
                assert_eq!(res.d_hats, secrets);
                total_verified_solves += k as u64;
                tot_fpms.push(res.total_fpm);
                kern_fpms.push(res.cold_kernel_fpm);
                desc_fpms.push(res.total_descent_fpm);
                amort_fpms.push(res.amortized_fpm_per_target);
                seed_json.push(format!(
                    "{{\"seed\":{},\"crt_primes_used\":{},\"block_spmv_passes\":{},\"cold_kernel_fpm\":{},\"total_descent_fpm\":{},\"total_fpm\":{},\"amortized_fpm_per_target\":{:.2},\"fb_size\":{}}}",
                    s, res.crt_primes_used, res.block_spmv_passes, res.cold_kernel_fpm,
                    res.total_descent_fpm, res.total_fpm, res.amortized_fpm_per_target, res.fb_size
                ));
            }
            let mean_amort = amort_fpms.iter().sum::<f64>() / (amort_fpms.len() as f64);
            println!(
                "OrderFree-MT p={:>2} r={:<10} K={:>2} | med_kernel={:>9} med_descent={:>8} med_total={:>9} mean_fpm/target={:>10.1}",
                p, r, k, median_u64(&kern_fpms), median_u64(&desc_fpms), median_u64(&tot_fpms), mean_amort
            );
            k_rows.push(format!(
                "{{\"k_targets\":{},\"median_cold_kernel_fpm\":{},\"median_descent_fpm\":{},\"median_total_fpm\":{},\"mean_amortized_fpm_per_target\":{:.2},\"seeds\":[{}]}}",
                k, median_u64(&kern_fpms), median_u64(&desc_fpms), median_u64(&tot_fpms), mean_amort, seed_json.join(",")
            ));
        }
        suite4_json.push(format!(
            "{{\"p\":{},\"true_r\":\"{}\",\"k_sweep\":[{}]}}",
            p,
            r,
            k_rows.join(",")
        ));
    }

    println!("\n=== Suite 5: Scientific Controls (A/A, Negative, Special-Curve Guards, Bitwise Replay) ===");
    aa_ratios.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let aa_med = aa_ratios[aa_ratios.len() / 2];
    let aa_min = aa_ratios[0];
    let aa_max = *aa_ratios.last().unwrap();

    let (crv_c, ord_c, r_c) = select_general_ordinary_curve(53, 1);
    let (d1_c, d2_c, _) = sample_target_pair(&crv_c, ord_c, r_c, 1, "r3_ctrl");
    let mut bad_d2 = d2_c.clone();
    bad_d2.v = Poly::from_vec(vec![(d2_c.v.coeff(0) + 1) % crv_c.p], crv_c.p);
    let mut neg_rejected = 0u64;
    if solve_frozen_r2_split_even_pade(&crv_c, &d1_c, &bad_d2, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_frozen_r2_odd_gray_sieve(&crv_c, &d1_c, &bad_d2, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r3_l1_ntt_remainder_tree_ic(&crv_c, &d1_c, &bad_d2, r_c, 16, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r3_l2_fused_gray_pade6(&crv_c, &d1_c, &bad_d2, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r3_l4_order_free_multitarget(&crv_c, &d1_c, &[bad_d2], 1).is_none() {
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
    if solve_frozen_r2_split_even_pade(&crv_c, &d1_c, &non_sub, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_frozen_r2_odd_gray_sieve(&crv_c, &d1_c, &non_sub, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r3_l2_fused_gray_pade6(&crv_c, &d1_c, &non_sub, r_c, 1).is_none() {
        neg_rejected += 1;
    }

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

    let mut replays_passed = 0u64;
    {
        let a = solve_r3_l1_ntt_remainder_tree_ic(&crv_c, &d1_c, &d2_c, r_c, 16, 5).unwrap();
        let b = solve_r3_l1_ntt_remainder_tree_ic(&crv_c, &d1_c, &d2_c, r_c, 16, 5).unwrap();
        if a.d_hat == b.d_hat && a.ops == b.ops && a.trials == b.trials {
            replays_passed += 1;
        }
        let a = solve_r3_l2_fused_gray_pade6(&crv_c, &d1_c, &d2_c, r_c, 5).unwrap();
        let b = solve_r3_l2_fused_gray_pade6(&crv_c, &d1_c, &d2_c, r_c, 5).unwrap();
        if a.d_hat == b.d_hat && a.ops == b.ops && a.spmv_passes == b.spmv_passes {
            replays_passed += 1;
        }
        let a = solve_frozen_r2_odd_gray_sieve(&crv_c, &d1_c, &d2_c, r_c, 5).unwrap();
        let b = solve_frozen_r2_odd_gray_sieve(&crv_c, &d1_c, &d2_c, r_c, 5).unwrap();
        if a.d_hat == b.d_hat && a.ops == b.ops && a.spmv_passes == b.spmv_passes {
            replays_passed += 1;
        }
        let (crv_of, ord_of, r_of) = select_general_ordinary_curve(31, 1);
        let (d1_of, t_of, _) = sample_multi_targets(&crv_of, ord_of, r_of, 4, 1, "r3_ctrl_of");
        let a = solve_r3_l4_order_free_multitarget(&crv_of, &d1_of, &t_of, 5).unwrap();
        let b = solve_r3_l4_order_free_multitarget(&crv_of, &d1_of, &t_of, 5).unwrap();
        if a.d_hats == b.d_hats
            && a.total_fpm == b.total_fpm
            && a.recovered_order == b.recovered_order
        {
            replays_passed += 1;
        }
    }

    // Strictly deterministic timestamp-free JSON (zero wall_ms inside the JSON!)
    let json = format!(
        "{{\n  \"schema\": \"hecdlp.pure_ic.r3.genus6.campaign/v1\",\n  \"genus\": 6,\n  \"standing\": \"pcc:unverified\",\n  \"total_verified_solves\": {},\n  \"kb_sources\": [\"source:4b5890d7ce9410cf4c1f9a5b264e617d\", \"source:7941c3f458dce0001ddcd14423fa8e84\", \"source:4daa0de1a067796c4272d7d48ddb30f4\", \"source:0550a958dcd2a68327a2ef3fb26ad575\"],\n  \"prior_round_refs\": [\"PR#6928\", \"PR#7420\", \"crypto#7208\", \"crypto#7443\"],\n  \"controls\": {{\"aa_n_pairs\":{},\"aa_median_ratio\":{:.4},\"aa_min_ratio\":{:.4},\"aa_max_ratio\":{:.4},\"ntt_classification_parity_all_ok\":{},\"negative_controls_rejected\":{},\"special_curves_rejected\":{},\"deterministic_replays_passed\":{}}},\n  \"suite1_ntt_crossover\": [{}],\n  \"suite2_r3_l2_and_block_wiedemann\": [{}],\n  \"suite3_r3_l3_phi6_node_pointed\": [{}],\n  \"suite4_r3_l4_order_free_multitarget\": [{}]\n}}\n",
        total_verified_solves,
        aa_ratios.len(),
        aa_med,
        aa_min,
        aa_max,
        ntt_parity_all_ok,
        neg_rejected,
        special_rejected,
        replays_passed,
        suite1_json.join(","),
        suite2_json.join(","),
        suite3_json.join(","),
        suite4_json.join(",")
    );

    let mut f = File::create(&out_path).expect("create receipt json");
    f.write_all(json.as_bytes()).expect("write receipt json");
    println!(
        "\nWrote {} ({} verified solves, {} ms wall, deterministic timestamp-free JSON).",
        out_path.display(),
        total_verified_solves,
        t_all.elapsed().as_millis()
    );
}

//! Pure-Rust Round-4 Genus-6 (`g = 6`) Campaign Runner & Deterministic Timestamp-Free JSON Receipt Emitter.
//! Strictly Pure-IC (IC-vs-IC vs Frozen Round-3 PR `#7590` & Round-2 PR `#7420` champions),
//! with top-level disjoint `solve_accounting` ledger and `--out <path>` exact bitwise replay.

use hecdlp_pure_ic_r4_g6::curve::{assert_nonspecial_elliptic, HypCurve6};
use hecdlp_pure_ic_r4_g6::field::{OpCounter, Rng64};
use hecdlp_pure_ic_r4_g6::phi6::{
    solve_r3_l3_phi6_node_pointed_sieve, solve_r4_l2_phi6_4node_conic_sge_bw8,
};
use hecdlp_pure_ic_r4_g6::poly::Poly;
use hecdlp_pure_ic_r4_g6::solvers::{
    benchmark_r4_l1_ntt_and_pellet_crossover, benchmark_r4_l1_pellet_deg3_to_6,
    benchmark_r4_l4_la_ablation, solve_frozen_r2_odd_gray_sieve, solve_r3_l2_fused_gray_pade6,
    solve_r4_l3_bigray_sge_bw8, solve_r4_l4_order_free_unimodular_sge_multitarget, SolveOutcome,
};
use hecdlp_pure_ic_r4_g6::{
    sample_multi_targets, sample_target_pair, select_general_ordinary_curve,
    select_phi6_4node_curve_r4, select_phi6_curve_r3,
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
        .join("r4_genus6_campaign.json")
}

fn sample_large_ordinary_curve(p: u64, seed: u64) -> HypCurve6 {
    let mut rng_c = Rng64::from_tagged("R4-L1-LargeCurve", p, seed);
    loop {
        let mut coeffs = vec![0u64; 14];
        coeffs[13] = 1;
        for slot in coeffs.iter_mut().take(12) {
            *slot = rng_c.next_u64() % p;
        }
        coeffs[1] = 1 + (rng_c.next_u64() % (p - 1));
        coeffs[2] = 1 + (rng_c.next_u64() % (p - 1));
        coeffs[3] = 1 + (rng_c.next_u64() % (p - 1));
        if let Ok(c) = HypCurve6::new_general_ordinary(Poly::from_vec(coeffs, p)) {
            return c;
        }
    }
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

    println!("=== Suite 1A: R4-L1a Pellet-Stickelberger (0 finv) + Addition-Chain Frobenius Ablation (deg 3..6) ===");
    let mut suite1a_json = Vec::new();
    let mut pellet_parity_all_ok = true;
    for &p in &[251u64, 997, 4099] {
        let rows = benchmark_r4_l1_pellet_deg3_to_6(p, 512, 1);
        for row in &rows {
            pellet_parity_all_ok &= row.parity_exact;
            non_dlp_benchmark_runs += 1;
            println!(
                "p={:>4} deg={} | splits={:>3} pellet_rej={:>3}/512 ({:>5.1}%) | R4={:>7} vs Naive={:>7} ({:.2}x) parity={}",
                row.p,
                row.deg,
                row.splits_found,
                row.pellet_rejected,
                100.0 * (row.pellet_rejected as f64) / (row.n_candidates as f64),
                row.r4_pellet_addchain_fpm,
                row.naive_frob_fpm,
                row.speedup,
                row.parity_exact
            );
            suite1a_json.push(format!(
                "{{\"p\":{},\"deg\":{},\"n_candidates\":{},\"splits_found\":{},\"pellet_rejected\":{},\"r4_pellet_addchain_fpm\":{},\"naive_frob_fpm\":{},\"speedup\":{:.4},\"parity_exact\":{}}}",
                row.p, row.deg, row.n_candidates, row.splits_found, row.pellet_rejected,
                row.r4_pellet_addchain_fpm, row.naive_frob_fpm, row.speedup, row.parity_exact
            ));
        }
    }

    println!("\n=== Suite 1B: R4-L1b Scaled 5-Way NTT Remainder Tree Crossover (|B| in {{1024, 2048, 4096}}, M in {{256, 512, 1024}}) ===");
    let mut suite1b_json = Vec::new();
    let mut ntt_parity_all_ok = true;
    for &(p, target_fb) in &[(2053u64, 1024usize), (4099, 2048), (8209, 4096)] {
        let crv = sample_large_ordinary_curve(p, 1);
        let rows =
            benchmark_r4_l1_ntt_and_pellet_crossover(&crv, target_fb, &[256, 512, 1024], 1024, 1);
        for row in &rows {
            ntt_parity_all_ok &= row.parity_exact;
            non_dlp_benchmark_runs += 1;
            println!(
                "p={:>4} |FB|={:>4} M={:>4} | R4-NTT={:>10} ({:>7.1}/c) R3-NTT={:>10} Kar={:>10} | R4/R3={:.2}x R4/Kar={:.2}x | PelAC={:>7} vs R3Frob={:>7} ({:.2}x) parity={}",
                row.p,
                row.fb_size,
                row.batch_size,
                row.r4_ntt_total_fpm,
                row.r4_ntt_fpm_per_cand,
                row.frozen_r3_ntt_total_fpm,
                row.karatsuba_total_fpm,
                row.r4_ntt_vs_r3_ntt_speedup,
                row.r4_ntt_vs_karatsuba_speedup,
                row.r4_pellet_addchain_fpm,
                row.frozen_r3_frob_fpm,
                row.r4_pellet_vs_r3_frob_speedup,
                row.parity_exact
            );
            suite1b_json.push(format!(
                "{{\"p\":{},\"fb_size\":{},\"batch_size\":{},\"n_candidates\":{},\"r4_ntt_total_fpm\":{},\"r4_ntt_fpm_per_cand\":{:.2},\"frozen_r3_ntt_total_fpm\":{},\"frozen_r3_ntt_fpm_per_cand\":{:.2},\"karatsuba_total_fpm\":{},\"karatsuba_fpm_per_cand\":{:.2},\"r4_pellet_addchain_fpm\":{},\"r4_pellet_addchain_per_cand\":{:.2},\"frozen_r3_frob_fpm\":{},\"frozen_r3_frob_per_cand\":{:.2},\"r4_ntt_vs_r3_ntt_speedup\":{:.4},\"r4_ntt_vs_karatsuba_speedup\":{:.4},\"r4_pellet_vs_r3_frob_speedup\":{:.4},\"parity_exact\":{},\"total_rels\":{}}}",
                row.p, row.fb_size, row.batch_size, row.n_candidates,
                row.r4_ntt_total_fpm, row.r4_ntt_fpm_per_cand,
                row.frozen_r3_ntt_total_fpm, row.frozen_r3_ntt_fpm_per_cand,
                row.karatsuba_total_fpm, row.karatsuba_fpm_per_cand,
                row.r4_pellet_addchain_fpm, row.r4_pellet_addchain_per_cand,
                row.frozen_r3_frob_fpm, row.frozen_r3_frob_per_cand,
                row.r4_ntt_vs_r3_ntt_speedup, row.r4_ntt_vs_karatsuba_speedup,
                row.r4_pellet_vs_r3_frob_speedup, row.parity_exact, row.total_rels
            ));
        }
    }

    println!("\n=== Suite 2: R4-L3 2D Bi-Gray + Markowitz SGE + Delayed b=8 BW + Zero-Walk Descent & R4-L4 5-Way LA Ablation (p in {{73, 131, 251}}) ===");
    let mut suite2_json = Vec::new();
    for &p in &[73u64, 131, 251] {
        let (crv, ord, r) = select_general_ordinary_curve(p, 1);
        let mut ops_fb = OpCounter::new();
        let (fb, _) = crv.enumerate_points(&mut ops_fb);
        let fb_size = fb.len();

        let mut f_r2_gray = Vec::new();
        let mut f_r3_l2 = Vec::new();
        let mut f_r4_l3 = Vec::new();
        let mut f_r4_l3_aa = Vec::new();
        let mut r4_fmul_steps = Vec::new();
        let mut seed_rows = Vec::new();

        for s in 1..=3u64 {
            let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, s, "r4_suite2");
            let o_r2_gray =
                solve_frozen_r2_odd_gray_sieve(&crv, &d1, &d2, r, s).expect("Frozen-R2 OddGray");
            assert_eq!(o_r2_gray.d_hat, d_secret);
            let o_r3_l2 =
                solve_r3_l2_fused_gray_pade6(&crv, &d1, &d2, r, s).expect("Frozen-R3 FusedGray");
            assert_eq!(o_r3_l2.d_hat, d_secret);
            let o_r4_l3 =
                solve_r4_l3_bigray_sge_bw8(&crv, &d1, &d2, r, s).expect("R4-L3 2D BiGray");
            assert_eq!(o_r4_l3.outcome.d_hat, d_secret);
            assert_eq!(o_r4_l3.descent_group_ops, 0);
            disjoint_known_order_solves += 3;

            // Independent-seed paired A/A control (`s + 10_000`) on R4-L3
            let o_r4_aa =
                solve_r4_l3_bigray_sge_bw8(&crv, &d1, &d2, r, s + 10_000).expect("R4-L3 AA");
            assert_eq!(o_r4_aa.outcome.d_hat, d_secret);
            assert_eq!(o_r4_aa.descent_group_ops, 0);
            disjoint_control_solves += 1;
            aa_ratios.push((o_r4_aa.outcome.ops.fpm() as f64) / (o_r4_l3.outcome.ops.fpm() as f64));

            f_r2_gray.push(o_r2_gray.ops.fpm());
            f_r3_l2.push(o_r3_l2.ops.fpm());
            f_r4_l3.push(o_r4_l3.outcome.ops.fpm());
            f_r4_l3_aa.push(o_r4_aa.outcome.ops.fpm());
            r4_fmul_steps.push(o_r4_l3.outcome.fmul_per_fb_step);

            seed_rows.push(format!(
                "{{\"seed\":{},\"frozen_r2_odd_gray\":{},\"frozen_r3_fused_gray\":{},\"r4_l3_bigray_sge_bw8\":{{\"outcome\":{},\"rel_deg6_pade\":{},\"rel_deg7_shift\":{},\"sge_orig_cols\":{},\"sge_core_cols\":{},\"sge_orig_nnz\":{},\"sge_core_nnz\":{},\"bw_block_size\":{},\"bw_la_mods\":{},\"descent_group_ops\":{},\"relation_fpm\":{},\"sge_fpm\":{},\"la_fpm\":{},\"descent_fpm\":{}}},\"r4_l3_aa_fpm\":{}}}",
                s,
                outcome_json(&o_r2_gray),
                outcome_json(&o_r3_l2),
                outcome_json(&o_r4_l3.outcome),
                o_r4_l3.rel_deg6_pade, o_r4_l3.rel_deg7_shift,
                o_r4_l3.sge_orig_cols, o_r4_l3.sge_core_cols,
                o_r4_l3.sge_orig_nnz, o_r4_l3.sge_core_nnz,
                o_r4_l3.bw_block_size, o_r4_l3.bw_la_mods,
                o_r4_l3.descent_group_ops, o_r4_l3.relation_fpm,
                o_r4_l3.sge_fpm, o_r4_l3.la_fpm, o_r4_l3.descent_fpm,
                o_r4_aa.outcome.ops.fpm()
            ));
        }

        // 5-way apples-to-apples LA ablation on real `D_cap = 3` `Jac(C_6)` matrix
        let ab = benchmark_r4_l4_la_ablation(&crv, r, 1).expect("R4-L4 5-way LA ablation");
        assert!(ab.all_five_proportional);
        non_dlp_benchmark_runs += 1;

        let m_gray = median_u64(&f_r2_gray);
        let m_r3 = median_u64(&f_r3_l2);
        let m_r4 = median_u64(&f_r4_l3);
        let mean_fmul = r4_fmul_steps.iter().sum::<f64>() / (r4_fmul_steps.len() as f64);

        println!(
            "p={:>3} #J={:<15} r={:<12} |FB|={:>3} | R2-Gray={:>8} R3-L2={:>8} R4-L3={:>8} ({:.2}x vs R2-Gray, {:.2}x vs R3-L2, {:.4} fmul/FB) | LA 5-way: b1={}p/{} b4R3={}p/{} b4Del={}p/{} b8Del={}p/{} SGE({}->{})+BW={}p/{} (mods {}->{})",
            p, ord, r, fb_size, m_gray, m_r3, m_r4,
            (m_gray as f64) / (m_r4 as f64),
            (m_r3 as f64) / (m_r4 as f64),
            mean_fmul,
            ab.scalar_b1_passes, ab.scalar_b1_fpm,
            ab.frozen_r3_bw4_passes, ab.frozen_r3_bw4_fpm,
            ab.r4_delayed_bw4_passes, ab.r4_delayed_bw4_fpm,
            ab.r4_delayed_bw8_passes, ab.r4_delayed_bw8_fpm,
            ab.orig_cols, ab.sge_core_cols,
            ab.r4_sge_bw8_passes, ab.r4_sge_bw8_fpm,
            ab.frozen_r3_bw4_mods, ab.r4_sge_bw8_mods
        );

        suite2_json.push(format!(
            "{{\"p\":{},\"jacobian_order\":\"{}\",\"subgroup_r\":\"{}\",\"fb_size\":{},\"fb_over_sqrt_r\":{:.6},\"median_fpm\":{{\"frozen_r2_odd_gray\":{},\"frozen_r3_fused_gray\":{},\"r4_l3_bigray_sge_bw8\":{},\"r4_l3_aa\":{}}},\"speedups\":{{\"r4_l3_vs_r2_gray\":{:.4},\"r4_l3_vs_r3_fused_gray\":{:.4}}},\"r4_l3_mean_fmul_per_fb_step\":{:.4},\"la_5way_ablation\":{{\"orig_cols\":{},\"orig_rows\":{},\"orig_nnz\":{},\"sge_core_cols\":{},\"sge_core_nnz\":{},\"scalar_b1_passes\":{},\"scalar_b1_fpm\":{},\"scalar_b1_mods\":{},\"frozen_r3_bw4_passes\":{},\"frozen_r3_bw4_fpm\":{},\"frozen_r3_bw4_mods\":{},\"r4_delayed_bw4_passes\":{},\"r4_delayed_bw4_fpm\":{},\"r4_delayed_bw4_mods\":{},\"r4_delayed_bw8_passes\":{},\"r4_delayed_bw8_fpm\":{},\"r4_delayed_bw8_mods\":{},\"r4_sge_bw8_passes\":{},\"r4_sge_bw8_fpm\":{},\"r4_sge_bw8_mods\":{},\"bw8_vs_b1_pass_red\":{:.4},\"bw8_vs_r3_bw4_fpm_speedup\":{:.4},\"sge_bw8_vs_r3_bw4_fpm_speedup\":{:.4},\"all_five_proportional\":{}}},\"seeds\":[{}]}}",
            p, ord, r, fb_size, (fb_size as f64) / (r as f64).sqrt(),
            m_gray, m_r3, m_r4, median_u64(&f_r4_l3_aa),
            (m_gray as f64) / (m_r4 as f64),
            (m_r3 as f64) / (m_r4 as f64),
            mean_fmul,
            ab.orig_cols, ab.orig_rows, ab.orig_nnz, ab.sge_core_cols, ab.sge_core_nnz,
            ab.scalar_b1_passes, ab.scalar_b1_fpm, ab.scalar_b1_mods,
            ab.frozen_r3_bw4_passes, ab.frozen_r3_bw4_fpm, ab.frozen_r3_bw4_mods,
            ab.r4_delayed_bw4_passes, ab.r4_delayed_bw4_fpm, ab.r4_delayed_bw4_mods,
            ab.r4_delayed_bw8_passes, ab.r4_delayed_bw8_fpm, ab.r4_delayed_bw8_mods,
            ab.r4_sge_bw8_passes, ab.r4_sge_bw8_fpm, ab.r4_sge_bw8_mods,
            ab.bw8_vs_b1_pass_red, ab.bw8_vs_r3_bw4_fpm_speedup,
            ab.sge_bw8_vs_r3_bw4_fpm_speedup, ab.all_five_proportional,
            seed_rows.join(",")
        ));
    }

    println!("\n=== Suite 3: R4-L2 4-Node Conic Pencil (deg 6->3) + Markowitz SGE + Delayed b=8 BW + Zero-Walk Descent on Phi_6 (p in {{251, 509, 733, 997}}, up to 60b #J) ===");
    let mut suite3_json = Vec::new();
    for &p in &[251u64, 509, 733, 997] {
        let (fam, crv, ord, r) = select_phi6_curve_r3(p, 1);
        let mut r4_fpms = Vec::new();
        let mut r3_fpms = Vec::new();
        let mut gray_fpms = Vec::new();
        let mut seed_rows = Vec::new();
        let mut last_smooth = 0usize;
        let mut last_nodes = 0usize;

        for s in 1..=2u64 {
            let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, s, "r4_suite3_phi6");
            let o_r4 = solve_r4_l2_phi6_4node_conic_sge_bw8(&fam, &crv, &d1, &d2, r, s)
                .expect("R4-L2 Phi6");
            assert_eq!(o_r4.outcome.d_hat, d_secret);
            assert_eq!(o_r4.descent_group_ops, 0);
            let o_r3 = solve_r3_l3_phi6_node_pointed_sieve(&fam, &crv, &d1, &d2, r, s)
                .expect("Frozen-R3 Phi6");
            assert_eq!(o_r3.outcome.d_hat, d_secret);
            let o_gray =
                solve_frozen_r2_odd_gray_sieve(&crv, &d1, &d2, r, s).expect("Frozen-R2 OddGray");
            assert_eq!(o_gray.d_hat, d_secret);
            disjoint_known_order_solves += 3;

            r4_fpms.push(o_r4.outcome.ops.fpm());
            r3_fpms.push(o_r3.outcome.ops.fpm());
            gray_fpms.push(o_gray.ops.fpm());
            last_smooth = o_r4.smooth_sextic_points;
            last_nodes = o_r4.rational_nodes_found;

            seed_rows.push(format!(
                "{{\"seed\":{},\"r4_l2_phi6\":{{\"outcome\":{},\"conic_4node_deg3_rels\":{},\"conic_3node_rels\":{},\"node_line_deg4_rels\":{},\"pointed_deg5_rels\":{},\"pellet_deg3_rejected\":{},\"pellet_deg3_tested\":{},\"sge_orig_cols\":{},\"sge_core_cols\":{},\"sge_orig_nnz\":{},\"sge_core_nnz\":{},\"bw_block_size\":{},\"bw_spmv_passes\":{},\"bw_la_mods\":{},\"descent_group_ops\":{},\"s_phi_points\":{},\"relation_fpm\":{},\"sge_fpm\":{},\"la_fpm\":{},\"descent_fpm\":{}}},\"frozen_r3_phi6\":{{\"total_fpm\":{},\"relation_fpm\":{},\"la_fpm\":{},\"descent_fpm\":{},\"spmv_passes\":{}}},\"frozen_r2_odd_gray\":{}}}",
                s,
                outcome_json(&o_r4.outcome),
                o_r4.conic_4node_deg3_rels, o_r4.conic_3node_rels,
                o_r4.node_line_deg4_rels, o_r4.pointed_deg5_rels,
                o_r4.pellet_deg3_rejected, o_r4.pellet_deg3_tested,
                o_r4.sge_orig_cols, o_r4.sge_core_cols,
                o_r4.sge_orig_nnz, o_r4.sge_core_nnz,
                o_r4.bw_block_size, o_r4.bw_spmv_passes, o_r4.bw_la_mods,
                o_r4.descent_group_ops, o_r4.s_phi_points,
                o_r4.relation_fpm, o_r4.sge_fpm, o_r4.la_fpm, o_r4.descent_fpm,
                o_r3.outcome.ops.fpm(), o_r3.relation_fpm, o_r3.la_fpm,
                o_r3.descent_fpm, o_r3.spmv_passes,
                outcome_json(&o_gray)
            ));
        }

        let m_r4 = median_u64(&r4_fpms);
        let m_r3 = median_u64(&r3_fpms);
        let m_gray = median_u64(&gray_fpms);
        println!(
            "Phi6 p={:>3} #J={:<19} |D'_6|={:>4} rat_nodes={} | R4-L2={:>9} vs Frozen-R3={:>9} ({:.2}x) vs OddGray={:>9} ({:.2}x)",
            p, ord, last_smooth, last_nodes, m_r4, m_r3,
            (m_r3 as f64) / (m_r4 as f64),
            m_gray,
            (m_gray as f64) / (m_r4 as f64)
        );
        suite3_json.push(format!(
            "{{\"p\":{},\"a\":{},\"b\":{},\"jacobian_order\":\"{}\",\"subgroup_r\":\"{}\",\"deg5_null_dim\":0,\"deg6_null_dim\":1,\"smooth_sextic_points\":{},\"rational_nodes_found\":{},\"median_fpm\":{{\"r4_l2_phi6\":{},\"frozen_r3_phi6\":{},\"frozen_r2_odd_gray\":{}}},\"speedups\":{{\"r4_vs_r3_phi6\":{:.4},\"r4_vs_odd_gray\":{:.4}}},\"seeds\":[{}]}}",
            p, fam.a, fam.b, ord, r, last_smooth, last_nodes,
            m_r4, m_r3, m_gray,
            (m_r3 as f64) / (m_r4 as f64),
            (m_gray as f64) / (m_r4 as f64),
            seed_rows.join(",")
        ));
    }

    // Dedicated certified multi-rational-node `Phi_6` showcase (prefers 4 rational nodes!)
    let (fam_4n, crv_4n, ord_4n, r_4n, n_rat_4n) = select_phi6_4node_curve_r4(251, 4, 1);
    let (d1_4n, d2_4n, ds_4n) = sample_target_pair(&crv_4n, ord_4n, r_4n, 1, "r4_phi6_4node_show");
    let o_4n = solve_r4_l2_phi6_4node_conic_sge_bw8(&fam_4n, &crv_4n, &d1_4n, &d2_4n, r_4n, 1)
        .expect("R4-L2 4-node showcase");
    assert_eq!(o_4n.outcome.d_hat, ds_4n);
    assert_eq!(o_4n.descent_group_ops, 0);
    disjoint_known_order_solves += 1;
    println!(
        "Phi6 4-Node Showcase p=251 (a={}, b={}) rat_nodes={} | R4-L2={} (4n_deg3={}, 3n={}, 1n_deg4={}, sge={}->{}, desc_gops=0)",
        fam_4n.a, fam_4n.b, n_rat_4n, o_4n.outcome.ops.fpm(),
        o_4n.conic_4node_deg3_rels, o_4n.conic_3node_rels, o_4n.node_line_deg4_rels,
        o_4n.sge_orig_cols, o_4n.sge_core_cols
    );
    let showcase_4n_json = format!(
        "{{\"p\":251,\"a\":{},\"b\":{},\"jacobian_order\":\"{}\",\"subgroup_r\":\"{}\",\"rational_nodes_found\":{},\"conic_4node_deg3_rels\":{},\"conic_3node_rels\":{},\"node_line_deg4_rels\":{},\"pointed_deg5_rels\":{},\"sge_orig_cols\":{},\"sge_core_cols\":{},\"bw_spmv_passes\":{},\"descent_group_ops\":{},\"total_fpm\":{},\"relation_fpm\":{},\"la_fpm\":{},\"descent_fpm\":{}}}",
        fam_4n.a, fam_4n.b, ord_4n, r_4n, o_4n.rational_nodes_found,
        o_4n.conic_4node_deg3_rels, o_4n.conic_3node_rels, o_4n.node_line_deg4_rels,
        o_4n.pointed_deg5_rels, o_4n.sge_orig_cols, o_4n.sge_core_cols,
        o_4n.bw_spmv_passes, o_4n.descent_group_ops, o_4n.outcome.ops.fpm(),
        o_4n.relation_fpm, o_4n.la_fpm, o_4n.descent_fpm
    );

    println!("\n=== Suite 4: R4-L4 Order-Free (r = None) Unimodular-SGE Multi-Target (K in {{1, 4, 16, 32}}) Zero-Walk Descent ===");
    let mut suite4_json = Vec::new();
    for &p in &[29u64, 31, 37] {
        let (crv, ord, r) = select_general_ordinary_curve(p, 1);
        let mut k_rows = Vec::new();
        for &k in &[1usize, 4, 16, 32] {
            let (d1, targets, secrets) = sample_multi_targets(&crv, ord, r, k, 1, "r4_suite4_mt");
            let res = solve_r4_l4_order_free_unimodular_sge_multitarget(&crv, &d1, &targets, 1)
                .expect("R4-L4 OrderFree MultiTarget");
            assert_eq!(res.recovered_order, r);
            assert_eq!(res.d_hats, secrets);
            assert_eq!(res.descent_group_ops, 0);
            disjoint_order_free_solves += k as u64;
            println!(
                "OrderFree-UniSGE p={:>2} r={:<10} K={:>2} | SGE {}->{} | CRT_p={} | kernel={:>9} desc={:>8} total={:>9} fpm/target={:>10.1} desc_gops=0",
                p, r, k, res.sge_orig_cols, res.sge_core_cols, res.crt_primes_used,
                res.cold_kernel_fpm, res.total_descent_fpm, res.total_fpm, res.amortized_fpm_per_target
            );
            k_rows.push(format!(
                "{{\"k_targets\":{},\"crt_primes_used\":{},\"sge_orig_cols\":{},\"sge_core_cols\":{},\"block_spmv_passes\":{},\"descent_group_ops\":{},\"cold_kernel_fpm\":{},\"total_descent_fpm\":{},\"total_fpm\":{},\"amortized_fpm_per_target\":{:.2},\"fb_size\":{}}}",
                k, res.crt_primes_used, res.sge_orig_cols, res.sge_core_cols,
                res.block_spmv_passes, res.descent_group_ops, res.cold_kernel_fpm,
                res.total_descent_fpm, res.total_fpm, res.amortized_fpm_per_target, res.fb_size
            ));
        }
        suite4_json.push(format!(
            "{{\"p\":{},\"true_r\":\"{}\",\"k_sweep\":[{}]}}",
            p,
            r,
            k_rows.join(",")
        ));
    }

    println!("\n=== Suite 5: Scientific Controls (Independent-Seed A/A, Negative, Special-Curve Guards, Bitwise Replay) ===");
    aa_ratios.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let aa_med = aa_ratios[aa_ratios.len() / 2];
    let aa_min = aa_ratios[0];
    let aa_max = *aa_ratios.last().unwrap();

    let (crv_c, ord_c, r_c) = select_general_ordinary_curve(73, 1);
    let (d1_c, d2_c, _) = sample_target_pair(&crv_c, ord_c, r_c, 7, "r4_ctrl");
    let mut bad_d2 = d2_c.clone();
    bad_d2.v = Poly::from_vec(vec![(d2_c.v.coeff(0) + 1) % crv_c.p], crv_c.p);
    let mut neg_rejected = 0u64;
    if solve_r4_l3_bigray_sge_bw8(&crv_c, &d1_c, &bad_d2, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r3_l2_fused_gray_pade6(&crv_c, &d1_c, &bad_d2, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_frozen_r2_odd_gray_sieve(&crv_c, &d1_c, &bad_d2, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r4_l4_order_free_unimodular_sge_multitarget(&crv_c, &d1_c, &[bad_d2], 1).is_none() {
        neg_rejected += 1;
    }
    let mut ops_ns = OpCounter::new();
    let mut rng_ns = Rng64::new(4444);
    let non_sub = loop {
        let cand = crv_c.random_divisor(&mut rng_ns, &mut ops_ns);
        if !crv_c.is_zero(&crv_c.scalar_mul(r_c, &cand, &mut ops_ns)) {
            break cand;
        }
    };
    if solve_r4_l3_bigray_sge_bw8(&crv_c, &d1_c, &non_sub, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_r3_l2_fused_gray_pade6(&crv_c, &d1_c, &non_sub, r_c, 1).is_none() {
        neg_rejected += 1;
    }
    if solve_frozen_r2_odd_gray_sieve(&crv_c, &d1_c, &non_sub, r_c, 1).is_none() {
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

    // Disjoint deterministic replay controls (counted strictly in `disjoint_control_solves`)
    let mut replays_passed = 0u64;
    {
        let a = solve_r4_l3_bigray_sge_bw8(&crv_c, &d1_c, &d2_c, r_c, 9).unwrap();
        let b = solve_r4_l3_bigray_sge_bw8(&crv_c, &d1_c, &d2_c, r_c, 9).unwrap();
        if a.outcome.d_hat == b.outcome.d_hat && a.outcome.ops == b.outcome.ops {
            replays_passed += 1;
        }
        disjoint_control_solves += 2;

        let (crv_of, ord_of, r_of) = select_general_ordinary_curve(31, 1);
        let (d1_of, t_of, _) = sample_multi_targets(&crv_of, ord_of, r_of, 1, 9, "r4_ctrl_of");
        let a =
            solve_r4_l4_order_free_unimodular_sge_multitarget(&crv_of, &d1_of, &t_of, 9).unwrap();
        let b =
            solve_r4_l4_order_free_unimodular_sge_multitarget(&crv_of, &d1_of, &t_of, 9).unwrap();
        if a.d_hats == b.d_hats
            && a.total_fpm == b.total_fpm
            && a.recovered_order == b.recovered_order
        {
            replays_passed += 1;
        }
        disjoint_control_solves += 2;
    }

    let total_disjoint_dlp_solves =
        disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves;

    // Strictly deterministic timestamp-free JSON (zero wall_ms inside the JSON!)
    let json = format!(
        "{{\n  \"schema\": \"hecdlp.pure_ic.r4.genus6.campaign/v1\",\n  \"genus\": 6,\n  \"standing\": \"pcc:unverified\",\n  \"kb_sources\": [\"source:4b5890d7ce9410cf4c1f9a5b264e617d\", \"source:7941c3f458dce0001ddcd14423fa8e84\", \"source:4daa0de1a067796c4272d7d48ddb30f4\", \"source:0550a958dcd2a68327a2ef3fb26ad575\"],\n  \"prior_round_refs\": [\"PR#6928\", \"PR#7420\", \"PR#7590\"],\n  \"solve_accounting\": {{\n    \"disjoint_known_order_solves\": {},\n    \"disjoint_order_free_solves\": {},\n    \"disjoint_control_solves\": {},\n    \"total_disjoint_dlp_solves\": {},\n    \"non_dlp_benchmark_runs\": {}\n  }},\n  \"controls\": {{\"aa_n_pairs\":{},\"aa_median_ratio\":{:.4},\"aa_min_ratio\":{:.4},\"aa_max_ratio\":{:.4},\"pellet_parity_all_ok\":{},\"ntt_classification_parity_all_ok\":{},\"negative_controls_rejected\":{},\"special_curves_rejected\":{},\"deterministic_replays_passed\":{}}},\n  \"suite1a_pellet_deg_ablation\": [{}],\n  \"suite1b_ntt_scaled_crossover\": [{}],\n  \"suite2_r4_l3_bigray_and_la_ablation\": [{}],\n  \"suite3_r4_l2_phi6_4node_conic\": [{}],\n  \"suite3_phi6_4node_showcase\": {},\n  \"suite4_r4_l4_order_free_unimodular_sge\": [{}]\n}}\n",
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        total_disjoint_dlp_solves,
        non_dlp_benchmark_runs,
        aa_ratios.len(),
        aa_med,
        aa_min,
        aa_max,
        pellet_parity_all_ok,
        ntt_parity_all_ok,
        neg_rejected,
        special_rejected,
        replays_passed,
        suite1a_json.join(","),
        suite1b_json.join(","),
        suite2_json.join(","),
        suite3_json.join(","),
        showcase_4n_json,
        suite4_json.join(",")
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

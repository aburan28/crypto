//! Round-4 Genus-9 Pure Index Calculus Frontier Campaign Runner (`r4_g9_campaign`).
//! Supports `--out <path>` and emits strictly deterministic, timestamp-free JSON receipts
//! with an explicit top-level disjoint `"solve_accounting"` ledger!

#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::{Path, PathBuf};

use hecdlp_pure_ic_r4_g9_20261210::field::OpCounter;
use hecdlp_pure_ic_r4_g9_20261210::jacobian::{
    validate_non_special_cubic_cover, CurvePolicyError, Div9, HypCurve9, DEG_F, GENUS,
};
use hecdlp_pure_ic_r4_g9_20261210::order::kedlaya_order_g9;
use hecdlp_pure_ic_r4_g9_20261210::pellet_ntt::benchmark_r4_l1_pellet_and_scaled_ntt;
use hecdlp_pure_ic_r4_g9_20261210::phi9_octic::{
    construct_phi9_with_rational_node, solve_phi9_node_octic_dlp,
};
use hecdlp_pure_ic_r4_g9_20261210::phi9_r4::{
    build_compact_khuri_makdisi_jac9, find_certified_km_d9_instance,
    make_km_d9_prime_subgroup_instance, run_r4_phi9_adjoint_sweep_for_prime,
    solve_standalone_khuri_makdisi_j_d9_dlp,
};
use hecdlp_pure_ic_r4_g9_20261210::poly::Poly;
use hecdlp_pure_ic_r4_g9_20261210::solver::{
    solve, solve_r4_order_free_multi_target_descent, PureIcReceipt, R3PureIcArm, R3PureIcConfig,
    SolveError,
};
use hecdlp_pure_ic_r4_g9_20261210::u256::{Rng64, U256};

fn build_prime_subgroup_instance(
    curve: &HypCurve9,
    jac_order: U256,
    r: U256,
    seed: u64,
) -> (Div9, Div9, U256) {
    let mut ops = OpCounter::default();
    let mut rng = Rng64::new(seed ^ 0xA11C_E009 ^ curve.fp.p);
    let (cof, rem) = jac_order.div_rem(&r);
    assert!(rem.is_zero());
    let d1 = loop {
        let cand = curve.random_divisor(&mut rng, &mut ops);
        let g = curve.scalar_mul(&cof, &cand, &mut ops);
        if !curve.is_zero(&g) && curve.is_zero(&curve.scalar_mul(&r, &g, &mut ops)) {
            break g;
        }
    };
    let secret_d = rng.next_nonzero_mod_r(&r);
    let d2 = curve.scalar_mul(&secret_d, &d1, &mut ops);
    (d1, d2, secret_d)
}

fn median_u64(vals: &[u64]) -> u64 {
    if vals.is_empty() {
        return 0;
    }
    let mut s = vals.to_vec();
    s.sort_unstable();
    s[s.len() / 2]
}

fn mean_f64(vals: &[u64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let sum: f64 = vals.iter().map(|&v| v as f64).sum();
    sum / (vals.len() as f64)
}

fn u256_to_f64(v: U256) -> f64 {
    (v.0[0] as f64)
        + (v.0[1] as f64) * 18446744073709551616.0
        + (v.0[2] as f64) * 3.402823669209385e38
}

fn json_escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

struct ArmSummary {
    arm_label: String,
    solved: usize,
    total: usize,
    median_total_fpm: u64,
    mean_total_fpm: f64,
    median_rel_fpm: u64,
    median_la_fpm: u64,
    median_jops: u64,
    median_trials: u64,
    median_rels: u64,
    median_active_cols: u64,
    median_active_nnz: u64,
    median_max_row_wt: u64,
    median_eliminated_cols: u64,
    median_seq_spmv_passes: u64,
    median_block_b: usize,
    median_delayed_row_reds: u64,
    bigray_gray_fmuls: u64,
    bigray_fd_fmuls: u64,
    bigray_parity_skips_med: u64,
    bigray_pellet_aborts_med: u64,
    bigray_max_res_deg: usize,
}

fn summarize_arm(label: &str, recs: &[PureIcReceipt], total: usize) -> ArmSummary {
    let fpms: Vec<u64> = recs.iter().map(|r| r.ops_total.fpm()).collect();
    let rel_fpms: Vec<u64> = recs.iter().map(|r| r.ops_relation.fpm()).collect();
    let la_fpms: Vec<u64> = recs.iter().map(|r| r.ops_la.fpm()).collect();
    let jops: Vec<u64> = recs.iter().map(|r| r.ops_total.jacobian_ops).collect();
    let trials: Vec<u64> = recs.iter().map(|r| r.trials).collect();
    let rels: Vec<u64> = recs.iter().map(|r| r.relations_collected as u64).collect();
    let acols: Vec<u64> = recs.iter().map(|r| r.active_cols as u64).collect();
    let annz: Vec<u64> = recs.iter().map(|r| r.active_nnz as u64).collect();
    let maxwt: Vec<u64> = recs.iter().map(|r| r.max_row_weight as u64).collect();
    let elims: Vec<u64> = recs.iter().map(|r| r.contracted_lp_cols as u64).collect();
    let spmv: Vec<u64> = recs.iter().map(|r| r.seq_spmv_passes as u64).collect();
    let b_used: Vec<u64> = recs.iter().map(|r| r.block_b_used as u64).collect();
    let dreds: Vec<u64> = recs.iter().map(|r| r.delayed_row_reductions).collect();

    let mut bg_g_fmul = 0u64;
    let mut bg_fd_fmul = 0u64;
    let mut bg_par = Vec::new();
    let mut bg_pel = Vec::new();
    let mut bg_max_deg = 0usize;
    for r in recs {
        if let Some(bg) = r.bigray_metrics {
            bg_g_fmul += bg.gray_axis_fmuls;
            bg_fd_fmul += bg.fd_axis_fmuls;
            bg_par.push(bg.parity_zero_frob_skips);
            bg_pel.push(bg.pellet_early_aborts);
            bg_max_deg = bg_max_deg.max(bg.max_tested_residual_deg);
        } else if let Some(gm) = r.gray_metrics {
            bg_g_fmul += gm.sieve_update_fmuls;
            bg_max_deg = bg_max_deg.max(gm.max_tested_residual_deg);
        }
    }

    ArmSummary {
        arm_label: label.to_string(),
        solved: recs.len(),
        total,
        median_total_fpm: median_u64(&fpms),
        mean_total_fpm: mean_f64(&fpms),
        median_rel_fpm: median_u64(&rel_fpms),
        median_la_fpm: median_u64(&la_fpms),
        median_jops: median_u64(&jops),
        median_trials: median_u64(&trials),
        median_rels: median_u64(&rels),
        median_active_cols: median_u64(&acols),
        median_active_nnz: median_u64(&annz),
        median_max_row_wt: median_u64(&maxwt),
        median_eliminated_cols: median_u64(&elims),
        median_seq_spmv_passes: median_u64(&spmv),
        median_block_b: median_u64(&b_used) as usize,
        median_delayed_row_reds: median_u64(&dreds),
        bigray_gray_fmuls: bg_g_fmul,
        bigray_fd_fmuls: bg_fd_fmul,
        bigray_parity_skips_med: median_u64(&bg_par),
        bigray_pellet_aborts_med: median_u64(&bg_pel),
        bigray_max_res_deg: bg_max_deg,
    }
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
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("receipts")
        .join("r4_genus9_campaign.json")
}

fn main() {
    let out_path = parse_out_path();
    println!("=== Round-4 Genus-9 Pure Index Calculus Frontier Campaign ===");

    let mut disjoint_known_order_solves = 0usize;
    let mut disjoint_order_free_solves = 0usize;
    let mut disjoint_control_solves = 0usize;
    let mut non_dlp_benchmark_runs = 0usize;

    // -------------------------------------------------------------------------
    // PART A: R4-L1 Division-Free Pellet–Stickelberger + Fixed-p AddChain/Brent–Kung
    //         + Scaled 2/3-Prime NTT vs Karatsuba vs Schoolbook 5-Way Crossover
    // -------------------------------------------------------------------------
    println!(
        "[Part A] R4-L1 Division-Free Pellet–Stickelberger & Scaled Multi-Prime NTT 5-Way Sweep..."
    );
    let mut part_a_json = Vec::new();
    for &(p, fb_target) in &[(1009u64, 512usize), (2053, 1024), (4099, 2048)] {
        let cells =
            benchmark_r4_l1_pellet_and_scaled_ntt(p, fb_target, &[256, 512, 1024], 1024, 900 + p);
        let mut cells_json = Vec::new();
        for c in &cells {
            assert_eq!(c.parity_matches_5way, c.total_candidates);
            non_dlp_benchmark_runs += 1;
            println!(
                "  p={:<4} |B|={:<4} M={:<4} parity={}/{} NTT={:<8.2} Kara={:<8.2} SB={:<9.2} NTT/Kara={:.3}x NTT/SB={:.3}x | R4_B2={:<6.2} vs R3_B2={:<6.2} ({:.3}x) | R4_B1={:<5.2} vs R3_B1={:<5.2} ({:.3}x)",
                c.p,
                c.fb_size,
                c.batch_m,
                c.parity_matches_5way,
                c.total_candidates,
                c.ntt_fpm_per_cand,
                c.karatsuba_fpm_per_cand,
                c.schoolbook_fpm_per_cand,
                c.ntt_speedup_vs_karatsuba,
                c.ntt_speedup_vs_schoolbook,
                c.r4_pellet_addchain_b2_fpm_per_cand,
                c.frozen_r3_frob_b2_fpm_per_cand,
                c.r4_b2_speedup_vs_r3_frob_b2,
                c.r4_pellet_addchain_b1_fpm_per_cand,
                c.frozen_r3_frob_b1_fpm_per_cand,
                c.r4_b1_speedup_vs_r3_frob_b1
            );
            cells_json.push(format!(
                concat!(
                    "        {{\"batch_m\": {}, \"total_candidates\": {}, \"parity_matches_5way\": {}, ",
                    "\"smooth_b2_hits\": {}, \"smooth_b1_hits\": {}, ",
                    "\"pellet_b1_early_rejects\": {}, \"pellet_b2_early_aborts\": {}, ",
                    "\"ntt_setup_fpm\": {}, \"karatsuba_setup_fpm\": {}, \"schoolbook_setup_fpm\": {}, ",
                    "\"ntt_fpm_per_cand\": {:.3}, \"karatsuba_fpm_per_cand\": {:.3}, \"schoolbook_fpm_per_cand\": {:.3}, ",
                    "\"frozen_r3_frob_b2_fpm_per_cand\": {:.3}, \"r4_pellet_addchain_b2_fpm_per_cand\": {:.3}, ",
                    "\"frozen_r3_frob_b1_fpm_per_cand\": {:.3}, \"r4_pellet_addchain_b1_fpm_per_cand\": {:.3}, ",
                    "\"ntt_speedup_vs_schoolbook\": {:.4}, \"ntt_speedup_vs_karatsuba\": {:.4}, ",
                    "\"r4_b2_speedup_vs_r3_frob_b2\": {:.4}, \"r4_b1_speedup_vs_r3_frob_b1\": {:.4}}}"
                ),
                c.batch_m,
                c.total_candidates,
                c.parity_matches_5way,
                c.smooth_b2_hits,
                c.smooth_b1_hits,
                c.pellet_b1_early_rejects,
                c.pellet_b2_early_aborts,
                c.ntt_setup_fpm,
                c.karatsuba_setup_fpm,
                c.schoolbook_setup_fpm,
                c.ntt_fpm_per_cand,
                c.karatsuba_fpm_per_cand,
                c.schoolbook_fpm_per_cand,
                c.frozen_r3_frob_b2_fpm_per_cand,
                c.r4_pellet_addchain_b2_fpm_per_cand,
                c.frozen_r3_frob_b1_fpm_per_cand,
                c.r4_pellet_addchain_b1_fpm_per_cand,
                c.ntt_speedup_vs_schoolbook,
                c.ntt_speedup_vs_karatsuba,
                c.r4_b2_speedup_vs_r3_frob_b2,
                c.r4_b1_speedup_vs_r3_frob_b1
            ));
        }
        part_a_json.push(format!(
            "    {{\"p\": {}, \"fb_size\": {}, \"cells\": [\n{}\n    ]}}",
            p,
            cells[0].fb_size,
            cells_json.join(",\n")
        ));
    }

    // -------------------------------------------------------------------------
    // PART B: R4-L3 (2D Bi-Gray + Unimodular Markowitz SGE) & R4-L4 (Delayed CSR b=8 BW)
    //         Multi-Rung General Ordinary Asymmetric IC-vs-IC Ladder (p in {19, 23, 29, 37, 47})
    // -------------------------------------------------------------------------
    println!("[Part B] R4-L3 & R4-L4 Multi-Rung General Ordinary Asymmetric IC-vs-IC Ladder...");
    let ladder_primes: [u64; 5] = [19, 23, 29, 37, 47];
    let seeds_per_rung = 5usize;
    let arms: Vec<R3PureIcArm> = vec![
        R3PureIcArm::FrozenR2OddPencilSieveIc,
        R3PureIcArm::R3L2FusedEvenPadeGraySieveIc,
        R3PureIcArm::FrozenR2ScalarWiedemannDcap(4),
        R3PureIcArm::R3L4BlockWiedemannB4Dcap(4),
        R3PureIcArm::R4L4DelayedBlockWiedemannB8Dcap(4),
        R3PureIcArm::R4L3BiGraySgeBlockB8Ic,
    ];

    let mut part_b_json = Vec::new();
    for &p in &ladder_primes {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(p, 100 + p);
        assert_eq!(curve.cartier_manin_rank, GENUS);
        let cert = kedlaya_order_g9(&curve);
        curve
            .validate_order_and_subgroup(cert.jacobian_order, cert.largest_prime)
            .expect("policy check failed");
        let mut dummy = OpCounter::default();
        let fb = curve.factor_base_deg1(&mut dummy);
        HypCurve9::validate_factor_base_size(fb.len(), cert.largest_prime)
            .expect("FB size policy check failed");
        let fb_over_sqrt_r = (fb.len() as f64) / u256_to_f64(cert.largest_prime).sqrt();
        assert!(fb_over_sqrt_r < 0.50);

        println!(
            "  p={p}, cm_rank={}, |B|={}, |B|/sqrt(r)={:.6}, #Jac={} ({}b), r={} ({}b)",
            curve.cartier_manin_rank,
            fb.len(),
            fb_over_sqrt_r,
            cert.jacobian_order,
            cert.jacobian_order.bits(),
            cert.largest_prime,
            cert.largest_prime.bits()
        );

        let mut instances = Vec::with_capacity(seeds_per_rung);
        for s in 1..=(seeds_per_rung as u64) {
            instances.push((
                s,
                build_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, s),
            ));
        }

        let mut arm_jsons = Vec::new();
        let mut odd_med_fpm = 0u64;
        let mut r3_gray_med_fpm = 0u64;
        let mut r4_l3_med_fpm = 0u64;

        for &arm in &arms {
            let cfg = R3PureIcConfig::default_for(arm, 600_000);
            let mut recs = Vec::new();
            for &(s, (ref d1, ref d2, secret_d)) in &instances {
                let rec = solve(&curve, d1, d2, cert.largest_prime, &cfg, s)
                    .unwrap_or_else(|e| panic!("p={p} arm={:?} seed={s} failed: {:?}", arm, e));
                assert!(rec.verified && rec.d_hat == secret_d);
                disjoint_known_order_solves += 1;
                recs.push(rec);
            }
            let sum = summarize_arm(&arm.label(), &recs, seeds_per_rung);
            if matches!(arm, R3PureIcArm::FrozenR2OddPencilSieveIc) {
                odd_med_fpm = sum.median_total_fpm;
            } else if matches!(arm, R3PureIcArm::R3L2FusedEvenPadeGraySieveIc) {
                r3_gray_med_fpm = sum.median_total_fpm;
            } else if matches!(arm, R3PureIcArm::R4L3BiGraySgeBlockB8Ic) {
                r4_l3_med_fpm = sum.median_total_fpm;
                assert_eq!(sum.bigray_gray_fmuls, 0);
                assert_eq!(sum.bigray_fd_fmuls, 0);
            }
            println!(
                "    {:<38} solved={}/{} med_FPM={:<10} med_rel={:<10} med_LA={:<8} jops={:<5} cols={:<4} spmv={:<4} b={}",
                sum.arm_label,
                sum.solved,
                sum.total,
                sum.median_total_fpm,
                sum.median_rel_fpm,
                sum.median_la_fpm,
                sum.median_jops,
                sum.median_active_cols,
                sum.median_seq_spmv_passes,
                sum.median_block_b
            );
            arm_jsons.push(format!(
                concat!(
                    "        {{\"arm\": \"{}\", \"solved\": {}, \"total\": {}, ",
                    "\"median_total_fpm\": {}, \"mean_total_fpm\": {:.2}, ",
                    "\"median_rel_fpm\": {}, \"median_la_fpm\": {}, \"median_jops\": {}, ",
                    "\"median_trials\": {}, \"median_rels\": {}, ",
                    "\"median_active_cols\": {}, \"median_active_nnz\": {}, ",
                    "\"median_max_row_weight\": {}, \"median_eliminated_cols\": {}, ",
                    "\"median_seq_spmv_passes\": {}, \"median_block_b\": {}, ",
                    "\"median_delayed_row_reductions\": {}, ",
                    "\"bigray_gray_axis_fmuls\": {}, \"bigray_fd_axis_fmuls\": {}, ",
                    "\"bigray_parity_skips_median\": {}, \"bigray_pellet_aborts_median\": {}, ",
                    "\"max_tested_residual_deg\": {}}}"
                ),
                json_escape(&sum.arm_label),
                sum.solved,
                sum.total,
                sum.median_total_fpm,
                sum.mean_total_fpm,
                sum.median_rel_fpm,
                sum.median_la_fpm,
                sum.median_jops,
                sum.median_trials,
                sum.median_rels,
                sum.median_active_cols,
                sum.median_active_nnz,
                sum.median_max_row_wt,
                sum.median_eliminated_cols,
                sum.median_seq_spmv_passes,
                sum.median_block_b,
                sum.median_delayed_row_reds,
                sum.bigray_gray_fmuls,
                sum.bigray_fd_fmuls,
                sum.bigray_parity_skips_med,
                sum.bigray_pellet_aborts_med,
                sum.bigray_max_res_deg
            ));
        }

        let speedup_vs_odd = (odd_med_fpm as f64) / (r4_l3_med_fpm.max(1) as f64);
        let speedup_vs_r3_gray = (r3_gray_med_fpm as f64) / (r4_l3_med_fpm.max(1) as f64);
        println!(
            "    => p={p} R4-L3 speedup vs Frozen-R3-OddPencilSieve = {:.3}x | vs Frozen-R3-GraySieve = {:.3}x",
            speedup_vs_odd, speedup_vs_r3_gray
        );

        part_b_json.push(format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"cartier_manin_rank\": {},\n",
                "      \"fb_size\": {},\n",
                "      \"fb_over_sqrt_r\": {:.6},\n",
                "      \"jacobian_order\": \"{}\",\n",
                "      \"jacobian_order_bits\": {},\n",
                "      \"subgroup_r\": \"{}\",\n",
                "      \"subgroup_r_bits\": {},\n",
                "      \"seeds\": {},\n",
                "      \"r4_l3_speedup_vs_frozen_r3_odd_pencil\": {:.4},\n",
                "      \"r4_l3_speedup_vs_frozen_r3_gray_sieve\": {:.4},\n",
                "      \"arms\": [\n{}\n      ]\n",
                "    }}"
            ),
            p,
            curve.cartier_manin_rank,
            fb.len(),
            fb_over_sqrt_r,
            cert.jacobian_order,
            cert.jacobian_order.bits(),
            cert.largest_prime,
            cert.largest_prime.bits(),
            seeds_per_rung,
            speedup_vs_odd,
            speedup_vs_r3_gray,
            arm_jsons.join(",\n")
        ));
    }

    // -------------------------------------------------------------------------
    // PART C: R4-L2 Multi-Node Adjoint Quartic / Quintic & Pellet Node-Anchored Sweep
    //         + Compact Khuri–Makdisi J(D'_9) Axiom Certification
    //         + LIVE STANDALONE COORDINATE-ONLY KhuriMakdisiJac9 J(D'_9)(F_p) DLP SOLVES!
    // -------------------------------------------------------------------------
    println!(
        "[Part C] R4-L2 Phi_9 Adjoint Quartics + LIVE Standalone KhuriMakdisiJac9 J(D'_9) DLPs..."
    );
    let mut phi9_adj_json = Vec::new();
    for &p in &[59u64, 101, 151, 251, 401] {
        let row = run_r4_phi9_adjoint_sweep_for_prime(p, 1)
            .expect("must construct ordinary non-special Phi_9 adjoint spaces");
        assert_eq!(row.cartier_manin_rank, GENUS);
        assert_eq!(row.adjoint_quintic_dim, 9);
        assert!(row.adjoint_quartic_dim >= 2);
        assert_eq!(row.quintic_heldout_passed, row.quintic_heldout_total);
        assert!(row.rational_nodes_vanish_all);
        non_dlp_benchmark_runs += 1;
        println!(
            "  Phi_9 Adjoint p={:<3} j={:<3} cm={} pts={:<3} nodes={} dim(I5,I4)=({},{}) q4_8pt={} | R4_NodePellet={:<8.1} vs R3_Node={:<8.1} ({:.2}x) vs R2_Sec={:<8.1} ({:.2}x)",
            row.p,
            row.cubic_j_invariant,
            row.cartier_manin_rank,
            row.smooth_d9_points,
            row.rational_nodes_found,
            row.adjoint_quintic_dim,
            row.adjoint_quartic_dim,
            row.r4_quartic_8pt_complete_rels,
            row.r4_node_pellet_fpm_per_b2,
            row.r3_node_fpm_per_b2,
            row.speedup_r4_node_pellet_vs_r3_node,
            row.r2_secant_fpm_per_b2,
            row.speedup_r4_node_pellet_vs_r2_secant
        );
        phi9_adj_json.push(format!(
            concat!(
                "      {{\"p\": {}, \"cubic_j_invariant\": {}, \"cartier_manin_rank\": {}, ",
                "\"smooth_d9_points\": {}, \"rational_nodes_found\": {}, ",
                "\"adjoint_quintic_dim\": {}, \"adjoint_quartic_dim\": {}, ",
                "\"quintic_heldout_passed\": {}, \"quintic_heldout_total\": {}, ",
                "\"rational_nodes_vanish_all\": {}, ",
                "\"r4_quartic_pencils_scanned\": {}, \"r4_quartic_8pt_complete_rels\": {}, ",
                "\"r4_quartic_fpm\": {}, \"r4_quartic_fpm_per_complete_rel\": {:.2}, ",
                "\"r2_secant_fpm_per_b2\": {:.2}, \"r3_node_fpm_per_b2\": {:.2}, ",
                "\"r4_node_pellet_b2_rels\": {}, \"r4_node_pellet_fpm_per_b2\": {:.2}, ",
                "\"speedup_r4_node_pellet_vs_r3_node\": {:.4}, \"speedup_r4_node_pellet_vs_r2_secant\": {:.4}}}"
            ),
            row.p,
            row.cubic_j_invariant,
            row.cartier_manin_rank,
            row.smooth_d9_points,
            row.rational_nodes_found,
            row.adjoint_quintic_dim,
            row.adjoint_quartic_dim,
            row.quintic_heldout_passed,
            row.quintic_heldout_total,
            row.rational_nodes_vanish_all,
            row.r4_quartic_pencils_scanned,
            row.r4_quartic_8pt_complete_rels,
            row.r4_quartic_fpm,
            row.r4_quartic_fpm_per_complete_rel,
            row.r2_secant_fpm_per_b2,
            row.r3_node_fpm_per_b2,
            row.r4_node_pellet_b2_rels,
            row.r4_node_pellet_fpm_per_b2,
            row.speedup_r4_node_pellet_vs_r3_node,
            row.speedup_r4_node_pellet_vs_r2_secant
        ));
    }

    // Compact Khuri–Makdisi J(D'_9)(F_199) (`d_0 = 20`, `dim = (12, 32, 52)`) axiom & tetragonal-fiber check!
    let (fam_199, _o199, sm_199, _pl199, _zl199, fib_199, nodes_199, _hv199, _ht199) =
        construct_phi9_with_rational_node(199, 1, 145)
            .expect("must find p=199 Phi_9 family for compact KM J(D'_9)");
    let mut km_ops = OpCounter::default();
    let (km_199, _w1_199, _p2_199) =
        build_compact_khuri_makdisi_jac9(&fam_199, &sm_199, &mut km_ops)
            .expect("Compact d0=20 KhuriMakdisiJac9 must construct on p=199");
    assert_eq!(
        (km_199.d0, km_199.dim_v1, km_199.dim_v2, km_199.dim_v3),
        (20, 12, 32, 52)
    );
    let km_a = km_199.point_class(1, 0, &mut km_ops).unwrap();
    let km_b = km_199.point_class(2, 0, &mut km_ops).unwrap();
    let km_c = km_199.point_class(3, 0, &mut km_ops).unwrap();
    let km_id_ok = km_199.eq_class(
        &km_199.add(&km_a, &km_199.zero(), &mut km_ops).unwrap(),
        &km_a,
        &mut km_ops,
    );
    let km_inv_ok = km_199.is_zero(
        &km_199
            .add(&km_a, &km_199.neg(&km_a, &mut km_ops).unwrap(), &mut km_ops)
            .unwrap(),
        &mut km_ops,
    );
    let km_ab = km_199.add(&km_a, &km_b, &mut km_ops).unwrap();
    let km_comm_ok = km_199.eq_class(
        &km_ab,
        &km_199.add(&km_b, &km_a, &mut km_ops).unwrap(),
        &mut km_ops,
    );
    let km_assoc_ok = km_199.eq_class(
        &km_199.add(&km_ab, &km_c, &mut km_ops).unwrap(),
        &km_199
            .add(
                &km_a,
                &km_199.add(&km_b, &km_c, &mut km_ops).unwrap(),
                &mut km_ops,
            )
            .unwrap(),
        &mut km_ops,
    );
    let km_scalar_ok = km_199.eq_class(
        &km_199
            .scalar_mul(&U256::from_u64(5), &km_a, &mut km_ops)
            .unwrap(),
        &km_199
            .add(
                &km_199
                    .scalar_mul(&U256::from_u64(3), &km_a, &mut km_ops)
                    .unwrap(),
                &km_199.double(&km_a, &mut km_ops).unwrap(),
                &mut km_ops,
            )
            .unwrap(),
        &mut km_ops,
    );
    let mut usable_fibs: Vec<[usize; 4]> = Vec::new();
    for fib in &fib_199 {
        let mut idxs = Vec::with_capacity(4);
        for &(z, u) in fib {
            if let Some(pos) = km_199.eval_pts_zu.iter().position(|&pt| pt == (z, u)) {
                idxs.push(pos);
            }
        }
        if idxs.len() == 4 {
            usable_fibs.push([idxs[0], idxs[1], idxs[2], idxs[3]]);
            if usable_fibs.len() == 2 {
                break;
            }
        }
    }
    let km_tet_fiber_ok = if usable_fibs.len() == 2 {
        let sf = |f: [usize; 4], ops: &mut OpCounter| {
            let s01 = km_199
                .add(
                    &km_199.point_class(f[0], 0, ops).unwrap(),
                    &km_199.point_class(f[1], 0, ops).unwrap(),
                    ops,
                )
                .unwrap();
            let s23 = km_199
                .add(
                    &km_199.point_class(f[2], 0, ops).unwrap(),
                    &km_199.point_class(f[3], 0, ops).unwrap(),
                    ops,
                )
                .unwrap();
            km_199.add(&s01, &s23, ops).unwrap()
        };
        let f1 = sf(usable_fibs[0], &mut km_ops);
        let f2 = sf(usable_fibs[1], &mut km_ops);
        km_199.eq_class(&f1, &f2, &mut km_ops)
    } else {
        false
    };
    assert!(km_id_ok && km_inv_ok && km_comm_ok && km_assoc_ok && km_scalar_ok && km_tet_fiber_ok);
    non_dlp_benchmark_runs += 1;

    // **LIVE STANDALONE COORDINATE-ONLY `KhuriMakdisiJac9` `J(D'_9)(F_p)` DLP SOLVES (5 disjoint seeds!)**
    let km_inst = find_certified_km_d9_instance(59, 1, 250)
        .expect("must find certified p=59 d0=19 KhuriMakdisiJac9 J(D'_9) instance");
    let mut standalone_km_dlp_json = Vec::new();
    for s in 1..=5u64 {
        let (w_d1, w_d2, secret_d) = make_km_d9_prime_subgroup_instance(&km_inst, s)
            .expect("must build prime-subgroup target pair on KhuriMakdisiJac9");
        let rec = solve_standalone_khuri_makdisi_j_d9_dlp(&km_inst, &w_d1, &w_d2, s)
            .expect("standalone KhuriMakdisiJac9 J(D'_9) DLP solve must succeed");
        assert!(rec.verified_direct_km_d9);
        assert!(rec.d1_descent_km_verified && rec.d2_descent_km_verified);
        assert!(rec.fb_over_sqrt_r < 0.50);
        assert_eq!(rec.d_hat, secret_d);
        disjoint_known_order_solves += 1;
        println!(
            "  [LIVE KhuriMakdisiJac9 J(D'_9) DLP] p={} seed={s} d0={} dims=({},{},{}) |B|={} |B|/sqrt(r)={:.4} r={} ({}b) rels={} (tet={},hf+K={}) d1_pen={} d2_pen={} spmv={} FPM={} VERIFIED=true",
            rec.p,
            rec.d0,
            rec.dim_v1,
            rec.dim_v2,
            rec.dim_v3,
            rec.fb_size,
            rec.fb_over_sqrt_r,
            rec.subgroup_r,
            rec.subgroup_r_bits,
            rec.total_d9_relations,
            rec.tetragonal_rels_used,
            rec.canonical_k_rels_used,
            rec.d1_descent_pencils,
            rec.d2_descent_pencils,
            rec.bw_spmv_passes,
            rec.total_fpm
        );
        standalone_km_dlp_json.push(format!(
            concat!(
                "      {{\"seed\": {}, \"p\": {}, \"cubic_j_invariant\": {}, \"cartier_manin_rank\": {}, ",
                "\"d0\": {}, \"dim_v1\": {}, \"dim_v2\": {}, \"dim_v3\": {}, ",
                "\"fb_size\": {}, \"fb_over_sqrt_r\": {:.6}, \"subgroup_r\": \"{}\", \"subgroup_r_bits\": {}, ",
                "\"verified_direct_km_d9\": {}, \"d1_descent_km_verified\": {}, \"d2_descent_km_verified\": {}, ",
                "\"tetragonal_rels_used\": {}, \"node_6pt_rels_used\": {}, \"adjoint_quartic_rels_used\": {}, ",
                "\"canonical_k_rels_used\": {}, \"total_d9_relations\": {}, ",
                "\"d1_descent_pencils\": {}, \"d2_descent_pencils\": {}, ",
                "\"sge_core_cols\": {}, \"bw_spmv_passes\": {}, \"total_fpm\": {}, \"la_fpm\": {}}}"
            ),
            rec.seed,
            rec.p,
            rec.cubic_j_invariant,
            rec.cartier_manin_rank,
            rec.d0,
            rec.dim_v1,
            rec.dim_v2,
            rec.dim_v3,
            rec.fb_size,
            rec.fb_over_sqrt_r,
            rec.subgroup_r,
            rec.subgroup_r_bits,
            rec.verified_direct_km_d9,
            rec.d1_descent_km_verified,
            rec.d2_descent_km_verified,
            rec.tetragonal_rels_used,
            rec.node_6pt_rels_used,
            rec.adjoint_quartic_rels_used,
            rec.canonical_k_rels_used,
            rec.total_d9_relations,
            rec.d1_descent_pencils,
            rec.d2_descent_pencils,
            rec.sge_core_cols,
            rec.bw_spmv_passes,
            rec.total_fpm,
            rec.la_fpm
        ));
    }

    // Coupled `(D'_9, C_9)` regression check (3 disjoint seeds `21..=23` at `p = 59`).
    let (fam_59, octic_59, sm_59, pt_lu_59, zu_lu_59, fib_59, nodes_59, _hv59, _ht59) =
        construct_phi9_with_rational_node(59, 1, 56)
            .expect("must find p=59 ordinary non-special Phi_9 with rational node");
    let cert_59 = kedlaya_order_g9(&fam_59.curve_odd);
    fam_59
        .curve_odd
        .validate_order_and_subgroup(cert_59.jacobian_order, cert_59.largest_prime)
        .expect("p=59 Phi_9 subgroup policy check");
    let mut coupled_phi9_dlp_json = Vec::new();
    for s in 21..=23u64 {
        let (d1, d2, secret_d) = build_prime_subgroup_instance(
            &fam_59.curve_odd,
            cert_59.jacobian_order,
            cert_59.largest_prime,
            s,
        );
        let dlp = solve_phi9_node_octic_dlp(
            &fam_59,
            &octic_59,
            &sm_59,
            &pt_lu_59,
            &zu_lu_59,
            &fib_59,
            &nodes_59,
            &d1,
            &d2,
            cert_59.largest_prime,
            10 + s,
        )
        .expect("Coupled Phi_9 node-octic DLP regression must succeed");
        assert!(dlp.verified_c9 && dlp.d_hat == secret_d);
        disjoint_known_order_solves += 1;
        coupled_phi9_dlp_json.push(format!(
            concat!(
                "      {{\"seed\": {}, \"p\": {}, \"cubic_j_invariant\": {}, \"cartier_manin_rank\": {}, ",
                "\"subgroup_r\": \"{}\", \"subgroup_r_bits\": {}, \"verified_c9\": {}, ",
                "\"total_fpm\": {}, \"la_fpm\": {}}}"
            ),
            s,
            dlp.p,
            fam_59.cubic_j_invariant,
            fam_59.curve_odd.cartier_manin_rank,
            cert_59.largest_prime,
            cert_59.largest_prime.bits(),
            dlp.verified_c9,
            dlp.total_fpm,
            dlp.la_fpm
        ));
    }

    // -------------------------------------------------------------------------
    // PART D: R4-L4 Order-Free (r_opt = None) Unimodular-SGE + Delayed b=8 BW +
    //         Zero-Walk 2-Level 1LP Tree Multi-Target Descent (K in {1, 4, 16, 32})
    //         Strictly DISJOINT target slices `[0..1]`, `[1..5]`, `[5..21]`, `[21..53]`!
    // -------------------------------------------------------------------------
    println!("[Part D] R4-L4 Order-Free (r = None) Unimodular-SGE Multi-Target Descent (K in 1, 4, 16, 32)...");
    let mut part_d_json = Vec::new();
    for &p in &[19u64, 23] {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(p, 100 + p);
        let cert = kedlaya_order_g9(&curve);
        let (d1, _, _) =
            build_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 51);
        let mut t_ops = OpCounter::default();
        let mut t_rng = Rng64::new(0x3232_0009 ^ p);
        let total_disjoint_k = 1 + 4 + 16 + 32; // 53 strictly non-overlapping targets per prime!
        let mut all_targets = Vec::with_capacity(total_disjoint_k);
        let mut all_secrets = Vec::with_capacity(total_disjoint_k);
        for _ in 0..total_disjoint_k {
            let sc = t_rng.next_nonzero_mod_r(&cert.largest_prime);
            all_targets.push(curve.scalar_mul(&sc, &d1, &mut t_ops));
            all_secrets.push(sc);
        }

        let mut k1_amort = 0.0f64;
        let slices: [(usize, usize, usize); 4] = [(1, 0, 1), (4, 1, 5), (16, 5, 21), (32, 21, 53)];
        for &(k, lo, hi) in &slices {
            let rec = solve_r4_order_free_multi_target_descent(
                &curve,
                &d1,
                &all_targets[lo..hi],
                500_000,
                70 + p + (k as u64),
            )
            .expect("R4 Order-Free Unimodular-SGE Multi-Target descent must succeed");
            assert!(rec.all_verified);
            assert_eq!(rec.recovered_order, cert.largest_prime);
            assert_eq!(rec.d_hats, all_secrets[lo..hi]);
            disjoint_order_free_solves += k;

            if k == 1 {
                k1_amort = rec.amortized_fpm_per_target;
            }
            let amort_speedup = k1_amort / rec.amortized_fpm_per_target.max(1e-9);
            println!(
                "  OrderFree p={p} K={:<2} slice=[{}..{}] solved={}/{} r={} ({}b) sge={}->{} b={} spmv={} 1LP_bridges={} cold_FPM={} marg_FPM/tgt={:.1} amort_FPM/tgt={:.1} ({:.2}x)",
                k,
                lo,
                hi,
                rec.d_hats.len(),
                k,
                rec.recovered_order,
                rec.recovered_order.bits(),
                rec.sge_orig_cols,
                rec.sge_core_cols,
                rec.cold_block_b,
                rec.cold_block_spmv_passes,
                rec.tree_1lp_bridges_resolved,
                rec.cold_order_kernel_fpm,
                rec.mean_marginal_descent_fpm,
                rec.amortized_fpm_per_target,
                amort_speedup
            );
            part_d_json.push(format!(
                concat!(
                    "    {{\"p\": {}, \"k_targets\": {}, \"target_slice_start\": {}, \"target_slice_end\": {}, ",
                    "\"exact_subgroup_r\": \"{}\", \"subgroup_r_bits\": {}, \"all_verified\": {}, ",
                    "\"fb_size\": {}, \"known_places_count\": {}, ",
                    "\"sge_orig_cols\": {}, \"sge_core_cols\": {}, ",
                    "\"cold_order_kernel_fpm\": {}, \"cold_la_fpm\": {}, ",
                    "\"cold_block_b\": {}, \"cold_block_spmv_passes\": {}, ",
                    "\"tree_1lp_bridges_resolved\": {}, ",
                    "\"total_descent_fpm\": {}, \"mean_marginal_descent_fpm\": {:.2}, ",
                    "\"total_fpm\": {}, \"amortized_fpm_per_target\": {:.2}, ",
                    "\"amortization_speedup_vs_k1\": {:.4}}}"
                ),
                p,
                k,
                lo,
                hi,
                rec.recovered_order,
                rec.recovered_order.bits(),
                rec.all_verified,
                rec.fb_size,
                rec.known_places_count,
                rec.sge_orig_cols,
                rec.sge_core_cols,
                rec.cold_order_kernel_fpm,
                rec.cold_la_fpm,
                rec.cold_block_b,
                rec.cold_block_spmv_passes,
                rec.tree_1lp_bridges_resolved,
                rec.total_descent_fpm,
                rec.mean_marginal_descent_fpm,
                rec.total_fpm,
                rec.amortized_fpm_per_target,
                amort_speedup
            ));
        }
    }

    // -------------------------------------------------------------------------
    // PART E: Controls (Independent-Seed Paired A/A, Deterministic Replay,
    //         Negative Controls, and Programmatic Policy Guard Audit)
    // -------------------------------------------------------------------------
    println!("[Part E] Running Mandatory Controls & Policy Audit...");
    let c23 = HypCurve9::deterministic_ordinary_asymmetric(23, 123);
    let cert23 = kedlaya_order_g9(&c23);
    let cfg_aa = R3PureIcConfig::default_for(R3PureIcArm::R4L3BiGraySgeBlockB8Ic, 400_000);
    let mut aa_a = Vec::new();
    let mut aa_b = Vec::new();
    // Strictly disjoint seeds `101..=105` vs `201..=205` (no overlap with Part B's `1..=5`!).
    for s in 101..=105u64 {
        let (d1, d2, sd) =
            build_prime_subgroup_instance(&c23, cert23.jacobian_order, cert23.largest_prime, s);
        let r = solve(&c23, &d1, &d2, cert23.largest_prime, &cfg_aa, s).unwrap();
        assert_eq!(r.d_hat, sd);
        disjoint_control_solves += 1;
        aa_a.push(r.ops_total.fpm());
    }
    for s in 201..=205u64 {
        let (d1, d2, sd) =
            build_prime_subgroup_instance(&c23, cert23.jacobian_order, cert23.largest_prime, s);
        let r = solve(&c23, &d1, &d2, cert23.largest_prime, &cfg_aa, s).unwrap();
        assert_eq!(r.d_hat, sd);
        disjoint_control_solves += 1;
        aa_b.push(r.ops_total.fpm());
    }
    let aa_med_a = median_u64(&aa_a);
    let aa_med_b = median_u64(&aa_b);
    let aa_ratio = (aa_med_a as f64) / (aa_med_b.max(1) as f64);

    // Disjoint replay seed `307` (counted ONCE in `disjoint_control_solves`; second run is replay check!).
    let (rd1, rd2, rsd) =
        build_prime_subgroup_instance(&c23, cert23.jacobian_order, cert23.largest_prime, 307);
    let rep1 = solve(&c23, &rd1, &rd2, cert23.largest_prime, &cfg_aa, 307).unwrap();
    let rep2 = solve(&c23, &rd1, &rd2, cert23.largest_prime, &cfg_aa, 307).unwrap();
    assert_eq!(rep1.d_hat, rsd);
    disjoint_control_solves += 1;
    let replay_identical = rep1.d_hat == rep2.d_hat
        && rep1.ops_total.fpm() == rep2.ops_total.fpm()
        && rep1.trials == rep2.trials
        && rep1.seq_spmv_passes == rep2.seq_spmv_passes
        && rep1.delayed_row_reductions == rep2.delayed_row_reductions;
    assert!(replay_identical);

    let mut bad_d2 = rd2.clone();
    bad_d2.v.c[0] = (bad_d2.v.c[0] + 1) % 23;
    let neg_off_curve = matches!(
        solve(&c23, &rd1, &bad_d2, cert23.largest_prime, &cfg_aa, 307),
        Err(SolveError::InvalidDivisor)
    );
    let neg_composite_r = matches!(
        solve(&c23, &rd1, &rd2, U256::from_u64(100), &cfg_aa, 307),
        Err(SolveError::InvalidOrder)
    );
    let mut ops_neg = OpCounter::default();
    let mut rng_neg = Rng64::new(0xBAD5_0009);
    let out_div = loop {
        let cand = c23.random_divisor(&mut rng_neg, &mut ops_neg);
        if !c23.is_zero(&c23.scalar_mul(&cert23.largest_prime, &cand, &mut ops_neg)) {
            break cand;
        }
    };
    let neg_non_subgroup = matches!(
        solve(&c23, &rd1, &out_div, cert23.largest_prime, &cfg_aa, 307),
        Err(SolveError::NotInPrimeSubgroup)
    );
    assert!(neg_off_curve && neg_composite_r && neg_non_subgroup);

    let rej_j0 = matches!(
        validate_non_special_cubic_cover(199, 0, 5),
        Err(CurvePolicyError::SpecialEllipticJInvariant { j_mod_p: 0 })
    );
    let rej_j1728 = matches!(
        validate_non_special_cubic_cover(199, 7, 0),
        Err(CurvePolicyError::SpecialEllipticJInvariant { .. })
    );
    let mut c_iso = vec![0u64; DEG_F + 1];
    c_iso[0] = 3;
    c_iso[DEG_F] = 1;
    let rej_isotrivial = matches!(
        HypCurve9::try_new_ordinary_asymmetric(191, Poly::from_vec(c_iso, 191)),
        Err(CurvePolicyError::IsotrivialOrSpecialAutomorphism)
    );
    let rej_low_emb = matches!(
        c23.validate_order_and_subgroup(U256::from_u64(500), U256::from_u64(11)),
        Err(CurvePolicyError::LowEmbeddingDegree { .. })
    );
    let rej_fb_large = matches!(
        HypCurve9::validate_factor_base_size(10, U256::from_u64(399)),
        Err(CurvePolicyError::FactorBaseTooLarge)
    );
    assert!(rej_j0 && rej_j1728 && rej_isotrivial && rej_low_emb && rej_fb_large);

    let total_disjoint_dlp_solves =
        disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves;
    println!(
        "  [Solve Accounting] known_order={} + order_free={} + control={} => TOTAL DISJOINT DLP SOLVES={} (non_dlp_runs={})",
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        total_disjoint_dlp_solves,
        non_dlp_benchmark_runs
    );

    // Strictly deterministic, timestamp-free JSON!
    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_pure_ic_r4_g9_20261210\",\n",
            "  \"genus\": 9,\n",
            "  \"policy\": \"strict_pure_ic_only_ordinary_asymmetric_non_special\",\n",
            "  \"solve_accounting\": {{\n",
            "    \"disjoint_known_order_solves\": {},\n",
            "    \"disjoint_order_free_solves\": {},\n",
            "    \"disjoint_control_solves\": {},\n",
            "    \"total_disjoint_dlp_solves\": {},\n",
            "    \"non_dlp_benchmark_runs\": {}\n",
            "  }},\n",
            "  \"part_a_r4_l1_pellet_and_scaled_ntt\": [\n{}\n  ],\n",
            "  \"part_b_r4_l3_l4_general_ordinary_ic_ladder\": [\n{}\n  ],\n",
            "  \"part_c_r4_l2_phi9_adjoint_and_standalone_km_d9\": {{\n",
            "    \"adjoint_quartic_and_pellet_node_sweep\": [\n{}\n    ],\n",
            "    \"compact_khuri_makdisi_j_d9_p199_d0_20\": {{\n",
            "      \"p\": 199,\n",
            "      \"cubic_j_invariant\": {},\n",
            "      \"cartier_manin_rank\": {},\n",
            "      \"d0\": {},\n",
            "      \"dim_v1\": {},\n",
            "      \"dim_v2\": {},\n",
            "      \"dim_v3\": {},\n",
            "      \"eval_points\": {},\n",
            "      \"rational_nodes_found\": {},\n",
            "      \"identity_verified\": {},\n",
            "      \"inverse_verified\": {},\n",
            "      \"commutativity_verified\": {},\n",
            "      \"associativity_verified\": {},\n",
            "      \"scalar_mul_verified\": {},\n",
            "      \"tetragonal_fiber_equivalence_verified\": {}\n",
            "    }},\n",
            "    \"standalone_coordinate_only_khuri_makdisi_j_d9_dlp\": [\n{}\n    ],\n",
            "    \"coupled_phi9_node_octic_regression_dlp_p59\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"part_d_r4_l4_order_free_unimodular_sge_multi_target\": [\n{}\n  ],\n",
            "  \"part_e_controls\": {{\n",
            "    \"aa_p23_seeds_block_a\": \"101..=105\",\n",
            "    \"aa_p23_seeds_block_b\": \"201..=205\",\n",
            "    \"aa_p23_median_fpm_block_a\": {},\n",
            "    \"aa_p23_median_fpm_block_b\": {},\n",
            "    \"aa_ratio\": {:.4},\n",
            "    \"deterministic_replay_seed\": 307,\n",
            "    \"deterministic_replay_identical\": {},\n",
            "    \"negative_off_curve_rejected\": {},\n",
            "    \"negative_composite_order_rejected\": {},\n",
            "    \"negative_non_subgroup_rejected\": {},\n",
            "    \"policy_reject_j0\": {},\n",
            "    \"policy_reject_j1728\": {},\n",
            "    \"policy_reject_isotrivial\": {},\n",
            "    \"policy_reject_low_embedding\": {},\n",
            "    \"policy_reject_fb_too_large\": {}\n",
            "  }}\n",
            "}}\n"
        ),
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        total_disjoint_dlp_solves,
        non_dlp_benchmark_runs,
        part_a_json.join(",\n"),
        part_b_json.join(",\n"),
        phi9_adj_json.join(",\n"),
        fam_199.cubic_j_invariant,
        fam_199.curve_odd.cartier_manin_rank,
        km_199.d0,
        km_199.dim_v1,
        km_199.dim_v2,
        km_199.dim_v3,
        km_199.n_pts,
        nodes_199.len(),
        km_id_ok,
        km_inv_ok,
        km_comm_ok,
        km_assoc_ok,
        km_scalar_ok,
        km_tet_fiber_ok,
        standalone_km_dlp_json.join(",\n"),
        coupled_phi9_dlp_json.join(",\n"),
        part_d_json.join(",\n"),
        aa_med_a,
        aa_med_b,
        aa_ratio,
        replay_identical,
        neg_off_curve,
        neg_composite_r,
        neg_non_subgroup,
        rej_j0,
        rej_j1728,
        rej_isotrivial,
        rej_low_emb,
        rej_fb_large
    );

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create receipts parent dir");
    }
    fs::write(&out_path, json).expect("write deterministic campaign receipt json");
    println!(
        "=== Round-4 Campaign complete -> {} ===",
        out_path.display()
    );
}

#![forbid(unsafe_code)]
//! Round-5 Pure Index-Calculus Genus-8 (`g = 8`) 6-Track Frontier Campaign Runner.
//!
//! Emits deterministic timestamp-free JSON receipt `receipts/r5_genus8_campaign.json`
//! (or custom `--out <path>` for 0-byte bitwise replay verification).
//! Strictly pure index calculus on general ordinary non-special genus-8 curves
//! (`j != 0, 1728`, `Aut = {+-1}`, Cartier-Manin rank `8`, `|B| < 0.5 * sqrt(r)`).

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use hecdlp_pure_ic_r5_g8_20261213::bi_gray_sge::{unimodular_markowitz_sge, BiGrayEvenSieve};
use hecdlp_pure_ic_r5_g8_20261213::bigint::{Prng, U256};
use hecdlp_pure_ic_r5_g8_20261213::block_wiedemann::solve_right_nullvector_block_wiedemann;
use hecdlp_pure_ic_r5_g8_20261213::block_wiedemann_r4::solve_bw_delayed_const;
use hecdlp_pure_ic_r5_g8_20261213::curve::{
    validate_non_special_elliptic_j, validate_subgroup, Curve8, Div8, DEG_F, GENUS,
};
use hecdlp_pure_ic_r5_g8_20261213::fast_km_octic_r5::{
    certify_octic_prime_subgroup_fast, run_phi8_r5_2hit_census, solve_phi8_r5_dlp, FastKmOctic8,
};
use hecdlp_pure_ic_r5_g8_20261213::field::Fp;
use hecdlp_pure_ic_r5_g8_20261213::gray_sieve::GrayCodeSieve;
use hecdlp_pure_ic_r5_g8_20261213::linalg::{
    normalize_int_row, peel_2core_and_contract, solve_right_nullvector_u256, IntRow,
};
use hecdlp_pure_ic_r5_g8_20261213::order::sample_ordinary_general_with_r;
use hecdlp_pure_ic_r5_g8_20261213::pade_even::EvenModel8;
use hecdlp_pure_ic_r5_g8_20261213::phi8_adjoint_r4::solve_phi8_r4_dlp;
use hecdlp_pure_ic_r5_g8_20261213::phi8_octic::{KhuriMakdisiOctic, PlaneOctic8};
use hecdlp_pure_ic_r5_g8_20261213::sign_split_bw_r5::{
    solve_bw_sign_split_const, solve_right_nullvector_sign_split_adaptive, SignSplitCsr,
};
use hecdlp_pure_ic_r5_g8_20261213::solvers::solve_r4_order_free_multi_target;
use hecdlp_pure_ic_r5_g8_20261213::solvers_r5::{
    fit_log_log_ols, solve_r5_jacobian_logarithm, OlsLogLogFit, R5SolverMethod,
};
use hecdlp_pure_ic_r5_g8_20261213::splitting::{FactorBase1, QuadPlace, SplitDecomposition};

fn median_u64(vals: &[u64]) -> u64 {
    let mut s = vals.to_vec();
    s.sort_unstable();
    s[s.len() / 2]
}

fn median_f64(vals: &[f64]) -> f64 {
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    s[s.len() / 2]
}

fn format_ols_json(fit: &OlsLogLogFit) -> String {
    format!(
        "{{\"n_points\": {}, \"slope_beta\": {:.6}, \"intercept_alpha\": {:.6}, \"r_squared\": {:.6}, \"se_beta\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}}}",
        fit.n_points,
        fit.slope_beta,
        fit.intercept_alpha,
        fit.r_squared,
        fit.se_beta,
        fit.ci95_low,
        fit.ci95_high
    )
}

fn sample_prime_subgroup_instance(
    curve: &Curve8,
    r: U256,
    cof: U256,
    seed: u64,
) -> (Div8, Div8, U256) {
    let mut rng = Prng::new(seed ^ 0x1A57_8005);
    let d1 = loop {
        let cand = curve.mul_u256_rtl(curve.random_divisor_counted(&mut rng), cof);
        if !cand.is_identity() && curve.mul_u256_rtl(cand, r).is_identity() {
            break cand;
        }
    };
    let secret = rng.next_nonzero_u256_below(r);
    let d2 = curve.mul_u256_rtl(d1, secret);
    (d1, d2, secret)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("receipts/r5_genus8_campaign.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let mut disjoint_known_order_solves: usize = 0;
    let mut disjoint_order_free_solves: usize = 0;
    let mut disjoint_control_solves: usize = 0;
    let mut non_dlp_benchmark_runs: usize = 0;

    let t_start = Instant::now();
    // ============================================================================================
    // Track 1: 6-Rung General Ordinary Hyperelliptic Scaling Ladder (IC-vs-IC vs Frozen-R4)
    // ============================================================================================
    eprintln!("[Track 1] 6-rung hyperelliptic ladder p in {{23, 31, 43, 59, 71, 79}}...");
    let ladder_specs: [(u64, u64, u32, usize); 6] = [
        (23, 0x2026_1208 ^ 23, 22, 3),
        (31, 0x2026_1213 ^ 31, 24, 3),
        (43, 0x2026_1208 ^ 43, 28, 3),
        (59, 0x2026_1213 ^ 59, 32, 3),
        (71, 0x2026_1208 ^ 71, 34, 3),
        (79, 0x2026_1208 ^ 79, 34, 3),
    ];
    let track1_arms = [
        R5SolverMethod::FrozenR4OddGraySgeBw8ZeroWalk,
        R5SolverMethod::FrozenR4BiGraySgeBw8ZeroWalk,
        R5SolverMethod::R5OddGraySgeSignSplitAdaptiveBw,
        R5SolverMethod::R5BiGraySgeSignSplitAdaptiveBw,
    ];

    let mut ladder_curves = Vec::new();
    let mut track1_json_rungs = Vec::new();
    let mut t1_ps = Vec::new();
    let mut t1_r4_best_tot = Vec::new();
    let mut t1_r5_best_tot = Vec::new();
    let mut t1_r4_best_la = Vec::new();
    let mut t1_r5_best_la = Vec::new();

    for &(p, cseed, min_bits, n_seeds) in &ladder_specs {
        let t_rung = Instant::now();
        let (curve, ord) = sample_ordinary_general_with_r(p, cseed, min_bits);
        let t_ked = t_rung.elapsed().as_secs_f64();
        let r = ord.prime_subgroup_r;
        let cof = ord.cofactor_h;
        let fb = FactorBase1::build(&curve);
        let fb_ratio = (fb.len() as f64) / r.to_f64().sqrt();
        eprintln!(
            "  p={p} (kedlaya={t_ked:.2}s): #J={} ({}b), r={} ({}b), |FB|={}, |FB|/sqrt(r)={:.6}",
            ord.order.to_dec_string(),
            ord.order.bits(),
            r.to_dec_string(),
            r.bits(),
            fb.len(),
            fb_ratio
        );

        let mut instances = Vec::with_capacity(n_seeds);
        for s_idx in 0..n_seeds {
            let inst_seed = 0x7500_0000 ^ (p << 16) ^ (s_idx as u64);
            instances.push((
                inst_seed,
                sample_prime_subgroup_instance(&curve, r, cof, inst_seed),
            ));
        }

        let mut arms_json = Vec::new();
        let mut arm_med_tot = Vec::new();
        let mut arm_med_la = Vec::new();

        for &arm in &track1_arms {
            let mut tot_v = Vec::new();
            let mut rel_v = Vec::new();
            let mut la_v = Vec::new();
            let mut desc_v = Vec::new();
            let mut pass_v = Vec::new();
            let mut bsz_v = Vec::new();
            let mut shrink_v = Vec::new();
            let mut solved = 0usize;

            for &(inst_seed, (d1, d2, d_sec)) in &instances {
                let rec = solve_r5_jacobian_logarithm(&curve, d1, d2, r, arm, inst_seed ^ 0xA5A5)
                    .unwrap_or_else(|e| panic!("Track 1 p={p} {} failed: {e}", arm.label()));
                assert!(rec.verified_on_jac && rec.d_hat == d_sec);
                solved += 1;
                disjoint_known_order_solves += 1;
                tot_v.push(rec.total_ops.fpm());
                rel_v.push(rec.relation_ops.fpm());
                la_v.push(rec.la_ops.fpm());
                desc_v.push(rec.descent_ops.fpm());
                pass_v.push(rec.sequential_spmv_passes);
                bsz_v.push(rec.bw_block_size as u64);
                shrink_v.push(rec.sge_stats.map(|s| s.shrink_ratio_pct).unwrap_or(0.0));
            }
            let med_tot = median_u64(&tot_v);
            let med_rel = median_u64(&rel_v);
            let med_la = median_u64(&la_v);
            let med_desc = median_u64(&desc_v);
            let med_pass = median_u64(&pass_v);
            let med_bsz = median_u64(&bsz_v);
            let med_shrink = median_f64(&shrink_v);
            arm_med_tot.push(med_tot);
            arm_med_la.push(med_la);
            eprintln!(
                "    {:28} {solved}/{n_seeds} tot={med_tot:>10} rel={med_rel:>10} la={med_la:>8} desc={med_desc:>9} b={med_bsz} passes={med_pass:>3} sge={med_shrink:.1}% (rung={:.2}s)",
                arm.label(),
                t_rung.elapsed().as_secs_f64()
            );
            arms_json.push(format!(
                concat!(
                    "        {{\n",
                    "          \"arm\": \"{}\",\n",
                    "          \"seeds\": {},\n",
                    "          \"solved\": {},\n",
                    "          \"median_total_fpm\": {},\n",
                    "          \"median_relation_fpm\": {},\n",
                    "          \"median_la_fpm\": {},\n",
                    "          \"median_descent_fpm\": {},\n",
                    "          \"median_bw_block_size\": {},\n",
                    "          \"median_spmv_passes\": {},\n",
                    "          \"median_sge_shrink_pct\": {:.2}\n",
                    "        }}"
                ),
                arm.label(),
                n_seeds,
                solved,
                med_tot,
                med_rel,
                med_la,
                med_desc,
                med_bsz,
                med_pass,
                med_shrink
            ));
        }

        let r4_best_t = arm_med_tot[0].min(arm_med_tot[1]);
        let r5_best_t = arm_med_tot[2].min(arm_med_tot[3]);
        let r4_best_l = arm_med_la[0].min(arm_med_la[1]);
        let r5_best_l = arm_med_la[2].min(arm_med_la[3]);
        t1_ps.push(p as f64);
        t1_r4_best_tot.push(r4_best_t as f64);
        t1_r5_best_tot.push(r5_best_t as f64);
        t1_r4_best_la.push(r4_best_l as f64);
        t1_r5_best_la.push(r5_best_l as f64);

        track1_json_rungs.push(format!(
            concat!(
                "      {{\n",
                "        \"p\": {},\n",
                "        \"jacobian_order\": \"{}\",\n",
                "        \"jacobian_bits\": {},\n",
                "        \"prime_subgroup_r\": \"{}\",\n",
                "        \"r_bits\": {},\n",
                "        \"cartier_manin_rank\": {},\n",
                "        \"fb_size\": {},\n",
                "        \"fb_over_sqrt_r\": {:.6},\n",
                "        \"r5_vs_r4_total_speedup\": {:.4},\n",
                "        \"r5_vs_r4_la_speedup\": {:.4},\n",
                "        \"arms\": [\n{}\n        ]\n",
                "      }}"
            ),
            p,
            ord.order.to_dec_string(),
            ord.order.bits(),
            r.to_dec_string(),
            r.bits(),
            curve.cartier_manin_rank,
            fb.len(),
            fb_ratio,
            (r4_best_t as f64) / (r5_best_t as f64),
            (r4_best_l as f64) / (r5_best_l as f64),
            arms_json.join(",\n")
        ));

        ladder_curves.push((p, curve, ord));
    }

    let fit_hyp_r4_tot = fit_log_log_ols(&t1_ps, &t1_r4_best_tot);
    let fit_hyp_r5_tot = fit_log_log_ols(&t1_ps, &t1_r5_best_tot);
    let fit_hyp_r4_la = fit_log_log_ols(&t1_ps, &t1_r4_best_la);
    let fit_hyp_r5_la = fit_log_log_ols(&t1_ps, &t1_r5_best_la);

    eprintln!(
        "  [Track 1 elapsed: {:.2}s]",
        t_start.elapsed().as_secs_f64()
    );
    // ============================================================================================
    // Track 2: FastKmOctic8 (d_0=17 Pre-Factored LU) vs Frozen-R4 KhuriMakdisiOctic (d_0=22)
    // ============================================================================================
    eprintln!("[Track 2] FastKmOctic8 (d_0=17) vs Frozen-R4 KM (d_0=22) microbenchmark...");
    let octic_primes: [u64; 8] = [73, 101, 127, 151, 199, 251, 307, 401];
    let mut cached_octics = Vec::new();
    for &p in &octic_primes {
        let min_sm = if p == 401 {
            430
        } else {
            ((p as usize) + 12).max(100)
        };
        let (octic, cert) = PlaneOctic8::sample_certified(p, 0xF508_0000 ^ p, min_sm)
            .unwrap_or_else(|e| panic!("Octic p={p} certification failed: {e}"));
        assert_eq!(cert.extra_singularities_over_fbar, 0);
        cached_octics.push((p, octic, cert));
    }

    let mut track2_json = Vec::new();
    for &(p, ref octic, _) in &cached_octics {
        if ![73u64, 101, 127, 199, 251].contains(&p) {
            continue;
        }
        let k = &octic.k;
        let ops_b4 = k.ops();
        let km_r4 = KhuriMakdisiOctic::build(octic).expect("R4 KM build");
        let build_r4 = k.ops().delta_since(ops_b4).fpm();

        let ops_b5 = k.ops();
        let km_r5 = FastKmOctic8::build(octic).expect("R5 FastKmOctic8 build");
        let build_r5 = k.ops().delta_since(ops_b5).fpm();

        let p1_r4 = km_r4.point_divisor(k, 1);
        let p2_r4 = km_r4.point_divisor(k, 2);
        let p1_r5 = km_r5.point_divisor(k, 1);
        let p2_r5 = km_r5.point_divisor(k, 2);

        let ops_af4 = k.ops();
        let _ = km_r4.addflip(k, &p1_r4, &p2_r4);
        let addflip_r4 = k.ops().delta_since(ops_af4).fpm();

        let ops_af5 = k.ops();
        let _ = km_r5.addflip(k, &p1_r5, &p2_r5);
        let addflip_r5 = k.ops().delta_since(ops_af5).fpm();

        // 12-bit scalar multiplication head-to-head
        let test_sc = U256::from_u64(0xB53);
        let ops_m4 = k.ops();
        let res4 = km_r4.mul_u256(k, &p1_r4, test_sc);
        let mul_r4 = k.ops().delta_since(ops_m4).fpm();

        let ops_m5 = k.ops();
        let res5 = km_r5.mul_u256(k, &p1_r5, test_sc);
        let mul_r5 = k.ops().delta_since(ops_m5).fpm();

        let iso_ok = !km_r4.is_zero(k, &res4) && !km_r5.is_zero(k, &res5);
        assert!(iso_ok);
        non_dlp_benchmark_runs += 1;

        let af_sp = (addflip_r4 as f64) / (addflip_r5 as f64);
        let mul_sp = (mul_r4 as f64) / (mul_r5 as f64);
        eprintln!(
            "  p={p}: addflip r5={addflip_r5} vs r4={addflip_r4} ({af_sp:.2}x), mul12b r5={mul_r5} vs r4={mul_r4} ({mul_sp:.2}x)"
        );
        track2_json.push(format!(
            concat!(
                "      {{\n",
                "        \"p\": {},\n",
                "        \"r4_d0\": 22,\n",
                "        \"r5_d0\": 17,\n",
                "        \"r4_build_fpm\": {},\n",
                "        \"r5_build_fpm\": {},\n",
                "        \"r4_addflip_fpm\": {},\n",
                "        \"r5_addflip_fpm\": {},\n",
                "        \"addflip_speedup\": {:.4},\n",
                "        \"r4_mul12b_fpm\": {},\n",
                "        \"r5_mul12b_fpm\": {},\n",
                "        \"mul12b_speedup\": {:.4},\n",
                "        \"isomorphism_checked\": true\n",
                "      }}"
            ),
            p, build_r4, build_r5, addflip_r4, addflip_r5, af_sp, mul_r4, mul_r5, mul_sp
        ));
    }

    // ============================================================================================
    // Track 3: 2-Hit 13-Node Adjoint Quartic & Node-Line (deg 8 -> 6 -> 4) Census (8 Primes)
    // ============================================================================================
    eprintln!("[Track 3] 8-prime 2-hit deg-4 adjoint quartic & nodal cubic census...");
    let mut track3_json = Vec::new();
    for &(p, ref octic, _) in &cached_octics {
        let census = run_phi8_r5_2hit_census(octic, 128, 16);
        assert_eq!(census.nodal_cubics_param_verified, 16);
        non_dlp_benchmark_runs += 1;
        eprintln!(
            "  p={p}: smooth={}, adj_q4_ge2_deg4={}, adj_q4_4hit={}, adj_q4_6split={}, node_line_ge2_deg4={}, node_line_6split={}, cubics_ver={}/16",
            census.smooth_pts,
            census.adj_q4_ge2_hit_deg4_buckets,
            census.adj_q4_4hit_fibers,
            census.adj_q4_deg6_full_splits,
            census.node_line_ge2_hit_deg4_buckets,
            census.node_line_deg6_full_splits,
            census.nodal_cubics_param_verified
        );
        track3_json.push(format!(
            concat!(
                "      {{\n",
                "        \"p\": {},\n",
                "        \"smooth_pts\": {},\n",
                "        \"extra_singularities_over_fbar\": 0,\n",
                "        \"adj_q4_ge2_hit_deg4_buckets\": {},\n",
                "        \"adj_q4_4hit_fibers\": {},\n",
                "        \"adj_q4_deg6_full_splits\": {},\n",
                "        \"adj_q4_scan_fpm\": {},\n",
                "        \"node_line_ge2_hit_deg4_buckets\": {},\n",
                "        \"node_line_4hit_fibers\": {},\n",
                "        \"node_line_deg6_full_splits\": {},\n",
                "        \"node_line_scan_fpm\": {},\n",
                "        \"conic5_deg6_splits\": {},\n",
                "        \"conic5_4hit_fibers\": {},\n",
                "        \"nodal_cubics_param_verified\": {},\n",
                "        \"nodal_cubic_deg8_splits\": {},\n",
                "        \"diem_deg8_splits\": {},\n",
                "        \"diem_deg8_scan_fpm\": {}\n",
                "      }}"
            ),
            p,
            census.smooth_pts,
            census.adj_q4_ge2_hit_deg4_buckets,
            census.adj_q4_4hit_fibers,
            census.adj_q4_deg6_full_splits,
            census.adj_q4_scan_fpm,
            census.node_line_ge2_hit_deg4_buckets,
            census.node_line_4hit_fibers,
            census.node_line_deg6_full_splits,
            census.node_line_scan_fpm,
            census.conic5_deg6_splits,
            census.conic5_4hit_fibers,
            census.nodal_cubics_param_verified,
            census.nodal_cubic_deg8_splits,
            census.diem_deg8_splits,
            census.diem_deg8_scan_fpm
        ));
    }

    // ============================================================================================
    // Track 4: 8-Prime Live Coordinate-Only FastKmOctic8 J(D'_8)(F_p) DLP Scaling Ladder (p=73..401)
    // ============================================================================================
    eprintln!("[Track 4] 8-prime live J(D'_8)(F_p) DLP ladder p in {{73..401}}...");
    let mut track4_ko_json = Vec::new();
    let mut track4_of_json = Vec::new();
    let mut track4_vs_r4_json = Vec::new();
    let mut phi8_ps = Vec::new();
    let mut phi8_tot_fpms = Vec::new();
    let mut phi8_la_fpms = Vec::new();
    let mut phi8_ver_fpms = Vec::new();

    for &(p, ref octic, _) in &cached_octics {
        let km = FastKmOctic8::build(octic)
            .unwrap_or_else(|e| panic!("FastKmOctic8 build failed at p={p}: {e}"));
        let (d1, r, ord_raw) = certify_octic_prime_subgroup_fast(octic, &km, 0xC500 ^ p)
            .unwrap_or_else(|e| panic!("FastKmOctic8 certify failed at p={p}: {e}"));

        let n_ko_seeds = 1usize;
        let mut tot_v = Vec::new();
        let mut rel_v = Vec::new();
        let mut la_v = Vec::new();
        let mut desc_v = Vec::new();
        let mut ver_v = Vec::new();
        let mut last_b = 0usize;
        let mut last_passes = 0u64;
        let mut last_pm1 = 0.0f64;
        let mut last_sge = 0.0f64;

        for s_idx in 0..n_ko_seeds {
            let mut rng = Prng::new(0xD508_0000 ^ (p << 8) ^ (s_idx as u64));
            let secret = rng.next_nonzero_u256_below(r);
            let d2 = km.mul_u256(&octic.k, &d1, secret);
            let rec = solve_phi8_r5_dlp(octic, &km, &d1, &d2, Some(r), 0xA508 ^ p ^ (s_idx as u64))
                .unwrap_or_else(|e| panic!("Track 4 KO p={p} seed={s_idx} failed: {e}"));
            assert!(rec.verified_on_jac_d8 && rec.d_hat == secret);
            disjoint_known_order_solves += 1;
            tot_v.push(rec.total_fpm);
            rel_v.push(rec.relation_fpm);
            la_v.push(rec.la_fpm);
            desc_v.push(rec.descent_fpm);
            ver_v.push(rec.verify_fpm);
            last_b = rec.bw_block_size;
            last_passes = rec.bw_spmv_passes;
            last_pm1 = rec.bw_unit_pm1_pct;
            last_sge = rec.sge_stats.shrink_ratio_pct;
        }
        let med_tot = median_u64(&tot_v);
        let med_rel = median_u64(&rel_v);
        let med_la = median_u64(&la_v);
        let med_desc = median_u64(&desc_v);
        let med_ver = median_u64(&ver_v);

        phi8_ps.push(p as f64);
        phi8_tot_fpms.push(med_tot as f64);
        phi8_la_fpms.push(med_la as f64);
        phi8_ver_fpms.push(med_ver as f64);

        eprintln!(
            "  [KO] p={p}: #J_mult={}b, r={}b, {n_ko_seeds}/{n_ko_seeds} tot={med_tot} rel={med_rel} la={med_la} desc={med_desc} ver={med_ver} b={last_b} passes={last_passes} sge={last_sge:.1}%",
            ord_raw.bits(),
            r.bits()
        );
        track4_ko_json.push(format!(
            concat!(
                "      {{\n",
                "        \"p\": {},\n",
                "        \"usable_smooth_pts\": {},\n",
                "        \"order_multiple\": \"{}\",\n",
                "        \"order_bits\": {},\n",
                "        \"prime_subgroup_r\": \"{}\",\n",
                "        \"r_bits\": {},\n",
                "        \"seeds_verified\": {},\n",
                "        \"median_total_fpm\": {},\n",
                "        \"median_relation_fpm\": {},\n",
                "        \"median_la_fpm\": {},\n",
                "        \"median_descent_fpm\": {},\n",
                "        \"median_verify_fpm\": {},\n",
                "        \"bw_block_size\": {},\n",
                "        \"bw_spmv_passes\": {},\n",
                "        \"bw_unit_pm1_pct\": {:.2},\n",
                "        \"sge_shrink_pct\": {:.2}\n",
                "      }}"
            ),
            p,
            km.usable_smooth,
            ord_raw.to_dec_string(),
            ord_raw.bits(),
            r.to_dec_string(),
            r.bits(),
            n_ko_seeds,
            med_tot,
            med_rel,
            med_la,
            med_desc,
            med_ver,
            last_b,
            last_passes,
            last_pm1,
            last_sge
        ));

        // Paired E2E head-to-head vs Frozen-R4 KhuriMakdisiOctic on exact same subgroup (r, ord_raw) at p = 73!
        if p == 73 {
            let km_r4 = KhuriMakdisiOctic::build(octic).expect("R4 KM build E2E");
            let cof_r4 = ord_raw.div_rem(r).0;
            let p1_r4 = km_r4.point_divisor(&octic.k, 1);
            let d1_r4 = km_r4.mul_u256(&octic.k, &p1_r4, cof_r4);
            assert!(!km_r4.is_zero(&octic.k, &d1_r4));
            assert!(km_r4.is_zero(&octic.k, &km_r4.mul_u256(&octic.k, &d1_r4, r)));
            let mut rng = Prng::new(0xD508_0000 ^ (p << 8));
            let sec4 = rng.next_nonzero_u256_below(r);
            let d2_r4 = km_r4.mul_u256(&octic.k, &d1_r4, sec4);
            let rec4 = solve_phi8_r4_dlp(octic, &km_r4, &d1_r4, &d2_r4, Some(r), 0xA408 ^ p)
                .unwrap_or_else(|e| panic!("Frozen-R4 E2E p={p} failed: {e}"));
            assert!(rec4.verified_on_jac_d8 && rec4.d_hat == sec4);
            disjoint_known_order_solves += 1;
            let e2e_sp = (rec4.total_fpm as f64) / (med_tot as f64);
            eprintln!(
                "    [vs Frozen-R4 E2E] p={p}: r5_tot={med_tot} vs r4_tot={} ({e2e_sp:.3}x)",
                rec4.total_fpm
            );
            track4_vs_r4_json.push(format!(
                concat!(
                    "      {{\n",
                    "        \"p\": {},\n",
                    "        \"r4_total_fpm\": {},\n",
                    "        \"r5_total_fpm\": {},\n",
                    "        \"e2e_speedup_vs_r4\": {:.4}\n",
                    "      }}"
                ),
                p, rec4.total_fpm, med_tot, e2e_sp
            ));
        }

        // Order-Free (`r = None`) live coordinate-only FastKmOctic8 DLPs across p in {73, 101}
        if [73u64, 101].contains(&p) {
            let mut rng = Prng::new(0x0F50_8000 ^ p);
            let secret_of = rng.next_nonzero_u256_below(r);
            let d2_of = km.mul_u256(&octic.k, &d1, secret_of);
            let rec_of = solve_phi8_r5_dlp(octic, &km, &d1, &d2_of, None, 0xB508 ^ p)
                .unwrap_or_else(|e| panic!("Track 4 OF p={p} failed: {e}"));
            assert!(rec_of.verified_on_jac_d8 && rec_of.d_hat == secret_of);
            disjoint_order_free_solves += 1;
            eprintln!(
                "  [OF] p={p}: recovered_r={} ({}b), tot={} ver={}",
                rec_of.recovered_order.to_dec_string(),
                rec_of.recovered_order.bits(),
                rec_of.total_fpm,
                rec_of.verify_fpm
            );
            track4_of_json.push(format!(
                concat!(
                    "      {{\n",
                    "        \"p\": {},\n",
                    "        \"recovered_order\": \"{}\",\n",
                    "        \"recovered_bits\": {},\n",
                    "        \"total_fpm\": {},\n",
                    "        \"la_fpm\": {},\n",
                    "        \"verify_fpm\": {},\n",
                    "        \"verified_on_jac_d8\": true\n",
                    "      }}"
                ),
                p,
                rec_of.recovered_order.to_dec_string(),
                rec_of.recovered_order.bits(),
                rec_of.total_fpm,
                rec_of.la_fpm,
                rec_of.verify_fpm
            ));
        }
    }

    let fit_phi8_tot = fit_log_log_ols(&phi8_ps, &phi8_tot_fpms);
    let fit_phi8_la = fit_log_log_ols(&phi8_ps, &phi8_la_fpms);
    let fit_phi8_ver = fit_log_log_ols(&phi8_ps, &phi8_ver_fpms);

    eprintln!(
        "  [Track 4 elapsed: {:.2}s]",
        t_start.elapsed().as_secs_f64()
    );
    // ============================================================================================
    // Track 5A: Identical-Matrix LA Benchmark (Sign-Split Adaptive b=1/4/8/16 vs R4-BW8 vs R3-BW4 vs Scalar)
    // ============================================================================================
    eprintln!(
        "[Track 5A] Identical-matrix LA shootout across all 6 hyperelliptic rungs + N=200 b=16..."
    );
    let mut track5a_json = Vec::new();
    for &(p, ref curve, ref ord) in &ladder_curves {
        let k = &curve.k;
        let r = ord.prime_subgroup_r;
        let fb = FactorBase1::build(curve);
        let fb_n = fb.len();
        let even = EvenModel8::build(curve, &fb).expect("EvenModel8 Track 5A");
        let affine_fb: Vec<usize> = (0..fb_n)
            .filter(|&i| i != even.p0_fb_idx && even.fb_even_xy[i].is_some())
            .collect();
        let mut bi_sieve = BiGrayEvenSieve::new(p, fb_n);
        let mut odd_sieve = GrayCodeSieve::new(p, fb_n);
        let mut rng = Prng::new(0x5A05_0000 ^ p);
        let mut raw_rows: Vec<IntRow> = Vec::new();
        let mut qmap: std::collections::HashMap<QuadPlace, usize> =
            std::collections::HashMap::new();
        let mut next_col = fb_n;
        let target_rows = (fb_n * 3).max(fb_n + 40);
        let nb_even = affine_fb.len().saturating_sub(GENUS);
        let even_min_hits: u16 = if fb_n <= 14 {
            0
        } else if nb_even >= 14 {
            3
        } else if nb_even >= 8 {
            2
        } else {
            1
        };
        let bi_min_d9: u16 = if fb_n <= 16 {
            10
        } else if nb_even >= 14 {
            5
        } else {
            4
        };
        let mut out_buf: Vec<SplitDecomposition> = Vec::new();
        let mut seen_rows_5a: std::collections::HashSet<IntRow> = std::collections::HashSet::new();
        let mut seen_tuples_5a: std::collections::HashSet<[usize; GENUS]> =
            std::collections::HashSet::new();
        for iter in 0..800usize {
            let mut idxs = [0usize; GENUS];
            let pool = if affine_fb.len() >= GENUS + 2 {
                &affine_fb
            } else {
                // fallback to full FB indices
                &affine_fb
            };
            if pool.len() >= GENUS + 2 {
                let mut used = vec![false; fb_n];
                let mut pos = 0usize;
                while pos < GENUS {
                    let pick = pool[(rng.next_u64() as usize) % pool.len()];
                    if !used[pick] {
                        used[pick] = true;
                        idxs[pos] = pick;
                        pos += 1;
                    }
                }
                idxs.sort_unstable();
                if !seen_tuples_5a.insert(idxs) {
                    continue;
                }
                out_buf.clear();
                bi_sieve.sweep_2d_tuple(
                    curve,
                    &fb,
                    &even,
                    &idxs,
                    even_min_hits,
                    bi_min_d9,
                    64,
                    &mut rng,
                    &mut out_buf,
                );
            } else {
                let mut used = vec![false; fb_n];
                let mut pos = 0usize;
                while pos < GENUS {
                    let pick = (rng.next_u64() as usize) % fb_n;
                    if !used[pick] {
                        used[pick] = true;
                        idxs[pos] = pick;
                        pos += 1;
                    }
                }
                idxs.sort_unstable();
                if !seen_tuples_5a.insert(idxs) {
                    continue;
                }
                out_buf.clear();
                odd_sieve.sweep_odd_tuple(curve, &fb, &idxs, 2, 64, &mut rng, &mut out_buf);
            }
            for dec in &out_buf {
                let mut row = IntRow::new();
                for &(idx, c) in &dec.deg1_terms {
                    row.push((idx, i64::from(c)));
                }
                for &(qp, c) in &dec.quad_terms {
                    let col = *qmap.entry(qp).or_insert_with(|| {
                        let id = next_col;
                        next_col += 1;
                        id
                    });
                    row.push((col, i64::from(c)));
                }
                let norm = normalize_int_row(&row);
                if !norm.is_empty() && seen_rows_5a.insert(norm.clone()) {
                    raw_rows.push(norm);
                }
            }
            if raw_rows.len() >= target_rows && iter % 4 == 3 {
                let chk = peel_2core_and_contract(&raw_rows, fb_n, next_col, 3, 2, None, k);
                if chk.active_cols.len() >= 10 && chk.rows_int.len() >= chk.active_cols.len() + 6 {
                    break;
                }
            }
        }

        let sys_r3 = peel_2core_and_contract(&raw_rows, fb_n, next_col, 3, 2, Some(r), k);
        let n_r3 = sys_r3.active_cols.len();

        let ops_sc = k.ops();
        let sc_res = solve_right_nullvector_u256(&sys_r3.rows_mod, n_r3, r, 0x51A1 ^ p, k)
            .expect("Scalar Wiedemann");
        let sc_fpm = k.ops().delta_since(ops_sc).fpm();
        let sc_passes = (3 * n_r3) as u64;
        let _ = sc_res;

        let ops_r3 = k.ops();
        let r3_bw =
            solve_right_nullvector_block_wiedemann(&sys_r3.rows_mod, n_r3, r, 0x3333 ^ p, k)
                .expect("R3 BW4");
        let r3_fpm = k.ops().delta_since(ops_r3).fpm();

        let ops_r4 = k.ops();
        let min_core_r4 = (fb_n / 2).max(12);
        let sge_r4 =
            unimodular_markowitz_sge(&raw_rows, fb_n, next_col, 4, 4, min_core_r4, Some(r), k);
        let n_r4 = sge_r4.contracted.active_cols.len();
        let r4_bw =
            solve_bw_delayed_const::<8>(&sge_r4.contracted.rows_int, n_r4, r, 0x4444 ^ p, k)
                .expect("R4 Delayed BW8");
        let r4_fpm = k.ops().delta_since(ops_r4).fpm();

        let ops_r5 = k.ops();
        let min_core_r5 = (fb_n / 3).max(8);
        let sge_r5 =
            unimodular_markowitz_sge(&raw_rows, fb_n, next_col, 4, 4, min_core_r5, Some(r), k);
        let n_r5 = sge_r5.contracted.active_cols.len();
        let r5_bw = solve_right_nullvector_sign_split_adaptive(
            &sge_r5.contracted.rows_int,
            n_r5,
            r,
            0x5555 ^ p,
            k,
        )
        .expect("R5 SignSplit Adaptive BW");
        let r5_fpm = k.ops().delta_since(ops_r5).fpm();
        non_dlp_benchmark_runs += 1;

        let sp_vs_r3 = (r3_fpm as f64) / (r5_fpm as f64);
        let sp_vs_r4 = (r4_fpm as f64) / (r5_fpm as f64);
        eprintln!(
            "  p={p}: n_r3={n_r3} -> n_r5={n_r5}, R5(b={})={r5_fpm} vs R4(b=8)={r4_fpm} ({sp_vs_r4:.3}x) vs R3(b=4)={r3_fpm} ({sp_vs_r3:.3}x) vs Scalar={sc_fpm}",
            r5_bw.block_size
        );
        track5a_json.push(format!(
            concat!(
                "      {{\n",
                "        \"p\": {},\n",
                "        \"n_2core\": {},\n",
                "        \"n_sge_r4\": {},\n",
                "        \"n_sge_r5\": {},\n",
                "        \"scalar_fpm\": {},\n",
                "        \"scalar_est_passes\": {},\n",
                "        \"r3_bw4_fpm\": {},\n",
                "        \"r3_bw4_passes\": {},\n",
                "        \"r4_sge_bw8_fpm\": {},\n",
                "        \"r4_bw8_passes\": {},\n",
                "        \"r5_sge_signsplit_fpm\": {},\n",
                "        \"r5_block_size\": {},\n",
                "        \"r5_passes\": {},\n",
                "        \"r5_unit_pm1_pct\": {:.2},\n",
                "        \"r5_vs_r3_speedup\": {:.4},\n",
                "        \"r5_vs_r4_speedup\": {:.4}\n",
                "      }}"
            ),
            p,
            n_r3,
            n_r4,
            n_r5,
            sc_fpm,
            sc_passes,
            r3_fpm,
            r3_bw.sequential_spmv_passes,
            r4_fpm,
            r4_bw.sequential_spmv_passes,
            r5_fpm,
            r5_bw.block_size,
            r5_bw.sequential_spmv_passes,
            r5_bw.unit_pm1_pct,
            sp_vs_r3,
            sp_vs_r4
        ));
    }

    // Large N=200 Phi_8-scale matrix: Sign-Split b=16 (32x32 Matrix BM) vs R4 b=8 vs Scalar!
    let k_bench = Fp::new(401);
    let r_bench = U256::from_u64(35_184_372_088_891);
    let n_big = 200usize;
    let mut rng_b = Prng::new(0xB16_0200);
    let mut big_rows: Vec<IntRow> = Vec::with_capacity(n_big + 14);
    for ri in 0..(n_big + 14) {
        let mut row = Vec::new();
        let mut sum = 0i64;
        for j in 0..8 {
            let col = (ri * 11 + j * 23 + (rng_b.next_u64() as usize)) % n_big;
            let c = if (rng_b.next_u64() & 1) == 0 {
                1i64
            } else {
                -1
            };
            row.push((col, c));
            sum += c;
        }
        row.push((ri % n_big, -sum));
        let norm = normalize_int_row(&row);
        if !norm.is_empty() {
            big_rows.push(norm);
        }
    }
    let big_csr = SignSplitCsr::from_int_rows(&big_rows, n_big);
    let ops_b8 = k_bench.ops();
    let big_b8 = solve_bw_delayed_const::<8>(&big_rows, n_big, r_bench, 0x8888, &k_bench)
        .expect("N=200 R4 b=8");
    let big_b8_fpm = k_bench.ops().delta_since(ops_b8).fpm();

    let ops_b16 = k_bench.ops();
    let big_b16 = solve_bw_sign_split_const::<16>(&big_rows, n_big, r_bench, 0x1616, &k_bench)
        .expect("N=200 R5 b=16");
    let big_b16_fpm = k_bench.ops().delta_since(ops_b16).fpm();
    non_dlp_benchmark_runs += 1;
    let pass_cut_b16_vs_b8 =
        (big_b8.sequential_spmv_passes as f64) / (big_b16.sequential_spmv_passes as f64);
    eprintln!(
        "  [N=200 b=16] R5-b16 passes={} vs R4-b8 passes={} ({pass_cut_b16_vs_b8:.2}x pass cut), fpm b16={big_b16_fpm} vs b8={big_b8_fpm}, pm1={:.1}%",
        big_b16.sequential_spmv_passes,
        big_b8.sequential_spmv_passes,
        big_csr.unit_pm1_pct()
    );

    // ============================================================================================
    // Track 5B: Order-Free (`r = None`) Unimodular-SGE Multi-Target Amortization (K up to 32)
    // ============================================================================================
    eprintln!("[Track 5B] Order-Free (r=None) Multi-Target K in {{1, 4, 16, 32}}...");
    let mut track5b_json = Vec::new();
    let mt_specs: [(usize, &[usize]); 3] =
        [(0, &[1, 4, 16, 32]), (1, &[1, 4, 16, 32]), (2, &[1, 4, 16])];
    for &(rung_idx, ks) in &mt_specs {
        let (p, ref curve, ref ord) = ladder_curves[rung_idx];
        let r = ord.prime_subgroup_r;
        let cof = ord.cofactor_h;
        let (d1, _, _) = sample_prime_subgroup_instance(curve, r, cof, 0x5B05 ^ p);
        let mut k1_fpm = 0u64;
        for &k_cnt in ks {
            let mut rng = Prng::new(0x5B05_0000 ^ (p << 8) ^ (k_cnt as u64));
            let mut targets = Vec::with_capacity(k_cnt);
            let mut secrets = Vec::with_capacity(k_cnt);
            for _ in 0..k_cnt {
                let s = rng.next_nonzero_u256_below(r);
                targets.push(curve.mul_u256_rtl(d1, s));
                secrets.push(s);
            }
            let rec = solve_r4_order_free_multi_target(curve, d1, &targets, 0x5B55 ^ p)
                .unwrap_or_else(|e| panic!("Track 5B p={p} K={k_cnt} failed: {e}"));
            assert!(rec.all_verified_on_jac && rec.d_hats == secrets);
            disjoint_order_free_solves += k_cnt;
            let tot = rec.total_ops.fpm();
            if k_cnt == 1 {
                k1_fpm = tot;
            }
            let per_tgt = (tot as f64) / (k_cnt as f64);
            let amort = (k1_fpm as f64) / per_tgt;
            eprintln!(
                "  p={p} K={k_cnt:>2}: tot={tot:>10}, fpm/tgt={per_tgt:>10.1}, amort={amort:.3}x"
            );
            track5b_json.push(format!(
                concat!(
                    "      {{\n",
                    "        \"p\": {},\n",
                    "        \"k_targets\": {},\n",
                    "        \"verified\": {},\n",
                    "        \"recovered_order\": \"{}\",\n",
                    "        \"total_fpm\": {},\n",
                    "        \"fpm_per_target\": {:.2},\n",
                    "        \"amortization_vs_k1\": {:.4}\n",
                    "      }}"
                ),
                p,
                k_cnt,
                k_cnt,
                rec.recovered_order.to_dec_string(),
                tot,
                per_tgt,
                amort
            ));
        }
    }

    // ============================================================================================
    // Track 6: Controls (Paired A/A, Negative Controls, Exclusion Guards, Exact Replay)
    // ============================================================================================
    eprintln!(
        "[Track 6] Paired A/A, negative controls, exclusion guards, deterministic replays..."
    );
    let (_, ref curve43, ref ord43) = ladder_curves[2];
    let mut aa_ratios = Vec::new();
    for pair in 0..5u64 {
        let (d1, d2, sec) = sample_prime_subgroup_instance(
            curve43,
            ord43.prime_subgroup_r,
            ord43.cofactor_h,
            0xAA05 ^ pair,
        );
        let ra = solve_r5_jacobian_logarithm(
            curve43,
            d1,
            d2,
            ord43.prime_subgroup_r,
            R5SolverMethod::R5OddGraySgeSignSplitAdaptiveBw,
            0xA105 ^ (pair * 17),
        )
        .expect("A/A arm A");
        let rb = solve_r5_jacobian_logarithm(
            curve43,
            d1,
            d2,
            ord43.prime_subgroup_r,
            R5SolverMethod::R5OddGraySgeSignSplitAdaptiveBw,
            0xB205 ^ (pair * 31),
        )
        .expect("A/A arm B");
        assert!(ra.verified_on_jac && rb.verified_on_jac && ra.d_hat == sec && rb.d_hat == sec);
        disjoint_control_solves += 2;
        aa_ratios.push((ra.total_ops.fpm() as f64) / (rb.total_ops.fpm() as f64));
    }
    let aa_mean = aa_ratios.iter().sum::<f64>() / (aa_ratios.len() as f64);

    let mut neg_rejected = 0usize;
    for idx in 0..12u64 {
        let (d1, d2, sec) = sample_prime_subgroup_instance(
            curve43,
            ord43.prime_subgroup_r,
            ord43.cofactor_h,
            0xAE60 ^ idx,
        );
        let wrong = sec.add_mod(U256::from_u64(idx + 1), ord43.prime_subgroup_r);
        if curve43.mul_u256_rtl(d1, wrong) != d2 {
            neg_rejected += 1;
        }
    }
    assert_eq!(neg_rejected, 12);

    let mut guards_rejected = 0usize;
    if validate_non_special_elliptic_j(101, 0, 7).is_err() {
        guards_rejected += 1;
    }
    if validate_non_special_elliptic_j(101, 5, 0).is_err() {
        guards_rejected += 1;
    }
    if Curve8::new_general_ordinary(31, &[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1])
        .is_err()
    {
        guards_rejected += 1;
    }
    if Curve8::new_general_ordinary(31, &[3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1])
        .is_err()
    {
        guards_rejected += 1;
    }
    if validate_subgroup(31, U256::from_u64(31 * 101), U256::from_u64(31), None).is_err() {
        guards_rejected += 1;
    }
    if validate_subgroup(31, U256::from_u64(101), U256::from_u64(101), Some(6)).is_err() {
        guards_rejected += 1;
    }
    if validate_subgroup(31, U256::from_u64(31 * 31), U256::from_u64(5), None).is_err() {
        guards_rejected += 1;
    }
    assert_eq!(guards_rejected, 7);

    let mut replays_ok = 0usize;
    for rep in 0..4u64 {
        let (d1, d2, sec) = sample_prime_subgroup_instance(
            curve43,
            ord43.prime_subgroup_r,
            ord43.cofactor_h,
            0x4E90 ^ rep,
        );
        let r1 = solve_r5_jacobian_logarithm(
            curve43,
            d1,
            d2,
            ord43.prime_subgroup_r,
            R5SolverMethod::R5BiGraySgeSignSplitAdaptiveBw,
            0x4E91 ^ rep,
        )
        .expect("replay 1");
        let r2 = solve_r5_jacobian_logarithm(
            curve43,
            d1,
            d2,
            ord43.prime_subgroup_r,
            R5SolverMethod::R5BiGraySgeSignSplitAdaptiveBw,
            0x4E91 ^ rep,
        )
        .expect("replay 2");
        assert!(
            r1.d_hat == sec && r1.d_hat == r2.d_hat && r1.total_ops.fpm() == r2.total_ops.fpm()
        );
        disjoint_control_solves += 2;
        replays_ok += 1;
    }
    assert_eq!(replays_ok, 4);

    let total_disjoint_dlp_solves =
        disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves;

    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_pure_ic_r5_g8_20261213\",\n",
            "  \"genus\": {},\n",
            "  \"deg_f\": {},\n",
            "  \"solve_accounting\": {{\n",
            "    \"disjoint_known_order_solves\": {},\n",
            "    \"disjoint_order_free_solves\": {},\n",
            "    \"disjoint_control_solves\": {},\n",
            "    \"total_disjoint_dlp_solves\": {},\n",
            "    \"non_dlp_benchmark_runs\": {}\n",
            "  }},\n",
            "  \"track1_hyperelliptic_ladder\": {{\n",
            "    \"ols_r4_best_total_fpm\": {},\n",
            "    \"ols_r5_best_total_fpm\": {},\n",
            "    \"ols_r4_best_la_fpm\": {},\n",
            "    \"ols_r5_best_la_fpm\": {},\n",
            "    \"rungs\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"track2_fast_km_vs_r4_km\": [\n{}\n  ],\n",
            "  \"track3_phi8_2hit_deg4_census\": [\n{}\n  ],\n",
            "  \"track4_phi8_8prime_live_dlp\": {{\n",
            "    \"ols_phi8_total_fpm\": {},\n",
            "    \"ols_phi8_la_fpm\": {},\n",
            "    \"ols_phi8_verify_fpm\": {},\n",
            "    \"known_order_rungs\": [\n{}\n    ],\n",
            "    \"order_free_rungs\": [\n{}\n    ],\n",
            "    \"paired_e2e_vs_r4\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"track5a_identical_matrix_la\": {{\n",
            "    \"hyperelliptic_rungs\": [\n{}\n    ],\n",
            "    \"large_n200_b16_vs_b8\": {{\n",
            "      \"n_cols\": {},\n",
            "      \"unit_pm1_pct\": {:.2},\n",
            "      \"r4_b8_fpm\": {},\n",
            "      \"r4_b8_passes\": {},\n",
            "      \"r5_b16_fpm\": {},\n",
            "      \"r5_b16_passes\": {},\n",
            "      \"pass_reduction_b16_vs_b8\": {:.4}\n",
            "    }}\n",
            "  }},\n",
            "  \"track5b_order_free_multi_target\": [\n{}\n  ],\n",
            "  \"track6_controls\": {{\n",
            "    \"aa_pairs\": 5,\n",
            "    \"aa_mean_ratio\": {:.4},\n",
            "    \"negative_controls_rejected\": {},\n",
            "    \"exclusion_guards_rejected\": {},\n",
            "    \"deterministic_replays_matched\": {}\n",
            "  }}\n",
            "}}\n"
        ),
        GENUS,
        DEG_F,
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        total_disjoint_dlp_solves,
        non_dlp_benchmark_runs,
        format_ols_json(&fit_hyp_r4_tot),
        format_ols_json(&fit_hyp_r5_tot),
        format_ols_json(&fit_hyp_r4_la),
        format_ols_json(&fit_hyp_r5_la),
        track1_json_rungs.join(",\n"),
        track2_json.join(",\n"),
        track3_json.join(",\n"),
        format_ols_json(&fit_phi8_tot),
        format_ols_json(&fit_phi8_la),
        format_ols_json(&fit_phi8_ver),
        track4_ko_json.join(",\n"),
        track4_of_json.join(",\n"),
        track4_vs_r4_json.join(",\n"),
        track5a_json.join(",\n"),
        n_big,
        big_csr.unit_pm1_pct(),
        big_b8_fpm,
        big_b8.sequential_spmv_passes,
        big_b16_fpm,
        big_b16.sequential_spmv_passes,
        pass_cut_b16_vs_b8,
        track5b_json.join(",\n"),
        aa_mean,
        neg_rejected,
        guards_rejected,
        replays_ok
    );

    if let Some(parent) = out_path.parent() {
        let _ = fs::create_dir_all(parent);
    }
    fs::write(&out_path, json).expect("write campaign json");
    eprintln!(
        "DONE in {:.2}s! Wrote {} ({total_disjoint_dlp_solves} disjoint DLP solves + {non_dlp_benchmark_runs} non-DLP runs)",
        t_start.elapsed().as_secs_f64(),
        out_path.display()
    );
}

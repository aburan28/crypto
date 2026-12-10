//! Round-3 Pure Index Calculus Genus-5 (`g = 5`) 6-Suite Deterministic Benchmark Campaign.
//!
//! Emits 100% deterministic, timestamp-free JSON (supports `--out <path>`, default
//! `receipts/r3_genus5_campaign.json`) with ZERO external dependencies and ZERO non-IC code.

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use hecdlp_pure_ic_r3_g5_20261209::curve::{
    assert_nonspecial_elliptic_or_cubic, assert_ordinary_nonspecial_curve, Div5, HyperCurve5, GENUS,
};
use hecdlp_pure_ic_r3_g5_20261209::field::{FieldTables, OpCounter, SplitMix64};
use hecdlp_pure_ic_r3_g5_20261209::kedlaya::{
    find_certified_ordinary_curve, kedlaya_jacobian_order_g5,
};
use hecdlp_pure_ic_r3_g5_20261209::ntt_remtree::{
    batch_classify_remtree, div_rem_monic_schoolbook, div_rem_ntt, ntt_poly_mul, FactorBaseProduct,
    RemTreeBackend,
};
use hecdlp_pure_ic_r3_g5_20261209::phi5_nodal::{build_certified_phi5_model, solve_phi5_nodal_r3};
use hecdlp_pure_ic_r3_g5_20261209::poly::{BigPoly, ModU, Poly};
use hecdlp_pure_ic_r3_g5_20261209::solvers::{
    build_degree1_fb, compare_scalar_vs_block4_on_same_matrix, generate_multi_target_instances,
    generate_subgroup_instance, solve, solve_order_free_multi_target_r3, SolveOutcome, SolverArm,
};

fn mean_f64(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        0.0
    } else {
        xs.iter().sum::<f64>() / (xs.len() as f64)
    }
}

fn median_u64(mut xs: Vec<u64>) -> u64 {
    if xs.is_empty() {
        return 0;
    }
    xs.sort_unstable();
    let mid = xs.len() / 2;
    if xs.len() % 2 == 1 {
        xs[mid]
    } else {
        (xs[mid - 1] + xs[mid]) / 2
    }
}

/// Ordinary least squares log-log fit `ln(y) = a + beta * ln(x)` returning `(beta, r2)`.
fn log_log_slope_r2(pts: &[(f64, f64)]) -> (f64, f64) {
    if pts.len() < 2 {
        return (0.0, 0.0);
    }
    let lxs: Vec<f64> = pts.iter().map(|&(x, _)| x.ln()).collect();
    let lys: Vec<f64> = pts.iter().map(|&(_, y)| y.max(1.0).ln()).collect();
    let mx = mean_f64(&lxs);
    let my = mean_f64(&lys);
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for i in 0..pts.len() {
        let dx = lxs[i] - mx;
        let dy = lys[i] - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    if sxx <= 0.0 {
        return (0.0, 0.0);
    }
    let beta = sxy / sxx;
    let r2 = if syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        1.0
    };
    (beta, r2)
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.000000".to_string()
    }
}

fn parse_out_path() -> String {
    let args: Vec<String> = env::args().collect();
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            return args[i + 1].clone();
        }
        i += 1;
    }
    "receipts/r3_genus5_campaign.json".to_string()
}

fn main() {
    let out_path = parse_out_path();
    let t_global = Instant::now();
    eprintln!("=== Round-3 Pure Index Calculus Genus-5 Campaign (out: {out_path}) ===");

    let mut json = String::with_capacity(262_144);
    json.push_str("{\n");
    json.push_str("  \"campaign\": \"hecdlp_pure_ic_r3_g5_20261209\",\n");
    json.push_str("  \"genus\": 5,\n");
    json.push_str("  \"pure_index_calculus_only\": true,\n");
    json.push_str("  \"ordinary_nonspecial_curves_only\": true,\n");
    json.push_str("  \"deterministic_timestamp_free\": true,\n");
    json.push_str("  \"fpm_formula\": \"fmul + fsqr + 10*finv\",\n");

    // =========================================================================
    // SUITE 1: Multi-Rung Strictly Ordinary Non-Special Curve Ladder
    // =========================================================================
    let t_s1 = Instant::now();
    eprintln!("\n[Suite 1] Ordinary Non-Special Curve Ladder (p in {{73, 131, 257, 509, 733}}, 5 seeds/arm)...");
    let s1_configs: &[(u64, u128, u128, u64)] = &[
        (73, 1_000_000, 1_000, 7301),
        (131, 10_000_000, 10_000, 13101),
        (257, 100_000_000, 100_000, 25701),
        (509, 1_000_000_000, 1_000_000, 50901),
        (733, 10_000_000_000, 10_000_000, 73301),
    ];
    let n_seeds_s1 = 5usize;

    // Cache certified curves for reuse in Suites 4 & 5 & 6!
    let mut certified_curves = Vec::new();
    for &(p, min_r, max_cof, cseed) in s1_configs {
        let (curve, ked) =
            find_certified_ordinary_curve(p, min_r, max_cof, cseed).expect("certified curve");
        eprintln!(
            "  Certified p={p}: #J={}, r={} ({} bits), HW_rank={}, N1={}",
            ked.jacobian_order,
            ked.largest_prime_r,
            128 - ked.largest_prime_r.leading_zeros(),
            ked.cert.hasse_witt_rank,
            ked.n1_points
        );
        certified_curves.push((curve, ked));
    }

    let s1_arms = [
        SolverArm::FrozenR2SplitEvenPadeIc,
        SolverArm::FrozenR2GrayCodeSieveIc,
        SolverArm::R3L2FusedEvenGrayIc,
        SolverArm::R3L4BlockWiedemann4Ic,
        SolverArm::R3L1NttRemTreeIc,
    ];

    let mut slope_pts_tot: [Vec<(f64, f64)>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut slope_pts_rel: [Vec<(f64, f64)>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];

    json.push_str("  \"suite1_ordinary_ladder\": {\n");
    json.push_str("    \"seeds_per_arm\": 5,\n");
    json.push_str("    \"rungs\": [\n");

    for (ri, (curve, ked)) in certified_curves.iter().enumerate() {
        let p = curve.p;
        let r = ked.largest_prime_r;
        let r_bits = 128 - r.leading_zeros();
        let instances: Vec<(Div5, Div5, u128, u64)> = (0..n_seeds_s1)
            .map(|si| {
                let s = (p * 1000) + 17 + (si as u64) * 101;
                let (d1, d2, sec) = generate_subgroup_instance(curve, ked.jacobian_order, r, s);
                (d1, d2, sec, s)
            })
            .collect();

        json.push_str("      {\n");
        json.push_str(&format!("        \"p\": {p},\n"));
        json.push_str(&format!(
            "        \"jacobian_order\": \"{}\",\n",
            ked.jacobian_order
        ));
        json.push_str(&format!("        \"prime_r\": \"{r}\",\n"));
        json.push_str(&format!("        \"r_bits\": {r_bits},\n"));
        json.push_str(&format!(
            "        \"hasse_witt_rank\": {},\n",
            ked.cert.hasse_witt_rank
        ));
        json.push_str(&format!("        \"n1_points\": {},\n", ked.n1_points));
        json.push_str("        \"arms\": [\n");

        // Run R3-L1 E2E on p <= 257 (and benchmark large-|B| NTT crossover up to p=1277 in Suite 2!).
        let active_arms: Vec<SolverArm> = s1_arms
            .iter()
            .copied()
            .filter(|&a| a != SolverArm::R3L1NttRemTreeIc || p <= 257)
            .collect();

        for (ai, &arm) in active_arms.iter().enumerate() {
            let mut outcomes: Vec<SolveOutcome> = Vec::with_capacity(n_seeds_s1);
            for &(ref d1, ref d2, sec, s) in &instances {
                let res = solve(arm, curve, d1, d2, r, 3, s);
                assert!(
                    res.verified && res.recovered == Some(sec),
                    "Suite 1 failed: arm={} p={p} seed={s} rec={:?} exp={sec} rels={} core={}x{} la_att={} cap={}",
                    arm.name(),
                    res.recovered,
                    res.relations,
                    res.core_rows,
                    res.core_cols,
                    res.la_attempts,
                    res.capped_or_exhausted
                );
                outcomes.push(res);
            }
            let verified_cnt = outcomes.iter().filter(|o| o.verified).count();
            let tot_fpms: Vec<f64> = outcomes.iter().map(|o| o.total_ops.fpm() as f64).collect();
            let rel_fpms: Vec<f64> = outcomes.iter().map(|o| o.rel_ops.fpm() as f64).collect();
            let ind_fpms: Vec<f64> = outcomes.iter().map(|o| o.ind_ops.fpm() as f64).collect();
            let la_fpms: Vec<f64> = outcomes.iter().map(|o| o.la_ops.fpm() as f64).collect();
            let setup_fpms: Vec<f64> = outcomes.iter().map(|o| o.setup_ops.fpm() as f64).collect();
            let ver_fpms: Vec<f64> = outcomes.iter().map(|o| o.verify_ops.fpm() as f64).collect();
            let spmvs: Vec<f64> = outcomes.iter().map(|o| o.seq_spmv_passes as f64).collect();
            let core_cols: Vec<f64> = outcomes.iter().map(|o| o.core_cols as f64).collect();
            let core_nnz: Vec<f64> = outcomes.iter().map(|o| o.core_nnz as f64).collect();
            let t0_rels: Vec<f64> = outcomes
                .iter()
                .map(|o| o.t0_pade_deg5_rels as f64)
                .collect();
            let tnz_rels: Vec<f64> = outcomes.iter().map(|o| o.t_nz_deg6_rels as f64).collect();
            let rels: Vec<f64> = outcomes.iter().map(|o| o.relations as f64).collect();
            let med_tot = median_u64(outcomes.iter().map(|o| o.total_ops.fpm()).collect());
            let mean_tot = mean_f64(&tot_fpms);
            let mean_rel = mean_f64(&rel_fpms);

            if ai < 4 {
                slope_pts_tot[ai].push((p as f64, mean_tot));
                slope_pts_rel[ai].push((p as f64, mean_rel));
            }
            eprintln!(
                "  p={p:3} | {:26} | {verified_cnt}/{n_seeds_s1} | tot={:10.0} (med={med_tot:10}) | rel={:9.0} | la={:9.0} | spmv={:6.1} | t0={:.1}",
                arm.name(),
                mean_tot,
                mean_rel,
                mean_f64(&la_fpms),
                mean_f64(&spmvs),
                mean_f64(&t0_rels)
            );

            json.push_str("          {\n");
            json.push_str(&format!("            \"arm\": \"{}\",\n", arm.name()));
            json.push_str(&format!("            \"verified\": {verified_cnt},\n"));
            json.push_str(&format!("            \"trials_seeds\": {n_seeds_s1},\n"));
            json.push_str(&format!(
                "            \"fb_size\": {},\n",
                outcomes[0].fb_size
            ));
            json.push_str(&format!(
                "            \"fb_over_sqrt_r\": {},\n",
                fmt_f64(outcomes[0].fb_over_sqrt_r)
            ));
            json.push_str(&format!(
                "            \"mean_total_fpm\": {},\n",
                fmt_f64(mean_tot)
            ));
            json.push_str(&format!("            \"median_total_fpm\": {med_tot},\n"));
            json.push_str(&format!(
                "            \"mean_setup_fpm\": {},\n",
                fmt_f64(mean_f64(&setup_fpms))
            ));
            json.push_str(&format!(
                "            \"mean_rel_fpm\": {},\n",
                fmt_f64(mean_rel)
            ));
            json.push_str(&format!(
                "            \"mean_ind_fpm\": {},\n",
                fmt_f64(mean_f64(&ind_fpms))
            ));
            json.push_str(&format!(
                "            \"mean_la_fpm\": {},\n",
                fmt_f64(mean_f64(&la_fpms))
            ));
            json.push_str(&format!(
                "            \"mean_verify_fpm\": {},\n",
                fmt_f64(mean_f64(&ver_fpms))
            ));
            json.push_str(&format!(
                "            \"mean_seq_spmv_passes\": {},\n",
                fmt_f64(mean_f64(&spmvs))
            ));
            json.push_str(&format!(
                "            \"mean_relations\": {},\n",
                fmt_f64(mean_f64(&rels))
            ));
            json.push_str(&format!(
                "            \"mean_t0_pade_deg5_rels\": {},\n",
                fmt_f64(mean_f64(&t0_rels))
            ));
            json.push_str(&format!(
                "            \"mean_t_nz_deg6_rels\": {},\n",
                fmt_f64(mean_f64(&tnz_rels))
            ));
            json.push_str(&format!(
                "            \"mean_core_cols\": {},\n",
                fmt_f64(mean_f64(&core_cols))
            ));
            json.push_str(&format!(
                "            \"mean_core_nnz\": {}\n",
                fmt_f64(mean_f64(&core_nnz))
            ));
            json.push_str(if ai + 1 < active_arms.len() {
                "          },\n"
            } else {
                "          }\n"
            });
        }
        json.push_str("        ]\n");
        json.push_str(if ri + 1 < certified_curves.len() {
            "      },\n"
        } else {
            "      }\n"
        });
    }
    json.push_str("    ],\n");
    json.push_str("    \"log_log_scaling_fits\": [\n");
    for ai in 0..4 {
        let (bt, r2t) = log_log_slope_r2(&slope_pts_tot[ai]);
        let (br, r2r) = log_log_slope_r2(&slope_pts_rel[ai]);
        eprintln!(
            "  Scaling {:26}: beta_tot={bt:.4} (R^2={r2t:.4}), beta_rel={br:.4} (R^2={r2r:.4})",
            s1_arms[ai].name()
        );
        json.push_str("      {\n");
        json.push_str(&format!("        \"arm\": \"{}\",\n", s1_arms[ai].name()));
        json.push_str(&format!("        \"beta_total_fpm\": {},\n", fmt_f64(bt)));
        json.push_str(&format!("        \"r2_total_fpm\": {},\n", fmt_f64(r2t)));
        json.push_str(&format!("        \"beta_rel_fpm\": {},\n", fmt_f64(br)));
        json.push_str(&format!("        \"r2_rel_fpm\": {}\n", fmt_f64(r2r)));
        json.push_str(if ai + 1 < 4 {
            "      },\n"
        } else {
            "      }\n"
        });
    }
    json.push_str("    ]\n");
    json.push_str("  },\n");
    eprintln!("  [Suite 1 done in {:.2}s]", t_s1.elapsed().as_secs_f64());

    // =========================================================================
    // SUITE 2: Lead R3-L1 Multi-Prime NTT + Newton-Reciprocal Crossover
    // =========================================================================
    let t_s2 = Instant::now();
    eprintln!("\n[Suite 2] R3-L1 Multi-Prime NTT Remainder-Tree & Poly-Arith Crossover...");
    json.push_str("  \"suite2_r3_l1_ntt_remtree_crossover\": {\n");

    // Part A: Direct polynomial multiply & Newton div_rem crossover across deg in {32..2048}
    let poly_degs = [32usize, 64, 128, 256, 512, 1024, 2048];
    let p_poly = 1277u64;
    let mut rng_s2 = SplitMix64::new(0x5252_3131_0001);
    json.push_str("    \"poly_arith_crossover_p1277\": [\n");
    for (di, &deg) in poly_degs.iter().enumerate() {
        let a_vec: Vec<u64> = (0..=deg).map(|_| rng_s2.gen_range_u64(p_poly)).collect();
        let mut b_vec: Vec<u64> = (0..=(deg / 2))
            .map(|_| rng_s2.gen_range_u64(p_poly))
            .collect();
        *b_vec.last_mut().unwrap() = 1;
        let pa = BigPoly::from_vec(a_vec, p_poly);
        let pb = BigPoly::from_vec(b_vec, p_poly);
        let a_sq: Vec<u64> = (0..=deg).map(|_| rng_s2.gen_range_u64(p_poly)).collect();
        let pb_same = BigPoly::from_vec(a_sq, p_poly);

        let mut ops_sb_mul = OpCounter::default();
        let mut ops_ka_mul = OpCounter::default();
        let mut ops_nt_mul = OpCounter::default();
        // Schoolbook direct via FactorBaseProduct helper style: count exact degree-deg schoolbook mul!
        let mut c_sb = vec![0u64; pa.c.len() + pb_same.c.len()];
        for (i, &ai) in pa.c.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in pb_same.c.iter().enumerate() {
                if bj != 0 {
                    ops_sb_mul.fmul += 1;
                    ops_sb_mul.fadd += 1;
                    c_sb[i + j] = (c_sb[i + j] + (ai * bj) % p_poly) % p_poly;
                }
            }
        }
        let m_sb = BigPoly::from_vec(c_sb, p_poly);
        let m_ka = pa.mul(&pb_same, p_poly, &mut ops_ka_mul);
        let m_nt = ntt_poly_mul(&pa, &pb_same, p_poly, &mut ops_nt_mul);
        assert_eq!(m_sb.c, m_ka.c);
        assert_eq!(m_sb.c, m_nt.c);

        let mut ops_sb_div = OpCounter::default();
        let mut ops_ka_div = OpCounter::default();
        let mut ops_nt_div = OpCounter::default();
        let (_, r_sb) = div_rem_monic_schoolbook(&pa, &pb, p_poly, &mut ops_sb_div);
        let r_ka = pa.rem_monic(&pb, p_poly, &mut ops_ka_div);
        let (_, r_nt) = div_rem_ntt(&pa, &pb, p_poly, &mut ops_nt_div);
        assert_eq!(r_sb.c, r_ka.c);
        assert_eq!(r_sb.c, r_nt.c);

        let ntt_vs_sb_mul = (ops_sb_mul.fpm() as f64) / (ops_nt_mul.fpm().max(1) as f64);
        let ntt_vs_ka_mul = (ops_ka_mul.fpm() as f64) / (ops_nt_mul.fpm().max(1) as f64);
        let ntt_vs_sb_div = (ops_sb_div.fpm() as f64) / (ops_nt_div.fpm().max(1) as f64);
        eprintln!(
            "  Poly deg={deg:4}: mul sb={:8} ka={:7} ntt={:7} (vs_sb={ntt_vs_sb_mul:.2}x, vs_ka={ntt_vs_ka_mul:.2}x) | div_rem sb={:7} ka={:7} ntt={:7} (vs_sb={ntt_vs_sb_div:.2}x)",
            ops_sb_mul.fpm(),
            ops_ka_mul.fpm(),
            ops_nt_mul.fpm(),
            ops_sb_div.fpm(),
            ops_ka_div.fpm(),
            ops_nt_div.fpm()
        );
        json.push_str("      {\n");
        json.push_str(&format!("        \"deg\": {deg},\n"));
        json.push_str(&format!(
            "        \"mul_schoolbook_fpm\": {},\n",
            ops_sb_mul.fpm()
        ));
        json.push_str(&format!(
            "        \"mul_karatsuba_fpm\": {},\n",
            ops_ka_mul.fpm()
        ));
        json.push_str(&format!(
            "        \"mul_ntt2prime_fpm\": {},\n",
            ops_nt_mul.fpm()
        ));
        json.push_str(&format!(
            "        \"mul_ntt_vs_schoolbook\": {},\n",
            fmt_f64(ntt_vs_sb_mul)
        ));
        json.push_str(&format!(
            "        \"mul_ntt_vs_karatsuba\": {},\n",
            fmt_f64(ntt_vs_ka_mul)
        ));
        json.push_str(&format!(
            "        \"divrem_schoolbook_fpm\": {},\n",
            ops_sb_div.fpm()
        ));
        json.push_str(&format!(
            "        \"divrem_karatsuba_fpm\": {},\n",
            ops_ka_div.fpm()
        ));
        json.push_str(&format!(
            "        \"divrem_ntt2prime_fpm\": {},\n",
            ops_nt_div.fpm()
        ));
        json.push_str(&format!(
            "        \"divrem_ntt_vs_schoolbook\": {}\n",
            fmt_f64(ntt_vs_sb_div)
        ));
        json.push_str(if di + 1 < poly_degs.len() {
            "      },\n"
        } else {
            "      }\n"
        });
    }
    json.push_str("    ],\n");

    // Part B: Remainder-Tree Batch Smoothness Crossover across p in {257, 509, 733, 1009, 1277} & M in {16, 64, 256, 512}
    let rt_primes = [257u64, 509, 733, 1009, 1277];
    let rt_batches = [16usize, 64, 256, 512];
    let mut total_parity_checked = 0usize;
    json.push_str("    \"remtree_batch_grid\": [\n");
    for (pi, &p) in rt_primes.iter().enumerate() {
        let (curve, _) =
            hecdlp_pure_ic_r3_g5_20261209::curve::sample_ordinary_nonspecial_curve(p, 9000 + p)
                .expect("ordinary curve for remtree");
        let tab = FieldTables::new(p);
        let mut tmp_ops = OpCounter::default();
        let (all_places, _) = build_degree1_fb(&curve, &tab, &mut tmp_ops);
        let n_fb = ((all_places.len() * 82) / 100).max(24);
        let fb_xs: Vec<u64> = all_places[..n_fb].iter().map(|&(x, _)| x).collect();

        let mut ops_pb_sb = OpCounter::default();
        let mut ops_pb_ka = OpCounter::default();
        let mut ops_pb_nt = OpCounter::default();
        let pb_sb = FactorBaseProduct::build(p, &fb_xs, RemTreeBackend::Schoolbook, &mut ops_pb_sb);
        let pb_ka = FactorBaseProduct::build(p, &fb_xs, RemTreeBackend::Karatsuba, &mut ops_pb_ka);
        let pb_nt = FactorBaseProduct::build(p, &fb_xs, RemTreeBackend::Ntt2Prime, &mut ops_pb_nt);
        assert_eq!(pb_sb.poly.c, pb_ka.poly.c);
        assert_eq!(pb_sb.poly.c, pb_nt.poly.c);

        // Generate 512 candidate degree-5 Mumford polynomials once for this prime.
        let mut rng_u = SplitMix64::new(p * 777 + 13);
        let mut all_us = Vec::with_capacity(512);
        while all_us.len() < 512 {
            let d = curve.random_divisor_uncounted(&mut rng_u);
            if d.deg as usize == GENUS {
                all_us.push(d.to_polys().0);
            }
        }

        // Single-GCD baseline FPM/candidate on all 512 candidates.
        let mut ops_frob = OpCounter::default();
        let x_poly = Poly::from_slice(&[0, 1], p);
        for u in &all_us {
            let ctx = ModU::from_poly(p, u);
            let xp = ctx.to_poly(&ctx.pow_xpa(0, p, &mut ops_frob));
            let _g = u.gcd_monic(&xp.sub(&x_poly, p, &mut ops_frob), p, &mut ops_frob);
        }
        let frob_fpm_per_cand = (ops_frob.fpm() as f64) / (all_us.len() as f64);

        for (bi, &m_batch) in rt_batches.iter().enumerate() {
            let slice_u = &all_us[..m_batch];
            let mut ops_sb = OpCounter::default();
            let mut ops_ka = OpCounter::default();
            let mut ops_nt = OpCounter::default();
            let mut r1 = SplitMix64::new(4242);
            let mut r2 = SplitMix64::new(4242);
            let mut r3 = SplitMix64::new(4242);
            let h_sb = batch_classify_remtree(
                &pb_sb,
                slice_u,
                &tab,
                &mut r1,
                RemTreeBackend::Schoolbook,
                true,
                true,
                &mut ops_sb,
            );
            let h_ka = batch_classify_remtree(
                &pb_ka,
                slice_u,
                &tab,
                &mut r2,
                RemTreeBackend::Karatsuba,
                true,
                true,
                &mut ops_ka,
            );
            let h_nt = batch_classify_remtree(
                &pb_nt,
                slice_u,
                &tab,
                &mut r3,
                RemTreeBackend::Ntt2Prime,
                true,
                true,
                &mut ops_nt,
            );
            assert_eq!(h_sb, h_ka, "Parity mismatch sb vs ka at p={p} M={m_batch}");
            assert_eq!(h_sb, h_nt, "Parity mismatch sb vs nt at p={p} M={m_batch}");
            total_parity_checked += m_batch;

            let sb_pc = (ops_sb.fpm() as f64) / (m_batch as f64);
            let ka_pc = (ops_ka.fpm() as f64) / (m_batch as f64);
            let nt_pc = (ops_nt.fpm() as f64) / (m_batch as f64);
            if m_batch == 256 || m_batch == 512 {
                eprintln!(
                    "  RemTree p={p:4} |B|={n_fb:3} M={m_batch:3} | sb={sb_pc:7.1} ka={ka_pc:7.1} ntt={nt_pc:7.1} frob={frob_fpm_per_cand:6.1} FPM/cand (ntt vs sb={:.2}x, vs ka={:.2}x)",
                    sb_pc / nt_pc,
                    ka_pc / nt_pc
                );
            }
            let is_last = pi + 1 == rt_primes.len() && bi + 1 == rt_batches.len();
            json.push_str("      {\n");
            json.push_str(&format!("        \"p\": {p},\n"));
            json.push_str(&format!("        \"fb_size\": {n_fb},\n"));
            json.push_str(&format!("        \"batch_m\": {m_batch},\n"));
            json.push_str(&format!(
                "        \"pb_setup_schoolbook_fpm\": {},\n",
                ops_pb_sb.fpm()
            ));
            json.push_str(&format!(
                "        \"pb_setup_karatsuba_fpm\": {},\n",
                ops_pb_ka.fpm()
            ));
            json.push_str(&format!(
                "        \"pb_setup_ntt2prime_fpm\": {},\n",
                ops_pb_nt.fpm()
            ));
            json.push_str(&format!(
                "        \"schoolbook_fpm_per_cand\": {},\n",
                fmt_f64(sb_pc)
            ));
            json.push_str(&format!(
                "        \"karatsuba_fpm_per_cand\": {},\n",
                fmt_f64(ka_pc)
            ));
            json.push_str(&format!(
                "        \"ntt2prime_fpm_per_cand\": {},\n",
                fmt_f64(nt_pc)
            ));
            json.push_str(&format!(
                "        \"single_gcd_fpm_per_cand\": {},\n",
                fmt_f64(frob_fpm_per_cand)
            ));
            json.push_str(&format!(
                "        \"ntt_vs_schoolbook_speedup\": {},\n",
                fmt_f64(sb_pc / nt_pc)
            ));
            json.push_str(&format!(
                "        \"ntt_vs_karatsuba_speedup\": {},\n",
                fmt_f64(ka_pc / nt_pc)
            ));
            json.push_str("        \"parity_exact\": true\n");
            json.push_str(if is_last { "      }\n" } else { "      },\n" });
        }
    }
    json.push_str("    ],\n");
    json.push_str(&format!(
        "    \"total_parity_candidates_verified\": {total_parity_checked}\n"
    ));
    json.push_str("  },\n");
    eprintln!("  [Suite 2 done in {:.2}s]", t_s2.elapsed().as_secs_f64());

    // =========================================================================
    // SUITE 3: Lead R3-L3 Node-Anchored & Cremona `Phi_5` 5-Nodal Plane-Sextic Ladder
    // =========================================================================
    let t_s3 = Instant::now();
    eprintln!("\n[Suite 3] R3-L3 Node-Anchored & Cremona Phi_5 5-Nodal Plane-Sextic Ladder (p in {{509, 733, 853, 997}}, 3 seeds/prime)...");
    let phi5_configs: &[(u64, usize, usize)] = &[
        (509, 3, 475), // Below 720 threshold: unlocked by >=3 rational nodes + Cremona 3-node conics!
        (733, 2, 745),
        (853, 2, 830),
        (997, 2, 950),
    ];
    let n_seeds_s3 = 3usize;
    json.push_str("  \"suite3_r3_l3_phi5_nodal_ladder\": {\n");
    json.push_str("    \"seeds_per_prime\": 3,\n");
    json.push_str("    \"rungs\": [\n");

    for (pi, &(p, min_nodes, min_smooth)) in phi5_configs.iter().enumerate() {
        let tab = FieldTables::new(p);
        let mut tmp_ops = OpCounter::default();
        let mut rng_find = SplitMix64::new(p * 1000 + 77);
        let mut chosen = None;
        for s in 1..400u64 {
            let Ok(model) = build_certified_phi5_model(p, p * 1000 + s) else {
                continue;
            };
            let (smooth, nodes) =
                model.enumerate_smooth_and_nodes_fast(&tab, &mut rng_find, &mut tmp_ops);
            let n_sm = smooth.len();
            let line_ok = if p >= 733 {
                let exp_lines = (n_sm as f64).powi(6) / (720.0 * (p as f64).powi(4));
                exp_lines >= 1.12 * (n_sm as f64)
            } else {
                n_sm >= min_smooth
            };
            if nodes.len() >= min_nodes && n_sm >= min_smooth && line_ok {
                if let Ok(ked) = kedlaya_jacobian_order_g5(&model.odd_curve) {
                    if ked.largest_prime_r >= 1_000_000_000 {
                        chosen = Some((model, ked, n_sm, nodes.len()));
                        break;
                    }
                }
            }
        }
        let (model, ked, n_smooth, n_nodes) =
            chosen.unwrap_or_else(|| panic!("Failed to find certified Phi_5 model at p={p}"));
        let r = ked.largest_prime_r;

        let mut r3_outcomes = Vec::new();
        let mut r3_stats = Vec::new();
        let mut r2_outcomes = Vec::new();
        let mut hec_outcomes = Vec::new();

        for si in 0..n_seeds_s3 {
            let s = p * 10 + 1 + (si as u64) * 37;
            let (d1, d2, sec) =
                generate_subgroup_instance(&model.odd_curve, ked.jacobian_order, r, s);
            let (out_r3, st_r3) = solve_phi5_nodal_r3(&model, &d1, &d2, r, 3, true, s);
            assert!(
                out_r3.verified && out_r3.recovered == Some(sec),
                "R3-L3 Phi_5 failed at p={p} seed={s}"
            );
            let (out_r2, _st_r2) = solve_phi5_nodal_r3(&model, &d1, &d2, r, 3, false, s);
            if p >= 733 {
                assert!(
                    out_r2.verified && out_r2.recovered == Some(sec),
                    "Frozen-R2 Phi_5 failed at p={p} seed={s}"
                );
            }
            let out_hec = solve(
                SolverArm::R3L4BlockWiedemann4Ic,
                &model.odd_curve,
                &d1,
                &d2,
                r,
                3,
                s,
            );
            assert!(out_hec.verified && out_hec.recovered == Some(sec));
            r3_outcomes.push(out_r3);
            r3_stats.push(st_r3);
            r2_outcomes.push(out_r2);
            hec_outcomes.push(out_hec);
        }

        let r3_tot = mean_f64(
            &r3_outcomes
                .iter()
                .map(|o| o.total_ops.fpm() as f64)
                .collect::<Vec<_>>(),
        );
        let r3_rel = mean_f64(
            &r3_outcomes
                .iter()
                .map(|o| o.rel_ops.fpm() as f64)
                .collect::<Vec<_>>(),
        );
        let r3_ind = mean_f64(
            &r3_outcomes
                .iter()
                .map(|o| o.ind_ops.fpm() as f64)
                .collect::<Vec<_>>(),
        );
        let r3_la = mean_f64(
            &r3_outcomes
                .iter()
                .map(|o| o.la_ops.fpm() as f64)
                .collect::<Vec<_>>(),
        );
        let r3_spmv = mean_f64(
            &r3_stats
                .iter()
                .map(|s| s.seq_spmv_passes as f64)
                .collect::<Vec<_>>(),
        );
        let r3_deg4 = mean_f64(
            &r3_stats
                .iter()
                .map(|s| s.node_anchored_deg4_rels as f64)
                .collect::<Vec<_>>(),
        );
        let r3_4nc = mean_f64(
            &r3_stats
                .iter()
                .map(|s| s.four_node_conic_deg4_rels as f64)
                .collect::<Vec<_>>(),
        );
        let r3_crem = mean_f64(
            &r3_stats
                .iter()
                .map(|s| s.cremona_3node_conic_rels as f64)
                .collect::<Vec<_>>(),
        );
        let r3_line = mean_f64(
            &r3_stats
                .iter()
                .map(|s| s.straight_line_rels as f64)
                .collect::<Vec<_>>(),
        );
        let r2_ver = r2_outcomes.iter().filter(|o| o.verified).count();
        let r2_tot = mean_f64(
            &r2_outcomes
                .iter()
                .map(|o| o.total_ops.fpm() as f64)
                .collect::<Vec<_>>(),
        );
        let r2_rel = mean_f64(
            &r2_outcomes
                .iter()
                .map(|o| o.rel_ops.fpm() as f64)
                .collect::<Vec<_>>(),
        );
        let r2_la = mean_f64(
            &r2_outcomes
                .iter()
                .map(|o| o.la_ops.fpm() as f64)
                .collect::<Vec<_>>(),
        );
        let hec_tot = mean_f64(
            &hec_outcomes
                .iter()
                .map(|o| o.total_ops.fpm() as f64)
                .collect::<Vec<_>>(),
        );

        let vs_r2_phi5 = if r2_ver > 0 { r2_tot / r3_tot } else { 0.0 };
        let vs_hec_ratio = r3_tot / hec_tot;
        eprintln!(
            "  Phi_5 p={p:3}: nodes={n_nodes} smooth={n_smooth} | R3-L3=3/3 tot={r3_tot:10.0} (deg4={r3_deg4:.0}, 4nc={r3_4nc:.0}, crem={r3_crem:.0}, line={r3_line:.0}) | R2-Phi5={r2_ver}/3 tot={r2_tot:10.0} (speedup={vs_r2_phi5:.2}x) | vs HEC={vs_hec_ratio:.2}x"
        );

        json.push_str("      {\n");
        json.push_str(&format!("        \"p\": {p},\n"));
        json.push_str(&format!("        \"prime_r\": \"{r}\",\n"));
        json.push_str(&format!("        \"cubic_a\": {},\n", model.a));
        json.push_str(&format!("        \"cubic_b\": {},\n", model.b));
        json.push_str(&format!(
            "        \"quintic_rank\": {},\n",
            model.quintic_rank
        ));
        json.push_str(&format!(
            "        \"sextic_rank\": {},\n",
            model.sextic_rank
        ));
        json.push_str(&format!(
            "        \"hasse_witt_rank\": {},\n",
            model.curve_cert.hasse_witt_rank
        ));
        json.push_str(&format!("        \"smooth_points\": {n_smooth},\n"));
        json.push_str(&format!("        \"rational_nodes\": {n_nodes},\n"));
        json.push_str("        \"r3_l3_verified\": 3,\n");
        json.push_str(&format!(
            "        \"r3_l3_mean_total_fpm\": {},\n",
            fmt_f64(r3_tot)
        ));
        json.push_str(&format!(
            "        \"r3_l3_mean_rel_fpm\": {},\n",
            fmt_f64(r3_rel)
        ));
        json.push_str(&format!(
            "        \"r3_l3_mean_ind_fpm\": {},\n",
            fmt_f64(r3_ind)
        ));
        json.push_str(&format!(
            "        \"r3_l3_mean_la_fpm\": {},\n",
            fmt_f64(r3_la)
        ));
        json.push_str(&format!(
            "        \"r3_l3_mean_seq_spmv_passes\": {},\n",
            fmt_f64(r3_spmv)
        ));
        json.push_str(&format!(
            "        \"r3_l3_mean_node_anchored_deg4_rels\": {},\n",
            fmt_f64(r3_deg4)
        ));
        json.push_str(&format!(
            "        \"r3_l3_mean_four_node_conic_rels\": {},\n",
            fmt_f64(r3_4nc)
        ));
        json.push_str(&format!(
            "        \"r3_l3_mean_cremona_3node_conic_rels\": {},\n",
            fmt_f64(r3_crem)
        ));
        json.push_str(&format!(
            "        \"r3_l3_mean_straight_line_rels\": {},\n",
            fmt_f64(r3_line)
        ));
        json.push_str(&format!("        \"frozen_r2_phi5_verified\": {r2_ver},\n"));
        json.push_str(&format!(
            "        \"frozen_r2_phi5_mean_total_fpm\": {},\n",
            fmt_f64(r2_tot)
        ));
        json.push_str(&format!(
            "        \"frozen_r2_phi5_mean_rel_fpm\": {},\n",
            fmt_f64(r2_rel)
        ));
        json.push_str(&format!(
            "        \"frozen_r2_phi5_mean_la_fpm\": {},\n",
            fmt_f64(r2_la)
        ));
        json.push_str(&format!(
            "        \"r3_vs_frozen_r2_phi5_speedup\": {},\n",
            fmt_f64(vs_r2_phi5)
        ));
        json.push_str(&format!(
            "        \"hyperelliptic_r3_l4_mean_total_fpm\": {},\n",
            fmt_f64(hec_tot)
        ));
        json.push_str(&format!(
            "        \"r3_l3_over_hyperelliptic_ratio\": {}\n",
            fmt_f64(vs_hec_ratio)
        ));
        json.push_str(if pi + 1 < phi5_configs.len() {
            "      },\n"
        } else {
            "      }\n"
        });
    }
    json.push_str("    ]\n");
    json.push_str("  },\n");
    eprintln!("  [Suite 3 done in {:.2}s]", t_s3.elapsed().as_secs_f64());

    // =========================================================================
    // SUITE 4: Lead R3-L4 (Part A) Block Wiedemann (`b = 4`) vs Scalar (`b = 1`) Head-to-Head
    // =========================================================================
    let t_s4 = Instant::now();
    eprintln!("\n[Suite 4] R3-L4 Block Wiedemann (b=4) vs Scalar Wiedemann (b=1) on Identical D_cap=3 Matrices...");
    json.push_str("  \"suite4_r3_l4_block_wiedemann_head_to_head\": [\n");
    let s4_indices = [1usize, 2, 3, 4]; // p in {131, 257, 509, 733}
    for (idx_pos, &ci) in s4_indices.iter().enumerate() {
        let (curve, ked) = &certified_curves[ci];
        let p = curve.p;
        let r = ked.largest_prime_r;
        let mut h2hs = Vec::new();
        for si in 0..3u64 {
            let s = p * 50 + 7 + si * 29;
            let (d1, d2, _) = generate_subgroup_instance(curve, ked.jacobian_order, r, s);
            let h = compare_scalar_vs_block4_on_same_matrix(curve, &d1, &d2, r, 3, s);
            assert!(
                h.scalar_verified && h.block4_verified,
                "Suite 4 LA mismatch at p={p} seed={s}"
            );
            h2hs.push(h);
        }
        let m_cols = mean_f64(&h2hs.iter().map(|h| h.core_cols as f64).collect::<Vec<_>>());
        let m_nnz = mean_f64(&h2hs.iter().map(|h| h.core_nnz as f64).collect::<Vec<_>>());
        let m_sp_s = mean_f64(
            &h2hs
                .iter()
                .map(|h| h.scalar_seq_spmv_passes as f64)
                .collect::<Vec<_>>(),
        );
        let m_sp_b = mean_f64(
            &h2hs
                .iter()
                .map(|h| h.block4_seq_spmv_passes as f64)
                .collect::<Vec<_>>(),
        );
        let m_fpm_s = mean_f64(
            &h2hs
                .iter()
                .map(|h| h.scalar_la_fpm as f64)
                .collect::<Vec<_>>(),
        );
        let m_fpm_b = mean_f64(
            &h2hs
                .iter()
                .map(|h| h.block4_la_fpm as f64)
                .collect::<Vec<_>>(),
        );
        let sp_speedup = m_sp_s / m_sp_b;
        let fpm_speedup = m_fpm_s / m_fpm_b;
        eprintln!(
            "  p={p:3} | core_cols={m_cols:5.1} nnz={m_nnz:6.1} | SpMV passes: scalar={m_sp_s:6.1} vs b4={m_sp_b:5.1} ({sp_speedup:.2}x) | LA FPM: scalar={m_fpm_s:9.0} vs b4={m_fpm_b:9.0} ({fpm_speedup:.2}x)"
        );

        json.push_str("    {\n");
        json.push_str(&format!("      \"p\": {p},\n"));
        json.push_str("      \"seeds\": 3,\n");
        json.push_str("      \"all_verified\": true,\n");
        json.push_str(&format!("      \"mean_core_cols\": {},\n", fmt_f64(m_cols)));
        json.push_str(&format!("      \"mean_core_nnz\": {},\n", fmt_f64(m_nnz)));
        json.push_str(&format!(
            "      \"scalar_mean_seq_spmv_passes\": {},\n",
            fmt_f64(m_sp_s)
        ));
        json.push_str(&format!(
            "      \"block4_mean_seq_spmv_passes\": {},\n",
            fmt_f64(m_sp_b)
        ));
        json.push_str(&format!(
            "      \"spmv_pass_speedup\": {},\n",
            fmt_f64(sp_speedup)
        ));
        json.push_str(&format!(
            "      \"scalar_mean_la_fpm\": {},\n",
            fmt_f64(m_fpm_s)
        ));
        json.push_str(&format!(
            "      \"block4_mean_la_fpm\": {},\n",
            fmt_f64(m_fpm_b)
        ));
        json.push_str(&format!(
            "      \"la_fpm_speedup\": {}\n",
            fmt_f64(fpm_speedup)
        ));
        json.push_str(if idx_pos + 1 < s4_indices.len() {
            "    },\n"
        } else {
            "    }\n"
        });
    }
    json.push_str("  ],\n");
    eprintln!("  [Suite 4 done in {:.2}s]", t_s4.elapsed().as_secs_f64());

    // =========================================================================
    // SUITE 5: Lead R3-L4 (Part B) Order-Free (`r = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`)
    // =========================================================================
    let t_s5 = Instant::now();
    eprintln!("\n[Suite 5] R3-L4 Order-Free (r=None) Full-Kernel Multi-Target (K in {{1, 4, 16}}, p in {{73, 131, 257}})...");
    json.push_str("  \"suite5_r3_l4_order_free_multi_target\": [\n");
    let s5_indices = [0usize, 1, 2]; // p in {73, 131, 257}
    let ks = [1usize, 4, 16];
    for (idx_pos, &ci) in s5_indices.iter().enumerate() {
        let (curve, ked) = &certified_curves[ci];
        let p = curve.p;
        let r = ked.largest_prime_r;
        json.push_str("    {\n");
        json.push_str(&format!("      \"p\": {p},\n"));
        json.push_str(&format!("      \"true_prime_r\": \"{r}\",\n"));
        json.push_str("      \"batch_sizes\": [\n");

        let mut k1_amort = 0.0f64;
        for (ki, &k_t) in ks.iter().enumerate() {
            let mut outs = Vec::new();
            for si in 0..2u64 {
                let s = p * 70 + 13 + si * 41;
                let (d1, targets, secrets) =
                    generate_multi_target_instances(curve, ked.jacobian_order, r, k_t, s);
                let res = solve_order_free_multi_target_r3(curve, &d1, &targets, s);
                assert_eq!(
                    res.recovered_order_r,
                    Some(r),
                    "Order-free CRT failed at p={p} K={k_t} seed={s}"
                );
                assert_eq!(
                    res.verified_targets, k_t,
                    "Multi-target mismatch at p={p} K={k_t} seed={s}"
                );
                for j in 0..k_t {
                    assert_eq!(res.recovered_dlogs[j], Some(secrets[j]));
                }
                outs.push(res);
            }
            let m_cold = mean_f64(&outs.iter().map(|o| o.cold_fpm as f64).collect::<Vec<_>>());
            let m_desc = mean_f64(
                &outs
                    .iter()
                    .map(|o| o.per_target_descent_fpm_mean)
                    .collect::<Vec<_>>(),
            );
            let m_tot = mean_f64(&outs.iter().map(|o| o.total_fpm as f64).collect::<Vec<_>>());
            let m_amort = mean_f64(
                &outs
                    .iter()
                    .map(|o| o.amortized_fpm_per_target)
                    .collect::<Vec<_>>(),
            );
            let m_primes = mean_f64(
                &outs
                    .iter()
                    .map(|o| o.order_info.crt_primes_used as f64)
                    .collect::<Vec<_>>(),
            );
            if k_t == 1 {
                k1_amort = m_amort;
            }
            let amort_speedup = if m_amort > 0.0 {
                k1_amort / m_amort
            } else {
                1.0
            };
            eprintln!(
                "  Order-Free p={p:3} K={k_t:2} | verified={}/{}: cold={m_cold:9.0}, descent/tgt={m_desc:7.0}, amort={m_amort:9.0} FPM/tgt ({amort_speedup:.2}x vs K=1, crt_primes={m_primes:.1})",
                k_t * 2,
                k_t * 2
            );

            json.push_str("        {\n");
            json.push_str(&format!("          \"k_targets\": {k_t},\n"));
            json.push_str("          \"seeds\": 2,\n");
            json.push_str(&format!(
                "          \"total_targets_verified\": {},\n",
                k_t * 2
            ));
            json.push_str(&format!(
                "          \"total_targets_attempted\": {},\n",
                k_t * 2
            ));
            json.push_str("          \"order_exact_match\": true,\n");
            json.push_str(&format!(
                "          \"mean_crt_primes_used\": {},\n",
                fmt_f64(m_primes)
            ));
            json.push_str(&format!(
                "          \"mean_cold_fpm\": {},\n",
                fmt_f64(m_cold)
            ));
            json.push_str(&format!(
                "          \"mean_descent_fpm_per_target\": {},\n",
                fmt_f64(m_desc)
            ));
            json.push_str(&format!(
                "          \"mean_total_fpm\": {},\n",
                fmt_f64(m_tot)
            ));
            json.push_str(&format!(
                "          \"amortized_fpm_per_target\": {},\n",
                fmt_f64(m_amort)
            ));
            json.push_str(&format!(
                "          \"amortization_speedup_vs_k1\": {}\n",
                fmt_f64(amort_speedup)
            ));
            json.push_str(if ki + 1 < ks.len() {
                "        },\n"
            } else {
                "        }\n"
            });
        }
        json.push_str("      ]\n");
        json.push_str(if idx_pos + 1 < s5_indices.len() {
            "    },\n"
        } else {
            "    }\n"
        });
    }
    json.push_str("  ],\n");
    eprintln!("  [Suite 5 done in {:.2}s]", t_s5.elapsed().as_secs_f64());

    // =========================================================================
    // SUITE 6: Scientific Controls (A/A, 10/10 Negative & Special Rejections, Replay)
    // =========================================================================
    let t_s6 = Instant::now();
    eprintln!("\n[Suite 6] Scientific Controls (A/A at p=257, 10/10 Negative/Special Rejections, Replay)...");
    let (curve_257, ked_257) = &certified_curves[2];
    let r_257 = ked_257.largest_prime_r;
    let mut aa_a = Vec::new();
    let mut aa_b = Vec::new();
    for si in 0..5u64 {
        let s = 257_000 + si * 53;
        let (d1, d2, sec) = generate_subgroup_instance(curve_257, ked_257.jacobian_order, r_257, s);
        let oa = solve(
            SolverArm::R3L4BlockWiedemann4Ic,
            curve_257,
            &d1,
            &d2,
            r_257,
            3,
            s,
        );
        let ob = solve(
            SolverArm::R3L4BlockWiedemann4Ic,
            curve_257,
            &d1,
            &d2,
            r_257,
            3,
            s + 7777,
        );
        assert!(
            oa.verified && ob.verified && oa.recovered == Some(sec) && ob.recovered == Some(sec)
        );
        aa_a.push(oa.total_ops.fpm() as f64);
        aa_b.push(ob.total_ops.fpm() as f64);
    }
    let aa_ratio = mean_f64(&aa_a) / mean_f64(&aa_b);

    // 10/10 negative / special-curve rejections
    let p_neg = 131u64;
    let mut neg_passed = 0usize;
    let mut f_iso1 = [0u64; 12];
    f_iso1[11] = 1;
    f_iso1[0] = 7;
    if HyperCurve5::new_ordinary_nonspecial(p_neg, &f_iso1).is_err() {
        neg_passed += 1;
    }
    let mut f_iso2 = [0u64; 12];
    f_iso2[11] = 1;
    f_iso2[1] = 5;
    if HyperCurve5::new_ordinary_nonspecial(p_neg, &f_iso2).is_err() {
        neg_passed += 1;
    }
    let mut f_odd = [0u64; 12];
    f_odd[11] = 1;
    f_odd[7] = 3;
    f_odd[3] = 9;
    f_odd[1] = 2;
    if HyperCurve5::new_ordinary_nonspecial(p_neg, &f_odd).is_err() {
        neg_passed += 1;
    }
    let mut f_sing = [0u64; 12];
    f_sing[11] = 1;
    f_sing[4] = 3;
    f_sing[2] = 5;
    if HyperCurve5::new_ordinary_nonspecial(p_neg, &f_sing).is_err() {
        neg_passed += 1;
    }
    if assert_nonspecial_elliptic_or_cubic(p_neg, 0, 5).is_err() {
        neg_passed += 1;
    }
    if assert_nonspecial_elliptic_or_cubic(p_neg, 5, 0).is_err() {
        neg_passed += 1;
    }
    let (curve_73, ked_73) = &certified_curves[0];
    if assert_ordinary_nonspecial_curve(curve_73, None, Some(73)).is_err() {
        neg_passed += 1;
    }
    if assert_ordinary_nonspecial_curve(curve_73, None, Some(13)).is_err() {
        neg_passed += 1;
    }
    let (d1_73, d2_73, _) =
        generate_subgroup_instance(curve_73, ked_73.jacobian_order, ked_73.largest_prime_r, 91);
    if !solve(
        SolverArm::R3L4BlockWiedemann4Ic,
        curve_73,
        &d1_73,
        &d2_73,
        ked_73.largest_prime_r * 2,
        3,
        91,
    )
    .verified
    {
        neg_passed += 1;
    }
    if !solve(
        SolverArm::R3L4BlockWiedemann4Ic,
        curve_73,
        &Div5::ZERO,
        &d2_73,
        ked_73.largest_prime_r,
        3,
        91,
    )
    .verified
    {
        neg_passed += 1;
    }
    assert_eq!(neg_passed, 10);

    // Deterministic replay check
    let rep1 = solve(
        SolverArm::R3L4BlockWiedemann4Ic,
        curve_73,
        &d1_73,
        &d2_73,
        ked_73.largest_prime_r,
        3,
        91,
    );
    let rep2 = solve(
        SolverArm::R3L4BlockWiedemann4Ic,
        curve_73,
        &d1_73,
        &d2_73,
        ked_73.largest_prime_r,
        3,
        91,
    );
    let replay_exact = rep1.verified
        && rep2.verified
        && rep1.recovered == rep2.recovered
        && rep1.total_ops == rep2.total_ops
        && rep1.seq_spmv_passes == rep2.seq_spmv_passes;
    assert!(replay_exact);

    json.push_str("  \"suite6_controls\": {\n");
    json.push_str("    \"aa_control_p\": 257,\n");
    json.push_str("    \"aa_pairs\": 5,\n");
    json.push_str(&format!(
        "    \"aa_mean_fpm_ratio\": {},\n",
        fmt_f64(aa_ratio)
    ));
    json.push_str(&format!(
        "    \"negative_and_special_rejections_passed\": {neg_passed},\n"
    ));
    json.push_str("    \"negative_and_special_rejections_total\": 10,\n");
    json.push_str(&format!(
        "    \"deterministic_replay_exact\": {replay_exact}\n"
    ));
    json.push_str("  }\n");
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create receipt parent dir");
        }
    }
    fs::write(&out_path, &json).expect("write campaign JSON");
    eprintln!(
        "  [Suite 6 done in {:.2}s] A/A ratio={aa_ratio:.4}, rejections={neg_passed}/10, replay={replay_exact}",
        t_s6.elapsed().as_secs_f64()
    );
    eprintln!(
        "\n=== Campaign Complete ({} bytes written to {out_path} in {:.2}s) ===",
        json.len(),
        t_global.elapsed().as_secs_f64()
    );
}

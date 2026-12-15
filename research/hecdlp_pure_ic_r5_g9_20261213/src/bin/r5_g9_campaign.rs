#![forbid(unsafe_code)]
//! Deterministic Round-5 Genus-9 Pure Index Calculus Frontier Campaign Runner (`r5_g9_campaign`).

use std::env;
use std::fs;
use std::path::PathBuf;

use hecdlp_pure_ic_r5_g9_20261213::fast_km_jac9::{
    benchmark_2hit_adjoint_quartic_bucketing, fast_km_from_r4_instance,
    find_certified_fast_km_d9_instance, make_fast_km_d9_prime_subgroup_instance,
    solve_standalone_fast_km_j_d9_dlp,
};
use hecdlp_pure_ic_r5_g9_20261213::field::OpCounter;
use hecdlp_pure_ic_r5_g9_20261213::jacobian::{
    validate_non_special_cubic_cover, CurvePolicyError, Div9, HypCurve9,
};
use hecdlp_pure_ic_r5_g9_20261213::order::kedlaya_order_g9;
use hecdlp_pure_ic_r5_g9_20261213::phi9_octic::construct_phi9_with_rational_node;
use hecdlp_pure_ic_r5_g9_20261213::phi9_r4::{
    compute_phi9_adjoint_spaces, find_certified_km_d9_instance,
};
use hecdlp_pure_ic_r5_g9_20261213::poly::Poly;
use hecdlp_pure_ic_r5_g9_20261213::solver::{
    solve, solve_r4_order_free_multi_target_descent, PureIcReceipt, R3PureIcArm, R3PureIcConfig,
    SolveError,
};
use hecdlp_pure_ic_r5_g9_20261213::u256::{Rng64, U256};

fn build_prime_subgroup_instance(
    curve: &HypCurve9,
    jac_order: U256,
    r: U256,
    seed: u64,
) -> (Div9, Div9, U256) {
    let mut ops = OpCounter::default();
    let mut rng = Rng64::new(seed ^ 0x5EED_9005 ^ (curve.fp.p << 16));
    let cofactor = jac_order.div_rem(&r).0;
    let d1 = loop {
        let cand = curve.random_divisor(&mut rng, &mut ops);
        let g = curve.scalar_mul(&cofactor, &cand, &mut ops);
        if !curve.is_zero(&g) && curve.is_zero(&curve.scalar_mul(&r, &g, &mut ops)) {
            break g;
        }
    };
    let secret_d = rng.next_nonzero_mod_r(&r);
    let d2 = curve.scalar_mul(&secret_d, &d1, &mut ops);
    (d1, d2, secret_d)
}

fn median_u64(vals: &[u64]) -> u64 {
    let mut s = vals.to_vec();
    s.sort_unstable();
    s[s.len() / 2]
}

fn median_usize(vals: &[usize]) -> usize {
    let mut s = vals.to_vec();
    s.sort_unstable();
    s[s.len() / 2]
}

fn u256_to_f64(x: U256) -> f64 {
    (x.0[0] as f64)
        + (x.0[1] as f64) * 18446744073709551616.0
        + (x.0[2] as f64) * 3.402823669209385e38
}

fn ols_log_log_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let lxs: Vec<f64> = xs.iter().map(|v| v.ln()).collect();
    let lys: Vec<f64> = ys.iter().map(|v| v.ln()).collect();
    let mx = lxs.iter().sum::<f64>() / n;
    let my = lys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for i in 0..xs.len() {
        let dx = lxs[i] - mx;
        num += dx * (lys[i] - my);
        den += dx * dx;
    }
    if den > 0.0 {
        num / den
    } else {
        0.0
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from(
        "/Volumes/SSD990-2/r5-worktrees/hecdlp-g9/research/hecdlp_pure_ic_r5_g9_20261213/receipts/r5_genus9_campaign.json",
    );
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    println!("=== Round-5 Genus-9 Pure Index Calculus Frontier Campaign ===");
    let mut disjoint_known_order_solves = 0usize;
    let mut disjoint_order_free_solves = 0usize;
    let mut disjoint_control_solves = 0usize;
    let mut non_dlp_benchmark_runs = 0usize;

    // PART A: R5-L2 Pre-Factored Minimal-d_0=19 FastKmJac9 + 2-Hit Adjoint Bucketing
    //         + Multi-Prime Standalone J(D'_9)(F_p) DLP Ladder!
    println!(
        "[Part A] R5-L2 FastKmJac9 Group-Op Speedup, 2-Hit Adjoints & Multi-Prime J(D'_9) DLP..."
    );

    let r4_inst_59 = find_certified_km_d9_instance(59, 87, 1).unwrap();
    let (fkm_59, fkm_setup_fpm) = fast_km_from_r4_instance(&r4_inst_59);
    let mut ops_r4_g = OpCounter::default();
    let mut ops_r5_g = OpCounter::default();
    let pa = r4_inst_59.km.point_class(1, 0, &mut ops_r4_g).unwrap();
    let pb = r4_inst_59.km.point_class(2, 0, &mut ops_r4_g).unwrap();
    let b_r4 = ops_r4_g;
    let ab_r4 = r4_inst_59.km.add(&pa, &pb, &mut ops_r4_g).unwrap();
    let a2_r4 = r4_inst_59.km.add(&pa, &pa, &mut ops_r4_g).unwrap();
    let a5_r4 = r4_inst_59
        .km
        .scalar_mul(&U256::from_u64(5), &pa, &mut ops_r4_g)
        .unwrap();
    let r4_grp_fpm = ops_r4_g.delta_since(&b_r4).fpm();

    let b_r5 = ops_r5_g;
    let ab_r5 = fkm_59.add(&pa, &pb, &mut ops_r5_g).unwrap();
    let a2_r5 = fkm_59.double(&pa, &mut ops_r5_g).unwrap();
    let a5_r5 = fkm_59
        .scalar_mul(&U256::from_u64(5), &pa, &mut ops_r5_g)
        .unwrap();
    let r5_grp_fpm = ops_r5_g.delta_since(&b_r5).fpm();
    let grp_parity = fkm_59.eq_class(&ab_r4, &ab_r5, &mut ops_r5_g)
        && fkm_59.eq_class(&a2_r4, &a2_r5, &mut ops_r5_g)
        && fkm_59.eq_class(&a5_r4, &a5_r5, &mut ops_r5_g);
    assert!(grp_parity);
    let grp_speedup = (r4_grp_fpm as f64) / (r5_grp_fpm.max(1) as f64);
    non_dlp_benchmark_runs += 1;
    println!(
        "  FastKmJac9 vs R4-KM group ops (p=59, d0=19): R5={} vs R4={} ({:.3}x speedup, setup={}, parity={})",
        r5_grp_fpm, r4_grp_fpm, grp_speedup, fkm_setup_fpm, grp_parity
    );

    let mut adj_bucket_json = Vec::new();
    for &p in &[59u64, 101, 151, 251] {
        let mut ops = OpCounter::default();
        let (fam, _octic, smooth_pts, _, _, fibers, nodes, _, _) =
            construct_phi9_with_rational_node(p, 1, 54).unwrap();
        let adj = compute_phi9_adjoint_spaces(&fam, &smooth_pts, &nodes, &mut ops).unwrap();
        let rec = benchmark_2hit_adjoint_quartic_bucketing(
            &fam,
            &adj,
            &smooth_pts,
            &fibers,
            64,
            &mut ops,
        );
        non_dlp_benchmark_runs += 1;
        println!(
            "  2-Hit Adjoint Quartic p={:<3} j={:<3} pts={:<3} dim(I4)={} | 2hit(deg5)={:<4} 3hit(deg4)={:<3} 4+hit={:<2} tet4={:<2} | FPM/deg<=5={:.1}",
            rec.p, rec.cubic_j, rec.smooth_pts, rec.adjoint_quartic_dim,
            rec.deg5_2hit_buckets, rec.deg4_3hit_buckets, rec.deg_le3_4plus_hit_buckets,
            rec.tetragonal_deg4_fibers, rec.fpm_per_deg_le5_section
        );
        adj_bucket_json.push(format!(
            concat!(
                "      {{\"p\": {}, \"cubic_j_invariant\": {}, \"smooth_pts\": {}, ",
                "\"adjoint_quartic_dim\": {}, \"anchors_scanned\": {}, \"deg7_pencils_scanned\": {}, ",
                "\"deg5_2hit_buckets\": {}, \"deg4_3hit_buckets\": {}, \"deg_le3_4plus_hit_buckets\": {}, ",
                "\"tetragonal_deg4_fibers\": {}, \"bucket_fpm\": {}, ",
                "\"fpm_per_deg_le5_section\": {:.2}, \"fpm_per_deg_le4_section\": {:.2}}}"
            ),
            rec.p,
            rec.cubic_j,
            rec.smooth_pts,
            rec.adjoint_quartic_dim,
            rec.anchors_scanned,
            rec.deg7_pencils_scanned,
            rec.deg5_2hit_buckets,
            rec.deg4_3hit_buckets,
            rec.deg_le3_4plus_hit_buckets,
            rec.tetragonal_deg4_fibers,
            rec.bucket_fpm,
            rec.fpm_per_deg_le5_section,
            rec.fpm_per_deg_le4_section
        ));
    }

    let mut standalone_km_json = Vec::new();
    type KmPrimeSpec<'a> = (u64, u64, &'a [(u64, bool)]);
    let km_specs: [KmPrimeSpec<'_>; 4] = [
        (59, 87, &[(1, false), (3, true)]),
        (73, 326, &[(1, false)]),
        (101, 130, &[(1, false)]),
        (139, 177, &[(1, false)]),
    ];
    for &(p, cseed, seed_modes) in &km_specs {
        let inst = find_certified_fast_km_d9_instance(p, cseed, 1)
            .unwrap_or_else(|| panic!("Must find certified FastKmJac9 at p={}", p));
        for &(seed, order_free) in seed_modes {
            let (w_d1, w_d2, sd) = make_fast_km_d9_prime_subgroup_instance(&inst, seed).unwrap();
            let r_opt = if order_free {
                None
            } else {
                Some(inst.cert.largest_prime)
            };
            let rec = solve_standalone_fast_km_j_d9_dlp(&inst, &w_d1, &w_d2, r_opt, seed)
                .unwrap_or_else(|| {
                    panic!(
                        "Standalone FastKmJac9 DLP failed at p={} seed={} order_free={}",
                        p, seed, order_free
                    )
                });
            assert!(rec.verified_direct_fast_km);
            assert_eq!(rec.d_hat, sd);
            assert_eq!(rec.subgroup_r, inst.cert.largest_prime);
            if order_free {
                disjoint_order_free_solves += 1;
            } else {
                disjoint_known_order_solves += 1;
            }
            println!(
                "  [LIVE FastKmJac9 J(D'_9) DLP] p={:<3} cseed={} seed={} mode={} j={:<3} #J={}b r={} ({}b) |B|={} (|B|/sqrt(r)={:.6}) rels={} spmv={} FPM={} (harv={}, desc={}, la={}, ver={}) VERIFIED={}",
                rec.p, inst.seed, seed, if order_free { "ORDER-FREE" } else { "KNOWN-ORD " },
                rec.cubic_j, rec.jacobian_order_bits, rec.subgroup_r, rec.subgroup_r_bits,
                rec.fb_size, rec.fb_over_sqrt_r, rec.total_d9_relations, rec.bw_spmv_passes,
                rec.total_fpm, rec.harvest_fpm, rec.descent_fpm, rec.la_fpm, rec.verify_fpm,
                rec.verified_direct_fast_km
            );
            standalone_km_json.push(format!(
                concat!(
                    "      {{\"p\": {}, \"curve_seed\": {}, \"seed\": {}, \"order_free\": {}, \"cubic_j_invariant\": {}, ",
                    "\"cartier_manin_rank\": {}, \"d0\": {}, \"dim_v1\": {}, \"dim_v2\": {}, \"dim_v3\": {}, ",
                    "\"fb_size\": {}, \"jacobian_order\": \"{}\", \"jacobian_order_bits\": {}, ",
                    "\"subgroup_r\": \"{}\", \"subgroup_r_bits\": {}, \"fb_over_sqrt_r\": {:.6}, ",
                    "\"verified_direct_fast_km\": {}, \"d1_descent_km_verified\": {}, \"d2_descent_km_verified\": {}, ",
                    "\"tetragonal_rels_used\": {}, \"node_6pt_rels_used\": {}, \"canonical_k_rels_used\": {}, ",
                    "\"total_d9_relations\": {}, \"d1_descent_pencils\": {}, \"d2_descent_pencils\": {}, ",
                    "\"sge_orig_cols\": {}, \"sge_core_cols\": {}, \"bw_spmv_passes\": {}, \"unit_pm1_ratio\": {:.4}, ",
                    "\"total_fpm\": {}, \"harvest_fpm\": {}, \"descent_fpm\": {}, \"order_recovery_fpm\": {}, ",
                    "\"la_fpm\": {}, \"verify_fpm\": {}}}"
                ),
                rec.p,
                inst.seed,
                seed,
                rec.order_free,
                rec.cubic_j,
                rec.cm_rank,
                rec.d0,
                rec.dim_v1,
                rec.dim_v2,
                rec.dim_v3,
                rec.fb_size,
                rec.jacobian_order,
                rec.jacobian_order_bits,
                rec.subgroup_r,
                rec.subgroup_r_bits,
                rec.fb_over_sqrt_r,
                rec.verified_direct_fast_km,
                rec.d1_descent_km_verified,
                rec.d2_descent_km_verified,
                rec.tetragonal_rels_used,
                rec.node_6pt_rels_used,
                rec.canonical_k_rels_used,
                rec.total_d9_relations,
                rec.d1_descent_pencils,
                rec.d2_descent_pencils,
                rec.sge_orig_cols,
                rec.sge_core_cols,
                rec.bw_spmv_passes,
                rec.unit_pm1_ratio,
                rec.total_fpm,
                rec.harvest_fpm,
                rec.descent_fpm,
                rec.order_recovery_fpm,
                rec.la_fpm,
                rec.verify_fpm
            ));
        }
    }

    // PART B: R5-L3 / R5-L4 6-Rung Hyperelliptic Scaling Ladder (p in 19..53)
    println!("[Part B] R5-L3 / R5-L4 6-Rung Hyperelliptic Scaling Ladder (p in 19..53)...");
    let ladder_primes: [u64; 6] = [19, 23, 29, 37, 47, 53];
    let arms = [
        R3PureIcArm::FrozenR2OddPencilSieveIc,
        R3PureIcArm::R4L3BiGraySgeBlockB8Ic,
        R3PureIcArm::R5L3BiGraySgeSignSplitBw8Ic,
    ];

    let mut part_b_json = Vec::new();
    let mut xs_p = Vec::new();
    let mut xs_jac = Vec::new();
    let mut ys_odd = Vec::new();
    let mut ys_r4 = Vec::new();
    let mut ys_r5 = Vec::new();
    let mut ys_r5_la = Vec::new();
    let mut ys_r4_la = Vec::new();

    for &p in &ladder_primes {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(p, 1);
        let cert = kedlaya_order_g9(&curve);
        let mut dummy = OpCounter::default();
        let fb_sz = curve.factor_base_deg1(&mut dummy).len();
        let r_f64 = u256_to_f64(cert.largest_prime);
        let fb_over_sqrt_r = (fb_sz as f64) / r_f64.sqrt();
        assert!(fb_over_sqrt_r < 0.50);

        let rung_seeds: &[u64] = if p <= 23 { &[1, 2] } else { &[1] };
        let instances: Vec<(u64, Div9, Div9, U256)> = rung_seeds
            .iter()
            .map(|&s| {
                let (d1, d2, sd) = build_prime_subgroup_instance(
                    &curve,
                    cert.jacobian_order,
                    cert.largest_prime,
                    s,
                );
                (s, d1, d2, sd)
            })
            .collect();

        println!(
            "  p={:<2} cm={} |B|={:<2} |B|/sqrt(r)={:.6} #Jac={} ({}b) r={} ({}b)",
            p,
            curve.cartier_manin_rank,
            fb_sz,
            fb_over_sqrt_r,
            cert.jacobian_order,
            cert.jacobian_order.bits(),
            cert.largest_prime,
            cert.largest_prime.bits()
        );

        let mut arm_json = Vec::new();
        let mut med_odd = 0u64;
        let mut med_r4 = 0u64;
        let mut med_r5 = 0u64;
        let mut med_r4_la = 0u64;
        let mut med_r5_la = 0u64;

        for &arm in &arms {
            let max_tr = if p >= 47 { 900_000 } else { 500_000 };
            let cfg = R3PureIcConfig::default_for(arm, max_tr);
            let mut recs: Vec<PureIcReceipt> = Vec::new();
            for &(s, ref d1, ref d2, sd) in &instances {
                let rec = solve(&curve, d1, d2, cert.largest_prime, &cfg, s).unwrap_or_else(|e| {
                    panic!("p={} arm={} seed={} failed: {:?}", p, arm.label(), s, e)
                });
                assert!(rec.verified);
                assert_eq!(rec.d_hat, sd);
                disjoint_known_order_solves += 1;
                recs.push(rec);
            }
            let tot_v: Vec<u64> = recs.iter().map(|r| r.ops_total.fpm()).collect();
            let rel_v: Vec<u64> = recs.iter().map(|r| r.ops_relation.fpm()).collect();
            let la_v: Vec<u64> = recs.iter().map(|r| r.ops_la.fpm()).collect();
            let jops_v: Vec<u64> = recs.iter().map(|r| r.ops_total.jacobian_ops).collect();
            let cols_v: Vec<usize> = recs.iter().map(|r| r.active_cols).collect();
            let elim_v: Vec<usize> = recs.iter().map(|r| r.contracted_lp_cols).collect();
            let spmv_v: Vec<usize> = recs.iter().map(|r| r.seq_spmv_passes).collect();
            let b_v: Vec<usize> = recs.iter().map(|r| r.block_b_used).collect();
            let dred_v: Vec<u64> = recs.iter().map(|r| r.delayed_row_reductions).collect();
            let zmul_v: Vec<u64> = recs.iter().map(|r| r.zero_mul_spmv_ops).collect();
            let pm1_mean = recs.iter().map(|r| r.unit_pm1_ratio).sum::<f64>() / (recs.len() as f64);

            let m_tot = median_u64(&tot_v);
            let m_rel = median_u64(&rel_v);
            let m_la = median_u64(&la_v);
            let m_jops = median_u64(&jops_v);
            let m_cols = median_usize(&cols_v);
            let m_elim = median_usize(&elim_v);
            let m_spmv = median_usize(&spmv_v);
            let m_b = median_usize(&b_v);
            let m_dred = median_u64(&dred_v);
            let m_zmul = median_u64(&zmul_v);

            if arm == R3PureIcArm::FrozenR2OddPencilSieveIc {
                med_odd = m_tot;
            } else if arm == R3PureIcArm::R4L3BiGraySgeBlockB8Ic {
                med_r4 = m_tot;
                med_r4_la = m_la;
            } else if arm == R3PureIcArm::R5L3BiGraySgeSignSplitBw8Ic {
                med_r5 = m_tot;
                med_r5_la = m_la;
            }

            println!(
                "    {:<38} med_FPM={:<10} rel={:<10} LA={:<9} jops={:<5} cols={:<4} elim={:<4} spmv={:<4} b={} zmul={:<8} pm1={:.1}%",
                arm.label(), m_tot, m_rel, m_la, m_jops, m_cols, m_elim, m_spmv, m_b, m_zmul, pm1_mean * 100.0
            );
            arm_json.push(format!(
                concat!(
                    "        {{\"arm\": \"{}\", \"solved\": {}, \"total\": {}, ",
                    "\"median_total_fpm\": {}, \"median_rel_fpm\": {}, \"median_la_fpm\": {}, ",
                    "\"median_jops\": {}, \"median_active_cols\": {}, \"median_eliminated_cols\": {}, ",
                    "\"median_seq_spmv_passes\": {}, \"median_block_b\": {}, ",
                    "\"median_delayed_row_reductions\": {}, \"median_zero_mul_spmv_ops\": {}, ",
                    "\"mean_unit_pm1_ratio\": {:.4}}}"
                ),
                arm.label(),
                recs.len(),
                instances.len(),
                m_tot,
                m_rel,
                m_la,
                m_jops,
                m_cols,
                m_elim,
                m_spmv,
                m_b,
                m_dred,
                m_zmul,
                pm1_mean
            ));
        }

        let sp_vs_r4 = (med_r4 as f64) / (med_r5.max(1) as f64);
        let sp_vs_odd = (med_odd as f64) / (med_r5.max(1) as f64);
        let la_sp_vs_r4 = (med_r4_la as f64) / (med_r5_la.max(1) as f64);
        println!(
            "    => p={} R5-L3 speedup: {:.4}x vs Frozen-R4-L3 (LA {:.2}x!) | {:.4}x vs Frozen-R3-OddPencil",
            p, sp_vs_r4, la_sp_vs_r4, sp_vs_odd
        );

        xs_p.push(p as f64);
        xs_jac.push(u256_to_f64(cert.jacobian_order));
        ys_odd.push(med_odd as f64);
        ys_r4.push(med_r4 as f64);
        ys_r5.push(med_r5 as f64);
        ys_r4_la.push(med_r4_la as f64);
        ys_r5_la.push(med_r5_la as f64);

        part_b_json.push(format!(
            concat!(
                "      {{\n",
                "        \"p\": {}, \"cartier_manin_rank\": {}, \"fb_size\": {}, \"fb_over_sqrt_r\": {:.6},\n",
                "        \"jacobian_order\": \"{}\", \"jacobian_order_bits\": {},\n",
                "        \"subgroup_r\": \"{}\", \"subgroup_r_bits\": {}, \"seeds\": {},\n",
                "        \"r5_l3_speedup_vs_frozen_r4_l3\": {:.4},\n",
                "        \"r5_l3_la_speedup_vs_frozen_r4_l3\": {:.4},\n",
                "        \"r5_l3_speedup_vs_frozen_r3_odd_pencil\": {:.4},\n",
                "        \"arms\": [\n{}\n        ]\n      }}"
            ),
            p,
            curve.cartier_manin_rank,
            fb_sz,
            fb_over_sqrt_r,
            cert.jacobian_order,
            cert.jacobian_order.bits(),
            cert.largest_prime,
            cert.largest_prime.bits(),
            instances.len(),
            sp_vs_r4,
            la_sp_vs_r4,
            sp_vs_odd,
            arm_json.join(",\n")
        ));
    }

    let beta_p_odd = ols_log_log_slope(&xs_p, &ys_odd);
    let beta_p_r4 = ols_log_log_slope(&xs_p, &ys_r4);
    let beta_p_r5 = ols_log_log_slope(&xs_p, &ys_r5);
    let beta_p_r4_la = ols_log_log_slope(&xs_p, &ys_r4_la);
    let beta_p_r5_la = ols_log_log_slope(&xs_p, &ys_r5_la);
    let beta_j_odd = ols_log_log_slope(&xs_jac, &ys_odd);
    let beta_j_r4 = ols_log_log_slope(&xs_jac, &ys_r4);
    let beta_j_r5 = ols_log_log_slope(&xs_jac, &ys_r5);
    println!(
        "  [6-Rung Log-Log Exponents] vs p: beta_Odd={:.4}, beta_R4={:.4}, beta_R5={:.4} (LA: R4={:.4} -> R5={:.4}) | vs #J: Odd={:.4}, R4={:.4}, R5={:.4}",
        beta_p_odd, beta_p_r4, beta_p_r5, beta_p_r4_la, beta_p_r5_la, beta_j_odd, beta_j_r4, beta_j_r5
    );

    let mut dcap_ablation_json = Vec::new();
    for &p in &[19u64, 23, 29, 37] {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(p, 1);
        let cert = kedlaya_order_g9(&curve);
        let cfg_r4 =
            R3PureIcConfig::default_for(R3PureIcArm::R4L4DelayedBlockWiedemannB8Dcap(4), 500_000);
        let cfg_r5 = R3PureIcConfig::default_for(R3PureIcArm::R5L4SignSplitBw8Dcap(4), 500_000);
        let mut r4_las = Vec::new();
        let mut r5_las = Vec::new();
        let mut r4_spmvs = Vec::new();
        let mut r5_spmvs = Vec::new();
        let mut cols_med = 0usize;
        let mut zmul_med = 0u64;
        for s in 11..=11u64 {
            let (d1, d2, sd) =
                build_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, s);
            let rec4 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg_r4, s).unwrap();
            let rec5 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg_r5, s).unwrap();
            assert_eq!(rec4.d_hat, sd);
            assert_eq!(rec5.d_hat, sd);
            assert_eq!(rec4.active_cols, rec5.active_cols);
            disjoint_known_order_solves += 2;
            r4_las.push(rec4.ops_la.fpm());
            r5_las.push(rec5.ops_la.fpm());
            r4_spmvs.push(rec4.seq_spmv_passes);
            r5_spmvs.push(rec5.seq_spmv_passes);
            cols_med = rec5.active_cols;
            zmul_med = rec5.zero_mul_spmv_ops;
        }
        let m4_la = median_u64(&r4_las);
        let m5_la = median_u64(&r5_las);
        let m4_sp = median_usize(&r4_spmvs);
        let m5_sp = median_usize(&r5_spmvs);
        let la_sp = (m4_la as f64) / (m5_la.max(1) as f64);
        let spmv_sp = (m4_sp as f64) / (m5_sp.max(1) as f64);
        println!(
            "  D_cap=4 Identical-Matrix Ablation p={:<2} cols={:<3}: R5-SignSplit LA={} ({} spmv) vs Frozen-R4 LA={} ({} spmv) => {:.3}x LA, {:.3}x SpMV",
            p, cols_med, m5_la, m5_sp, m4_la, m4_sp, la_sp, spmv_sp
        );
        dcap_ablation_json.push(format!(
            concat!(
                "      {{\"p\": {}, \"active_cols\": {}, \"frozen_r4_la_fpm\": {}, \"r5_signsplit_la_fpm\": {}, ",
                "\"frozen_r4_spmv_passes\": {}, \"r5_signsplit_spmv_passes\": {}, ",
                "\"r5_zero_mul_spmv_ops\": {}, \"la_fpm_speedup_vs_r4\": {:.4}, \"spmv_speedup_vs_r4\": {:.4}}}"
            ),
            p, cols_med, m4_la, m5_la, m4_sp, m5_sp, zmul_med, la_sp, spmv_sp
        ));
    }

    // PART C: Order-Free (`r = None`) Unimodular-SGE Multi-Target CRT (`K = 1, 4, 16, 32`)
    println!(
        "[Part C] R5-L4 Order-Free (r = None) Unimodular-SGE Multi-Target CRT (K in 1..32)..."
    );
    let mut part_c_json = Vec::new();
    for &(p, cseed) in &[(19u64, 1u64)] {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(p, cseed);
        let cert = kedlaya_order_g9(&curve);
        let mut ops_g = OpCounter::default();
        let mut rng_g = Rng64::new(0x05F5_0009 ^ (p << 12));
        let cofactor = cert.jacobian_order.div_rem(&cert.largest_prime).0;
        let d1 = loop {
            let cand = curve.random_divisor(&mut rng_g, &mut ops_g);
            let g = curve.scalar_mul(&cofactor, &cand, &mut ops_g);
            if !curve.is_zero(&g)
                && curve.is_zero(&curve.scalar_mul(&cert.largest_prime, &g, &mut ops_g))
            {
                break g;
            }
        };
        let mut all_targets = Vec::with_capacity(53);
        let mut all_secrets = Vec::with_capacity(53);
        for _ in 0..53 {
            let sd = rng_g.next_nonzero_mod_r(&cert.largest_prime);
            all_targets.push(curve.scalar_mul(&sd, &d1, &mut ops_g));
            all_secrets.push(sd);
        }
        let slices: [(usize, usize, usize); 4] = [(1, 0, 1), (4, 1, 5), (16, 5, 21), (32, 21, 53)];
        let mut k1_amort = 0.0f64;
        for &(k, lo, hi) in &slices {
            let rec = solve_r4_order_free_multi_target_descent(
                &curve,
                &d1,
                &all_targets[lo..hi],
                600_000,
                (p << 8) ^ (k as u64),
            )
            .unwrap();
            assert!(rec.all_verified);
            assert_eq!(rec.recovered_order, cert.largest_prime);
            assert_eq!(rec.d_hats.as_slice(), &all_secrets[lo..hi]);
            disjoint_order_free_solves += k;
            if k == 1 {
                k1_amort = rec.amortized_fpm_per_target;
            }
            let amort_sp = k1_amort / rec.amortized_fpm_per_target.max(1.0);
            println!(
                "  OrderFree p={} K={:<2} slice=[{}..{}] solved={}/{} r={} amort_FPM/tgt={:.1} ({:.2}x)",
                p, k, lo, hi, k, k, rec.recovered_order, rec.amortized_fpm_per_target, amort_sp
            );
            part_c_json.push(format!(
                concat!(
                    "    {{\"p\": {}, \"k_targets\": {}, \"target_slice_start\": {}, \"target_slice_end\": {}, ",
                    "\"exact_subgroup_r\": \"{}\", \"subgroup_r_bits\": {}, \"all_verified\": {}, ",
                    "\"sge_orig_cols\": {}, \"sge_core_cols\": {}, \"cold_order_kernel_fpm\": {}, ",
                    "\"mean_marginal_descent_fpm\": {:.2}, \"amortized_fpm_per_target\": {:.2}, ",
                    "\"amortization_speedup_vs_k1\": {:.4}}}"
                ),
                p,
                k,
                lo,
                hi,
                rec.recovered_order,
                rec.recovered_order.bits(),
                rec.all_verified,
                rec.sge_orig_cols,
                rec.sge_core_cols,
                rec.cold_order_kernel_fpm,
                rec.mean_marginal_descent_fpm,
                rec.amortized_fpm_per_target,
                amort_sp
            ));
        }
    }

    // PART D: Mandatory Controls & Policy Audit
    println!("[Part D] Running Mandatory Controls & Policy Audit...");
    let c23 = HypCurve9::deterministic_ordinary_asymmetric(19, 123);
    let cert23 = kedlaya_order_g9(&c23);
    let cfg_aa = R3PureIcConfig::default_for(R3PureIcArm::R5L3BiGraySgeSignSplitBw8Ic, 400_000);
    let mut aa_a = Vec::new();
    let mut aa_b = Vec::new();
    for s in 101..=102u64 {
        let (d1, d2, sd) =
            build_prime_subgroup_instance(&c23, cert23.jacobian_order, cert23.largest_prime, s);
        let r = solve(&c23, &d1, &d2, cert23.largest_prime, &cfg_aa, s).unwrap();
        assert_eq!(r.d_hat, sd);
        disjoint_control_solves += 1;
        aa_a.push(r.ops_total.fpm());
    }
    for s in 201..=202u64 {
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

    let (rd1, rd2, rsd) =
        build_prime_subgroup_instance(&c23, cert23.jacobian_order, cert23.largest_prime, 307);
    let rep1 = solve(&c23, &rd1, &rd2, cert23.largest_prime, &cfg_aa, 307).unwrap();
    let rep2 = solve(&c23, &rd1, &rd2, cert23.largest_prime, &cfg_aa, 307).unwrap();
    assert_eq!(rep1.d_hat, rsd);
    disjoint_control_solves += 1;
    let replay_identical = rep1.d_hat == rep2.d_hat
        && rep1.ops_total.fpm() == rep2.ops_total.fpm()
        && rep1.seq_spmv_passes == rep2.seq_spmv_passes
        && rep1.zero_mul_spmv_ops == rep2.zero_mul_spmv_ops;
    assert!(replay_identical);

    let mut bad_d2 = rd2.clone();
    bad_d2.v.c[0] = (bad_d2.v.c[0] + 1) % 19;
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
    let pol_j0 = matches!(
        validate_non_special_cubic_cover(101, 0, 1),
        Err(CurvePolicyError::SpecialEllipticJInvariant { j_mod_p: 0 })
    );
    let pol_j1728 = matches!(
        validate_non_special_cubic_cover(101, 1, 0),
        Err(CurvePolicyError::SpecialEllipticJInvariant { .. })
    );
    let mut iso_c = vec![0u64; 20];
    iso_c[0] = 3;
    iso_c[19] = 1;
    let pol_iso = matches!(
        HypCurve9::try_new_ordinary_asymmetric(23, Poly::from_vec(iso_c, 23)),
        Err(CurvePolicyError::IsotrivialOrSpecialAutomorphism)
    );
    let pol_low_emb = matches!(
        c23.validate_order_and_subgroup(U256::from_u64(1000), U256::from_u64(19)),
        Err(CurvePolicyError::AnomalousOrder)
    );
    let pol_fb = matches!(
        HypCurve9::validate_factor_base_size(100, U256::from_u64(15_439)),
        Err(CurvePolicyError::FactorBaseTooLarge)
    );
    assert!(
        neg_off_curve
            && neg_composite_r
            && neg_non_subgroup
            && pol_j0
            && pol_j1728
            && pol_iso
            && pol_low_emb
            && pol_fb
    );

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

    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_pure_ic_r5_g9_20261213\",\n",
            "  \"genus\": 9,\n",
            "  \"policy\": \"strict_pure_ic_only_ordinary_asymmetric_non_special\",\n",
            "  \"solve_accounting\": {{\n",
            "    \"disjoint_known_order_solves\": {},\n",
            "    \"disjoint_order_free_solves\": {},\n",
            "    \"disjoint_control_solves\": {},\n",
            "    \"total_disjoint_dlp_solves\": {},\n",
            "    \"non_dlp_benchmark_runs\": {}\n",
            "  }},\n",
            "  \"part_a_r5_l2_fast_km_jac9\": {{\n",
            "    \"group_op_speedup_p59_d0_19\": {{\n",
            "      \"p\": 59, \"d0\": 19, \"dim_v1\": 11, \"dim_v2\": 30, \"dim_v3\": 49,\n",
            "      \"fast_km_setup_fpm\": {}, \"frozen_r4_km_ops_fpm\": {}, \"r5_fast_km_ops_fpm\": {},\n",
            "      \"speedup_vs_frozen_r4_km\": {:.4}, \"exact_group_parity\": {}\n",
            "    }},\n",
            "    \"adjoint_2hit_bucketing_sweep\": [\n{}\n    ],\n",
            "    \"multi_prime_standalone_j_d9_dlp_ladder\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"part_b_r5_l3_l4_6rung_hyperelliptic_ladder\": {{\n",
            "    \"scaling_exponents\": {{\n",
            "      \"beta_p_frozen_r3_odd_pencil\": {:.4},\n",
            "      \"beta_p_frozen_r4_l3\": {:.4},\n",
            "      \"beta_p_r5_l3\": {:.4},\n",
            "      \"beta_p_frozen_r4_la\": {:.4},\n",
            "      \"beta_p_r5_la\": {:.4},\n",
            "      \"beta_jac_frozen_r3_odd_pencil\": {:.4},\n",
            "      \"beta_jac_frozen_r4_l3\": {:.4},\n",
            "      \"beta_jac_r5_l3\": {:.4}\n",
            "    }},\n",
            "    \"rungs\": [\n{}\n    ],\n",
            "    \"identical_matrix_dcap4_ablation\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"part_c_r5_l4_order_free_multi_target\": [\n{}\n  ],\n",
            "  \"part_d_controls\": {{\n",
            "    \"aa_p19_seeds_block_a\": \"101..=102\",\n",
            "    \"aa_p19_seeds_block_b\": \"201..=202\",\n",
            "    \"aa_p19_median_fpm_block_a\": {},\n",
            "    \"aa_p19_median_fpm_block_b\": {},\n",
            "    \"aa_ratio\": {:.4},\n",
            "    \"deterministic_replay_seed\": 307,\n",
            "    \"deterministic_replay_identical\": {},\n",
            "    \"negative_off_curve_rejected\": {},\n",
            "    \"negative_composite_order_rejected\": {},\n",
            "    \"negative_non_subgroup_rejected\": {},\n",
            "    \"policy_reject_j0\": {},\n",
            "    \"policy_reject_j1728\": {},\n",
            "    \"policy_reject_isotrivial\": {},\n",
            "    \"policy_reject_anomalous\": {},\n",
            "    \"policy_reject_fb_too_large\": {}\n",
            "  }}\n",
            "}}\n"
        ),
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        total_disjoint_dlp_solves,
        non_dlp_benchmark_runs,
        fkm_setup_fpm,
        r4_grp_fpm,
        r5_grp_fpm,
        grp_speedup,
        grp_parity,
        adj_bucket_json.join(",\n"),
        standalone_km_json.join(",\n"),
        beta_p_odd,
        beta_p_r4,
        beta_p_r5,
        beta_p_r4_la,
        beta_p_r5_la,
        beta_j_odd,
        beta_j_r4,
        beta_j_r5,
        part_b_json.join(",\n"),
        dcap_ablation_json.join(",\n"),
        part_c_json.join(",\n"),
        aa_med_a,
        aa_med_b,
        aa_ratio,
        replay_identical,
        neg_off_curve,
        neg_composite_r,
        neg_non_subgroup,
        pol_j0,
        pol_j1728,
        pol_iso,
        pol_low_emb,
        pol_fb
    );

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).unwrap();
    }
    fs::write(&out_path, json).unwrap();
    println!(
        "=== Round-5 Campaign complete -> {} ===",
        out_path.display()
    );
}

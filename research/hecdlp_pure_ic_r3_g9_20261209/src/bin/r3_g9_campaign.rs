//! Round-3 Genus-9 Pure Index Calculus Campaign Runner (`r3_g9_campaign`).
//! Supports `--out <path>` and emits strictly deterministic, timestamp-free JSON receipts!

use std::env;
use std::fs;
use std::path::{Path, PathBuf};

use hecdlp_pure_ic_r3_g9_20261209::field::OpCounter;
use hecdlp_pure_ic_r3_g9_20261209::jacobian::{
    validate_non_special_cubic_cover, CurvePolicyError, Div9, HypCurve9, DEG_F, GENUS,
};
use hecdlp_pure_ic_r3_g9_20261209::ntt::benchmark_ntt_vs_schoolbook_crossover;
use hecdlp_pure_ic_r3_g9_20261209::order::kedlaya_order_g9;
use hecdlp_pure_ic_r3_g9_20261209::phi9_octic::{
    construct_phi9_with_rational_node, run_phi9_node_pencil_benchmark, solve_phi9_node_octic_dlp,
    KhuriMakdisiJac9,
};
use hecdlp_pure_ic_r3_g9_20261209::poly::Poly;
use hecdlp_pure_ic_r3_g9_20261209::solver::{
    solve, solve_order_free_multi_target_descent, PureIcReceipt, R3PureIcArm, R3PureIcConfig,
    SolveError,
};
use hecdlp_pure_ic_r3_g9_20261209::u256::{Rng64, U256};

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

fn json_escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

struct ArmSummary {
    arm_label: String,
    solved: usize,
    total: usize,
    median_total_fpm: u64,
    mean_total_fpm: f64,
    median_jops: u64,
    median_la_fpm: u64,
    median_trials: u64,
    median_rels: u64,
    median_active_cols: u64,
    median_active_nnz: u64,
    median_max_row_wt: u64,
    median_contracted_lp: u64,
    median_seq_spmv_passes: u64,
    gray_step_fmuls_total: u64,
    gray_step_fadds_per_fb: f64,
    gray_max_residual_deg: usize,
}

fn summarize_arm(label: &str, recs: &[PureIcReceipt], total: usize) -> ArmSummary {
    let fpms: Vec<u64> = recs.iter().map(|r| r.ops_total.fpm()).collect();
    let jops: Vec<u64> = recs.iter().map(|r| r.ops_total.jacobian_ops).collect();
    let la_fpms: Vec<u64> = recs.iter().map(|r| r.ops_la.fpm()).collect();
    let trials: Vec<u64> = recs.iter().map(|r| r.trials).collect();
    let rels: Vec<u64> = recs.iter().map(|r| r.relations_collected as u64).collect();
    let acols: Vec<u64> = recs.iter().map(|r| r.active_cols as u64).collect();
    let annz: Vec<u64> = recs.iter().map(|r| r.active_nnz as u64).collect();
    let maxwt: Vec<u64> = recs.iter().map(|r| r.max_row_weight as u64).collect();
    let clp: Vec<u64> = recs.iter().map(|r| r.contracted_lp_cols as u64).collect();
    let spmv: Vec<u64> = recs.iter().map(|r| r.seq_spmv_passes as u64).collect();

    let mut g_fmuls = 0u64;
    let mut g_fadds = 0u64;
    let mut g_updates = 0u64;
    let mut g_max_deg = 0usize;
    for r in recs {
        if let Some(gm) = r.gray_metrics {
            g_fmuls += gm.sieve_update_fmuls;
            g_fadds += gm.sieve_update_fadds;
            g_updates += gm.sieve_fb_updates;
            g_max_deg = g_max_deg.max(gm.max_tested_residual_deg);
        }
    }

    ArmSummary {
        arm_label: label.to_string(),
        solved: recs.len(),
        total,
        median_total_fpm: median_u64(&fpms),
        mean_total_fpm: mean_f64(&fpms),
        median_jops: median_u64(&jops),
        median_la_fpm: median_u64(&la_fpms),
        median_trials: median_u64(&trials),
        median_rels: median_u64(&rels),
        median_active_cols: median_u64(&acols),
        median_active_nnz: median_u64(&annz),
        median_max_row_wt: median_u64(&maxwt),
        median_contracted_lp: median_u64(&clp),
        median_seq_spmv_passes: median_u64(&spmv),
        gray_step_fmuls_total: g_fmuls,
        gray_step_fadds_per_fb: if g_updates > 0 {
            (g_fadds as f64) / (g_updates as f64)
        } else {
            0.0
        },
        gray_max_residual_deg: g_max_deg,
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
        .join("r3_genus9_campaign.json")
}

fn main() {
    let out_path = parse_out_path();
    println!("=== Round-3 Genus-9 Pure Index Calculus Frontier Campaign ===");

    // -------------------------------------------------------------------------
    // PART A: R3-L1 Multi-Prime NTT + Newton-Reciprocal Remainder-Tree Crossover
    // -------------------------------------------------------------------------
    println!("[Part A] R3-L1 Multi-Prime NTT + Newton-Reciprocal Remainder-Tree Crossover...");
    let mut part_a_json = Vec::new();
    for &p in &[101u64, 257, 521, 1009] {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(p, 500 + p);
        let pts = benchmark_ntt_vs_schoolbook_crossover(&curve, 512, &[16, 64, 256, 512], 700 + p);
        let mut pts_json = Vec::new();
        for pt in &pts {
            println!(
                "  p={:<4} |B|={:<3} M={:<3} parity={}/{} hits={:<3} NTT={:<8.2} SB={:<9.2} FrobB2={:<7.2} NTT/SB={:.2}x",
                pt.p,
                pt.fb_size,
                pt.batch_m,
                pt.parity_matches,
                pt.total_candidates,
                pt.smooth_hits,
                pt.ntt_fpm_per_cand,
                pt.schoolbook_fpm_per_cand,
                pt.frozen_r2_b2_fpm_per_cand,
                pt.speedup_vs_schoolbook
            );
            pts_json.push(format!(
                concat!(
                    "        {{\"batch_m\": {}, \"total_candidates\": {}, \"parity_matches\": {}, ",
                    "\"smooth_hits\": {}, \"ntt_setup_fpm\": {}, \"schoolbook_setup_fpm\": {}, ",
                    "\"ntt_fpm_per_cand\": {:.3}, \"schoolbook_fpm_per_cand\": {:.3}, ",
                    "\"frozen_r2_quad2lp_fpm_per_cand\": {:.3}, \"frozen_r2_b2_fpm_per_cand\": {:.3}, ",
                    "\"speedup_vs_schoolbook\": {:.4}, \"speedup_vs_frobenius_b2\": {:.4}}}"
                ),
                pt.batch_m,
                pt.total_candidates,
                pt.parity_matches,
                pt.smooth_hits,
                pt.ntt_setup_fpm,
                pt.schoolbook_setup_fpm,
                pt.ntt_fpm_per_cand,
                pt.schoolbook_fpm_per_cand,
                pt.frozen_r2_quad2lp_fpm_per_cand,
                pt.frozen_r2_b2_fpm_per_cand,
                pt.speedup_vs_schoolbook,
                pt.speedup_vs_frobenius_b2
            ));
        }
        part_a_json.push(format!(
            "    {{\"p\": {}, \"fb_size\": {}, \"sweep\": [\n{}\n    ]}}",
            p,
            pts[0].fb_size,
            pts_json.join(",\n")
        ));
    }

    // -------------------------------------------------------------------------
    // PART B: R3-L2 (Fused Split-Even Gray-Code Padé) & R3-L4 (Block Wiedemann b=4)
    //         Multi-Rung General Ordinary Asymmetric IC-vs-IC Ladder
    // -------------------------------------------------------------------------
    println!("[Part B] R3-L2 & R3-L4 Multi-Rung General Ordinary Asymmetric IC-vs-IC Ladder...");
    let ladder_primes: [u64; 5] = [19, 23, 29, 37, 47];
    let seeds_per_rung = 5usize;
    let arms: Vec<R3PureIcArm> = vec![
        R3PureIcArm::FrozenR2OddPencilSieveIc,
        R3PureIcArm::FrozenR2SplitEvenPadeIc,
        R3PureIcArm::FrozenR2ScalarWiedemannDcap(4),
        R3PureIcArm::R3L2FusedEvenPadeGraySieveIc,
        R3PureIcArm::R3L4BlockWiedemannB4Dcap(4),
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

        println!(
            "  p={p}, cm_rank={}, |B|={}, #Jac={} ({}b), r={} ({}b)",
            curve.cartier_manin_rank,
            fb.len(),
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
        for &arm in &arms {
            let cfg = R3PureIcConfig::default_for(arm, 600_000);
            let mut recs = Vec::new();
            for &(s, (ref d1, ref d2, secret_d)) in &instances {
                let rec = solve(&curve, d1, d2, cert.largest_prime, &cfg, s)
                    .unwrap_or_else(|e| panic!("p={p} arm={:?} seed={s} failed: {:?}", arm, e));
                assert!(rec.verified && rec.d_hat == secret_d);
                recs.push(rec);
            }
            let sum = summarize_arm(&arm.label(), &recs, seeds_per_rung);
            println!(
                "    {:<36} solved={}/{} med_FPM={:<10} med_jops={:<6} med_LA={:<9} cols={:<4} spmv={:<4}",
                sum.arm_label,
                sum.solved,
                sum.total,
                sum.median_total_fpm,
                sum.median_jops,
                sum.median_la_fpm,
                sum.median_active_cols,
                sum.median_seq_spmv_passes
            );
            arm_jsons.push(format!(
                concat!(
                    "        {{\"arm\": \"{}\", \"solved\": {}, \"total\": {}, ",
                    "\"median_total_fpm\": {}, \"mean_total_fpm\": {:.2}, ",
                    "\"median_jops\": {}, \"median_la_fpm\": {}, \"median_trials\": {}, ",
                    "\"median_rels\": {}, \"median_active_cols\": {}, \"median_active_nnz\": {}, ",
                    "\"median_max_row_weight\": {}, \"median_contracted_lp_cols\": {}, ",
                    "\"median_seq_spmv_passes\": {}, \"gray_step_fmuls_total\": {}, ",
                    "\"gray_step_fadds_per_fb\": {:.4}, \"gray_max_residual_deg\": {}}}"
                ),
                json_escape(&sum.arm_label),
                sum.solved,
                sum.total,
                sum.median_total_fpm,
                sum.mean_total_fpm,
                sum.median_jops,
                sum.median_la_fpm,
                sum.median_trials,
                sum.median_rels,
                sum.median_active_cols,
                sum.median_active_nnz,
                sum.median_max_row_wt,
                sum.median_contracted_lp,
                sum.median_seq_spmv_passes,
                sum.gray_step_fmuls_total,
                sum.gray_step_fadds_per_fb,
                sum.gray_max_residual_deg
            ));
        }

        part_b_json.push(format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"cartier_manin_rank\": {},\n",
                "      \"fb_size\": {},\n",
                "      \"jacobian_order\": \"{}\",\n",
                "      \"jacobian_order_bits\": {},\n",
                "      \"subgroup_r\": \"{}\",\n",
                "      \"subgroup_r_bits\": {},\n",
                "      \"seeds\": {},\n",
                "      \"arms\": [\n{}\n      ]\n",
                "    }}"
            ),
            p,
            curve.cartier_manin_rank,
            fb.len(),
            cert.jacobian_order,
            cert.jacobian_order.bits(),
            cert.largest_prime,
            cert.largest_prime.bits(),
            seeds_per_rung,
            arm_jsons.join(",\n")
        ));
    }

    // -------------------------------------------------------------------------
    // PART C: R3-L3 Node-Anchored Phi_9 12-Nodal Plane-Octic Line-Pencil Sieve +
    //         Khuri–Makdisi J(D'_9) Certification & Live Coordinate-Only DLP
    // -------------------------------------------------------------------------
    println!(
        "[Part C] R3-L3 Node-Anchored Phi_9 Plane-Octic Pencil Sieve & Khuri-Makdisi J(D'_9)..."
    );
    let mut phi9_node_json = Vec::new();
    for &(p, seed, max_sec) in &[
        (59u64, 1u64, 1_500usize),
        (101, 1, 2_000),
        (151, 1, 3_000),
        (251, 1, 4_000),
        (401, 1, 5_000),
    ] {
        let rec = run_phi9_node_pencil_benchmark(p, seed, max_sec)
            .expect("must construct ordinary non-special Phi_9 with rational node");
        println!(
            "  Phi_9 p={:<3} j={:<3} cm={} nodes={} (m={},split={}) R2_b2={:<3} ({:<8.1} FPM/rel) vs R3_node_b2={:<3} ({:<8.1} FPM/rel) speedup={:.2}x | 6pt={} (pb={}/{})",
            rec.p,
            rec.cubic_j_invariant,
            rec.cartier_manin_rank,
            rec.rational_nodes_found,
            rec.anchor_node_multiplicity,
            rec.anchor_node_is_split,
            rec.r2_secant_b2_rels,
            rec.r2_secant_fpm_per_b2_rel,
            rec.r3_node_b2_rels,
            rec.r3_node_fpm_per_b2_rel,
            rec.speedup_b2_fpm_per_rel,
            rec.r3_node_6pt_rels,
            rec.r3_node_6pt_pullback_passed,
            rec.r3_node_6pt_pullback_checks
        );
        phi9_node_json.push(format!(
            concat!(
                "      {{\"p\": {}, \"cubic_j_invariant\": {}, \"cartier_manin_rank\": {}, ",
                "\"exact_plane_degree\": {}, \"smooth_d9_points\": {}, \"heldout_vanish\": {}, ",
                "\"heldout_total\": {}, \"rational_nodes_found\": {}, \"anchor_node_multiplicity\": {}, ",
                "\"anchor_node_is_split\": {}, \"dual_2x_passed\": {}, \"dual_2x_checks\": {}, ",
                "\"tetragonal_fiber_passed\": {}, \"tetragonal_fiber_checks\": {}, ",
                "\"r2_secant_lines_tested\": {}, \"r2_secant_8pt_rels\": {}, \"r2_secant_b2_rels\": {}, ",
                "\"r2_secant_fpm\": {}, \"r2_secant_fpm_per_b2_rel\": {:.2}, ",
                "\"r3_node_lines_tested\": {}, \"r3_node_6pt_rels\": {}, ",
                "\"r3_node_6pt_pullback_passed\": {}, \"r3_node_6pt_pullback_checks\": {}, ",
                "\"r3_node_b2_rels\": {}, \"r3_node_fpm\": {}, \"r3_node_fpm_per_b2_rel\": {:.2}, ",
                "\"speedup_b2_fpm_per_rel\": {:.4}}}"
            ),
            rec.p,
            rec.cubic_j_invariant,
            rec.cartier_manin_rank,
            rec.exact_plane_degree,
            rec.smooth_d9_points,
            rec.heldout_vanish,
            rec.heldout_total,
            rec.rational_nodes_found,
            rec.anchor_node_multiplicity,
            rec.anchor_node_is_split,
            rec.dual_2x_passed,
            rec.dual_2x_checks,
            rec.tetragonal_fiber_passed,
            rec.tetragonal_fiber_checks,
            rec.r2_secant_lines_tested,
            rec.r2_secant_8pt_rels,
            rec.r2_secant_b2_rels,
            rec.r2_secant_fpm,
            rec.r2_secant_fpm_per_b2_rel,
            rec.r3_node_lines_tested,
            rec.r3_node_6pt_rels,
            rec.r3_node_6pt_pullback_passed,
            rec.r3_node_6pt_pullback_checks,
            rec.r3_node_b2_rels,
            rec.r3_node_fpm,
            rec.r3_node_fpm_per_b2_rel,
            rec.speedup_b2_fpm_per_rel
        ));
    }

    // Khuri–Makdisi J(D'_9)(F_199) group-law & tetragonal-fiber equivalence certification!
    let (fam_199, _o199, sm_199, _pl199, _zl199, fib_199, nodes_199, _hv199, _ht199) =
        construct_phi9_with_rational_node(199, 1, 145)
            .expect("must find p=199 Phi_9 family for KM J(D'_9)");
    let mut km_ops = OpCounter::default();
    let km = KhuriMakdisiJac9::build(&fam_199, &sm_199, &mut km_ops)
        .expect("KhuriMakdisiJac9 must construct on p=199");
    let km_a = km.point_class(1, 0, &mut km_ops).unwrap();
    let km_b = km.point_class(2, 0, &mut km_ops).unwrap();
    let km_c = km.point_class(3, 0, &mut km_ops).unwrap();
    let km_id_ok = km.eq_class(
        &km.add(&km_a, &km.zero(), &mut km_ops).unwrap(),
        &km_a,
        &mut km_ops,
    );
    let km_inv_ok = km.is_zero(
        &km.add(&km_a, &km.neg(&km_a, &mut km_ops).unwrap(), &mut km_ops)
            .unwrap(),
        &mut km_ops,
    );
    let km_ab = km.add(&km_a, &km_b, &mut km_ops).unwrap();
    let km_comm_ok = km.eq_class(
        &km_ab,
        &km.add(&km_b, &km_a, &mut km_ops).unwrap(),
        &mut km_ops,
    );
    let km_assoc_ok = km.eq_class(
        &km.add(&km_ab, &km_c, &mut km_ops).unwrap(),
        &km.add(
            &km_a,
            &km.add(&km_b, &km_c, &mut km_ops).unwrap(),
            &mut km_ops,
        )
        .unwrap(),
        &mut km_ops,
    );
    let km_scalar_ok = km.eq_class(
        &km.scalar_mul(&U256::from_u64(5), &km_a, &mut km_ops)
            .unwrap(),
        &km.add(
            &km.scalar_mul(&U256::from_u64(3), &km_a, &mut km_ops)
                .unwrap(),
            &km.double(&km_a, &mut km_ops).unwrap(),
            &mut km_ops,
        )
        .unwrap(),
        &mut km_ops,
    );
    let mut usable_fibs: Vec<[usize; 4]> = Vec::new();
    for fib in &fib_199 {
        let mut idxs = Vec::with_capacity(4);
        for &(z, u) in fib {
            if let Some(pos) = km.eval_pts_zu.iter().position(|&pt| pt == (z, u)) {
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
            let s01 = km
                .add(
                    &km.point_class(f[0], 0, ops).unwrap(),
                    &km.point_class(f[1], 0, ops).unwrap(),
                    ops,
                )
                .unwrap();
            let s23 = km
                .add(
                    &km.point_class(f[2], 0, ops).unwrap(),
                    &km.point_class(f[3], 0, ops).unwrap(),
                    ops,
                )
                .unwrap();
            km.add(&s01, &s23, ops).unwrap()
        };
        let f1 = sf(usable_fibs[0], &mut km_ops);
        let f2 = sf(usable_fibs[1], &mut km_ops);
        km.eq_class(&f1, &f2, &mut km_ops)
    } else {
        false
    };
    assert!(km_id_ok && km_inv_ok && km_comm_ok && km_assoc_ok && km_scalar_ok && km_tet_fiber_ok);
    println!(
        "  Khuri-Makdisi J(D'_9)(F_199): dims=({},{},{}) nodes={} all_axioms_and_tet_fiber=true",
        km.dim_v1,
        km.dim_v2,
        km.dim_v3,
        nodes_199.len()
    );

    // Coordinate-only Phi_9 node-octic DLP across 5 seeds at p = 59 (exact Kedlaya order)!
    let (fam_59, octic_59, sm_59, pt_lu_59, zu_lu_59, fib_59, nodes_59, _hv59, _ht59) =
        construct_phi9_with_rational_node(59, 1, 56)
            .expect("must find p=59 ordinary non-special Phi_9 with rational node");
    let cert_59 = kedlaya_order_g9(&fam_59.curve_odd);
    fam_59
        .curve_odd
        .validate_order_and_subgroup(cert_59.jacobian_order, cert_59.largest_prime)
        .expect("p=59 Phi_9 subgroup policy check");
    let mut phi9_dlp_json = Vec::new();
    for s in 1..=5u64 {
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
        .expect("Phi_9 node-octic DLP must succeed");
        assert!(dlp.verified_c9 && dlp.d_hat == secret_d);
        println!(
            "  Phi_9 Node-Octic DLP p=59 seed={s} verified=true r_bits={} node_lines={} tet={} bridge={} total_FPM={}",
            cert_59.largest_prime.bits(),
            dlp.node_6pt_lines_used,
            dlp.tetragonal_fibers_used,
            dlp.phi9_bridge_edges_used,
            dlp.total_fpm
        );
        phi9_dlp_json.push(format!(
            concat!(
                "      {{\"seed\": {}, \"p\": {}, \"cubic_j_invariant\": {}, \"cartier_manin_rank\": {}, ",
                "\"subgroup_r\": \"{}\", \"subgroup_r_bits\": {}, \"verified\": {}, ",
                "\"node_6pt_lines_used\": {}, \"tetragonal_fibers_used\": {}, \"phi9_bridge_edges_used\": {}, ",
                "\"active_rows\": {}, \"active_cols\": {}, \"active_nnz\": {}, \"total_fpm\": {}, \"la_fpm\": {}}}"
            ),
            s,
            dlp.p,
            fam_59.cubic_j_invariant,
            fam_59.curve_odd.cartier_manin_rank,
            cert_59.largest_prime,
            cert_59.largest_prime.bits(),
            dlp.verified_c9,
            dlp.node_6pt_lines_used,
            dlp.tetragonal_fibers_used,
            dlp.phi9_bridge_edges_used,
            dlp.active_rows,
            dlp.active_cols,
            dlp.active_nnz,
            dlp.total_fpm,
            dlp.la_fpm
        ));
    }

    // -------------------------------------------------------------------------
    // PART D: R3-L4 Order-Free (r_opt = None) Full-Kernel Multi-Target (K in {1, 4, 16})
    // -------------------------------------------------------------------------
    println!(
        "[Part D] R3-L4 Order-Free (r = None) Multi-Target Algebraic Descent (K in 1, 4, 16)..."
    );
    let mut part_d_json = Vec::new();
    for &p in &[19u64, 23] {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(p, 100 + p);
        let cert = kedlaya_order_g9(&curve);
        let (d1, _, _) =
            build_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 1);
        let mut t_ops = OpCounter::default();
        let mut t_rng = Rng64::new(0x1616_0009 ^ p);
        let mut all_targets = Vec::with_capacity(16);
        let mut all_secrets = Vec::with_capacity(16);
        for _ in 0..16 {
            let sc = t_rng.next_nonzero_mod_r(&cert.largest_prime);
            all_targets.push(curve.scalar_mul(&sc, &d1, &mut t_ops));
            all_secrets.push(sc);
        }
        let mut k1_amort = 0.0f64;
        for &k in &[1usize, 4, 16] {
            let rec = solve_order_free_multi_target_descent(
                &curve,
                &d1,
                &all_targets[..k],
                350_000,
                7 + p,
            )
            .expect("Order-Free Multi-Target descent must succeed");
            assert!(rec.all_verified);
            assert_eq!(rec.recovered_order, cert.largest_prime);
            assert_eq!(rec.d_hats, all_secrets[..k]);
            if k == 1 {
                k1_amort = rec.amortized_fpm_per_target;
            }
            let amort_speedup = k1_amort / rec.amortized_fpm_per_target.max(1e-9);
            println!(
                "  OrderFree p={p} K={:<2} solved={}/{} r={} ({}b) cold_FPM={} marg_FPM/tgt={:.1} amort_FPM/tgt={:.1} ({:.2}x)",
                k,
                rec.d_hats.len(),
                k,
                rec.recovered_order,
                rec.recovered_order.bits(),
                rec.cold_order_kernel_fpm,
                rec.mean_marginal_descent_fpm,
                rec.amortized_fpm_per_target,
                amort_speedup
            );
            part_d_json.push(format!(
                concat!(
                    "    {{\"p\": {}, \"k_targets\": {}, \"exact_subgroup_r\": \"{}\", ",
                    "\"subgroup_r_bits\": {}, \"all_verified\": {}, \"fb_size\": {}, ",
                    "\"known_places_count\": {}, \"cold_order_kernel_fpm\": {}, ",
                    "\"cold_la_fpm\": {}, \"cold_block_spmv_passes\": {}, ",
                    "\"total_descent_fpm\": {}, \"mean_marginal_descent_fpm\": {:.2}, ",
                    "\"total_fpm\": {}, \"amortized_fpm_per_target\": {:.2}, ",
                    "\"amortization_speedup_vs_k1\": {:.4}}}"
                ),
                p,
                k,
                rec.recovered_order,
                rec.recovered_order.bits(),
                rec.all_verified,
                rec.fb_size,
                rec.known_places_count,
                rec.cold_order_kernel_fpm,
                rec.cold_la_fpm,
                rec.cold_block_spmv_passes,
                rec.total_descent_fpm,
                rec.mean_marginal_descent_fpm,
                rec.total_fpm,
                rec.amortized_fpm_per_target,
                amort_speedup
            ));
        }
    }

    // -------------------------------------------------------------------------
    // PART E: Controls (A/A, Negative Controls, Deterministic Replay, Policy Audit)
    // -------------------------------------------------------------------------
    println!("[Part E] Running Mandatory Controls & Policy Audit...");
    let c23 = HypCurve9::deterministic_ordinary_asymmetric(23, 123);
    let cert23 = kedlaya_order_g9(&c23);
    let cfg_aa = R3PureIcConfig::default_for(R3PureIcArm::R3L2FusedEvenPadeGraySieveIc, 400_000);
    let mut aa_a = Vec::new();
    let mut aa_b = Vec::new();
    for s in 1..=5u64 {
        let (d1, d2, sd) =
            build_prime_subgroup_instance(&c23, cert23.jacobian_order, cert23.largest_prime, s);
        let r = solve(&c23, &d1, &d2, cert23.largest_prime, &cfg_aa, s).unwrap();
        assert_eq!(r.d_hat, sd);
        aa_a.push(r.ops_total.fpm());
    }
    for s in 101..=105u64 {
        let (d1, d2, sd) =
            build_prime_subgroup_instance(&c23, cert23.jacobian_order, cert23.largest_prime, s);
        let r = solve(&c23, &d1, &d2, cert23.largest_prime, &cfg_aa, s).unwrap();
        assert_eq!(r.d_hat, sd);
        aa_b.push(r.ops_total.fpm());
    }
    let aa_med_a = median_u64(&aa_a);
    let aa_med_b = median_u64(&aa_b);
    let aa_ratio = (aa_med_a as f64) / (aa_med_b.max(1) as f64);

    let (rd1, rd2, _) =
        build_prime_subgroup_instance(&c23, cert23.jacobian_order, cert23.largest_prime, 7);
    let rep1 = solve(&c23, &rd1, &rd2, cert23.largest_prime, &cfg_aa, 7).unwrap();
    let rep2 = solve(&c23, &rd1, &rd2, cert23.largest_prime, &cfg_aa, 7).unwrap();
    let replay_identical = rep1.d_hat == rep2.d_hat
        && rep1.ops_total.fpm() == rep2.ops_total.fpm()
        && rep1.trials == rep2.trials
        && rep1.seq_spmv_passes == rep2.seq_spmv_passes;
    assert!(replay_identical);

    let mut bad_d2 = rd2.clone();
    bad_d2.v.c[0] = (bad_d2.v.c[0] + 1) % 23;
    let neg_off_curve = matches!(
        solve(&c23, &rd1, &bad_d2, cert23.largest_prime, &cfg_aa, 7),
        Err(SolveError::InvalidDivisor)
    );
    let neg_composite_r = matches!(
        solve(&c23, &rd1, &rd2, U256::from_u64(100), &cfg_aa, 7),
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
        solve(&c23, &rd1, &out_div, cert23.largest_prime, &cfg_aa, 7),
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

    // Strictly deterministic, timestamp-free JSON!
    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_pure_ic_r3_g9_20261209\",\n",
            "  \"genus\": 9,\n",
            "  \"policy\": \"strict_pure_ic_only_ordinary_asymmetric_non_special\",\n",
            "  \"part_a_r3_l1_ntt_remainder_tree_crossover\": [\n{}\n  ],\n",
            "  \"part_b_r3_l2_l4_general_ordinary_ic_ladder\": [\n{}\n  ],\n",
            "  \"part_c_r3_l3_phi9_node_octic\": {{\n",
            "    \"node_anchored_vs_secant_rungs\": [\n{}\n    ],\n",
            "    \"khuri_makdisi_j_d9_p199\": {{\n",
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
            "    \"coordinate_only_node_octic_dlp_p59\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"part_d_r3_l4_order_free_multi_target\": [\n{}\n  ],\n",
            "  \"part_e_controls\": {{\n",
            "    \"aa_p23_median_fpm_block_a\": {},\n",
            "    \"aa_p23_median_fpm_block_b\": {},\n",
            "    \"aa_ratio\": {:.4},\n",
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
        part_a_json.join(",\n"),
        part_b_json.join(",\n"),
        phi9_node_json.join(",\n"),
        fam_199.cubic_j_invariant,
        fam_199.curve_odd.cartier_manin_rank,
        km.d0,
        km.dim_v1,
        km.dim_v2,
        km.dim_v3,
        km.n_pts,
        nodes_199.len(),
        km_id_ok,
        km_inv_ok,
        km_comm_ok,
        km_assoc_ok,
        km_scalar_ok,
        km_tet_fiber_ok,
        phi9_dlp_json.join(",\n"),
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
        "=== Round-3 Campaign complete -> {} ===",
        out_path.display()
    );
}

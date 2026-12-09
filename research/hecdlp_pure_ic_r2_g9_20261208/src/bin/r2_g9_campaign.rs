//! Round-2 Pure Index Calculus & Next-Gen Point Splitting Campaign Runner (`g = 9`).
//! Executes strictly IC-vs-IC benchmarks across ordinary asymmetric genus-9 curves and
//! writes the complete structured JSON receipt to `receipts/r2_genus9_campaign.json`.

use std::fs;
use std::path::Path;
use std::time::Instant;

use hecdlp_pure_ic_r2_g9_20261208::field::OpCounter;
use hecdlp_pure_ic_r2_g9_20261208::jacobian::{
    validate_non_special_cubic_cover, CurvePolicyError, Div9, HypCurve9, DEG_F, GENUS,
};
use hecdlp_pure_ic_r2_g9_20261208::order::kedlaya_order_g9;
use hecdlp_pure_ic_r2_g9_20261208::phi9_octic::{
    construct_ordinary_phi9_family, run_phi9_live_line_section_campaign, solve_phi9_plane_octic_dlp,
};
use hecdlp_pure_ic_r2_g9_20261208::poly::Poly;
use hecdlp_pure_ic_r2_g9_20261208::solver::{
    solve, PureIcArm, PureIcConfig, PureIcReceipt, SolveError,
};
use hecdlp_pure_ic_r2_g9_20261208::splitting::benchmark_remainder_tree_crossover;
use hecdlp_pure_ic_r2_g9_20261208::u256::{Rng64, U256};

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
    gray_step_fmuls_total: u64,
    gray_step_fadds_per_fb: f64,
    elapsed_ms: u128,
}

fn summarize_arm(
    label: &str,
    recs: &[PureIcReceipt],
    total: usize,
    elapsed_ms: u128,
) -> ArmSummary {
    let fpms: Vec<u64> = recs.iter().map(|r| r.ops_total.fpm()).collect();
    let jops: Vec<u64> = recs.iter().map(|r| r.ops_total.jacobian_ops).collect();
    let la_fpms: Vec<u64> = recs.iter().map(|r| r.ops_la.fpm()).collect();
    let trials: Vec<u64> = recs.iter().map(|r| r.trials).collect();
    let rels: Vec<u64> = recs.iter().map(|r| r.relations_collected as u64).collect();
    let acols: Vec<u64> = recs.iter().map(|r| r.active_cols as u64).collect();
    let annz: Vec<u64> = recs.iter().map(|r| r.active_nnz as u64).collect();
    let maxwt: Vec<u64> = recs.iter().map(|r| r.max_row_weight as u64).collect();
    let clp: Vec<u64> = recs.iter().map(|r| r.contracted_lp_cols as u64).collect();

    let mut g_fmuls = 0u64;
    let mut g_fadds = 0u64;
    let mut g_updates = 0u64;
    for r in recs {
        if let Some(gm) = r.gray_metrics {
            g_fmuls += gm.sieve_update_fmuls;
            g_fadds += gm.sieve_update_fadds;
            g_updates += gm.sieve_fb_updates;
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
        gray_step_fmuls_total: g_fmuls,
        gray_step_fadds_per_fb: if g_updates > 0 {
            (g_fadds as f64) / (g_updates as f64)
        } else {
            0.0
        },
        elapsed_ms,
    }
}

fn main() {
    let t_start = Instant::now();
    println!("=== Round-2 Genus-9 Pure Index Calculus Campaign ===");

    // -------------------------------------------------------------------------
    // PART A: General Ordinary Asymmetric Multi-Rung IC-vs-IC Ladder
    // -------------------------------------------------------------------------
    let ladder_primes: [u64; 5] = [19, 23, 29, 37, 47];
    let seeds_per_rung = 5usize;
    let arms: Vec<PureIcArm> = vec![
        PureIcArm::FrozenR1B1Ic,
        PureIcArm::FrozenR1EngeGaudryB2Ic,
        PureIcArm::FrozenR1OddPencilSieveIc,
        PureIcArm::R2L1EvenPadeSieve,
        PureIcArm::R2L2RemainderTreeBatch,
        PureIcArm::R2L3GrayCodePadeSieve,
        PureIcArm::R2L4BoundedContractDcap(2),
        PureIcArm::R2L4BoundedContractDcap(3),
        PureIcArm::R2L4BoundedContractDcap(4),
    ];

    let mut part_a_json = Vec::new();
    for &p in &ladder_primes {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(p, 100 + p);
        assert_eq!(curve.cartier_manin_rank, GENUS);
        let cert = kedlaya_order_g9(&curve);
        curve
            .validate_order_and_subgroup(cert.jacobian_order, cert.largest_prime)
            .expect("curve order/subgroup must satisfy non-anomalous & high-embedding policy");
        let mut dummy = OpCounter::default();
        let fb = curve.factor_base_deg1(&mut dummy);
        HypCurve9::validate_factor_base_size(fb.len(), cert.largest_prime)
            .expect("FB must satisfy |B| < 0.5*sqrt(r)");

        println!(
            "[Part A] p={p}, cm_rank={}, |B|={}, #Jac={} ({}b), r={} ({}b)",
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
            let max_trials = match arm {
                PureIcArm::FrozenR1B1Ic => 10_000,
                _ => 600_000,
            };
            let cfg = PureIcConfig::default_for(arm, max_trials);
            let t_arm = Instant::now();
            let mut recs = Vec::new();
            for &(s, (ref d1, ref d2, secret_d)) in &instances {
                match solve(&curve, d1, d2, Some(cert.largest_prime), &cfg, s) {
                    Ok(rec) => {
                        assert!(rec.verified);
                        assert_eq!(rec.d_hat, secret_d);
                        recs.push(rec);
                    }
                    Err(SolveError::BudgetExhausted { .. }) => {}
                    Err(e) => panic!("unexpected solve error on p={p} arm={:?}: {:?}", arm, e),
                }
            }
            let summary = summarize_arm(
                &arm.label(),
                &recs,
                seeds_per_rung,
                t_arm.elapsed().as_millis(),
            );
            println!(
                "  {:<34} solved={}/{} med_FPM={:<10} med_jops={:<6} med_LA={:<9} cols={:<4} nnz={:<5} maxwt={:<3} clp={:<3} ({}ms)",
                summary.arm_label,
                summary.solved,
                summary.total,
                summary.median_total_fpm,
                summary.median_jops,
                summary.median_la_fpm,
                summary.median_active_cols,
                summary.median_active_nnz,
                summary.median_max_row_wt,
                summary.median_contracted_lp,
                summary.elapsed_ms
            );
            arm_jsons.push(format!(
                concat!(
                    "        {{\"arm\": \"{}\", \"solved\": {}, \"total\": {}, ",
                    "\"median_total_fpm\": {}, \"mean_total_fpm\": {:.2}, ",
                    "\"median_jops\": {}, \"median_la_fpm\": {}, \"median_trials\": {}, ",
                    "\"median_rels\": {}, \"median_active_cols\": {}, \"median_active_nnz\": {}, ",
                    "\"median_max_row_weight\": {}, \"median_contracted_lp_cols\": {}, ",
                    "\"gray_step_fmuls_total\": {}, \"gray_step_fadds_per_fb\": {:.4}, \"elapsed_ms\": {}}}"
                ),
                json_escape(&summary.arm_label),
                summary.solved,
                summary.total,
                summary.median_total_fpm,
                summary.mean_total_fpm,
                summary.median_jops,
                summary.median_la_fpm,
                summary.median_trials,
                summary.median_rels,
                summary.median_active_cols,
                summary.median_active_nnz,
                summary.median_max_row_wt,
                summary.median_contracted_lp,
                summary.gray_step_fmuls_total,
                summary.gray_step_fadds_per_fb,
                summary.elapsed_ms
            ));
        }

        part_a_json.push(format!(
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
    // PART B: R2-L2 Bernstein Remainder-Tree Batch Crossover Sweep
    // -------------------------------------------------------------------------
    println!("[Part B] R2-L2 Bernstein Remainder-Tree Batch Crossover Sweep...");
    let mut part_b_json = Vec::new();
    for &p in &[29u64, 47, 101] {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(p, 500 + p);
        let sweep = benchmark_remainder_tree_crossover(&curve, 1024, 900 + p);
        let mut pts_json = Vec::new();
        for pt in &sweep {
            println!(
                "  p={:<3} M={:<3} hits={:<3} setup_FPM={:<7} FPM/cand={:<8.2} FPM/rel={:<10.2} (R1-Q2={:.2}, R1-B2={:.2})",
                p,
                pt.batch_m,
                pt.smooth_hits,
                pt.cold_setup_fpm,
                pt.fpm_per_candidate,
                pt.fpm_per_rel,
                pt.frozen_r1_quad2lp_fpm_per_cand,
                pt.frozen_r1_b2_fpm_per_cand
            );
            pts_json.push(format!(
                concat!(
                    "        {{\"batch_m\": {}, \"total_candidates\": {}, \"smooth_hits\": {}, ",
                    "\"cold_setup_fpm\": {}, \"total_fpm\": {}, \"fpm_per_candidate\": {:.3}, ",
                    "\"fpm_per_rel\": {:.3}, \"frozen_r1_quad2lp_fpm_per_cand\": {:.3}, ",
                    "\"frozen_r1_b2_fpm_per_cand\": {:.3}}}"
                ),
                pt.batch_m,
                pt.total_candidates,
                pt.smooth_hits,
                pt.cold_setup_fpm,
                pt.total_fpm,
                pt.fpm_per_candidate,
                pt.fpm_per_rel,
                pt.frozen_r1_quad2lp_fpm_per_cand,
                pt.frozen_r1_b2_fpm_per_cand
            ));
        }
        part_b_json.push(format!(
            "    {{\"p\": {}, \"sweep\": [\n{}\n    ]}}",
            p,
            pts_json.join(",\n")
        ));
    }

    // -------------------------------------------------------------------------
    // PART C: R2-L3 First End-to-End Phi_9 Plane-Octic (d(9)=8) Live Lines & DLP
    // -------------------------------------------------------------------------
    println!("[Part C] R2-L3 Phi_9 Plane-Octic d(9)=8 Live Line-Section & Coordinate DLP...");
    let mut phi9_lines_json = Vec::new();
    for &(p, seed, max_lines) in &[
        (199u64, 17u64, 15_000usize),
        (257, 23, 15_000),
        (401, 17, 15_000),
        (521, 11, 15_000),
    ] {
        let rec = run_phi9_live_line_section_campaign(p, seed, max_lines)
            .expect("must construct ordinary non-special Phi_9 family");
        println!(
            "  Phi_9 p={:<3} j={:<3} cm={} d={} smooth={} heldout={}/{} dual2x={}/{} tet={}/{} lines_8pt={} pullback_eq={} q2lp_hits={}",
            rec.p,
            rec.cubic_j_invariant,
            rec.cartier_manin_rank,
            rec.exact_plane_degree,
            rec.smooth_d9_points,
            rec.heldout_vanish,
            rec.heldout_total,
            rec.dual_2x_passed,
            rec.dual_2x_checks,
            rec.tetragonal_fiber_passed,
            rec.tetragonal_fiber_checks,
            rec.line_8pt_relations_harvested,
            rec.line_8pt_pullback_passed,
            rec.line_deg6_quad2lp_hits
        );
        phi9_lines_json.push(format!(
            concat!(
                "      {{\"p\": {}, \"cubic_j_invariant\": {}, \"cartier_manin_rank\": {}, ",
                "\"exact_plane_degree\": {}, \"octic_monomials\": {}, \"smooth_d9_points\": {}, ",
                "\"heldout_vanish\": {}, \"heldout_total\": {}, \"dual_2x_passed\": {}, ",
                "\"dual_2x_checks\": {}, \"tetragonal_fiber_passed\": {}, \"tetragonal_fiber_checks\": {}, ",
                "\"secant_lines_tested\": {}, \"line_8pt_relations_harvested\": {}, ",
                "\"line_8pt_pullback_passed\": {}, \"line_deg6_quad2lp_hits\": {}, \"total_fpm\": {}}}"
            ),
            rec.p,
            rec.cubic_j_invariant,
            rec.cartier_manin_rank,
            rec.exact_plane_degree,
            rec.octic_monomials,
            rec.smooth_d9_points,
            rec.heldout_vanish,
            rec.heldout_total,
            rec.dual_2x_passed,
            rec.dual_2x_checks,
            rec.tetragonal_fiber_passed,
            rec.tetragonal_fiber_checks,
            rec.secant_lines_tested,
            rec.line_8pt_relations_harvested,
            rec.line_8pt_pullback_passed,
            rec.line_deg6_quad2lp_hits,
            rec.total_fpm
        ));
    }

    // End-to-end coordinate-only Phi_9 Plane-Octic DLP on ordinary non-special p = 59 (5 seeds).
    let mut ops_p59 = OpCounter::default();
    let fam_59 = (1..80u64)
        .find_map(|s| {
            let fam = construct_ordinary_phi9_family(59, s, &mut ops_p59)?;
            let mut rng = Rng64::new(s ^ 0x5909);
            let (pts, _) = fam.enumerate_d9_and_tetragonal_fibers(&mut rng, &mut ops_p59);
            if pts.len() >= 60 && fam.interpolate_plane_octic(&pts, &mut ops_p59).is_some() {
                Some(fam)
            } else {
                None
            }
        })
        .expect("must find p=59 ordinary non-special Phi_9 family");
    let cert_59 = kedlaya_order_g9(&fam_59.curve_odd);
    fam_59
        .curve_odd
        .validate_order_and_subgroup(cert_59.jacobian_order, cert_59.largest_prime)
        .expect("p=59 Phi_9 subgroup must pass policy");
    let mut phi9_dlp_json = Vec::new();
    for s in 1..=5u64 {
        let (d1, d2, secret_d) = build_prime_subgroup_instance(
            &fam_59.curve_odd,
            cert_59.jacobian_order,
            cert_59.largest_prime,
            s,
        );
        let dlp = solve_phi9_plane_octic_dlp(&fam_59, &d1, &d2, cert_59.largest_prime, 10 + s)
            .expect("Phi_9 plane-octic coordinate DLP must succeed");
        assert!(dlp.verified && dlp.d_hat == secret_d);
        println!(
            "  Phi_9 DLP p=59 seed={s} verified=true r_bits={} tet_fibers={} bridge={} cols={} nnz={} total_FPM={} la_FPM={}",
            cert_59.largest_prime.bits(),
            dlp.tetragonal_fibers_used,
            dlp.phi9_bridge_edges_used,
            dlp.active_cols,
            dlp.active_nnz,
            dlp.total_fpm,
            dlp.la_fpm
        );
        phi9_dlp_json.push(format!(
            concat!(
                "      {{\"seed\": {}, \"p\": {}, \"cubic_j_invariant\": {}, \"cartier_manin_rank\": {}, ",
                "\"subgroup_r\": \"{}\", \"subgroup_r_bits\": {}, \"verified\": {}, ",
                "\"plane_8pt_lines_used\": {}, \"tetragonal_fibers_used\": {}, \"phi9_bridge_edges_used\": {}, ",
                "\"active_rows\": {}, \"active_cols\": {}, \"active_nnz\": {}, \"total_fpm\": {}, \"la_fpm\": {}}}"
            ),
            s,
            dlp.p,
            fam_59.cubic_j_invariant,
            fam_59.curve_odd.cartier_manin_rank,
            cert_59.largest_prime,
            cert_59.largest_prime.bits(),
            dlp.verified,
            dlp.plane_8pt_lines_used,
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
    // PART D: R2-L4 Order-Free Multi-Prime CRT Sparse-Wiedemann HECDLP (r_opt = None!)
    // -------------------------------------------------------------------------
    println!("[Part D] R2-L4 Order-Free Multi-Prime CRT Sparse-Wiedemann HECDLP (r_opt = None)...");
    let mut part_d_json = Vec::new();
    for &(p, n_seeds) in &[(19u64, 5usize), (23, 5)] {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(p, 100 + p);
        let cert = kedlaya_order_g9(&curve);
        let cfg = PureIcConfig::default_for(PureIcArm::R2L4OrderFreeCrtWiedemann, 400_000);
        let t_of = Instant::now();
        let mut recs = Vec::new();
        for s in 1..=(n_seeds as u64) {
            let (d1, d2, secret_d) =
                build_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, s);
            let rec = solve(&curve, &d1, &d2, None, &cfg, s)
                .expect("Order-Free CRT Wiedemann HECDLP must solve with r_opt = None");
            assert!(rec.verified);
            assert_eq!(rec.recovered_order, cert.largest_prime);
            assert_eq!(rec.d_hat, secret_d);
            recs.push(rec);
        }
        let sum = summarize_arm(
            &PureIcArm::R2L4OrderFreeCrtWiedemann.label(),
            &recs,
            n_seeds,
            t_of.elapsed().as_millis(),
        );
        println!(
            "  OrderFree p={p} solved={}/{} exact_r_bits={} med_FPM={} med_LA_FPM={} med_cols={} ({}ms)",
            sum.solved,
            sum.total,
            cert.largest_prime.bits(),
            sum.median_total_fpm,
            sum.median_la_fpm,
            sum.median_active_cols,
            sum.elapsed_ms
        );
        part_d_json.push(format!(
            concat!(
                "    {{\"p\": {}, \"exact_subgroup_r\": \"{}\", \"subgroup_r_bits\": {}, ",
                "\"solved\": {}, \"total\": {}, \"exact_order_matches\": {}, ",
                "\"median_total_fpm\": {}, \"median_la_fpm\": {}, \"median_rels\": {}, ",
                "\"median_active_cols\": {}, \"elapsed_ms\": {}}}"
            ),
            p,
            cert.largest_prime,
            cert.largest_prime.bits(),
            sum.solved,
            sum.total,
            sum.solved,
            sum.median_total_fpm,
            sum.median_la_fpm,
            sum.median_rels,
            sum.median_active_cols,
            sum.elapsed_ms
        ));
    }

    // -------------------------------------------------------------------------
    // PART E: Controls (A/A, Negative Controls, Deterministic Replay, Policy Audit)
    // -------------------------------------------------------------------------
    println!("[Part E] Running Mandatory Controls & Policy Audit...");
    let c23 = HypCurve9::deterministic_ordinary_asymmetric(23, 123);
    let cert23 = kedlaya_order_g9(&c23);
    let cfg_aa = PureIcConfig::default_for(PureIcArm::R2L1EvenPadeSieve, 400_000);
    let mut aa_block_a = Vec::new();
    let mut aa_block_b = Vec::new();
    for s in 1..=5u64 {
        let (d1, d2, sd) =
            build_prime_subgroup_instance(&c23, cert23.jacobian_order, cert23.largest_prime, s);
        let r = solve(&c23, &d1, &d2, Some(cert23.largest_prime), &cfg_aa, s).unwrap();
        assert_eq!(r.d_hat, sd);
        aa_block_a.push(r.ops_total.fpm());
    }
    for s in 101..=105u64 {
        let (d1, d2, sd) =
            build_prime_subgroup_instance(&c23, cert23.jacobian_order, cert23.largest_prime, s);
        let r = solve(&c23, &d1, &d2, Some(cert23.largest_prime), &cfg_aa, s).unwrap();
        assert_eq!(r.d_hat, sd);
        aa_block_b.push(r.ops_total.fpm());
    }
    let aa_med_a = median_u64(&aa_block_a);
    let aa_med_b = median_u64(&aa_block_b);
    let aa_ratio = (aa_med_a as f64) / (aa_med_b.max(1) as f64);

    // Deterministic replay check.
    let (rd1, rd2, _) =
        build_prime_subgroup_instance(&c23, cert23.jacobian_order, cert23.largest_prime, 7);
    let rep1 = solve(&c23, &rd1, &rd2, Some(cert23.largest_prime), &cfg_aa, 7).unwrap();
    let rep2 = solve(&c23, &rd1, &rd2, Some(cert23.largest_prime), &cfg_aa, 7).unwrap();
    let replay_identical = rep1.d_hat == rep2.d_hat
        && rep1.ops_total.fpm() == rep2.ops_total.fpm()
        && rep1.trials == rep2.trials
        && rep1.active_cols == rep2.active_cols;
    assert!(replay_identical);

    // Negative controls.
    let mut bad_d2 = rd2.clone();
    bad_d2.v.c[0] = (bad_d2.v.c[0] + 1) % 23;
    let neg_off_curve = matches!(
        solve(&c23, &rd1, &bad_d2, Some(cert23.largest_prime), &cfg_aa, 7),
        Err(SolveError::InvalidDivisor)
    );
    let neg_composite_r = matches!(
        solve(&c23, &rd1, &rd2, Some(U256::from_u64(100)), &cfg_aa, 7),
        Err(SolveError::InvalidOrder)
    );
    assert!(neg_off_curve && neg_composite_r);

    // Policy rejection audit.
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

    let total_wall_ms = t_start.elapsed().as_millis();
    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_pure_ic_r2_g9_20261208\",\n",
            "  \"genus\": 9,\n",
            "  \"policy\": \"strict_pure_ic_only_ordinary_asymmetric_non_special\",\n",
            "  \"total_wall_ms\": {},\n",
            "  \"part_a_general_ordinary_ic_ladder\": [\n{}\n  ],\n",
            "  \"part_b_r2_l2_remainder_tree_crossover\": [\n{}\n  ],\n",
            "  \"part_c_r2_l3_phi9_plane_octic\": {{\n",
            "    \"live_line_section_rungs\": [\n{}\n    ],\n",
            "    \"coordinate_only_dlp_p59\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"part_d_r2_l4_order_free_crt_wiedemann\": [\n{}\n  ],\n",
            "  \"part_e_controls\": {{\n",
            "    \"aa_p23_median_fpm_block_a\": {},\n",
            "    \"aa_p23_median_fpm_block_b\": {},\n",
            "    \"aa_ratio\": {:.4},\n",
            "    \"deterministic_replay_identical\": {},\n",
            "    \"negative_off_curve_rejected\": {},\n",
            "    \"negative_composite_order_rejected\": {},\n",
            "    \"policy_reject_j0\": {},\n",
            "    \"policy_reject_j1728\": {},\n",
            "    \"policy_reject_isotrivial\": {},\n",
            "    \"policy_reject_low_embedding\": {},\n",
            "    \"policy_reject_fb_too_large\": {}\n",
            "  }}\n",
            "}}\n"
        ),
        total_wall_ms,
        part_a_json.join(",\n"),
        part_b_json.join(",\n"),
        phi9_lines_json.join(",\n"),
        phi9_dlp_json.join(",\n"),
        part_d_json.join(",\n"),
        aa_med_a,
        aa_med_b,
        aa_ratio,
        replay_identical,
        neg_off_curve,
        neg_composite_r,
        rej_j0,
        rej_j1728,
        rej_isotrivial,
        rej_low_emb,
        rej_fb_large
    );

    let out_dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("receipts");
    fs::create_dir_all(&out_dir).expect("create receipts dir");
    let out_path = out_dir.join("r2_genus9_campaign.json");
    fs::write(&out_path, json).expect("write campaign receipt json");
    println!(
        "=== Campaign complete in {}ms -> {} ===",
        total_wall_ms,
        out_path.display()
    );
}

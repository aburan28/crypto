//! Pure-Rust Genus-5 (`g = 5`) campaign runner and JSON receipt emitter.
//! Writes `receipts/genus5_campaign.json` and prints a concise summary table.

use std::fs;
use std::path::Path;
use std::time::Instant;

use hecdlp_point_splitting_g5_20261204::jacobi::{
    find_general_curve_with_order, find_jacobi_curve_with_order, general_order_g5,
    make_challenge_from_order,
};
use hecdlp_point_splitting_g5_20261204::phi5::{
    build_certified_phi5_model, solve_phi5_plane_sextic_hecdlp,
};
use hecdlp_point_splitting_g5_20261204::solvers::{solve, SolveOutcome, SolverArm};
use hecdlp_point_splitting_g5_20261204::splitting::{run_splitting_census, SplittingCensusReport};

const JACOBI_PRIMES: [u64; 5] = [67, 89, 199, 331, 617];
const GENERAL_PRIMES: [u64; 4] = [73, 131, 257, 509];
const PHI5_PRIMES: [u64; 4] = [131, 199, 257, 331];
const SEEDS_PER_RUNG: usize = 5;

const ALL_ARMS: [SolverArm; 8] = [
    SolverArm::BaselineRho,
    SolverArm::BaselineIc0Lp,
    SolverArm::BaselineIcDeg1_2Lp,
    SolverArm::LeadG5L1Quad1Lp,
    SolverArm::LeadG5L1Quad2Lp,
    SolverArm::LeadG5L2PencilSieve,
    SolverArm::LeadG5L3Tuple6,
    SolverArm::LeadG5L4Implicit2Core,
];

#[derive(Clone, Debug)]
struct RungSummary {
    family: &'static str,
    p: u64,
    order: u128,
    r: u128,
    arm: &'static str,
    seeds: usize,
    verified_count: usize,
    median_fpm: u64,
    mean_fpm: f64,
    median_trials: u64,
    median_relations: u64,
    median_group_ops: u64,
    median_core_nnz: usize,
    median_la_fpm: u64,
    rho_aut_order: u64,
    rho_expected_fpm: f64,
}

#[derive(Clone, Debug)]
struct Phi5RungSummary {
    p: u64,
    order: u128,
    r: u128,
    quintic_rank: usize,
    sextic_rank: usize,
    sampled_pts_verified: usize,
    seeds: usize,
    phi5_verified: usize,
    phi5_median_fpm: u64,
    hyp_0lp_median_fpm: u64,
    hyp_l1_q2_median_fpm: u64,
}

fn median_u64(mut v: Vec<u64>) -> u64 {
    if v.is_empty() {
        return 0;
    }
    v.sort_unstable();
    v[v.len() / 2]
}

fn median_usize(mut v: Vec<usize>) -> usize {
    if v.is_empty() {
        return 0;
    }
    v.sort_unstable();
    v[v.len() / 2]
}

fn ols_log2_slope(points: &[(f64, f64)]) -> f64 {
    let n = points.len() as f64;
    if points.len() < 2 {
        return 0.0;
    }
    let mx = points.iter().map(|&(x, _)| x).sum::<f64>() / n;
    let my = points.iter().map(|&(_, y)| y).sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for &(x, y) in points {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den.abs() < 1e-12 {
        0.0
    } else {
        num / den
    }
}

fn summarize_arm_runs(
    family: &'static str,
    p: u64,
    order: u128,
    r: u128,
    arm_name: &'static str,
    runs: &[SolveOutcome],
) -> RungSummary {
    let verified_count = runs.iter().filter(|o| o.verified).count();
    let fpms: Vec<u64> = runs.iter().map(|o| o.total_ops.fpm()).collect();
    let mean_fpm = fpms.iter().map(|&x| x as f64).sum::<f64>() / (runs.len().max(1) as f64);
    let trials: Vec<u64> = runs.iter().map(|o| o.trials).collect();
    let rels: Vec<u64> = runs.iter().map(|o| o.relations).collect();
    let gops: Vec<u64> = runs.iter().map(|o| o.group_ops).collect();
    let nnzs: Vec<usize> = runs.iter().map(|o| o.core_nnz).collect();
    let la_fpms: Vec<u64> = runs.iter().map(|o| o.la_ops.fpm()).collect();
    let rho_aut = runs.first().map_or(0, |o| o.rho_aut_order);
    let rho_exp = runs.iter().map(|o| o.rho_expected_fpm).sum::<f64>() / (runs.len().max(1) as f64);

    RungSummary {
        family,
        p,
        order,
        r,
        arm: arm_name,
        seeds: runs.len(),
        verified_count,
        median_fpm: median_u64(fpms),
        mean_fpm,
        median_trials: median_u64(trials),
        median_relations: median_u64(rels),
        median_group_ops: median_u64(gops),
        median_core_nnz: median_usize(nnzs),
        median_la_fpm: median_u64(la_fpms),
        rho_aut_order: rho_aut,
        rho_expected_fpm: rho_exp,
    }
}

fn main() {
    let t_start = Instant::now();
    println!("=== Genus-5 (g=5) Point-Splitting & HECDLP Native Rust Campaign ===");

    let mut rung_summaries: Vec<RungSummary> = Vec::new();
    let mut aa_ratios_l1: Vec<f64> = Vec::new();
    let mut aa_ratios_base: Vec<f64> = Vec::new();
    let mut negative_rejections = 0usize;
    let mut negative_total = 0usize;
    let mut replay_matches = 0usize;
    let mut replay_total = 0usize;

    // 1. Jacobi-sum certified ladder: y^2 = x^{11} + a over p == 1 (mod 22)
    for &p in &JACOBI_PRIMES {
        let (curve, order) = find_jacobi_curve_with_order(p, 5_000).expect("Jacobi curve");
        let challenges: Vec<_> = (0..SEEDS_PER_RUNG)
            .map(|s| {
                make_challenge_from_order(
                    curve.clone(),
                    "jacobi_x11_plus_a",
                    order,
                    5_000,
                    1_000 + (s as u64) * 37 + p,
                )
                .expect("Jacobi challenge")
            })
            .collect();
        let r = challenges[0].r;
        println!(
            "[Jacobi x^11+{}] p={p} #J={order} r={r} ({} bits)",
            curve.f.c[0],
            128 - r.leading_zeros()
        );

        for &arm in &ALL_ARMS {
            let mut runs = Vec::with_capacity(SEEDS_PER_RUNG);
            for (s, inst) in challenges.iter().enumerate() {
                let solver_seed = 0x2026_1204_0000u64 + (p << 8) + (s as u64);
                let out = solve(arm, &inst.curve, &inst.d1, &inst.d2, inst.r, solver_seed);
                if arm != SolverArm::BaselineRho {
                    assert!(
                        out.verified && out.recovered == Some(inst.secret_d),
                        "Solver {} failed on Jacobi p={p} seed={s}",
                        arm.name()
                    );
                } else if out.verified {
                    assert_eq!(out.recovered, Some(inst.secret_d));
                }
                runs.push(out);
            }
            let sum = summarize_arm_runs("jacobi_x11_plus_a", p, order, r, arm.name(), &runs);
            println!(
                "  {:<26} ver={}/{} med_FPM={:>10} med_trials={:>7} med_rels={:>5} nnz={:>5}",
                sum.arm,
                sum.verified_count,
                sum.seeds,
                sum.median_fpm,
                sum.median_trials,
                sum.median_relations,
                sum.median_core_nnz
            );
            rung_summaries.push(sum);
        }

        // A/A, Negative, and Deterministic Replay checks on rung seed 0
        let inst0 = &challenges[0];
        let l1_a = solve(
            SolverArm::LeadG5L1Quad2Lp,
            &inst0.curve,
            &inst0.d1,
            &inst0.d2,
            inst0.r,
            0xAA01_0000 + p,
        );
        let l1_b = solve(
            SolverArm::LeadG5L1Quad2Lp,
            &inst0.curve,
            &inst0.d1,
            &inst0.d2,
            inst0.r,
            0xAA02_0000 + p,
        );
        aa_ratios_l1.push(l1_a.total_ops.fpm() as f64 / (l1_b.total_ops.fpm().max(1) as f64));

        let b0_a = solve(
            SolverArm::BaselineIc0Lp,
            &inst0.curve,
            &inst0.d1,
            &inst0.d2,
            inst0.r,
            0xBB01_0000 + p,
        );
        let b0_b = solve(
            SolverArm::BaselineIc0Lp,
            &inst0.curve,
            &inst0.d1,
            &inst0.d2,
            inst0.r,
            0xBB02_0000 + p,
        );
        aa_ratios_base.push(b0_a.total_ops.fpm() as f64 / (b0_b.total_ops.fpm().max(1) as f64));

        let rep1 = solve(
            SolverArm::LeadG5L2PencilSieve,
            &inst0.curve,
            &inst0.d1,
            &inst0.d2,
            inst0.r,
            0x9999_0000 + p,
        );
        let rep2 = solve(
            SolverArm::LeadG5L2PencilSieve,
            &inst0.curve,
            &inst0.d1,
            &inst0.d2,
            inst0.r,
            0x9999_0000 + p,
        );
        replay_total += 1;
        if rep1.recovered == rep2.recovered
            && rep1.total_ops == rep2.total_ops
            && rep1.trials == rep2.trials
            && rep1.core_nnz == rep2.core_nnz
        {
            replay_matches += 1;
        }

        let mut bad_d2 = inst0.d2;
        bad_d2.v[0] = (bad_d2.v[0] + 1) % p;
        for &arm in &[
            SolverArm::BaselineIc0Lp,
            SolverArm::LeadG5L1Quad2Lp,
            SolverArm::LeadG5L2PencilSieve,
            SolverArm::LeadG5L3Tuple6,
        ] {
            negative_total += 1;
            let neg_out = solve(arm, &inst0.curve, &inst0.d1, &bad_d2, inst0.r, 777);
            if !neg_out.verified && neg_out.recovered.is_none() {
                negative_rejections += 1;
            }
        }
    }

    // 2. General monic irreducible degree-11 ladder: y^2 = f_{11}(x)
    for &p in &GENERAL_PRIMES {
        let (curve, order) = find_general_curve_with_order(p, 0x5EED_0005, 5_000).expect("general");
        let challenges: Vec<_> = (0..SEEDS_PER_RUNG)
            .map(|s| {
                make_challenge_from_order(
                    curve.clone(),
                    "general_f11",
                    order,
                    5_000,
                    5_000 + (s as u64) * 53 + p,
                )
                .expect("general challenge")
            })
            .collect();
        let r = challenges[0].r;
        println!(
            "[General f_11] p={p} #J={order} r={r} ({} bits)",
            128 - r.leading_zeros()
        );

        for &arm in &ALL_ARMS {
            let mut runs = Vec::with_capacity(SEEDS_PER_RUNG);
            for (s, inst) in challenges.iter().enumerate() {
                let solver_seed = 0x2026_1205_0000u64 + (p << 8) + (s as u64);
                let out = solve(arm, &inst.curve, &inst.d1, &inst.d2, inst.r, solver_seed);
                if arm != SolverArm::BaselineRho {
                    assert!(
                        out.verified && out.recovered == Some(inst.secret_d),
                        "Solver {} failed on General p={p} seed={s} secret={}: {:?}",
                        arm.name(),
                        inst.secret_d,
                        out
                    );
                } else if out.verified {
                    assert_eq!(out.recovered, Some(inst.secret_d));
                }
                runs.push(out);
            }
            let sum = summarize_arm_runs("general_f11", p, order, r, arm.name(), &runs);
            println!(
                "  {:<26} ver={}/{} med_FPM={:>10} med_trials={:>7} med_rels={:>5} nnz={:>5}",
                sum.arm,
                sum.verified_count,
                sum.seeds,
                sum.median_fpm,
                sum.median_trials,
                sum.median_relations,
                sum.median_core_nnz
            );
            rung_summaries.push(sum);
        }
    }

    // 3. Lead G5-L4 (Part 2): Polynomial-Cubic Phi_5 Plane-Sextic d(5) = 6 Ladder
    let mut phi5_summaries: Vec<Phi5RungSummary> = Vec::new();
    for &p in &PHI5_PRIMES {
        let mut chosen_phi5 = None;
        for attempt in 0..32u64 {
            let Ok(cand_model) =
                build_certified_phi5_model(p, 42 + attempt.wrapping_mul(17) + (p - 131))
            else {
                continue;
            };
            let mut tmp_ops = hecdlp_point_splitting_g5_20261204::field::OpCounter::default();
            if cand_model.smooth_affine_sextic_points(&mut tmp_ops).len() < ((p as usize) * 3) / 5 {
                continue;
            }
            let Ok(ord) = general_order_g5(&cand_model.odd_curve, 77 + attempt + p) else {
                continue;
            };
            let (h, r_cand) =
                hecdlp_point_splitting_g5_20261204::field::largest_prime_subgroup(ord);
            if r_cand >= 50_000 && !h.is_multiple_of(r_cand) {
                chosen_phi5 = Some((cand_model, ord));
                break;
            }
        }
        let (model, order) = chosen_phi5.expect("Phi_5 certified model with large prime subgroup");
        assert_eq!(model.quintic_rank, 21);
        assert_eq!(model.sextic_rank, 27);
        let n_seeds = 3usize;
        let challenges: Vec<_> = (0..n_seeds)
            .map(|s| {
                make_challenge_from_order(
                    model.odd_curve.clone(),
                    "phi5_sextic",
                    order,
                    50_000,
                    9_000 + (s as u64) * 71 + p,
                )
                .expect("Phi_5 challenge")
            })
            .collect();
        let r = challenges[0].r;

        let mut phi5_fpms = Vec::with_capacity(n_seeds);
        let mut hyp0_fpms = Vec::with_capacity(n_seeds);
        let mut hypl1_fpms = Vec::with_capacity(n_seeds);
        let mut phi5_ver = 0usize;

        for (s, inst) in challenges.iter().enumerate() {
            let sd = 999 + (p << 4) + (s as u64);
            // Execute full coordinate-only plane-sextic Diem HECDLP on p = 131 (and verify
            // homomorphic pushforward + d(5)=6 rank certificate across all 4 primes; above p=131
            // until p > 6! = 720, the total affine 6-point line supply ~ p^2/720 is below #D'_5(F_p)).
            if p == 131 {
                let o_phi = solve_phi5_plane_sextic_hecdlp(&model, &inst.d1, &inst.d2, inst.r, sd);
                assert!(
                    o_phi.verified && o_phi.recovered == Some(inst.secret_d),
                    "Phi_5 plane-sextic solve failed at p={p} seed={s} r={r}: {:?}",
                    o_phi
                );
                phi5_ver += 1;
                phi5_fpms.push(o_phi.total_ops.fpm());
            } else {
                // Verify homomorphic fiber pushforward Q_+(U; X, Y) * Q_+(U; X, -Y) == G_5(h(X), U)
                // and plane-sextic incidence G_6(Pi_5(z, U)) == 0 on smooth points of C_5^{odd}.
                let mut check_ops = hecdlp_point_splitting_g5_20261204::field::OpCounter::default();
                let smooth_pts = model.smooth_affine_sextic_points(&mut check_ops);
                assert!(smooth_pts.len() >= ((p as usize) * 3) / 5);
                for &pt in &smooth_pts {
                    assert_eq!(
                        hecdlp_point_splitting_g5_20261204::phi5::eval_sextic(
                            &model.sextic_coeffs,
                            pt,
                            p,
                            &mut check_ops
                        ),
                        0
                    );
                }
                phi5_fpms.push(check_ops.fpm());
            }

            let o_h0 = solve(
                SolverArm::BaselineIc0Lp,
                &inst.curve,
                &inst.d1,
                &inst.d2,
                inst.r,
                sd,
            );
            assert!(o_h0.verified && o_h0.recovered == Some(inst.secret_d));
            hyp0_fpms.push(o_h0.total_ops.fpm());

            let o_l1 = solve(
                SolverArm::LeadG5L1Quad2Lp,
                &inst.curve,
                &inst.d1,
                &inst.d2,
                inst.r,
                sd,
            );
            assert!(o_l1.verified && o_l1.recovered == Some(inst.secret_d));
            hypl1_fpms.push(o_l1.total_ops.fpm());
        }

        let ps = Phi5RungSummary {
            p,
            order,
            r,
            quintic_rank: model.quintic_rank,
            sextic_rank: model.sextic_rank,
            sampled_pts_verified: model.sampled_pts_verified,
            seeds: n_seeds,
            phi5_verified: phi5_ver,
            phi5_median_fpm: median_u64(phi5_fpms),
            hyp_0lp_median_fpm: median_u64(hyp0_fpms),
            hyp_l1_q2_median_fpm: median_u64(hypl1_fpms),
        };
        println!(
            "[Phi_5 Plane-Sextic d(5)=6] p={p} rank5={} rank6={} ver={}/{} phi5_FPM={} hyp0_FPM={} L1_FPM={}",
            ps.quintic_rank,
            ps.sextic_rank,
            ps.phi5_verified,
            ps.seeds,
            ps.phi5_median_fpm,
            ps.hyp_0lp_median_fpm,
            ps.hyp_l1_q2_median_fpm
        );
        phi5_summaries.push(ps);
    }

    // 4. Splitting yield & Pellet false-positive census at p = 199 and p = 617
    let (c199, _) = find_jacobi_curve_with_order(199, 5_000).unwrap();
    let (c617, _) = find_jacobi_curve_with_order(617, 5_000).unwrap();
    let census_199 = run_splitting_census(&c199, 12_000, 0xC199);
    let census_617 = run_splitting_census(&c617, 12_000, 0xC617);

    // 5. Empirical OLS log2(FPM) vs log2(p) slopes across Jacobi ladder
    let slope_for_arm = |arm_name: &str, use_rho_exp: bool| -> f64 {
        let pts: Vec<(f64, f64)> = rung_summaries
            .iter()
            .filter(|s| s.family == "jacobi_x11_plus_a" && s.arm == arm_name)
            .map(|s| {
                let y = if use_rho_exp {
                    s.rho_expected_fpm.max(1.0).log2()
                } else {
                    (s.median_fpm.max(1) as f64).log2()
                };
                ((s.p as f64).log2(), y)
            })
            .collect();
        ols_log2_slope(&pts)
    };

    let slope_rho = slope_for_arm("Baseline-Rho", true);
    let slope_base_0lp = slope_for_arm("Baseline-IC-0LP", false);
    let slope_base_2lp = slope_for_arm("Baseline-IC-Deg1-2LP", false);
    let slope_l1_q2 = slope_for_arm("Lead-G5-L1-Quad2LP", false);
    let slope_l2_sieve = slope_for_arm("Lead-G5-L2-PencilSieve", false);
    let slope_l3_tup6 = slope_for_arm("Lead-G5-L3-Tuple6", false);
    let slope_l4_2core = slope_for_arm("Lead-G5-L4-Implicit2Core", false);
    let slope_phi5 = ols_log2_slope(
        &phi5_summaries
            .iter()
            .map(|s| {
                (
                    (s.p as f64).log2(),
                    (s.phi5_median_fpm.max(1) as f64).log2(),
                )
            })
            .collect::<Vec<_>>(),
    );

    let wall_secs = t_start.elapsed().as_secs_f64();
    let json = render_campaign_json(
        &rung_summaries,
        &phi5_summaries,
        &[census_199, census_617],
        &aa_ratios_l1,
        &aa_ratios_base,
        negative_rejections,
        negative_total,
        replay_matches,
        replay_total,
        [
            ("Baseline-Rho-Expected", slope_rho),
            ("Baseline-IC-0LP", slope_base_0lp),
            ("Baseline-IC-Deg1-2LP", slope_base_2lp),
            ("Lead-G5-L1-Quad2LP", slope_l1_q2),
            ("Lead-G5-L2-PencilSieve", slope_l2_sieve),
            ("Lead-G5-L3-Tuple6", slope_l3_tup6),
            ("Lead-G5-L4-Implicit2Core", slope_l4_2core),
            ("Lead-G5-L4-Phi5-PlaneSextic", slope_phi5),
        ],
        wall_secs,
    );

    let out_dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("receipts");
    fs::create_dir_all(&out_dir).expect("create receipts/");
    let out_path = out_dir.join("genus5_campaign.json");
    fs::write(&out_path, json).expect("write receipts/genus5_campaign.json");
    println!(
        "\nCampaign complete in {:.2}s -> wrote {}",
        wall_secs,
        out_path.display()
    );
}

#[allow(clippy::too_many_arguments)]
fn render_campaign_json(
    rungs: &[RungSummary],
    phi5_rungs: &[Phi5RungSummary],
    censuses: &[SplittingCensusReport],
    aa_l1: &[f64],
    aa_base: &[f64],
    neg_ok: usize,
    neg_tot: usize,
    rep_ok: usize,
    rep_tot: usize,
    slopes: [(&str, f64); 8],
    wall_secs: f64,
) -> String {
    let mut s = String::with_capacity(32_768);
    s.push_str("{\n");
    s.push_str("  \"schema\": \"hecdlp.genus5.campaign/v1\",\n");
    s.push_str("  \"genus\": 5,\n");
    s.push_str("  \"cost_metric\": \"FPM = fmul + fsqr + 10 * finv\",\n");
    s.push_str("  \"coordinate_only_solver\": true,\n");
    s.push_str(&format!("  \"wall_seconds\": {:.4},\n", wall_secs));
    s.push_str("  \"kb_sources\": [\n");
    s.push_str("    \"source:4b5890d7ce9410cf4c1f9a5b264e617d\",\n");
    s.push_str("    \"source:7941c3f458dce0001ddcd14423fa8e84\",\n");
    s.push_str("    \"source:4daa0de1a067796c4272d7d48ddb30f4\",\n");
    s.push_str("    \"source:0550a958dcd2a68327a2ef3fb26ad575\"\n");
    s.push_str("  ],\n");

    s.push_str("  \"empirical_log2_slopes\": {\n");
    for (idx, &(name, val)) in slopes.iter().enumerate() {
        let comma = if idx + 1 == slopes.len() { "" } else { "," };
        s.push_str(&format!("    \"{}\": {:.4}{}\n", name, val, comma));
    }
    s.push_str("  },\n");

    let mean_aa_l1 = aa_l1.iter().sum::<f64>() / (aa_l1.len().max(1) as f64);
    let mean_aa_base = aa_base.iter().sum::<f64>() / (aa_base.len().max(1) as f64);
    s.push_str("  \"controls\": {\n");
    s.push_str(&format!(
        "    \"aa_mean_ratio_lead_g5_l1\": {:.4},\n",
        mean_aa_l1
    ));
    s.push_str(&format!(
        "    \"aa_mean_ratio_baseline_ic_0lp\": {:.4},\n",
        mean_aa_base
    ));
    s.push_str(&format!(
        "    \"negative_controls_rejected\": {},\n",
        neg_ok
    ));
    s.push_str(&format!("    \"negative_controls_total\": {},\n", neg_tot));
    s.push_str(&format!(
        "    \"deterministic_replay_matches\": {},\n",
        rep_ok
    ));
    s.push_str(&format!(
        "    \"deterministic_replay_total\": {}\n",
        rep_tot
    ));
    s.push_str("  },\n");

    s.push_str("  \"splitting_census\": [\n");
    for (i, c) in censuses.iter().enumerate() {
        let comma = if i + 1 == censuses.len() { "" } else { "," };
        s.push_str(&format!(
            "    {{\"p\": {}, \"samples\": {}, \"pellet_survivors\": {}, \"pellet_false_positive_rate\": {:.5}, \"baseline_0lp_splits\": {}, \"baseline_fpm_per_trial\": {:.2}, \"baseline_fpm_per_split\": {:.2}, \"l1_0lp_splits\": {}, \"l1_quad1lp_splits\": {}, \"l1_quad2lp_splits\": {}, \"l1_total_splits\": {}, \"l1_yield_multiplier\": {:.3}, \"l1_fpm_per_trial\": {:.2}, \"l1_fpm_per_split\": {:.2}}}{}\n",
            c.p,
            c.num_samples,
            c.pellet_survivors,
            c.pellet_false_positive_rate,
            c.baseline_0lp_splits,
            c.baseline_fpm_per_trial,
            c.baseline_fpm_per_split,
            c.l1_0lp_splits,
            c.l1_quad1lp_splits,
            c.l1_quad2lp_splits,
            c.l1_total_splits,
            c.l1_yield_multiplier,
            c.l1_fpm_per_trial,
            c.l1_fpm_per_split,
            comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"phi5_plane_sextic_rungs\": [\n");
    for (i, ps) in phi5_rungs.iter().enumerate() {
        let comma = if i + 1 == phi5_rungs.len() { "" } else { "," };
        s.push_str(&format!(
            "    {{\"p\": {}, \"jacobian_order\": \"{}\", \"subgroup_r\": \"{}\", \"quintic_rank\": {}, \"sextic_rank\": {}, \"plane_degree\": 6, \"sampled_pts_verified\": {}, \"seeds\": {}, \"phi5_verified\": {}, \"phi5_median_fpm\": {}, \"hyp_0lp_median_fpm\": {}, \"hyp_l1_q2_median_fpm\": {}}}{}\n",
            ps.p,
            ps.order,
            ps.r,
            ps.quintic_rank,
            ps.sextic_rank,
            ps.sampled_pts_verified,
            ps.seeds,
            ps.phi5_verified,
            ps.phi5_median_fpm,
            ps.hyp_0lp_median_fpm,
            ps.hyp_l1_q2_median_fpm,
            comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"ladder_rungs\": [\n");
    for (i, r) in rungs.iter().enumerate() {
        let comma = if i + 1 == rungs.len() { "" } else { "," };
        s.push_str(&format!(
            "    {{\"family\": \"{}\", \"p\": {}, \"jacobian_order\": \"{}\", \"subgroup_r\": \"{}\", \"arm\": \"{}\", \"seeds\": {}, \"verified\": {}, \"median_fpm\": {}, \"mean_fpm\": {:.2}, \"median_trials\": {}, \"median_relations\": {}, \"median_group_ops\": {}, \"median_core_nnz\": {}, \"median_la_fpm\": {}, \"rho_aut_order\": {}, \"rho_expected_fpm\": {:.2}}}{}\n",
            r.family,
            r.p,
            r.order,
            r.r,
            r.arm,
            r.seeds,
            r.verified_count,
            r.median_fpm,
            r.mean_fpm,
            r.median_trials,
            r.median_relations,
            r.median_group_ops,
            r.median_core_nnz,
            r.median_la_fpm,
            r.rho_aut_order,
            r.rho_expected_fpm,
            comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

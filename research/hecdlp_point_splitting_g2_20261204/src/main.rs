//! Campaign runner & JSON receipt generator for Genus-2 (`g = 2`) point splitting
//! and hyperelliptic curve index calculus (`HECDLP`).
//!
//! Runs multi-rung benchmarks across `p in {131, 251, 521, 1031, 2081}` (`6` seeds/rung)
//! on BOTH general quintics `y^2 = f_5(x)` and cyclic `zeta_5` quintics `y^2 = x^5 + a`,
//! plus point-splitting / Harley batch microbenchmarks, A/A controls, negative controls,
//! and bitwise deterministic replay verification.

use std::fs;
use std::path::Path;
use std::time::Instant;

use hecdlp_point_splitting_g2_20261204::curve::{
    find_cyclic_quintic_with_prime_subgroup, find_general_curve_with_prime_subgroup, CurveG2,
    DivisorG2,
};
use hecdlp_point_splitting_g2_20261204::field::{OpCount, Rng64};
use hecdlp_point_splitting_g2_20261204::solver::{solve_hecdlp, SolveOutcome, SolverArm};
use hecdlp_point_splitting_g2_20261204::split::benchmark_point_splitting;

const PRIMES: [u64; 5] = [131, 251, 521, 1031, 2081];
const SEEDS_PER_RUNG: usize = 6;

fn sample_challenge(curve: &CurveG2, h: u64, r: u64, seed: u64) -> (DivisorG2, DivisorG2, u64) {
    let mut rng = Rng64::new(seed);
    let mut ops = OpCount::ZERO;
    let mut d1 = DivisorG2::IDENTITY;
    for _ in 0..128 {
        let raw = curve.random_divisor_uncounted(&mut rng);
        let cand = curve.cantor_scalar_mul(&raw, h, &mut ops);
        if !cand.is_identity() && curve.cantor_scalar_mul(&cand, r, &mut ops).is_identity() {
            d1 = cand;
            break;
        }
    }
    assert!(!d1.is_identity(), "generator of order r must exist");
    let secret_d = 2 + rng.gen_range(r - 3);
    let d2 = curve.cantor_scalar_mul(&d1, secret_d, &mut ops);
    (d1, d2, secret_d)
}

fn median_u64(vals: &mut [u64]) -> u64 {
    vals.sort_unstable();
    let n = vals.len();
    if n == 0 {
        0
    } else if n % 2 == 1 {
        vals[n / 2]
    } else {
        (vals[n / 2 - 1] + vals[n / 2]) / 2
    }
}

fn mean_u64(vals: &[u64]) -> u64 {
    if vals.is_empty() {
        0
    } else {
        let s: u128 = vals.iter().map(|&x| x as u128).sum();
        (s / (vals.len() as u128)) as u64
    }
}

#[derive(Clone, Debug)]
struct ArmSummary {
    arm: &'static str,
    solves_ok: usize,
    trials: usize,
    median_total_fpm: u64,
    mean_total_fpm: u64,
    median_setup_fpm: u64,
    median_rel_fpm: u64,
    median_la_fpm: u64,
    median_verify_fpm: u64,
    mean_fb_cols: usize,
    mean_lp_cols: usize,
    mean_walk_steps: u64,
    mean_relations: usize,
    mean_nnz: usize,
    max_row_weight: usize,
    mean_row_weight_x100: u64,
}

fn summarize_arm(arm: SolverArm, runs: &[SolveOutcome]) -> ArmSummary {
    let mut tot: Vec<u64> = runs.iter().map(|r| r.total_ops.fpm()).collect();
    let mut set: Vec<u64> = runs.iter().map(|r| r.setup_ops.fpm()).collect();
    let mut rel: Vec<u64> = runs.iter().map(|r| r.rel_ops.fpm()).collect();
    let mut la: Vec<u64> = runs.iter().map(|r| r.la_ops.fpm()).collect();
    let mut ver: Vec<u64> = runs.iter().map(|r| r.verify_ops.fpm()).collect();
    let n = runs.len().max(1);

    ArmSummary {
        arm: arm.name(),
        solves_ok: runs.iter().filter(|r| r.verified).count(),
        trials: runs.len(),
        mean_total_fpm: mean_u64(&tot),
        median_total_fpm: median_u64(&mut tot),
        median_setup_fpm: median_u64(&mut set),
        median_rel_fpm: median_u64(&mut rel),
        median_la_fpm: median_u64(&mut la),
        median_verify_fpm: median_u64(&mut ver),
        mean_fb_cols: runs.iter().map(|r| r.fb_cols).sum::<usize>() / n,
        mean_lp_cols: runs.iter().map(|r| r.lp_cols).sum::<usize>() / n,
        mean_walk_steps: runs.iter().map(|r| r.walk_steps).sum::<u64>() / (n as u64),
        mean_relations: runs.iter().map(|r| r.relations).sum::<usize>() / n,
        mean_nnz: runs.iter().map(|r| r.matrix_nnz).sum::<usize>() / n,
        max_row_weight: runs.iter().map(|r| r.max_row_weight).max().unwrap_or(0),
        mean_row_weight_x100: runs.iter().map(|r| r.avg_row_weight_x100).sum::<u64>() / (n as u64),
    }
}

fn format_arm_json(s: &ArmSummary) -> String {
    format!(
        concat!(
            "        {{\n",
            "          \"arm\": \"{}\",\n",
            "          \"solves_ok\": {},\n",
            "          \"trials\": {},\n",
            "          \"median_total_fpm\": {},\n",
            "          \"mean_total_fpm\": {},\n",
            "          \"median_setup_fpm\": {},\n",
            "          \"median_rel_fpm\": {},\n",
            "          \"median_la_fpm\": {},\n",
            "          \"median_verify_fpm\": {},\n",
            "          \"mean_fb_cols\": {},\n",
            "          \"mean_lp_cols\": {},\n",
            "          \"mean_walk_steps\": {},\n",
            "          \"mean_relations\": {},\n",
            "          \"mean_matrix_nnz\": {},\n",
            "          \"max_row_weight\": {},\n",
            "          \"mean_row_weight_x100\": {}\n",
            "        }}"
        ),
        s.arm,
        s.solves_ok,
        s.trials,
        s.median_total_fpm,
        s.mean_total_fpm,
        s.median_setup_fpm,
        s.median_rel_fpm,
        s.median_la_fpm,
        s.median_verify_fpm,
        s.mean_fb_cols,
        s.mean_lp_cols,
        s.mean_walk_steps,
        s.mean_relations,
        s.mean_nnz,
        s.max_row_weight,
        s.mean_row_weight_x100
    )
}

fn main() {
    let t_start = Instant::now();
    let out_path = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "receipts/genus2_campaign.json".to_string());

    println!("=== Genus-2 Point Splitting & HECDLP Campaign ===");
    println!("Primes: {:?}, Seeds/rung: {}", PRIMES, SEEDS_PER_RUNG);

    let general_arms = [
        SolverArm::BaselineRhoNeg2,
        SolverArm::BaselineIcFull,
        SolverArm::BaselineIc2LpTree,
        SolverArm::LeadG2L1VietaFull,
        SolverArm::LeadG2L2HarleyBatchFull,
        SolverArm::LeadG2L3NagaoSieve0Lp,
        SolverArm::LeadG2L3NagaoSieve2LpTree,
        SolverArm::LeadG2L4NagaoSieve2Lp2Core,
        SolverArm::LeadG2L4Walk2Lp2Core,
    ];

    let cyclic_arms = [
        SolverArm::BaselineRhoNeg2,
        SolverArm::BaselineRhoAuto10,
        SolverArm::BaselineIcFull,
        SolverArm::LeadG2L2HarleyBatchFull,
        SolverArm::LeadG2L4Zeta5HarleyVieta,
        SolverArm::LeadG2L4Zeta5NagaoSieve,
    ];

    let mut split_json_entries = Vec::new();
    let mut harley_json_entries = Vec::new();
    let mut general_rung_jsons = Vec::new();
    let mut cyclic_rung_jsons = Vec::new();
    let mut aa_control_jsons = Vec::new();
    let mut negative_checks_passed = 0usize;
    let mut replay_checks_passed = 0usize;

    for (rung_idx, &p) in PRIMES.iter().enumerate() {
        let curve_seed = 0x2026_1204u64 + (rung_idx as u64) * 101;
        let (gen_curve, gen_ord, gen_h, gen_r) =
            find_general_curve_with_prime_subgroup(p, curve_seed, 16)
                .expect("general quintic curve");
        let (cyc_curve, cyc_ord, cyc_h, cyc_r) =
            find_cyclic_quintic_with_prime_subgroup(p, (rung_idx as u64) + 2)
                .expect("cyclic zeta_5 quintic curve");

        println!(
            "\n--- Rung p = {p} | General #J = {gen_ord} (h={gen_h}, r={gen_r}) | Cyclic x^5+{} #J = {cyc_ord} (h={cyc_h}, r={cyc_r}) ---",
            cyc_curve.f[0]
        );

        // 1. Point-splitting microbenchmark (G2-L1 vs Baseline Pellet+Frobenius+CZ)
        let (d1_split, _, _) = sample_challenge(&gen_curve, gen_h, gen_r, 5000 + p);
        let sb = benchmark_point_splitting(&gen_curve, &d1_split, 2000, 9000 + p);
        let base_per_cand = (sb.baseline_ops.fpm() as f64) / (sb.candidates as f64);
        let vt_per_cand = (sb.vieta_table_ops.fpm() as f64) / (sb.candidates as f64);
        let va_per_cand = (sb.vieta_alg_ops.fpm() as f64) / (sb.candidates as f64);
        let base_per_split = (sb.baseline_ops.fpm() as f64) / (sb.splits_squarefree.max(1) as f64);
        let vt_per_split = (sb.vieta_table_ops.fpm() as f64) / (sb.splits_squarefree.max(1) as f64);
        let va_per_split = (sb.vieta_alg_ops.fpm() as f64) / (sb.splits_squarefree.max(1) as f64);
        println!(
            "  [Split G2-L1] cands={} splits={}: Baseline={:.1} FPM/cand ({:.1}/split) | VietaTable={:.2} FPM/cand ({:.2}/split) | VietaAlg={:.1} FPM/cand ({:.1}/split)",
            sb.candidates, sb.splits_squarefree, base_per_cand, base_per_split, vt_per_cand, vt_per_split, va_per_cand, va_per_split
        );
        split_json_entries.push(format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"candidates\": {},\n",
                "      \"splits\": {},\n",
                "      \"baseline_fpm_total\": {},\n",
                "      \"vieta_table_fpm_total\": {},\n",
                "      \"vieta_alg_fpm_total\": {},\n",
                "      \"baseline_fpm_per_cand_x100\": {},\n",
                "      \"vieta_table_fpm_per_cand_x100\": {},\n",
                "      \"vieta_alg_fpm_per_cand_x100\": {},\n",
                "      \"baseline_fpm_per_split_x100\": {},\n",
                "      \"vieta_table_fpm_per_split_x100\": {},\n",
                "      \"vieta_alg_fpm_per_split_x100\": {}\n",
                "    }}"
            ),
            p,
            sb.candidates,
            sb.splits_squarefree,
            sb.baseline_ops.fpm(),
            sb.vieta_table_ops.fpm(),
            sb.vieta_alg_ops.fpm(),
            (base_per_cand * 100.0).round() as u64,
            (vt_per_cand * 100.0).round() as u64,
            (va_per_cand * 100.0).round() as u64,
            (base_per_split * 100.0).round() as u64,
            (vt_per_split * 100.0).round() as u64,
            (va_per_split * 100.0).round() as u64,
        ));

        // 2. Group-law microbenchmark (G2-L2: Cantor vs Harley-Single vs Harley-Batch32)
        let mut rng_g = Rng64::new(7777 + p);
        let divs_a: Vec<DivisorG2> = (0..1024)
            .map(|_| gen_curve.random_divisor_uncounted(&mut rng_g))
            .collect();
        let divs_b: Vec<DivisorG2> = (0..1024)
            .map(|_| gen_curve.random_divisor_uncounted(&mut rng_g))
            .collect();
        let mut ops_cantor = OpCount::ZERO;
        let mut ops_harley1 = OpCount::ZERO;
        let mut ops_harley32 = OpCount::ZERO;
        for i in 0..1024 {
            let c1 = gen_curve.cantor_add(&divs_a[i], &divs_b[i], &mut ops_cantor);
            let h1 = gen_curve.harley_add(&divs_a[i], &divs_b[i], &mut ops_harley1);
            assert_eq!(c1, h1);
        }
        let mut states32 = divs_a.clone();
        for chunk in 0..32 {
            let lo = chunk * 32;
            let hi = lo + 32;
            gen_curve.harley_batch_add_inplace(
                &mut states32[lo..hi],
                &divs_b[lo..hi],
                &mut ops_harley32,
            );
        }
        println!(
            "  [Group G2-L2] 1024 adds: Cantor={:.2} FPM/add | Harley1={:.2} FPM/add | HarleyBatch32={:.2} FPM/add",
            ops_cantor.fpm() as f64 / 1024.0,
            ops_harley1.fpm() as f64 / 1024.0,
            ops_harley32.fpm() as f64 / 1024.0
        );
        harley_json_entries.push(format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"adds\": 1024,\n",
                "      \"cantor_fpm_x100_per_add\": {},\n",
                "      \"harley_single_fpm_x100_per_add\": {},\n",
                "      \"harley_batch32_fpm_x100_per_add\": {}\n",
                "    }}"
            ),
            p,
            ((ops_cantor.fpm() as f64 / 1024.0) * 100.0).round() as u64,
            ((ops_harley1.fpm() as f64 / 1024.0) * 100.0).round() as u64,
            ((ops_harley32.fpm() as f64 / 1024.0) * 100.0).round() as u64,
        ));

        // 3. Multi-seed E2E challenges on General Quintic
        let gen_challenges: Vec<(DivisorG2, DivisorG2, u64)> = (0..SEEDS_PER_RUNG)
            .map(|s| sample_challenge(&gen_curve, gen_h, gen_r, 10_000 + p * 31 + (s as u64)))
            .collect();

        let mut gen_arm_jsons = Vec::new();
        for &arm in &general_arms {
            let mut outcomes = Vec::with_capacity(SEEDS_PER_RUNG);
            for (s, (d1, d2, secret_d)) in gen_challenges.iter().enumerate() {
                let solver_seed = 0x9000_0000 + p * 97 + (s as u64) * 13;
                let out = solve_hecdlp(&gen_curve, d1, d2, gen_r, solver_seed, arm);
                assert_eq!(
                    out.recovered,
                    Some(*secret_d),
                    "General arm {} failed at p={p} seed={s}",
                    arm.name()
                );
                assert!(out.verified);
                if s == 0 {
                    // Deterministic replay check on seed 0 of every rung & arm:
                    let replay = solve_hecdlp(&gen_curve, d1, d2, gen_r, solver_seed, arm);
                    assert_eq!(out.recovered, replay.recovered);
                    assert_eq!(out.total_ops, replay.total_ops);
                    replay_checks_passed += 1;
                }
                outcomes.push(out);
            }
            let sum = summarize_arm(arm, &outcomes);
            println!(
                "  [Gen {:<38}] ok={}/{} med_FPM={:>9} (rel={:>8}, la={:>8}) fb={:>4} nnz={:>5} max_w={:>2}",
                sum.arm,
                sum.solves_ok,
                sum.trials,
                sum.median_total_fpm,
                sum.median_rel_fpm,
                sum.median_la_fpm,
                sum.mean_fb_cols,
                sum.mean_nnz,
                sum.max_row_weight
            );
            gen_arm_jsons.push(format_arm_json(&sum));
        }

        // A/A control on General Quintic (Lead-G2-L2-HarleyBatch32-Full with two independent seed streams)
        let mut aa_stream1 = Vec::with_capacity(SEEDS_PER_RUNG);
        let mut aa_stream2 = Vec::with_capacity(SEEDS_PER_RUNG);
        for (s, (d1, d2, secret_d)) in gen_challenges.iter().enumerate() {
            let o1 = solve_hecdlp(
                &gen_curve,
                d1,
                d2,
                gen_r,
                0xAA11_0000 + p * 17 + (s as u64),
                SolverArm::LeadG2L2HarleyBatchFull,
            );
            let o2 = solve_hecdlp(
                &gen_curve,
                d1,
                d2,
                gen_r,
                0xAA22_0000 + p * 17 + (s as u64),
                SolverArm::LeadG2L2HarleyBatchFull,
            );
            assert_eq!(o1.recovered, Some(*secret_d));
            assert_eq!(o2.recovered, Some(*secret_d));
            aa_stream1.push(o1.total_ops.fpm());
            aa_stream2.push(o2.total_ops.fpm());
        }
        let med_a1 = median_u64(&mut aa_stream1);
        let med_a2 = median_u64(&mut aa_stream2);
        let aa_ratio_x1000 = ((med_a1 as f64 / med_a2.max(1) as f64) * 1000.0).round() as u64;
        aa_control_jsons.push(format!(
            "    {{ \"p\": {}, \"stream_a_median_fpm\": {}, \"stream_b_median_fpm\": {}, \"ratio_x1000\": {} }}",
            p, med_a1, med_a2, aa_ratio_x1000
        ));

        // Negative control on General Quintic (mutated off-curve target cleanly rejected)
        let (nd1, mut nd2_bad, _) = gen_challenges[0];
        nd2_bad.v[0] = (nd2_bad.v[0] + 1) % p;
        for neg_arm in [
            SolverArm::BaselineRhoNeg2,
            SolverArm::BaselineIcFull,
            SolverArm::LeadG2L2HarleyBatchFull,
            SolverArm::LeadG2L3NagaoSieve0Lp,
        ] {
            let neg_out = solve_hecdlp(&gen_curve, &nd1, &nd2_bad, gen_r, 0xDEAD_BEEF, neg_arm);
            assert!(neg_out.recovered.is_none() && !neg_out.verified);
            negative_checks_passed += 1;
        }

        general_rung_jsons.push(format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"f_coeffs\": {:?},\n",
                "      \"jacobian_order\": {},\n",
                "      \"cofactor_h\": {},\n",
                "      \"prime_r\": {},\n",
                "      \"arms\": [\n{}\n      ]\n",
                "    }}"
            ),
            p,
            gen_curve.f,
            gen_ord,
            gen_h,
            gen_r,
            gen_arm_jsons.join(",\n")
        ));

        // 4. Multi-seed E2E challenges on Cyclic Zeta_5 Quintic y^2 = x^5 + a
        let cyc_challenges: Vec<(DivisorG2, DivisorG2, u64)> = (0..SEEDS_PER_RUNG)
            .map(|s| sample_challenge(&cyc_curve, cyc_h, cyc_r, 20_000 + p * 43 + (s as u64)))
            .collect();

        let mut cyc_arm_jsons = Vec::new();
        for &arm in &cyclic_arms {
            let mut outcomes = Vec::with_capacity(SEEDS_PER_RUNG);
            for (s, (d1, d2, secret_d)) in cyc_challenges.iter().enumerate() {
                let solver_seed = 0xB000_0000 + p * 103 + (s as u64) * 19;
                let out = solve_hecdlp(&cyc_curve, d1, d2, cyc_r, solver_seed, arm);
                assert_eq!(
                    out.recovered,
                    Some(*secret_d),
                    "Cyclic arm {} failed at p={p} seed={s}",
                    arm.name()
                );
                assert!(out.verified);
                if s == 0 {
                    let replay = solve_hecdlp(&cyc_curve, d1, d2, cyc_r, solver_seed, arm);
                    assert_eq!(out.recovered, replay.recovered);
                    assert_eq!(out.total_ops, replay.total_ops);
                    replay_checks_passed += 1;
                }
                outcomes.push(out);
            }
            let sum = summarize_arm(arm, &outcomes);
            println!(
                "  [Cyc {:<38}] ok={}/{} med_FPM={:>9} (rel={:>8}, la={:>8}) fb={:>4} nnz={:>5}",
                sum.arm,
                sum.solves_ok,
                sum.trials,
                sum.median_total_fpm,
                sum.median_rel_fpm,
                sum.median_la_fpm,
                sum.mean_fb_cols,
                sum.mean_nnz
            );
            cyc_arm_jsons.push(format_arm_json(&sum));
        }

        cyclic_rung_jsons.push(format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"a_const\": {},\n",
                "      \"jacobian_order\": {},\n",
                "      \"cofactor_h\": {},\n",
                "      \"prime_r\": {},\n",
                "      \"arms\": [\n{}\n      ]\n",
                "    }}"
            ),
            p,
            cyc_curve.f[0],
            cyc_ord,
            cyc_h,
            cyc_r,
            cyc_arm_jsons.join(",\n")
        ));
    }

    let elapsed_ms = t_start.elapsed().as_millis() as u64;
    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_point_splitting_g2_20261204\",\n",
            "  \"genus\": 2,\n",
            "  \"cost_metric\": \"FPM = fmul + fsqr + 10 * finv\",\n",
            "  \"primes\": {:?},\n",
            "  \"seeds_per_rung\": {},\n",
            "  \"controls\": {{\n",
            "    \"coordinate_only_api\": true,\n",
            "    \"negative_checks_passed\": {},\n",
            "    \"deterministic_replay_checks_passed\": {},\n",
            "    \"aa_controls\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"microbench_g2_l1_splitting\": [\n{}\n  ],\n",
            "  \"microbench_g2_l2_harley_batch\": [\n{}\n  ],\n",
            "  \"general_quintic_ladder\": [\n{}\n  ],\n",
            "  \"cyclic_zeta5_quintic_ladder\": [\n{}\n  ],\n",
            "  \"wall_time_ms\": {}\n",
            "}}\n"
        ),
        PRIMES,
        SEEDS_PER_RUNG,
        negative_checks_passed,
        replay_checks_passed,
        aa_control_jsons.join(",\n"),
        split_json_entries.join(",\n"),
        harley_json_entries.join(",\n"),
        general_rung_jsons.join(",\n"),
        cyclic_rung_jsons.join(",\n"),
        elapsed_ms
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create receipt parent dir");
        }
    }
    fs::write(&out_path, json).expect("write JSON receipt");
    println!(
        "\nCampaign completed in {} ms -> wrote {} (neg_ok={}, replay_ok={})",
        elapsed_ms, out_path, negative_checks_passed, replay_checks_passed
    );
}

//! Round-2 Pure-IC Genus-2 Campaign Runner & JSON Receipt Generator.
//!
//! Benchmarks all 4 Round-2 Pure-IC Leads strictly IC-vs-IC against Frozen Round-1
//! Pure-IC Baselines on general ordinary non-special genus-2 curves across
//! `p in {131, 251, 521, 1031, 2081}` (`6` seeds/rung), including Remainder-Tree
//! batch-size `M` crossover sweep, `D_cap` contraction sweep, Order-Free CRT HECDLP,
//! A/A controls, negative controls, and deterministic bitwise replay checks.

use std::fs;
use std::path::Path;
use std::time::Instant;

use hecdlp_pure_ic_r2_g2_20261208::curve::{
    find_general_ordinary_g2_with_prime_subgroup, CurveG2, DivisorG2,
};
use hecdlp_pure_ic_r2_g2_20261208::exterior_vieta::{
    collect_gray_window_sieve_relations, decompose_divisor_exterior_vieta_cubic, PairwiseInvTable,
};
use hecdlp_pure_ic_r2_g2_20261208::field::{FieldTables, OpCount, Rng64};
use hecdlp_pure_ic_r2_g2_20261208::linalg::{reduce_and_solve_mod_r, FactorBase, LpReduceMode};
use hecdlp_pure_ic_r2_g2_20261208::rem_tree::benchmark_remainder_tree_batch_sizes;
use hecdlp_pure_ic_r2_g2_20261208::solver::{solve_pure_ic, PureIcArm, PureIcOutcome};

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
    assert!(!d1.is_identity());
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
    fb_over_sqrt_r_x1000: u64,
    mean_lp_vertices: usize,
    mean_group_steps: u64,
    mean_relations: usize,
    mean_reduced_cols: usize,
    mean_nnz: usize,
    max_row_weight: usize,
    mean_row_weight_x100: u64,
}

fn summarize_arm(arm: PureIcArm, runs: &[PureIcOutcome]) -> ArmSummary {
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
        fb_over_sqrt_r_x1000: runs.first().map_or(0, |r| r.fb_over_sqrt_r_x1000),
        mean_lp_vertices: runs.iter().map(|r| r.lp_vertices).sum::<usize>() / n,
        mean_group_steps: runs.iter().map(|r| r.group_steps).sum::<u64>() / (n as u64),
        mean_relations: runs.iter().map(|r| r.relations).sum::<usize>() / n,
        mean_reduced_cols: runs.iter().map(|r| r.reduced_cols).sum::<usize>() / n,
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
            "          \"fb_over_sqrt_r_x1000\": {},\n",
            "          \"mean_lp_vertices\": {},\n",
            "          \"mean_group_steps\": {},\n",
            "          \"mean_relations\": {},\n",
            "          \"mean_reduced_cols\": {},\n",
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
        s.fb_over_sqrt_r_x1000,
        s.mean_lp_vertices,
        s.mean_group_steps,
        s.mean_relations,
        s.mean_reduced_cols,
        s.mean_nnz,
        s.max_row_weight,
        s.mean_row_weight_x100
    )
}

fn main() {
    let t_start = Instant::now();
    let out_path = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "receipts/r2_genus2_campaign.json".to_string());

    println!(
        "=== Round-2 Pure-IC Genus-2 HECDLP Campaign (General Ordinary Non-Special Curves) ==="
    );
    println!("Primes: {:?}, Seeds/rung: {}", PRIMES, SEEDS_PER_RUNG);

    let arms = [
        PureIcArm::FrozenR1Cantor2LpIc,
        PureIcArm::FrozenR1HarleyVieta2LpIc,
        PureIcArm::FrozenR1OddPencilSieve2LpIc,
        PureIcArm::LeadR2L1SplitEvenPadeIc,
        PureIcArm::LeadR2L2RemainderTreeQuadIc,
        PureIcArm::LeadR2L3GrayExteriorVietaIc,
        PureIcArm::LeadR2L4BoundedContractIc,
        PureIcArm::LeadR2L4OrderFreeCrtIc,
    ];

    let mut rem_tree_jsons = Vec::new();
    let mut dcap_sweep_jsons = Vec::new();
    let mut ladder_jsons = Vec::new();
    let mut aa_jsons = Vec::new();
    let mut negative_checks_passed = 0usize;
    let mut replay_checks_passed = 0usize;

    for (rung_idx, &p) in PRIMES.iter().enumerate() {
        let curve_seed = 0x7416_2026u64 + (rung_idx as u64) * 137;
        let (curve, ord, h, r) = find_general_ordinary_g2_with_prime_subgroup(p, curve_seed, 4)
            .expect("general ordinary non-special curve");

        println!(
            "\n--- Rung p = {p} | General f = {:?} | #J = {ord} (h={h}, r={r}, det_HW={}) ---",
            curve.f, curve.invariants.det_hasse_witt
        );

        let challenges: Vec<(DivisorG2, DivisorG2, u64)> = (0..SEEDS_PER_RUNG)
            .map(|s| sample_challenge(&curve, h, r, 30_000 + p * 37 + (s as u64)))
            .collect();

        // 1. Lead R2-L2 Remainder-Tree batch-size M crossover sweep:
        let mut setup_ops = OpCount::ZERO;
        let tables = FieldTables::new_counted(p, &mut setup_ops);
        let fb_rt = FactorBase::new(
            &curve,
            (((p as f64).sqrt() * 1.8).ceil() as usize).min(((r as f64).sqrt() * 0.45) as usize),
            None,
            &tables,
            &mut setup_ops,
        );
        let rt_rows = benchmark_remainder_tree_batch_sizes(
            &curve,
            &challenges[0].0,
            &fb_rt,
            &tables,
            &[8, 16, 32, 64, 128],
        );
        for row in &rt_rows {
            rem_tree_jsons.push(format!(
                "    {{ \"p\": {}, \"fb_cols\": {}, \"batch_m\": {}, \"fpm_per_cand_x100\": {}, \"zero_lp\": {}, \"deg1_1lp\": {}, \"deg1_2lp\": {}, \"quad_1lp\": {} }}",
                row.p, row.fb_size, row.batch_m, row.tree_fpm_per_cand_x100,
                row.zero_lp_hits, row.deg1_1lp_hits, row.deg1_2lp_hits, row.quad_1lp_hits
            ));
        }
        println!(
            "  [R2-L2 RemTree] |B|={} FPM/cand: M=8:{:.2}, M=32:{:.2}, M=128:{:.2} (Quad-1LP={}/512)",
            fb_rt.num_fb,
            rt_rows[0].tree_fpm_per_cand_x100 as f64 / 100.0,
            rt_rows[2].tree_fpm_per_cand_x100 as f64 / 100.0,
            rt_rows[4].tree_fpm_per_cand_x100 as f64 / 100.0,
            rt_rows[2].quad_1lp_hits
        );

        // 2. Lead R2-L4a D_cap Contraction Sweep (`Implicit2Core` vs `D_cap in {2, 3, 4}` vs `SpanningTree`):
        {
            let mut sweep_ops = OpCount::ZERO;
            let mut fb_sw = FactorBase::new(
                &curve,
                (((p as f64).sqrt() * 2.4).ceil() as usize)
                    .min(((r as f64).sqrt() * 0.45) as usize),
                None,
                &tables,
                &mut sweep_ops,
            );
            let pair_inv = PairwiseInvTable::new_cold(p, &fb_sw, &mut sweep_ops);
            let mut sw_rng = Rng64::new(0x55EE_0000 + p);
            let v_tot = fb_sw.num_fb + fb_sw.total_lp_vertices();
            let (mut rels, _) = collect_gray_window_sieve_relations(
                &curve,
                &mut fb_sw,
                &pair_inv,
                &tables,
                2,
                false,
                ((v_tot * 114) / 100) + 22,
                &mut sw_rng,
                &mut sweep_ops,
            );
            let mask_fb = vec![true; fb_sw.num_fb];
            let mask_lp = vec![true; fb_sw.total_lp_vertices() + 1];
            rels.extend(decompose_divisor_exterior_vieta_cubic(
                &curve,
                &challenges[0].0,
                &fb_sw,
                &mask_fb,
                &mask_lp,
                &pair_inv,
                &tables,
                0,
                -1,
                2,
                &mut sweep_ops,
            ));
            rels.extend(decompose_divisor_exterior_vieta_cubic(
                &curve,
                &challenges[0].1,
                &fb_sw,
                &mask_fb,
                &mask_lp,
                &pair_inv,
                &tables,
                1,
                0,
                2,
                &mut sweep_ops,
            ));

            for (label, mode) in [
                ("Implicit2Core_D1", LpReduceMode::Implicit2Core),
                (
                    "BoundedContract_D2",
                    LpReduceMode::BoundedContract { d_cap: 2 },
                ),
                (
                    "BoundedContract_D3",
                    LpReduceMode::BoundedContract { d_cap: 3 },
                ),
                (
                    "BoundedContract_D4",
                    LpReduceMode::BoundedContract { d_cap: 4 },
                ),
                ("SpanningTree", LpReduceMode::SpanningTree),
            ] {
                let mut v_ops = OpCount::ZERO;
                let (d_opt, tel) = reduce_and_solve_mod_r(
                    &curve,
                    &challenges[0].0,
                    &challenges[0].1,
                    r,
                    &rels,
                    fb_sw.dense_base_cols(),
                    fb_sw.total_lp_vertices(),
                    mode,
                    &mut Rng64::new(0x1234 + p),
                    &mut v_ops,
                );
                assert_eq!(d_opt, Some(challenges[0].2));
                let la_fpm = (tel.reduce_ops + tel.wiedemann_ops).fpm();
                dcap_sweep_jsons.push(format!(
                    "    {{ \"p\": {}, \"mode\": \"{}\", \"reduced_cols\": {}, \"nnz\": {}, \"max_row_weight\": {}, \"la_fpm\": {} }}",
                    p, label, tel.reduced_cols, tel.nnz, tel.max_row_weight, la_fpm
                ));
            }
        }

        // 3. Head-to-head IC-vs-IC End-to-End Solves across all 8 Pure-IC Arms:
        let mut arm_jsons = Vec::new();
        for &arm in &arms {
            let mut outcomes = Vec::with_capacity(SEEDS_PER_RUNG);
            for (s, (d1, d2, secret_d)) in challenges.iter().enumerate() {
                let solver_seed = 0x7416_0000 + p * 109 + (s as u64) * 17;
                let r_arg = if arm == PureIcArm::LeadR2L4OrderFreeCrtIc {
                    None
                } else {
                    Some(r)
                };
                let out = solve_pure_ic(&curve, d1, d2, r_arg, solver_seed, arm);
                assert_eq!(
                    out.recovered_d,
                    Some(*secret_d),
                    "Arm {} failed at p={p} seed={s}",
                    arm.name()
                );
                assert_eq!(out.certified_r, Some(r));
                assert!(out.verified);
                assert!(out.fb_over_sqrt_r_x1000 < 500);

                if s == 0 {
                    let replay = solve_pure_ic(&curve, d1, d2, r_arg, solver_seed, arm);
                    assert_eq!(out.recovered_d, replay.recovered_d);
                    assert_eq!(out.certified_r, replay.certified_r);
                    assert_eq!(out.total_ops, replay.total_ops);
                    replay_checks_passed += 1;
                }
                outcomes.push(out);
            }
            let sum = summarize_arm(arm, &outcomes);
            println!(
                "  [{:<38}] ok={}/{} med_FPM={:>8} (setup={:>6}, rel={:>6}, la={:>7}) |B|={:>3} ({:.3}sr) steps={:>4} cols={:>3} max_w={:>2}",
                sum.arm,
                sum.solves_ok,
                sum.trials,
                sum.median_total_fpm,
                sum.median_setup_fpm,
                sum.median_rel_fpm,
                sum.median_la_fpm,
                sum.mean_fb_cols,
                sum.fb_over_sqrt_r_x1000 as f64 / 1000.0,
                sum.mean_group_steps,
                sum.mean_reduced_cols,
                sum.max_row_weight
            );
            arm_jsons.push(format_arm_json(&sum));
        }

        // 4. A/A Paired-Seed Control on `Lead-R2-L4-BoundedContract-IC`:
        let mut aa1 = Vec::with_capacity(SEEDS_PER_RUNG);
        let mut aa2 = Vec::with_capacity(SEEDS_PER_RUNG);
        for (s, (d1, d2, secret_d)) in challenges.iter().enumerate() {
            let o1 = solve_pure_ic(
                &curve,
                d1,
                d2,
                Some(r),
                0xAA01_0000 + p * 19 + (s as u64),
                PureIcArm::LeadR2L4BoundedContractIc,
            );
            let o2 = solve_pure_ic(
                &curve,
                d1,
                d2,
                Some(r),
                0xAA02_0000 + p * 19 + (s as u64),
                PureIcArm::LeadR2L4BoundedContractIc,
            );
            assert_eq!(o1.recovered_d, Some(*secret_d));
            assert_eq!(o2.recovered_d, Some(*secret_d));
            aa1.push(o1.total_ops.fpm());
            aa2.push(o2.total_ops.fpm());
        }
        let m1 = median_u64(&mut aa1);
        let m2 = median_u64(&mut aa2);
        let ratio_x1000 = ((m1 as f64 / m2.max(1) as f64) * 1000.0).round() as u64;
        aa_jsons.push(format!(
            "    {{ \"p\": {}, \"stream_a_median_fpm\": {}, \"stream_b_median_fpm\": {}, \"ratio_x1000\": {} }}",
            p, m1, m2, ratio_x1000
        ));

        // 5. Negative Controls (off-curve target rejected across all 4 Round-2 leads):
        let (nd1, mut nd2_bad, _) = challenges[0];
        nd2_bad.v[0] = (nd2_bad.v[0] + 1) % p;
        for neg_arm in [
            PureIcArm::LeadR2L1SplitEvenPadeIc,
            PureIcArm::LeadR2L2RemainderTreeQuadIc,
            PureIcArm::LeadR2L4BoundedContractIc,
            PureIcArm::LeadR2L4OrderFreeCrtIc,
        ] {
            let neg_out = solve_pure_ic(&curve, &nd1, &nd2_bad, Some(r), 0xDEAD_7416, neg_arm);
            assert!(neg_out.recovered_d.is_none() && !neg_out.verified);
            negative_checks_passed += 1;
        }

        ladder_jsons.push(format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"f_coeffs\": {:?},\n",
                "      \"depressed_coeffs\": {:?},\n",
                "      \"hasse_witt_det\": {},\n",
                "      \"a1\": {},\n",
                "      \"a2\": {},\n",
                "      \"jacobian_order\": {},\n",
                "      \"cofactor_h\": {},\n",
                "      \"prime_r\": {},\n",
                "      \"arms\": [\n{}\n      ]\n",
                "    }}"
            ),
            p,
            curve.f,
            curve.invariants.depressed,
            curve.invariants.det_hasse_witt,
            curve.invariants.a1,
            curve.invariants.a2,
            ord,
            h,
            r,
            arm_jsons.join(",\n")
        ));
    }

    let elapsed_ms = t_start.elapsed().as_millis() as u64;
    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_pure_ic_r2_g2_20261208\",\n",
            "  \"round\": 2,\n",
            "  \"genus\": 2,\n",
            "  \"pure_index_calculus_only\": true,\n",
            "  \"general_ordinary_non_special_only\": true,\n",
            "  \"cost_metric\": \"FPM = fmul + fsqr + 10 * finv\",\n",
            "  \"primes\": {:?},\n",
            "  \"seeds_per_rung\": {},\n",
            "  \"controls\": {{\n",
            "    \"coordinate_only_api\": true,\n",
            "    \"sub_sqrt_factor_base_enforced\": true,\n",
            "    \"negative_checks_passed\": {},\n",
            "    \"deterministic_replay_checks_passed\": {},\n",
            "    \"aa_controls\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"r2_l2_remainder_tree_sweep\": [\n{}\n  ],\n",
            "  \"r2_l4_dcap_contraction_sweep\": [\n{}\n  ],\n",
            "  \"general_ordinary_g2_ladder\": [\n{}\n  ],\n",
            "  \"wall_time_ms\": {}\n",
            "}}\n"
        ),
        PRIMES,
        SEEDS_PER_RUNG,
        negative_checks_passed,
        replay_checks_passed,
        aa_jsons.join(",\n"),
        rem_tree_jsons.join(",\n"),
        dcap_sweep_jsons.join(",\n"),
        ladder_jsons.join(",\n"),
        elapsed_ms
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create receipt dir");
        }
    }
    fs::write(&out_path, json).expect("write JSON receipt");
    println!(
        "\nRound-2 Genus-2 Pure-IC Campaign completed in {} ms -> wrote {} (neg_ok={}, replay_ok={})",
        elapsed_ms, out_path, negative_checks_passed, replay_checks_passed
    );
}

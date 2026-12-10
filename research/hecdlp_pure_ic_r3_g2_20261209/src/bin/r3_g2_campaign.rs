//! Round-3 Pure-IC Genus-2 Campaign Runner & Deterministic Timestamp-Free JSON Receipt Generator.
//!
//! Supports `--out <path>` (or `--out=<path>` or positional `<path>`, defaulting to
//! `receipts/r3_genus2_campaign.json`). Emits 100% deterministic timestamp-free JSON so
//! independent `--out` replay runs match byte-for-byte (`cmp -s` / `sha256`).

use std::fs;
use std::path::Path;
use std::time::Instant;

use hecdlp_pure_ic_r3_g2_20261209::curve::{
    find_general_ordinary_g2_with_prime_subgroup, CurveG2, DivisorG2,
};
use hecdlp_pure_ic_r3_g2_20261209::field::{FieldTables, OpCount, Rng64};
use hecdlp_pure_ic_r3_g2_20261209::linalg::WiedemannMode;
use hecdlp_pure_ic_r3_g2_20261209::ntt_rem_tree::benchmark_ntt_vs_schoolbook_crossover;
use hecdlp_pure_ic_r3_g2_20261209::solver::{
    solve_multi_target_pure_ic, solve_pure_ic_r3, PureIcArmR3, PureIcOutcomeR3,
};

const PRIMES: [u64; 6] = [131, 251, 521, 1031, 2081, 4099];
const SEEDS_PER_RUNG: usize = 5;

fn parse_out_path() -> String {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0usize;
    while i < args.len() {
        if args[i] == "--out" {
            if let Some(p) = args.get(i + 1) {
                return p.clone();
            }
        } else if let Some(p) = args[i].strip_prefix("--out=") {
            return p.to_string();
        } else if !args[i].starts_with('-') {
            return args[i].clone();
        }
        i += 1;
    }
    "receipts/r3_genus2_campaign.json".to_string()
}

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
    mean_quad_collisions: usize,
    mean_group_steps: u64,
    mean_relations: usize,
    mean_reduced_cols: usize,
    mean_nnz: usize,
    max_row_weight: usize,
    mean_seq_spmv_passes: u64,
}

fn summarize_arm(arm: PureIcArmR3, runs: &[PureIcOutcomeR3]) -> ArmSummary {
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
        mean_quad_collisions: runs.iter().map(|r| r.quad_1lp_collisions).sum::<usize>() / n,
        mean_group_steps: runs.iter().map(|r| r.group_steps).sum::<u64>() / (n as u64),
        mean_relations: runs.iter().map(|r| r.relations).sum::<usize>() / n,
        mean_reduced_cols: runs.iter().map(|r| r.reduced_cols).sum::<usize>() / n,
        mean_nnz: runs.iter().map(|r| r.matrix_nnz).sum::<usize>() / n,
        max_row_weight: runs.iter().map(|r| r.max_row_weight).max().unwrap_or(0),
        mean_seq_spmv_passes: runs.iter().map(|r| r.seq_spmv_passes).sum::<u64>() / (n as u64),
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
            "          \"mean_quad_1lp_collisions\": {},\n",
            "          \"mean_group_steps\": {},\n",
            "          \"mean_relations\": {},\n",
            "          \"mean_reduced_cols\": {},\n",
            "          \"mean_matrix_nnz\": {},\n",
            "          \"max_row_weight\": {},\n",
            "          \"mean_seq_spmv_passes\": {}\n",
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
        s.mean_quad_collisions,
        s.mean_group_steps,
        s.mean_relations,
        s.mean_reduced_cols,
        s.mean_nnz,
        s.max_row_weight,
        s.mean_seq_spmv_passes
    )
}

fn main() {
    let t_start = Instant::now();
    let out_path = parse_out_path();

    println!(
        "=== Round-3 Pure-IC Genus-2 Frontier Campaign (General Ordinary Non-Special Curves) ==="
    );
    println!("Primes: {:?}, Seeds/rung: {}", PRIMES, SEEDS_PER_RUNG);

    let arms = [
        PureIcArmR3::FrozenR2OddGrayCodeSieveIc,
        PureIcArmR3::FrozenR2SplitEvenPadeIc,
        PureIcArmR3::FrozenR2ScalarWiedemannDcapIc,
        PureIcArmR3::LeadR3L1NttRemTreeIc,
        PureIcArmR3::LeadR3L2FusedSplitEvenGrayPadeIc,
        PureIcArmR3::LeadR3L3RiemannRochL3DinfQuadSieveIc,
        PureIcArmR3::LeadR3L4BlockWiedemann4DcapIc,
        PureIcArmR3::LeadR3L4OrderFreeCrtBlock4Ic,
    ];

    let mut ntt_crossover_jsons = Vec::new();
    let mut multi_target_jsons = Vec::new();
    let mut ladder_jsons = Vec::new();
    let mut aa_jsons = Vec::new();
    let mut negative_checks_passed = 0usize;
    let mut replay_checks_passed = 0usize;

    for (rung_idx, &p) in PRIMES.iter().enumerate() {
        let curve_seed = 0x7586_2026u64 + (rung_idx as u64) * 149;
        let max_h = if p >= 2081 { 2 } else { 4 };
        let (curve, ord, h, r) = find_general_ordinary_g2_with_prime_subgroup(p, curve_seed, max_h)
            .expect("general ordinary non-special curve");

        println!(
            "\n--- Rung p = {p} | General f = {:?} | #J = {ord} (h={h}, r={r}, det_HW={}) ---",
            curve.f, curve.invariants.det_hasse_witt
        );

        let challenges: Vec<(DivisorG2, DivisorG2, u64)> = (0..SEEDS_PER_RUNG)
            .map(|s| sample_challenge(&curve, h, r, 40_000 + p * 41 + (s as u64)))
            .collect();

        // 1. Lead R3-L1 Multi-Prime NTT + Newton-Reciprocal Remainder-Tree Crossover Sweep
        // (`M in {16, 64, 256, 512}`, strictly sub-sqrt(r) factor bases up to `|B| = 1024` at `p = 4099`!):
        if p >= 521 {
            let mut setup_ops = OpCount::ZERO;
            let tables = FieldTables::new_counted(p, &mut setup_ops);
            let sub_sqrt_cap = ((r as f64).sqrt() * 0.45).floor() as usize;
            let sweep_bs: Vec<usize> = match p {
                521 => vec![64],
                1031 => vec![128, 256],
                2081 => vec![256, 512],
                4099 => vec![512, 1024],
                _ => vec![],
            };
            for &b_req in &sweep_bs {
                let fb_sz = b_req.min(sub_sqrt_cap);
                let rows = benchmark_ntt_vs_schoolbook_crossover(
                    &curve,
                    &challenges[0].0,
                    fb_sz,
                    &tables,
                    &[16, 64, 256, 512],
                );
                for row in &rows {
                    assert!(row.parity_100pct);
                    ntt_crossover_jsons.push(format!(
                        "    {{ \"p\": {}, \"fb_cols\": {}, \"batch_m\": {}, \"schoolbook_steady_fpm_x100\": {}, \"ntt_steady_fpm_x100\": {}, \"schoolbook_cold_fpm_x100\": {}, \"ntt_cold_fpm_x100\": {}, \"frob_cz_fpm_x100\": {}, \"parity_100pct\": {}, \"zero_lp\": {}, \"deg1_1lp\": {}, \"deg1_2lp\": {}, \"quad_1lp\": {} }}",
                        row.p,
                        row.fb_cols,
                        row.batch_m,
                        row.schoolbook_steady_fpm_per_cand_x100,
                        row.ntt_steady_fpm_per_cand_x100,
                        row.schoolbook_cold_fpm_per_cand_x100,
                        row.ntt_cold_fpm_per_cand_x100,
                        row.frob_cz_fpm_per_cand_x100,
                        row.parity_100pct,
                        row.zero_lp,
                        row.deg1_1lp,
                        row.deg1_2lp,
                        row.quad_1lp
                    ));
                }
                println!(
                    "  [R3-L1 NTT vs SB |B|={:>4}] steady FPM/cand: M=16 SB={:.2}/NTT={:.2}, M=256 SB={:.2}/NTT={:.2}, M=512 SB={:.2}/NTT={:.2} (FrobCZ={:.2}, parity=100%)",
                    rows[0].fb_cols,
                    rows[0].schoolbook_steady_fpm_per_cand_x100 as f64 / 100.0,
                    rows[0].ntt_steady_fpm_per_cand_x100 as f64 / 100.0,
                    rows[2].schoolbook_steady_fpm_per_cand_x100 as f64 / 100.0,
                    rows[2].ntt_steady_fpm_per_cand_x100 as f64 / 100.0,
                    rows[3].schoolbook_steady_fpm_per_cand_x100 as f64 / 100.0,
                    rows[3].ntt_steady_fpm_per_cand_x100 as f64 / 100.0,
                    rows[0].frob_cz_fpm_per_cand_x100 as f64 / 100.0
                );
            }
        }

        // 2. Head-to-head IC-vs-IC End-to-End Solves across all 8 Pure-IC Arms:
        let mut arm_jsons = Vec::new();
        for &arm in &arms {
            let mut outcomes = Vec::with_capacity(SEEDS_PER_RUNG);
            for (s, (d1, d2, secret_d)) in challenges.iter().enumerate() {
                let solver_seed = 0x7586_0000 + p * 113 + (s as u64) * 19;
                let r_arg = if arm == PureIcArmR3::LeadR3L4OrderFreeCrtBlock4Ic {
                    None
                } else {
                    Some(r)
                };
                let out = solve_pure_ic_r3(&curve, d1, d2, r_arg, solver_seed, arm);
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
                    let replay = solve_pure_ic_r3(&curve, d1, d2, r_arg, solver_seed, arm);
                    assert_eq!(out.recovered_d, replay.recovered_d);
                    assert_eq!(out.certified_r, replay.certified_r);
                    assert_eq!(out.seq_spmv_passes, replay.seq_spmv_passes);
                    assert_eq!(out.total_ops, replay.total_ops);
                    replay_checks_passed += 1;
                }
                outcomes.push(out);
            }
            let sum = summarize_arm(arm, &outcomes);
            println!(
                "  [{:<41}] ok={}/{} med_FPM={:>8} (set={:>6}, rel={:>6}, la={:>7}) |B|={:>3} ({:.3}sr) steps={:>4} cols={:>3} spmv={:>4}",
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
                sum.mean_seq_spmv_passes
            );
            arm_jsons.push(format_arm_json(&sum));
        }

        // 3. Lead R3-L4 Multi-Target (`K in {1, 4, 16}`) Known-Order & Order-Free (`r = None`) Sweep:
        {
            let d1 = challenges[0].0;
            let mut mt_rng = Rng64::new(0x4716_0000 + p);
            let mut gen_ops = OpCount::ZERO;
            let mut all_q = Vec::with_capacity(16);
            let mut all_d = Vec::with_capacity(16);
            for _ in 0..16 {
                let dk = 2 + mt_rng.gen_range(r - 3);
                all_d.push(dk);
                all_q.push(curve.harley_scalar_mul(&d1, dk, &mut gen_ops));
            }

            for (order_free, r_opt) in [(false, Some(r)), (true, None)] {
                for &k_batch in &[1usize, 4, 16] {
                    let mt_out = solve_multi_target_pure_ic(
                        &curve,
                        &d1,
                        &all_q[..k_batch],
                        r_opt,
                        0x9988_7586 + p + (k_batch as u64),
                        WiedemannMode::BlockB4,
                    );
                    assert!(
                        mt_out.all_verified,
                        "Multi-target K={k_batch} order_free={order_free} failed at p={p}"
                    );
                    assert_eq!(mt_out.certified_r, Some(r));
                    assert_eq!(mt_out.group_steps, 0);
                    let got: Vec<u64> = mt_out.recovered_ds.iter().copied().flatten().collect();
                    assert_eq!(got, all_d[..k_batch]);

                    let tot_fpm = mt_out.total_ops.fpm();
                    let per_target_fpm = tot_fpm / (k_batch as u64);
                    multi_target_jsons.push(format!(
                        "    {{ \"p\": {}, \"mode\": \"{}\", \"order_free\": {}, \"k_targets\": {}, \"total_fpm\": {}, \"fpm_per_target\": {}, \"rel_fpm\": {}, \"la_fpm\": {}, \"descent_fpm\": {}, \"seq_spmv_passes\": {}, \"reduced_cols\": {} }}",
                        p,
                        mt_out.mode_label,
                        order_free,
                        k_batch,
                        tot_fpm,
                        per_target_fpm,
                        mt_out.rel_ops.fpm(),
                        mt_out.la_ops.fpm(),
                        mt_out.descent_ops.fpm(),
                        mt_out.seq_spmv_passes,
                        mt_out.reduced_cols
                    ));
                }
            }
        }

        // 4. Same-Curve Same-Target Paired-Seed A/A Control on `Lead-R3-L4-BlockWiedemann4-Dcap-IC`:
        let mut aa1 = Vec::with_capacity(SEEDS_PER_RUNG);
        let mut aa2 = Vec::with_capacity(SEEDS_PER_RUNG);
        for (s, (d1, d2, secret_d)) in challenges.iter().enumerate() {
            let o1 = solve_pure_ic_r3(
                &curve,
                d1,
                d2,
                Some(r),
                0xAA01_0000 + p * 23 + (s as u64),
                PureIcArmR3::LeadR3L4BlockWiedemann4DcapIc,
            );
            let o2 = solve_pure_ic_r3(
                &curve,
                d1,
                d2,
                Some(r),
                0xAA02_0000 + p * 23 + (s as u64),
                PureIcArmR3::LeadR3L4BlockWiedemann4DcapIc,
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

        // 5. Negative Controls across all 4 Round-3 leads:
        let (nd1, mut nd2_bad, _) = challenges[0];
        nd2_bad.v[0] = (nd2_bad.v[0] + 1) % p;
        for neg_arm in [
            PureIcArmR3::LeadR3L1NttRemTreeIc,
            PureIcArmR3::LeadR3L2FusedSplitEvenGrayPadeIc,
            PureIcArmR3::LeadR3L3RiemannRochL3DinfQuadSieveIc,
            PureIcArmR3::LeadR3L4BlockWiedemann4DcapIc,
            PureIcArmR3::LeadR3L4OrderFreeCrtBlock4Ic,
        ] {
            let neg_out = solve_pure_ic_r3(&curve, &nd1, &nd2_bad, Some(r), 0xDEAD_7586, neg_arm);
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
    // Deterministic timestamp-free JSON receipt so `--out` replays match byte-for-byte!
    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_pure_ic_r3_g2_20261209\",\n",
            "  \"round\": 3,\n",
            "  \"genus\": 2,\n",
            "  \"pure_index_calculus_only\": true,\n",
            "  \"general_ordinary_non_special_only\": true,\n",
            "  \"cost_metric\": \"FPM = fmul + fsqr + 10 * finv (honestly charging F_p and 2-prime NTT ops)\",\n",
            "  \"primes\": {:?},\n",
            "  \"seeds_per_rung\": {},\n",
            "  \"controls\": {{\n",
            "    \"coordinate_only_api\": true,\n",
            "    \"sub_sqrt_factor_base_enforced\": true,\n",
            "    \"deterministic_timestamp_free_json\": true,\n",
            "    \"negative_checks_passed\": {},\n",
            "    \"deterministic_replay_checks_passed\": {},\n",
            "    \"aa_controls\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"r3_l1_ntt_remainder_tree_crossover\": [\n{}\n  ],\n",
            "  \"r3_l4_multi_target_and_order_free_sweep\": [\n{}\n  ],\n",
            "  \"general_ordinary_g2_ladder\": [\n{}\n  ]\n",
            "}}\n"
        ),
        PRIMES,
        SEEDS_PER_RUNG,
        negative_checks_passed,
        replay_checks_passed,
        aa_jsons.join(",\n"),
        ntt_crossover_jsons.join(",\n"),
        multi_target_jsons.join(",\n"),
        ladder_jsons.join(",\n")
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create receipt dir");
        }
    }
    fs::write(&out_path, json).expect("write JSON receipt");
    println!(
        "\nRound-3 Genus-2 Pure-IC Campaign completed in {} ms -> wrote {} (neg_ok={}, replay_ok={})",
        elapsed_ms, out_path, negative_checks_passed, replay_checks_passed
    );
}

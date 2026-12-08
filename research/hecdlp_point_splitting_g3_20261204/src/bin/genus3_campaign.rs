//! Pure-Rust Genus-3 HECDLP campaign benchmark and JSON receipt generator.
//! Emits `receipts/genus3_campaign.json` with exact op counts, matrix nnz,
//! scaling slopes, `c_base` sweep, cyclic Jacobi-sum ladder, and controls.

use std::fs;
use std::path::Path;
use std::time::Instant;

use hecdlp_point_splitting_g3_20261204::{
    ols_log2_slope, solve, ChallengeInstance, LaVariant, MumfordDiv3, OpCount, Rng64, SolveReceipt,
    SolverMethod,
};

#[derive(Clone, Debug, Default)]
struct ArmAgg {
    label: String,
    n_runs: usize,
    n_verified: usize,
    mean_total_fpm: f64,
    median_total_fpm: f64,
    mean_rel_fpm: f64,
    mean_la_fpm: f64,
    mean_total_fadd: f64,
    mean_finv: f64,
    mean_group_steps: f64,
    mean_trials: f64,
    mean_splits: f64,
    mean_quad_splits: f64,
    mean_relations: f64,
    mean_fb_size: f64,
    mean_matrix_nnz: f64,
    mean_row_weight: f64,
    mean_active_cols: f64,
    mean_priced_0_1: f64,
    mean_priced_1_0: f64,
}

fn aggregate(label: &str, recs: &[SolveReceipt]) -> ArmAgg {
    let n = recs.len().max(1) as f64;
    let mut fpms: Vec<u64> = recs.iter().map(|r| r.total_fpm()).collect();
    fpms.sort_unstable();
    let median = if fpms.is_empty() {
        0.0
    } else if fpms.len() % 2 == 1 {
        fpms[fpms.len() / 2] as f64
    } else {
        0.5 * ((fpms[fpms.len() / 2 - 1] + fpms[fpms.len() / 2]) as f64)
    };
    ArmAgg {
        label: label.to_string(),
        n_runs: recs.len(),
        n_verified: recs.iter().filter(|r| r.verified).count(),
        mean_total_fpm: recs.iter().map(|r| r.total_fpm() as f64).sum::<f64>() / n,
        median_total_fpm: median,
        mean_rel_fpm: recs.iter().map(|r| r.rel_fpm() as f64).sum::<f64>() / n,
        mean_la_fpm: recs.iter().map(|r| r.la_fpm() as f64).sum::<f64>() / n,
        mean_total_fadd: recs.iter().map(|r| r.total_ops.fadd as f64).sum::<f64>() / n,
        mean_finv: recs.iter().map(|r| r.total_ops.finv as f64).sum::<f64>() / n,
        mean_group_steps: recs.iter().map(|r| r.group_steps as f64).sum::<f64>() / n,
        mean_trials: recs.iter().map(|r| r.candidate_trials as f64).sum::<f64>() / n,
        mean_splits: recs.iter().map(|r| r.raw_splits as f64).sum::<f64>() / n,
        mean_quad_splits: recs.iter().map(|r| r.quad_1lp_splits as f64).sum::<f64>() / n,
        mean_relations: recs
            .iter()
            .map(|r| r.relations_collected as f64)
            .sum::<f64>()
            / n,
        mean_fb_size: recs.iter().map(|r| r.fb_size as f64).sum::<f64>() / n,
        mean_matrix_nnz: recs
            .iter()
            .map(|r| r.la_stats.matrix_nnz as f64)
            .sum::<f64>()
            / n,
        mean_row_weight: recs.iter().map(|r| r.la_stats.mean_row_weight).sum::<f64>() / n,
        mean_active_cols: recs
            .iter()
            .map(|r| r.la_stats.active_cols as f64)
            .sum::<f64>()
            / n,
        mean_priced_0_1: recs.iter().map(|r| r.total_ops.priced(0.1)).sum::<f64>() / n,
        mean_priced_1_0: recs.iter().map(|r| r.total_ops.priced(1.0)).sum::<f64>() / n,
    }
}

fn agg_to_json(a: &ArmAgg) -> String {
    format!(
        "{{\"method\":\"{}\",\"runs\":{},\"verified\":{},\"mean_total_fpm\":{:.2},\
\"median_total_fpm\":{:.2},\"mean_rel_fpm\":{:.2},\"mean_la_fpm\":{:.2},\
\"mean_total_fadd\":{:.2},\"mean_finv\":{:.2},\"mean_group_steps\":{:.2},\
\"mean_trials\":{:.2},\"mean_splits\":{:.2},\"mean_quad_splits\":{:.2},\
\"mean_relations\":{:.2},\"mean_fb_size\":{:.2},\"mean_matrix_nnz\":{:.2},\
\"mean_row_weight\":{:.3},\"mean_active_cols\":{:.2},\
\"mean_priced_add0_1\":{:.2},\"mean_priced_add1_0\":{:.2}}}",
        a.label,
        a.n_runs,
        a.n_verified,
        a.mean_total_fpm,
        a.median_total_fpm,
        a.mean_rel_fpm,
        a.mean_la_fpm,
        a.mean_total_fadd,
        a.mean_finv,
        a.mean_group_steps,
        a.mean_trials,
        a.mean_splits,
        a.mean_quad_splits,
        a.mean_relations,
        a.mean_fb_size,
        a.mean_matrix_nnz,
        a.mean_row_weight,
        a.mean_active_cols,
        a.mean_priced_0_1,
        a.mean_priced_1_0
    )
}

fn main() {
    let t0 = Instant::now();
    let primes: [u64; 5] = [127, 257, 521, 1031, 2053];
    let n_seeds: usize = 6;

    let main_methods: Vec<SolverMethod> = vec![
        SolverMethod::BaselineIcFull,
        SolverMethod::BaselineIc2LpTree { c_base: 1.0 },
        SolverMethod::LeadG3L1UnrolledFrob { c_base: 1.0 },
        SolverMethod::LeadG3L1ZeroCz { c_base: 1.0 },
        SolverMethod::LeadG3L1Quad1Lp { c_base: 1.0 },
        SolverMethod::LeadG3L2BatchedWalk {
            c_base: 1.0,
            lanes: 32,
        },
        SolverMethod::LeadG3L4ShortCycle { c_base: 1.0 },
        SolverMethod::LeadG3L4Implicit2Core { c_base: 1.0 },
        SolverMethod::LeadG3L3PencilSieve {
            c_base: 1.0,
            la: LaVariant::SpanningTreeGttd,
        },
        SolverMethod::LeadG3L3PencilSieve {
            c_base: 1.0,
            la: LaVariant::ShortestCycleBfs,
        },
        SolverMethod::LeadG3L3PencilSieve {
            c_base: 1.0,
            la: LaVariant::Implicit2Core,
        },
        SolverMethod::BaselineRho,
    ];

    // Pre-generate deterministic general-septic benchmark instances (p, 6 seeds each):
    let mut general_instances: Vec<(u64, Vec<ChallengeInstance>)> = Vec::new();
    for &p in &primes {
        let mut rung = Vec::with_capacity(n_seeds);
        let max_h = if p <= 257 { 256 } else { 1024 };
        for s_idx in 0..n_seeds {
            let inst_seed = 0x2026_1204_0000_0000u64 + p * 100 + (s_idx as u64) * 17 + 1;
            let inst = ChallengeInstance::generate_general(p, inst_seed, max_h)
                .expect("admissible general septic instance");
            rung.push(inst);
        }
        general_instances.push((p, rung));
    }

    // 1. Primary 5-prime ladder across all leads + baselines:
    let mut ladder_entries = Vec::new();
    let mut slope_series: Vec<Vec<f64>> = vec![Vec::new(); main_methods.len()];

    for (p, insts) in &general_instances {
        let mean_r_bits: f64 =
            insts.iter().map(|inst| (inst.r as f64).log2()).sum::<f64>() / (insts.len() as f64);
        let mut arm_jsons = Vec::new();
        for (m_idx, &method) in main_methods.iter().enumerate() {
            let mut recs = Vec::with_capacity(insts.len());
            for (s_idx, inst) in insts.iter().enumerate() {
                let solver_seed = 0x3333_0000u64 + (*p) * 1000 + (s_idx as u64) * 97 + 13;
                let rec = solve(&inst.curve, &inst.d1, &inst.d2, inst.r, solver_seed, method);
                assert!(
                    rec.verified
                        && rec.recovered_d == Some(inst.planted_scalar_for_harness_assert_only),
                    "FAILED p={} seed={} method={} reason={:?}",
                    p,
                    s_idx,
                    rec.method,
                    rec.rejected_reason
                );
                recs.push(rec);
            }
            let agg = aggregate(&method.label(), &recs);
            slope_series[m_idx].push(agg.mean_total_fpm);
            arm_jsons.push(agg_to_json(&agg));
        }
        ladder_entries.push(format!(
            "{{\"p\":{},\"seeds\":{},\"mean_log2_r\":{:.3},\"arms\":[{}]}}",
            p,
            insts.len(),
            mean_r_bits,
            arm_jsons.join(",")
        ));
    }

    let p_f64: Vec<f64> = primes.iter().map(|&p| p as f64).collect();
    let slope_jsons: Vec<String> = main_methods
        .iter()
        .enumerate()
        .map(|(i, m)| {
            let slope_all = ols_log2_slope(&p_f64, &slope_series[i]);
            let slope_upper = ols_log2_slope(&p_f64[2..], &slope_series[i][2..]);
            format!(
                "{{\"method\":\"{}\",\"slope_log2_fpm_vs_log2_p_all5\":{:.4},\
\"slope_upper3\":{:.4}}}",
                m.label(),
                slope_all,
                slope_upper
            )
        })
        .collect();

    // 2. Lead G3-L4 `c_base in {0.8, 1.0, 1.5}` sweep on p in {257, 521, 1031, 2053}:
    let c_values = [0.8_f64, 1.0, 1.5];
    let mut cbase_entries = Vec::new();
    for (p, insts) in &general_instances[1..] {
        let mut sweep_rows = Vec::new();
        for &c_base in &c_values {
            let variants = [
                SolverMethod::LeadG3L2BatchedWalk { c_base, lanes: 32 },
                SolverMethod::LeadG3L4ShortCycle { c_base },
                SolverMethod::LeadG3L4Implicit2Core { c_base },
                SolverMethod::LeadG3L3PencilSieve {
                    c_base,
                    la: LaVariant::SpanningTreeGttd,
                },
                SolverMethod::LeadG3L3PencilSieve {
                    c_base,
                    la: LaVariant::ShortestCycleBfs,
                },
                SolverMethod::LeadG3L3PencilSieve {
                    c_base,
                    la: LaVariant::Implicit2Core,
                },
            ];
            for &method in &variants {
                let mut recs = Vec::with_capacity(insts.len());
                for (s_idx, inst) in insts.iter().enumerate() {
                    let solver_seed = 0x4444_0000u64 + (*p) * 1000 + (s_idx as u64) * 53 + 7;
                    let rec = solve(&inst.curve, &inst.d1, &inst.d2, inst.r, solver_seed, method);
                    assert!(
                        rec.verified
                            && rec.recovered_d == Some(inst.planted_scalar_for_harness_assert_only),
                        "c_base sweep FAILED p={} method={}",
                        p,
                        rec.method
                    );
                    recs.push(rec);
                }
                let agg = aggregate(&method.label(), &recs);
                sweep_rows.push(agg_to_json(&agg));
            }
        }
        cbase_entries.push(format!(
            "{{\"p\":{},\"c_base_values\":[0.8,1.0,1.5],\"arms\":[{}]}}",
            p,
            sweep_rows.join(",")
        ));
    }

    // 3. Cyclic Jacobi-sum certified ladder `y^2 = x^7 + a` over `p = 1 mod 14`:
    let cyclic_primes: [u64; 5] = [127, 281, 547, 1009, 2017];
    let mut cyclic_entries = Vec::new();
    for &p in &cyclic_primes {
        let mut recs_sieve = Vec::new();
        let mut recs_walk = Vec::new();
        let mut recs_rho = Vec::new();
        let mut log2_r_sum = 0.0;
        for s_idx in 0..n_seeds {
            let inst_seed = 0x7140_0000u64 + p * 100 + (s_idx as u64) * 29 + 3;
            let inst = ChallengeInstance::generate_cyclic(p, inst_seed, 4096)
                .expect("admissible cyclic septic");
            log2_r_sum += (inst.r as f64).log2();
            let s_seed = 0x7141_0000u64 + p * 100 + (s_idx as u64) * 41 + 5;

            let r_s = solve(
                &inst.curve,
                &inst.d1,
                &inst.d2,
                inst.r,
                s_seed,
                SolverMethod::LeadG3L3PencilSieve {
                    c_base: 1.0,
                    la: LaVariant::ShortestCycleBfs,
                },
            );
            assert!(
                r_s.verified
                    && r_s.recovered_d == Some(inst.planted_scalar_for_harness_assert_only)
            );
            recs_sieve.push(r_s);

            let r_w = solve(
                &inst.curve,
                &inst.d1,
                &inst.d2,
                inst.r,
                s_seed,
                SolverMethod::LeadG3L4ShortCycle { c_base: 1.0 },
            );
            assert!(
                r_w.verified
                    && r_w.recovered_d == Some(inst.planted_scalar_for_harness_assert_only)
            );
            recs_walk.push(r_w);

            let r_rho = solve(
                &inst.curve,
                &inst.d1,
                &inst.d2,
                inst.r,
                s_seed,
                SolverMethod::BaselineRho,
            );
            assert!(
                r_rho.verified
                    && r_rho.recovered_d == Some(inst.planted_scalar_for_harness_assert_only)
            );
            recs_rho.push(r_rho);
        }
        let a_s = aggregate("G3-L3-PencilSieve-ShortCycle(c=1.0)", &recs_sieve);
        let a_w = aggregate("G3-L4-ShortCycleBFS(c=1.0)", &recs_walk);
        let a_r = aggregate("Baseline-Rho", &recs_rho);
        cyclic_entries.push(format!(
            "{{\"p\":{},\"seeds\":{},\"mean_log2_r\":{:.3},\"arms\":[{},{},{}]}}",
            p,
            n_seeds,
            log2_r_sum / (n_seeds as f64),
            agg_to_json(&a_s),
            agg_to_json(&a_w),
            agg_to_json(&a_r)
        ));
    }

    // 4. Controls: A/A paired control, Negative controls, Deterministic Replay
    let ctrl_insts = &general_instances[2].1; // p = 521
    let mut aa_a = Vec::new();
    let mut aa_b = Vec::new();
    let aa_method = SolverMethod::LeadG3L3PencilSieve {
        c_base: 1.0,
        la: LaVariant::ShortestCycleBfs,
    };
    for (i, inst) in ctrl_insts.iter().enumerate() {
        let ra = solve(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            0xAA00 + i as u64,
            aa_method,
        );
        let rb = solve(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            0xBB00 + i as u64,
            aa_method,
        );
        assert!(ra.verified && rb.verified && ra.recovered_d == rb.recovered_d);
        aa_a.push(ra);
        aa_b.push(rb);
    }
    let aa_ratio = (aa_a.iter().map(|r| r.total_fpm() as f64).sum::<f64>())
        / (aa_b.iter().map(|r| r.total_fpm() as f64).sum::<f64>());

    // Bitwise deterministic replay:
    let rep1 = solve(
        &ctrl_insts[0].curve,
        &ctrl_insts[0].d1,
        &ctrl_insts[0].d2,
        ctrl_insts[0].r,
        0xD00D,
        aa_method,
    );
    let rep2 = solve(
        &ctrl_insts[0].curve,
        &ctrl_insts[0].d1,
        &ctrl_insts[0].d2,
        ctrl_insts[0].r,
        0xD00D,
        aa_method,
    );
    let replay_exact = rep1.verified
        && rep1.recovered_d == rep2.recovered_d
        && rep1.total_ops == rep2.total_ops
        && rep1.la_stats.matrix_nnz == rep2.la_stats.matrix_nnz;
    assert!(replay_exact);

    // Negative controls:
    let mut mut_div = ctrl_insts[0].d2;
    mut_div.v[0] = (mut_div.v[0] + 1) % ctrl_insts[0].curve.p;
    let neg_mut = solve(
        &ctrl_insts[0].curve,
        &ctrl_insts[0].d1,
        &mut_div,
        ctrl_insts[0].r,
        1,
        aa_method,
    );
    let neg_id = solve(
        &ctrl_insts[0].curve,
        &MumfordDiv3::IDENTITY,
        &ctrl_insts[0].d2,
        ctrl_insts[0].r,
        2,
        aa_method,
    );
    let mut cyc_neg_opt = None;
    for s in 1..64u64 {
        if let Ok(c) = ChallengeInstance::generate_cyclic(127, s, 4096) {
            if c.cofactor > 1 {
                cyc_neg_opt = Some(c);
                break;
            }
        }
    }
    let cyc_neg = cyc_neg_opt.expect("cyclic curve at p=127 with cofactor > 1");
    let mut rng_n = Rng64::new(777);
    let mut dummy_ops = OpCount::ZERO;
    let mut non_sub_rejected = false;
    for _ in 0..256 {
        let cand = cyc_neg.curve.random_divisor(&mut rng_n, &mut dummy_ops);
        if !cyc_neg
            .curve
            .scalar_mul(&cand, cyc_neg.r, &mut dummy_ops)
            .is_identity()
        {
            let rec_ns = solve(&cyc_neg.curve, &cyc_neg.d1, &cand, cyc_neg.r, 3, aa_method);
            non_sub_rejected = !rec_ns.verified
                && rec_ns.recovered_d.is_none()
                && rec_ns.rejected_reason == Some("target_not_in_r_subgroup");
            break;
        }
    }
    assert!(!neg_mut.verified && !neg_id.verified && non_sub_rejected);

    let elapsed_ms = t0.elapsed().as_millis();
    let json = format!(
        "{{\n  \"schema\": \"hecdlp_g3_campaign/v1\",\n  \"genus\": 3,\n  \"elapsed_ms\": {},\n  \"kb_receipts\": [\n    \"source:2d3669196affd19d5c651097061df1a6\",\n    \"source:4b5890d7ce9410cf4c1f9a5b264e617d\",\n    \"source:7941c3f458dce0001ddcd14423fa8e84\",\n    \"source:4daa0de1a067796c4272d7d48ddb30f4\",\n    \"source:0550a958dcd2a68327a2ef3fb26ad575\"\n  ],\n  \"general_septic_ladder\": [\n    {}\n  ],\n  \"scaling_slopes\": [\n    {}\n  ],\n  \"c_base_sweep\": [\n    {}\n  ],\n  \"cyclic_jacobi_sum_ladder\": [\n    {}\n  ],\n  \"controls\": {{\n    \"aa_p\": 521,\n    \"aa_seeds\": {},\n    \"aa_fpm_ratio\": {:.4},\n    \"deterministic_replay_exact\": {},\n    \"negative_mutated_rejected\": {},\n    \"negative_identity_gen_rejected\": {},\n    \"negative_non_subgroup_rejected\": {}\n  }}\n}}\n",
        elapsed_ms,
        ladder_entries.join(",\n    "),
        slope_jsons.join(",\n    "),
        cbase_entries.join(",\n    "),
        cyclic_entries.join(",\n    "),
        n_seeds,
        aa_ratio,
        replay_exact,
        !neg_mut.verified && neg_mut.rejected_reason == Some("invalid_mumford_divisor"),
        !neg_id.verified && neg_id.rejected_reason == Some("identity_generator"),
        non_sub_rejected
    );

    let out_dir = Path::new("receipts");
    fs::create_dir_all(out_dir).expect("create receipts dir");
    let out_path = out_dir.join("genus3_campaign.json");
    fs::write(&out_path, &json).expect("write campaign json");
    println!(
        "Wrote {} ({} bytes) in {} ms",
        out_path.display(),
        json.len(),
        elapsed_ms
    );
}

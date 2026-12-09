//! Round-2 Genus-3 Pure Index Calculus Benchmark & JSON Receipt Emitter.
//! Strictly IC-vs-IC on general ordinary non-special curves (`Aut(C) = {+-1}`, `p`-rank 3).
//! Emits `receipts/r2_genus3_campaign.json`.

use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use hecdlp_pure_ic_r2_g3_20261208::curve::{
    validate_elliptic_non_special, ChallengeInstance, Genus3Curve, MumfordDiv3,
};
use hecdlp_pure_ic_r2_g3_20261208::linalg::LaVariant;
use hecdlp_pure_ic_r2_g3_20261208::ols_log2_slope;
use hecdlp_pure_ic_r2_g3_20261208::plane_quartic::{run_diem_plane_quartic_2lp, PlaneQuartic};
use hecdlp_pure_ic_r2_g3_20261208::solvers::{solve, SolveReceipt, SolverMethod};

#[derive(Clone, Debug)]
struct ArmSummary {
    arm: String,
    p: u64,
    trials: usize,
    verified: usize,
    mean_total_fpm: f64,
    median_total_fpm: f64,
    mean_setup_fpm: f64,
    mean_walk_fpm: f64,
    mean_split_fpm: f64,
    mean_ind_fpm: f64,
    mean_la_fpm: f64,
    mean_fpm_add015: f64,
    mean_fpm_inv30: f64,
    mean_fb_size: f64,
    mean_fb_over_sqrt_r: f64,
    mean_rels: f64,
    mean_cands: f64,
    mean_active_cols: f64,
    mean_matrix_nnz: f64,
    mean_row_weight: f64,
    mean_contracted_lp: f64,
    mean_crt_primes: f64,
}

fn summarize(arm: &str, p: u64, recs: &[SolveReceipt]) -> ArmSummary {
    let trials = recs.len();
    let verified = recs.iter().filter(|r| r.verified).count();
    let n = (trials.max(1)) as f64;
    let mut totals: Vec<f64> = recs.iter().map(|r| r.total_fpm() as f64).collect();
    totals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let median = if totals.is_empty() {
        0.0
    } else if totals.len() % 2 == 1 {
        totals[totals.len() / 2]
    } else {
        0.5 * (totals[totals.len() / 2 - 1] + totals[totals.len() / 2])
    };
    ArmSummary {
        arm: arm.to_string(),
        p,
        trials,
        verified,
        mean_total_fpm: recs.iter().map(|r| r.total_fpm() as f64).sum::<f64>() / n,
        median_total_fpm: median,
        mean_setup_fpm: recs.iter().map(|r| r.setup_ops.fpm() as f64).sum::<f64>() / n,
        mean_walk_fpm: recs.iter().map(|r| r.walk_ops.fpm() as f64).sum::<f64>() / n,
        mean_split_fpm: recs.iter().map(|r| r.split_ops.fpm() as f64).sum::<f64>() / n,
        mean_ind_fpm: recs.iter().map(|r| r.ind_ops.fpm() as f64).sum::<f64>() / n,
        mean_la_fpm: recs.iter().map(|r| r.la_ops.fpm() as f64).sum::<f64>() / n,
        mean_fpm_add015: recs.iter().map(|r| r.total_ops.priced(0.15)).sum::<f64>() / n,
        mean_fpm_inv30: recs
            .iter()
            .map(|r| (r.total_ops.fmul + r.total_ops.fsqr + 30 * r.total_ops.finv) as f64)
            .sum::<f64>()
            / n,
        mean_fb_size: recs.iter().map(|r| r.fb_size as f64).sum::<f64>() / n,
        mean_fb_over_sqrt_r: recs.iter().map(|r| r.fb_over_sqrt_r).sum::<f64>() / n,
        mean_rels: recs
            .iter()
            .map(|r| r.relations_collected as f64)
            .sum::<f64>()
            / n,
        mean_cands: recs.iter().map(|r| r.candidate_trials as f64).sum::<f64>() / n,
        mean_active_cols: recs
            .iter()
            .map(|r| r.la_stats.active_cols as f64)
            .sum::<f64>()
            / n,
        mean_matrix_nnz: recs
            .iter()
            .map(|r| r.la_stats.matrix_nnz as f64)
            .sum::<f64>()
            / n,
        mean_row_weight: recs.iter().map(|r| r.la_stats.mean_row_weight).sum::<f64>() / n,
        mean_contracted_lp: recs
            .iter()
            .map(|r| r.la_stats.contracted_lp_cols as f64)
            .sum::<f64>()
            / n,
        mean_crt_primes: recs
            .iter()
            .map(|r| r.la_stats.crt_primes_used as f64)
            .sum::<f64>()
            / n,
    }
}

fn arm_summary_to_json(s: &ArmSummary) -> String {
    format!(
        concat!(
            "{{\"arm\":\"{}\",\"p\":{},\"trials\":{},\"verified\":{},",
            "\"mean_total_fpm\":{:.2},\"median_total_fpm\":{:.2},",
            "\"mean_setup_fpm\":{:.2},\"mean_walk_fpm\":{:.2},\"mean_split_fpm\":{:.2},",
            "\"mean_ind_fpm\":{:.2},\"mean_la_fpm\":{:.2},",
            "\"mean_fpm_add015\":{:.2},\"mean_fpm_inv30\":{:.2},",
            "\"mean_fb_size\":{:.2},\"mean_fb_over_sqrt_r\":{:.6},",
            "\"mean_rels\":{:.2},\"mean_cands\":{:.2},",
            "\"mean_active_cols\":{:.2},\"mean_matrix_nnz\":{:.2},",
            "\"mean_row_weight\":{:.3},\"mean_contracted_lp\":{:.2},\"mean_crt_primes\":{:.2}}}"
        ),
        s.arm,
        s.p,
        s.trials,
        s.verified,
        s.mean_total_fpm,
        s.median_total_fpm,
        s.mean_setup_fpm,
        s.mean_walk_fpm,
        s.mean_split_fpm,
        s.mean_ind_fpm,
        s.mean_la_fpm,
        s.mean_fpm_add015,
        s.mean_fpm_inv30,
        s.mean_fb_size,
        s.mean_fb_over_sqrt_r,
        s.mean_rels,
        s.mean_cands,
        s.mean_active_cols,
        s.mean_matrix_nnz,
        s.mean_row_weight,
        s.mean_contracted_lp,
        s.mean_crt_primes,
    )
}

fn main() {
    let t0 = Instant::now();
    let primes = [127u64, 257, 521, 1031, 2053];
    let n_seeds = 4usize;

    // ── Generate frozen paired general-ordinary instances across all 5 primes ──
    let mut instances: Vec<(u64, Vec<ChallengeInstance>)> = Vec::new();
    for &p in &primes {
        let mut rung = Vec::with_capacity(n_seeds);
        for s in 0..n_seeds {
            let inst = ChallengeInstance::generate_general_ordinary(p, 1000 + (s as u64) * 37, 128)
                .unwrap_or_else(|e| {
                    panic!("failed to generate ordinary g=3 instance at p={p}: {e}")
                });
            assert_ne!(inst.curve.hw_det_mod_p, 0);
            rung.push(inst);
        }
        instances.push((p, rung));
    }
    eprintln!(
        "[r2-g3] generated {} general ordinary non-special instances in {:.2}s",
        primes.len() * n_seeds,
        t0.elapsed().as_secs_f64()
    );

    // ── 1. Primary Head-to-Head Pure-IC Ladder (Frozen R1 vs Round-2 Leads) ──
    let primary_arms: Vec<(&str, SolverMethod)> = vec![
        (
            "Frozen-R1-Cantor-2LP",
            SolverMethod::FrozenR1Cantor2Lp { c_base: 1.0 },
        ),
        (
            "Frozen-R1-ZeroCZ-BatchWalk",
            SolverMethod::FrozenR1ZeroCzBatchWalk { c_base: 1.0 },
        ),
        (
            "Frozen-R1-OddPencilSieve",
            SolverMethod::FrozenR1OddPencilSieve { c_base: 1.0 },
        ),
        (
            "R2-L1-SplitEvenPadeSieve",
            SolverMethod::R2L1SplitEvenPadeSieve {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        ),
        (
            "R2-L1-PadeDeg3Norm",
            SolverMethod::R2L1PadeDeg3Norm {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        ),
        (
            "R2-L2-RemTree-M64",
            SolverMethod::R2L2RemainderTreeBatch {
                c_base: 1.0,
                batch_m: 64,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        ),
        (
            "R2-L3-GrayCodeSieve",
            SolverMethod::R2L3GrayCodeSieve {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        ),
    ];

    let mut primary_rows: Vec<ArmSummary> = Vec::new();
    for &(arm_name, method) in &primary_arms {
        let ta = Instant::now();
        for (p, rung) in &instances {
            let mut recs = Vec::with_capacity(rung.len());
            for (si, inst) in rung.iter().enumerate() {
                let rec = solve(
                    &inst.curve,
                    &inst.d1,
                    &inst.d2,
                    Some(inst.r),
                    5000 + (si as u64) * 19,
                    method,
                );
                assert!(
                    rec.verified,
                    "primary arm {arm_name} failed at p={p} seed={si}: {:?}",
                    rec.rejected_reason
                );
                assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
                recs.push(rec);
            }
            primary_rows.push(summarize(arm_name, *p, &recs));
        }
        eprintln!(
            "[r2-g3] primary arm {:<26} done in {:.2}s",
            arm_name,
            ta.elapsed().as_secs_f64()
        );
    }

    // Compute OLS log2-log2 scaling slopes vs p across all 5 primes:
    let mut slopes_json = Vec::new();
    for &(arm_name, _) in &primary_arms {
        let xs: Vec<f64> = primes.iter().map(|&p| p as f64).collect();
        let ys: Vec<f64> = primes
            .iter()
            .map(|&p| {
                primary_rows
                    .iter()
                    .find(|r| r.arm == arm_name && r.p == p)
                    .unwrap()
                    .mean_total_fpm
            })
            .collect();
        let (beta, r2) = ols_log2_slope(&xs, &ys);
        let ys_la: Vec<f64> = primes
            .iter()
            .map(|&p| {
                primary_rows
                    .iter()
                    .find(|r| r.arm == arm_name && r.p == p)
                    .unwrap()
                    .mean_la_fpm
            })
            .collect();
        let (beta_la, r2_la) = ols_log2_slope(&xs, &ys_la);
        slopes_json.push(format!(
            "{{\"arm\":\"{arm_name}\",\"beta_total_vs_p\":{beta:.4},\"r2_total\":{r2:.5},\"beta_la_vs_p\":{beta_la:.4},\"r2_la\":{r2_la:.5}}}"
        ));
    }

    // ── 2. Lead R2-L2 Bernstein Remainder-Tree Batch Crossover Sweep (M in {16,32,64,128}) ──
    let mut l2_sweep_rows = Vec::new();
    let l2_primes = [257u64, 521, 1031];
    for &p in &l2_primes {
        let rung = &instances.iter().find(|x| x.0 == p).unwrap().1;
        for &batch_m in &[16usize, 32, 64, 128] {
            let method = SolverMethod::R2L2RemainderTreeBatch {
                c_base: 1.0,
                batch_m,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            };
            let mut recs = Vec::with_capacity(rung.len());
            for (si, inst) in rung.iter().enumerate() {
                let rec = solve(
                    &inst.curve,
                    &inst.d1,
                    &inst.d2,
                    Some(inst.r),
                    6000 + (si as u64) * 19,
                    method,
                );
                assert!(rec.verified);
                assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
                recs.push(rec);
            }
            let s = summarize(&format!("RemTree-M{batch_m}"), p, &recs);
            let fpm_per_cand = if s.mean_cands > 0.0 {
                s.mean_split_fpm / s.mean_cands
            } else {
                0.0
            };
            let fpm_per_rel = if s.mean_rels > 0.0 {
                (s.mean_setup_fpm + s.mean_walk_fpm + s.mean_split_fpm) / s.mean_rels
            } else {
                0.0
            };
            l2_sweep_rows.push(format!(
                "{{\"p\":{p},\"batch_m\":{batch_m},\"mean_setup_fpm\":{:.2},\"mean_split_fpm\":{:.2},\"mean_total_fpm\":{:.2},\"fpm_per_cand\":{:.2},\"fpm_per_rel\":{:.2}}}",
                s.mean_setup_fpm, s.mean_split_fpm, s.mean_total_fpm, fpm_per_cand, fpm_per_rel
            ));
        }
    }
    eprintln!(
        "[r2-g3] R2-L2 batch crossover sweep done ({:.2}s elapsed)",
        t0.elapsed().as_secs_f64()
    );

    // ── 3. Lead R2-L3b Non-Hyperelliptic Smooth Plane-Quartic Diem 2LP Crossover ──
    let mut pq_rows_json = Vec::new();
    let mut pq_xs = Vec::new();
    let mut pq_ys_total = Vec::new();
    let mut pq_ys_rel = Vec::new();
    for &p in &primes {
        let mut tot_sum = 0.0;
        let mut rel_sum = 0.0;
        let mut la_sum = 0.0;
        let mut setup_sum = 0.0;
        let mut fb_sum = 0.0;
        let mut lines_sum = 0.0;
        let mut rels_cnt = 0.0;
        let mut all_collinear = true;
        let mut all_solved = true;
        for si in 0..n_seeds {
            let q = PlaneQuartic::generate_general(p, 7000 + (si as u64) * 53)
                .unwrap_or_else(|e| panic!("plane quartic at p={p}: {e}"));
            let rec = run_diem_plane_quartic_2lp(
                &q,
                2.6,
                LaVariant::SpanningTreeGttd,
                1_000_000_007,
                7100 + (si as u64) * 29,
            );
            all_collinear &= rec.all_sections_verified_collinear;
            all_solved &= rec.la_solved;
            tot_sum += rec.total_fpm() as f64;
            setup_sum += rec.setup_ops.fpm() as f64;
            rel_sum += rec.rel_ops.fpm() as f64;
            la_sum += rec.la_ops.fpm() as f64;
            fb_sum += rec.fb_size as f64;
            lines_sum += rec.lines_tested as f64;
            rels_cnt += rec.relations_collected as f64;
        }
        assert!(all_collinear, "plane quartic collinearity failed at p={p}");
        assert!(all_solved, "plane quartic Diem LA failed at p={p}");
        let n = n_seeds as f64;
        let mean_tot = tot_sum / n;
        let mean_rel = rel_sum / n;
        let hyp_gray = primary_rows
            .iter()
            .find(|r| r.arm == "R2-L3-GrayCodeSieve" && r.p == p)
            .unwrap()
            .mean_total_fpm;
        let hyp_even = primary_rows
            .iter()
            .find(|r| r.arm == "R2-L1-SplitEvenPadeSieve" && r.p == p)
            .unwrap()
            .mean_total_fpm;
        pq_xs.push(p as f64);
        pq_ys_total.push(mean_tot);
        pq_ys_rel.push(mean_rel);
        pq_rows_json.push(format!(
            concat!(
                "{{\"p\":{},\"trials\":{},\"all_collinear\":{},\"all_la_solved\":{},",
                "\"mean_fb_size\":{:.2},\"mean_lines_tested\":{:.2},\"mean_rels\":{:.2},",
                "\"mean_setup_fpm\":{:.2},\"mean_rel_fpm\":{:.2},\"mean_la_fpm\":{:.2},",
                "\"mean_total_fpm\":{:.2},\"ratio_hyp_gray_over_pq\":{:.3},\"ratio_hyp_even_over_pq\":{:.3}}}"
            ),
            p,
            n_seeds,
            all_collinear,
            all_solved,
            fb_sum / n,
            lines_sum / n,
            rels_cnt / n,
            setup_sum / n,
            mean_rel,
            la_sum / n,
            mean_tot,
            hyp_gray / mean_tot,
            hyp_even / mean_tot
        ));
    }
    let (pq_beta_tot, pq_r2_tot) = ols_log2_slope(&pq_xs, &pq_ys_total);
    let (pq_beta_rel, pq_r2_rel) = ols_log2_slope(&pq_xs, &pq_ys_rel);
    eprintln!(
        "[r2-g3] R2-L3b plane-quartic Diem 2LP done ({:.2}s elapsed, beta_tot={:.3}, beta_rel={:.3})",
        t0.elapsed().as_secs_f64(),
        pq_beta_tot,
        pq_beta_rel
    );

    // ── 4. Lead R2-L4a Bounded-Degree 2-Core Contraction Pareto Sweep ──
    let mut l4a_rows = Vec::new();
    let l4a_primes = [257u64, 521, 1031, 2053];
    let la_variants = [
        ("SpanningTreeGttd", LaVariant::SpanningTreeGttd),
        ("Implicit2Core", LaVariant::Implicit2Core),
        ("Bounded2Core-D2", LaVariant::Bounded2Core { d_cap: 2 }),
        ("Bounded2Core-D3", LaVariant::Bounded2Core { d_cap: 3 }),
        ("Bounded2Core-D4", LaVariant::Bounded2Core { d_cap: 4 }),
    ];
    for &p in &l4a_primes {
        let rung = &instances.iter().find(|x| x.0 == p).unwrap().1;
        for &(vname, la) in &la_variants {
            let method = SolverMethod::R2L3GrayCodeSieve { c_base: 1.0, la };
            let mut recs = Vec::with_capacity(rung.len());
            for (si, inst) in rung.iter().enumerate() {
                let rec = solve(
                    &inst.curve,
                    &inst.d1,
                    &inst.d2,
                    Some(inst.r),
                    8000 + (si as u64) * 19,
                    method,
                );
                assert!(rec.verified, "L4a {vname} failed at p={p}");
                assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
                recs.push(rec);
            }
            l4a_rows.push(arm_summary_to_json(&summarize(vname, p, &recs)));
        }
    }
    eprintln!(
        "[r2-g3] R2-L4a bounded 2-core Pareto sweep done ({:.2}s elapsed)",
        t0.elapsed().as_secs_f64()
    );

    // ── 5. Lead R2-L4b Order-Free Multi-Prime CRT HECDLP (r_or_none = None) ──
    let mut l4b_rows = Vec::new();
    let l4b_primes = [127u64, 257, 521];
    for &p in &l4b_primes {
        let rung = &instances.iter().find(|x| x.0 == p).unwrap().1;
        let mut recs = Vec::with_capacity(rung.len());
        let mut exact_order_hits = 0usize;
        for (si, inst) in rung.iter().enumerate() {
            let rec = solve(
                &inst.curve,
                &inst.d1,
                &inst.d2,
                None,
                9000 + (si as u64) * 23,
                SolverMethod::R2L4OrderFreeCrt { c_base: 0.8 },
            );
            assert!(
                rec.verified,
                "R2-L4b order-free failed at p={p} seed={si}: {:?}",
                rec.rejected_reason
            );
            assert_eq!(rec.r_supplied, None);
            assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
            if rec.r_recovered_order_free == Some(inst.r) {
                exact_order_hits += 1;
            }
            recs.push(rec);
        }
        assert_eq!(exact_order_hits, rung.len());
        let s = summarize("R2-L4-OrderFree-CRT", p, &recs);
        let known_gray = primary_rows
            .iter()
            .find(|r| r.arm == "R2-L3-GrayCodeSieve" && r.p == p)
            .unwrap()
            .mean_total_fpm;
        l4b_rows.push(format!(
            "{{\"p\":{p},\"trials\":{},\"verified\":{},\"exact_order_recovered\":{},\"mean_crt_primes\":{:.2},\"mean_fb_size\":{:.2},\"mean_la_fpm\":{:.2},\"mean_total_fpm\":{:.2},\"overhead_vs_known_order_gray\":{:.3}}}",
            s.trials, s.verified, exact_order_hits, s.mean_crt_primes, s.mean_fb_size, s.mean_la_fpm, s.mean_total_fpm, s.mean_total_fpm / known_gray
        ));
    }
    eprintln!(
        "[r2-g3] R2-L4b order-free CRT ladder done ({:.2}s elapsed)",
        t0.elapsed().as_secs_f64()
    );

    // ── 6. Mandatory Scientific Controls ──
    let mut rejected_curves = 0usize;
    if validate_elliptic_non_special(127, 0, 7, None).is_err() {
        rejected_curves += 1;
    }
    if validate_elliptic_non_special(127, 5, 0, None).is_err() {
        rejected_curves += 1;
    }
    if validate_elliptic_non_special(127, 124, 2, None).is_err() {
        rejected_curves += 1;
    }
    if validate_elliptic_non_special(127, 3, 5, Some(127)).is_err() {
        rejected_curves += 1;
    }
    if validate_elliptic_non_special(127, 3, 5, Some(128)).is_err() {
        rejected_curves += 1;
    }
    if validate_elliptic_non_special(103, 3, 5, Some(17)).is_err() {
        rejected_curves += 1;
    }
    if Genus3Curve::new_general_ordinary(127, [5, 0, 0, 0, 0, 0, 0, 1]).is_err() {
        rejected_curves += 1;
    }
    if Genus3Curve::new_general_ordinary(127, [0, 5, 0, 0, 0, 0, 0, 1]).is_err() {
        rejected_curves += 1;
    }
    if Genus3Curve::new_general_ordinary(127, [0, 3, 0, 5, 0, 7, 0, 1]).is_err() {
        rejected_curves += 1;
    }
    if Genus3Curve::new_general_ordinary(127, [0, 0, 3, 5, 7, 11, 2, 1]).is_err() {
        rejected_curves += 1;
    }
    let mut fermat = [0u64; 15];
    fermat[0] = 1;
    fermat[10] = 1;
    fermat[14] = 1;
    if PlaneQuartic::new_general_smooth(127, fermat).is_err() {
        rejected_curves += 1;
    }
    assert_eq!(rejected_curves, 11);

    // A/A control, negative controls, and deterministic replay on p=257 instance 0:
    let ctrl_inst = &instances[1].1[0];
    let ctrl_m = SolverMethod::R2L1SplitEvenPadeSieve {
        c_base: 1.0,
        la: LaVariant::Bounded2Core { d_cap: 3 },
    };
    let aa1 = solve(
        &ctrl_inst.curve,
        &ctrl_inst.d1,
        &ctrl_inst.d2,
        Some(ctrl_inst.r),
        4242,
        ctrl_m,
    );
    let aa2 = solve(
        &ctrl_inst.curve,
        &ctrl_inst.d1,
        &ctrl_inst.d2,
        Some(ctrl_inst.r),
        4242,
        ctrl_m,
    );
    let aa_ratio = (aa1.total_fpm() as f64) / (aa2.total_fpm() as f64);
    let replay_exact = aa1.verified
        && aa2.verified
        && aa1.recovered_d == aa2.recovered_d
        && aa1.total_ops == aa2.total_ops
        && aa1.la_ops == aa2.la_ops;
    assert!(replay_exact);

    let mut bad_d2 = ctrl_inst.d2;
    bad_d2.v[0] = (bad_d2.v[0] + 1) % ctrl_inst.curve.p;
    let neg1 = solve(
        &ctrl_inst.curve,
        &ctrl_inst.d1,
        &bad_d2,
        Some(ctrl_inst.r),
        1,
        ctrl_m,
    );
    let neg2 = solve(
        &ctrl_inst.curve,
        &MumfordDiv3::IDENTITY,
        &ctrl_inst.d2,
        Some(ctrl_inst.r),
        1,
        ctrl_m,
    );
    let neg3 = solve(
        &ctrl_inst.curve,
        &ctrl_inst.d1,
        &ctrl_inst.d2,
        None,
        1,
        ctrl_m,
    );
    let neg4 = solve(
        &ctrl_inst.curve,
        &ctrl_inst.d1,
        &ctrl_inst.d2,
        Some(ctrl_inst.r + 2),
        1,
        ctrl_m,
    );
    let neg_all_rejected = !neg1.verified && !neg2.verified && !neg3.verified && !neg4.verified;
    assert!(neg_all_rejected);

    let wall_secs = t0.elapsed().as_secs_f64();

    // ── Emit clean JSON receipt ──
    let primary_json: Vec<String> = primary_rows.iter().map(arm_summary_to_json).collect();
    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_pure_ic_r2_g3_20261208\",\n",
            "  \"genus\": 3,\n",
            "  \"pure_ic_only\": true,\n",
            "  \"general_ordinary_non_special_only\": true,\n",
            "  \"cost_model\": \"FPM = fmul + fsqr + 10*finv (plus sensitivity w=1 and w=30)\",\n",
            "  \"primes\": [127, 257, 521, 1031, 2053],\n",
            "  \"seeds_per_rung\": {},\n",
            "  \"wall_seconds\": {:.3},\n",
            "  \"primary_ladder\": [\n    {}\n  ],\n",
            "  \"primary_scaling_slopes\": [\n    {}\n  ],\n",
            "  \"r2_l2_batch_crossover_sweep\": [\n    {}\n  ],\n",
            "  \"r2_l3b_plane_quartic_crossover\": {{\n",
            "    \"beta_total_vs_p\": {:.4},\n",
            "    \"r2_total\": {:.5},\n",
            "    \"beta_rel_vs_p\": {:.4},\n",
            "    \"r2_rel\": {:.5},\n",
            "    \"rungs\": [\n      {}\n    ]\n",
            "  }},\n",
            "  \"r2_l4a_bounded_2core_pareto\": [\n    {}\n  ],\n",
            "  \"r2_l4b_order_free_crt_ladder\": [\n    {}\n  ],\n",
            "  \"controls\": {{\n",
            "    \"curve_eligibility_rejections_passed\": {},\n",
            "    \"aa_paired_seed_ratio\": {:.6},\n",
            "    \"negative_controls_all_rejected\": {},\n",
            "    \"deterministic_replay_exact\": {}\n",
            "  }}\n",
            "}}\n"
        ),
        n_seeds,
        wall_secs,
        primary_json.join(",\n    "),
        slopes_json.join(",\n    "),
        l2_sweep_rows.join(",\n    "),
        pq_beta_tot,
        pq_r2_tot,
        pq_beta_rel,
        pq_r2_rel,
        pq_rows_json.join(",\n      "),
        l4a_rows.join(",\n    "),
        l4b_rows.join(",\n    "),
        rejected_curves,
        aa_ratio,
        neg_all_rejected,
        replay_exact,
    );

    let out_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("receipts");
    fs::create_dir_all(&out_dir).expect("create receipts dir");
    let out_path = out_dir.join("r2_genus3_campaign.json");
    fs::write(&out_path, &json).expect("write campaign json");
    println!(
        "Wrote {} ({} bytes) in {:.2}s",
        out_path.display(),
        json.len(),
        wall_secs
    );
}

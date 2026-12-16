//! Round-4 Pure Index Calculus Genus-3 (`g = 3`) Head-to-Head Campaign Runner.
//!
//! Pure zero-dependency Rust. Supports `--out <path>` and emits strictly deterministic
//! timestamp-free JSON to `receipts/r4_genus3_campaign.json` (by default).
//!
//! Disjoint Solve Ledger (`solve_accounting`):
//! - `disjoint_known_order_solves`: primary hyperelliptic ladder + live `QuarticJacobian3` DLP ladder
//! - `disjoint_order_free_solves`: `R4-L4c` Unimodular-SGE Order-Free Multi-Target (`K in {1,4,16,32}`)
//! - `disjoint_control_solves`: independent-seed A/A paired runs + identical-seed replay runs
//! - `non_dlp_benchmark_runs`: `R4-L1a` Pellet prefilter + `R4-L1b` Scaled NTT crossover cells

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use hecdlp_pure_ic_r4_g3_20261210::curve::{
    validate_elliptic_non_special, ChallengeInstance, Genus3Curve, MumfordDiv3,
};
use hecdlp_pure_ic_r4_g3_20261210::field::{OpCount, Rng64};
use hecdlp_pure_ic_r4_g3_20261210::linalg::LaVariant;
use hecdlp_pure_ic_r4_g3_20261210::ols_log2_slope;
use hecdlp_pure_ic_r4_g3_20261210::plane_quartic::PlaneQuartic;
use hecdlp_pure_ic_r4_g3_20261210::quartic_ic::{
    solve_quartic_dlp, QuarticChallengeInstance, QuarticSolverMethod,
};
use hecdlp_pure_ic_r4_g3_20261210::r4_bigray_sieve::{
    solve_r4_hyperelliptic_stack, solve_r4_order_free_multi_target,
};
use hecdlp_pure_ic_r4_g3_20261210::r4_pellet_ntt::{
    benchmark_pellet_prefilter, benchmark_scaled_ntt_crossover,
};
use hecdlp_pure_ic_r4_g3_20261210::solvers::{solve, SolverMethod};

#[derive(Clone, Debug)]
struct PrimaryArmRung {
    arm: &'static str,
    p: u64,
    trials: usize,
    solved: usize,
    mean_log2_r: f64,
    mean_fb_size: f64,
    mean_fb_over_sqrt_r: f64,
    mean_setup_fpm: f64,
    mean_split_fpm: f64,
    mean_ind_fpm: f64,
    mean_la_fpm: f64,
    mean_verify_fpm: f64,
    mean_total_fpm: f64,
    mean_fpm_add015: f64,
    mean_fpm_inv30: f64,
    mean_sge_orig_cols: f64,
    mean_sge_core_cols: f64,
    mean_sge_dim_drop_pct: f64,
    mean_bw_width: f64,
    mean_bw_seq_passes: f64,
    mean_mod_reds_delayed: f64,
    mean_mod_reds_naive: f64,
    mean_matrix_nnz: f64,
}

fn arm_rung_to_json(r: &PrimaryArmRung) -> String {
    format!(
        concat!(
            "{{\"arm\":\"{}\",\"p\":{},\"trials\":{},\"solved\":{},",
            "\"mean_log2_r\":{:.3},\"mean_fb_size\":{:.2},\"mean_fb_over_sqrt_r\":{:.5},",
            "\"mean_setup_fpm\":{:.2},\"mean_split_fpm\":{:.2},\"mean_ind_fpm\":{:.2},",
            "\"mean_la_fpm\":{:.2},\"mean_verify_fpm\":{:.2},\"mean_total_fpm\":{:.2},",
            "\"mean_fpm_add015\":{:.2},\"mean_fpm_inv30\":{:.2},",
            "\"mean_sge_orig_cols\":{:.2},\"mean_sge_core_cols\":{:.2},\"mean_sge_dim_drop_pct\":{:.2},",
            "\"mean_bw_width\":{:.2},\"mean_bw_seq_passes\":{:.2},",
            "\"mean_mod_reds_delayed\":{:.2},\"mean_mod_reds_naive\":{:.2},\"mean_matrix_nnz\":{:.2}}}"
        ),
        r.arm,
        r.p,
        r.trials,
        r.solved,
        r.mean_log2_r,
        r.mean_fb_size,
        r.mean_fb_over_sqrt_r,
        r.mean_setup_fpm,
        r.mean_split_fpm,
        r.mean_ind_fpm,
        r.mean_la_fpm,
        r.mean_verify_fpm,
        r.mean_total_fpm,
        r.mean_fpm_add015,
        r.mean_fpm_inv30,
        r.mean_sge_orig_cols,
        r.mean_sge_core_cols,
        r.mean_sge_dim_drop_pct,
        r.mean_bw_width,
        r.mean_bw_seq_passes,
        r.mean_mod_reds_delayed,
        r.mean_mod_reds_naive,
        r.mean_matrix_nnz,
    )
}

#[derive(Clone, Copy)]
enum HyperArm {
    FrozenR3OddGrayGttd,
    FrozenR3SplitEvenGrayGttd,
    FrozenR3BlockWiedemannB4Gttd,
    R4L3aBiGraySplitEvenGttd,
    R4L3bOddGrayMarkowitzSgeScalar,
    R4L4aOddGraySgeBwB8,
    R4L4bBiGraySplitEvenSgeBwB8,
}

impl HyperArm {
    fn label(self) -> &'static str {
        match self {
            Self::FrozenR3OddGrayGttd => "Frozen-R3-OddGrayCodeSieve-GTTD",
            Self::FrozenR3SplitEvenGrayGttd => "Frozen-R3-SplitEvenGraySieve-GTTD",
            Self::FrozenR3BlockWiedemannB4Gttd => "Frozen-R3-BlockWiedemann-b4-GTTD",
            Self::R4L3aBiGraySplitEvenGttd => "R4-L3a-BiGraySplitEven-GTTD",
            Self::R4L3bOddGrayMarkowitzSgeScalar => "R4-L3b-OddGray-MarkowitzSGE-Scalar",
            Self::R4L4aOddGraySgeBwB8 => "R4-L4a-OddGray-SGE-BlockWiedemann-b8",
            Self::R4L4bBiGraySplitEvenSgeBwB8 => "R4-L4b-BiGraySplitEven-SGE-BW-b8",
        }
    }
}

fn main() {
    let t0 = Instant::now();
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("receipts")
        .join("r4_genus3_campaign.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let mut disjoint_known_order_solves = 0usize;
    let mut disjoint_order_free_solves = 0usize;
    let mut disjoint_control_solves = 0usize;
    let mut non_dlp_benchmark_runs = 0usize;

    // ── 1. Primary 6-Rung Hyperelliptic IC-vs-IC Ladder (p = 127..4099, 3 seeds/rung) ──
    let primes: [u64; 6] = [127, 257, 521, 1031, 2053, 4099];
    let n_seeds = 3usize;

    let mut instances: Vec<(u64, Vec<ChallengeInstance>)> = Vec::with_capacity(primes.len());
    for &p in &primes {
        let mut rung = Vec::with_capacity(n_seeds);
        for si in 0..n_seeds {
            let inst_seed = 4000 + p * 7 + (si as u64) * 53;
            let inst = ChallengeInstance::generate_general_ordinary(p, inst_seed, 96)
                .unwrap_or_else(|e| {
                    panic!("failed generating general ordinary curve at p={p} si={si}: {e}")
                });
            rung.push(inst);
        }
        instances.push((p, rung));
    }
    eprintln!(
        "[r4-g3] generated {} general ordinary hyperelliptic instances (p=127..4099) in {:.2}s",
        primes.len() * n_seeds,
        t0.elapsed().as_secs_f64()
    );

    let arms = [
        HyperArm::FrozenR3OddGrayGttd,
        HyperArm::FrozenR3SplitEvenGrayGttd,
        HyperArm::FrozenR3BlockWiedemannB4Gttd,
        HyperArm::R4L3aBiGraySplitEvenGttd,
        HyperArm::R4L3bOddGrayMarkowitzSgeScalar,
        HyperArm::R4L4aOddGraySgeBwB8,
        HyperArm::R4L4bBiGraySplitEvenSgeBwB8,
    ];

    let mut primary_rows: Vec<PrimaryArmRung> = Vec::new();
    let mut slopes_json: Vec<String> = Vec::new();

    for &arm in &arms {
        let t_arm = Instant::now();
        let mut xs_p = Vec::new();
        let mut ys_tot = Vec::new();
        let mut ys_la = Vec::new();

        for (p, rung) in &instances {
            let mut sum_log2_r = 0.0;
            let mut sum_fb = 0.0;
            let mut sum_fb_ratio = 0.0;
            let mut sum_setup = 0.0;
            let mut sum_split = 0.0;
            let mut sum_ind = 0.0;
            let mut sum_la = 0.0;
            let mut sum_verify = 0.0;
            let mut sum_total = 0.0;
            let mut sum_add015 = 0.0;
            let mut sum_inv30 = 0.0;
            let mut sum_sge_orig = 0.0;
            let mut sum_sge_core = 0.0;
            let mut sum_sge_drop = 0.0;
            let mut sum_bw_w = 0.0;
            let mut sum_bw_pass = 0.0;
            let mut sum_red_del = 0.0;
            let mut sum_red_naive = 0.0;
            let mut sum_nnz = 0.0;
            let mut solved = 0usize;

            for (si, inst) in rung.iter().enumerate() {
                let s_seed = 777 + (si as u64) * 19 + (*p << 3);
                let (rec, tel_opt) = match arm {
                    HyperArm::FrozenR3OddGrayGttd => (
                        solve(
                            &inst.curve,
                            &inst.d1,
                            &inst.d2,
                            Some(inst.r),
                            s_seed,
                            SolverMethod::R2L3GrayCodeSieve {
                                c_base: 1.0,
                                la: LaVariant::SpanningTreeGttd,
                            },
                        ),
                        None,
                    ),
                    HyperArm::FrozenR3SplitEvenGrayGttd => (
                        solve(
                            &inst.curve,
                            &inst.d1,
                            &inst.d2,
                            Some(inst.r),
                            s_seed,
                            SolverMethod::R3L2aSplitEvenGraySieve {
                                c_base: 1.0,
                                la: LaVariant::SpanningTreeGttd,
                            },
                        ),
                        None,
                    ),
                    HyperArm::FrozenR3BlockWiedemannB4Gttd => (
                        solve(
                            &inst.curve,
                            &inst.d1,
                            &inst.d2,
                            Some(inst.r),
                            s_seed,
                            SolverMethod::R3L4BlockWiedemann {
                                c_base: 1.0,
                                la: LaVariant::SpanningTreeGttd,
                            },
                        ),
                        None,
                    ),
                    HyperArm::R4L3aBiGraySplitEvenGttd => {
                        let (r, t) = solve_r4_hyperelliptic_stack(
                            &inst.curve,
                            &inst.d1,
                            &inst.d2,
                            inst.r,
                            s_seed,
                            1.0,
                            true,
                            false,
                            false,
                        );
                        (r, Some(t))
                    }
                    HyperArm::R4L3bOddGrayMarkowitzSgeScalar => {
                        let (r, t) = solve_r4_hyperelliptic_stack(
                            &inst.curve,
                            &inst.d1,
                            &inst.d2,
                            inst.r,
                            s_seed,
                            1.0,
                            false,
                            false,
                            true,
                        );
                        (r, Some(t))
                    }
                    HyperArm::R4L4aOddGraySgeBwB8 => {
                        let (r, t) = solve_r4_hyperelliptic_stack(
                            &inst.curve,
                            &inst.d1,
                            &inst.d2,
                            inst.r,
                            s_seed,
                            1.0,
                            false,
                            true,
                            true,
                        );
                        (r, Some(t))
                    }
                    HyperArm::R4L4bBiGraySplitEvenSgeBwB8 => {
                        let (r, t) = solve_r4_hyperelliptic_stack(
                            &inst.curve,
                            &inst.d1,
                            &inst.d2,
                            inst.r,
                            s_seed,
                            1.0,
                            true,
                            true,
                            true,
                        );
                        (r, Some(t))
                    }
                };
                assert!(
                    rec.verified,
                    "{} failed at p={} si={}: {:?}",
                    arm.label(),
                    p,
                    si,
                    rec.rejected_reason
                );
                assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
                assert!(rec.fb_over_sqrt_r < 0.50);
                solved += 1;
                disjoint_known_order_solves += 1;

                let tot_ops = rec.total_ops;
                sum_log2_r += (inst.r as f64).log2();
                sum_fb += rec.fb_size as f64;
                sum_fb_ratio += rec.fb_over_sqrt_r;
                sum_setup += rec.setup_ops.fpm() as f64;
                sum_split += rec.split_ops.fpm() as f64;
                sum_ind += rec.ind_ops.fpm() as f64;
                sum_la += rec.la_ops.fpm() as f64;
                sum_verify += rec.verify_ops.fpm() as f64;
                sum_total += rec.total_fpm() as f64;
                sum_add015 += tot_ops.priced(0.15);
                sum_inv30 += (tot_ops.fmul + tot_ops.fsqr + 30 * tot_ops.finv) as f64;
                sum_nnz += rec.la_stats.matrix_nnz as f64;

                if let Some(t) = tel_opt {
                    let orig = if t.sge_stats.orig_cols > 0 {
                        t.sge_stats.orig_cols
                    } else {
                        rec.la_stats.active_cols
                    };
                    let core = if t.sge_stats.core_cols > 0 {
                        t.sge_stats.core_cols
                    } else {
                        rec.la_stats.active_cols
                    };
                    sum_sge_orig += orig as f64;
                    sum_sge_core += core as f64;
                    sum_sge_drop += t.sge_stats.dim_reduction_pct();
                    sum_bw_w += t.block_width.max(1) as f64;
                    sum_bw_pass += if t.seq_spmv_passes > 0 {
                        t.seq_spmv_passes as f64
                    } else {
                        (2 * core) as f64
                    };
                    sum_red_del += t.mod_reds_delayed as f64;
                    sum_red_naive += t.mod_reds_naive_equiv as f64;
                } else {
                    sum_sge_orig += rec.la_stats.active_cols as f64;
                    sum_sge_core += rec.la_stats.active_cols as f64;
                    sum_bw_w += if matches!(arm, HyperArm::FrozenR3BlockWiedemannB4Gttd) {
                        4.0
                    } else {
                        1.0
                    };
                    sum_bw_pass += (2 * rec.la_stats.active_cols) as f64;
                }
            }

            let nf = n_seeds as f64;
            let row = PrimaryArmRung {
                arm: arm.label(),
                p: *p,
                trials: n_seeds,
                solved,
                mean_log2_r: sum_log2_r / nf,
                mean_fb_size: sum_fb / nf,
                mean_fb_over_sqrt_r: sum_fb_ratio / nf,
                mean_setup_fpm: sum_setup / nf,
                mean_split_fpm: sum_split / nf,
                mean_ind_fpm: sum_ind / nf,
                mean_la_fpm: sum_la / nf,
                mean_verify_fpm: sum_verify / nf,
                mean_total_fpm: sum_total / nf,
                mean_fpm_add015: sum_add015 / nf,
                mean_fpm_inv30: sum_inv30 / nf,
                mean_sge_orig_cols: sum_sge_orig / nf,
                mean_sge_core_cols: sum_sge_core / nf,
                mean_sge_dim_drop_pct: sum_sge_drop / nf,
                mean_bw_width: sum_bw_w / nf,
                mean_bw_seq_passes: sum_bw_pass / nf,
                mean_mod_reds_delayed: sum_red_del / nf,
                mean_mod_reds_naive: sum_red_naive / nf,
                mean_matrix_nnz: sum_nnz / nf,
            };
            xs_p.push(*p as f64);
            ys_tot.push(row.mean_total_fpm);
            ys_la.push(row.mean_la_fpm);
            primary_rows.push(row);
        }

        let (b_tot, r2_tot) = ols_log2_slope(&xs_p, &ys_tot);
        let (b_la, r2_la) = ols_log2_slope(&xs_p, &ys_la);
        slopes_json.push(format!(
            "{{\"arm\":\"{}\",\"beta_total_vs_p\":{:.4},\"r2_total\":{:.5},\"beta_la_vs_p\":{:.4},\"r2_la\":{:.5}}}",
            arm.label(),
            b_tot,
            r2_tot,
            b_la,
            r2_la
        ));
        eprintln!(
            "[r4-g3] primary arm {:38} done in {:.2}s (beta_tot={:.3}, p4099={:.0})",
            arm.label(),
            t_arm.elapsed().as_secs_f64(),
            b_tot,
            ys_tot.last().copied().unwrap_or(0.0)
        );
    }

    // ── 2. Lead R4-L2: Live Coordinate-Only Smooth Plane-Quartic DLP Ladder on QuarticJacobian3 ──
    let pq_primes: [u64; 4] = [73, 127, 257, 521];
    let pq_seeds = 3usize;
    let mut pq_rungs_json = Vec::new();
    let mut pq_xs = Vec::new();
    let mut pq_r3_ys = Vec::new();
    let mut pq_r4a_ys = Vec::new();
    let mut pq_r4b_ys = Vec::new();
    let mut pq_r4a_rel_ys = Vec::new();

    for &p in &pq_primes {
        let mut r3_rel = 0.0;
        let mut r3_la = 0.0;
        let mut r3_tot = 0.0;
        let mut r4a_setup = 0.0;
        let mut r4a_rel = 0.0;
        let mut r4a_la = 0.0;
        let mut r4a_desc = 0.0;
        let mut r4a_ver = 0.0;
        let mut r4a_tot = 0.0;
        let mut r4b_rel = 0.0;
        let mut r4b_tot = 0.0;
        let mut r4b_conic_rels = 0.0;
        let mut fb_sum = 0.0;
        let mut lp_known_sum = 0.0;
        let mut log2_r_sum = 0.0;
        let mut sge_core_sum = 0.0;
        let mut solved_all = 0usize;

        for si in 0..pq_seeds {
            let q_seed = 7100 + p * 11 + (si as u64) * 67;
            let inst =
                QuarticChallengeInstance::generate_ordinary(p, q_seed, 40).unwrap_or_else(|| {
                    panic!("failed generating ordinary plane quartic at p={p} si={si}")
                });
            let s_seed = 900 + (si as u64) * 37 + p;

            let rec_r3 = solve_quartic_dlp(
                &inst.jac,
                &inst.d1,
                &inst.d2,
                inst.r,
                s_seed,
                QuarticSolverMethod::FrozenR3Diem2Lp,
            );
            let rec_r4a = solve_quartic_dlp(
                &inst.jac,
                &inst.d1,
                &inst.d2,
                inst.r,
                s_seed,
                QuarticSolverMethod::R4L2aPointedLinePencil,
            );
            let rec_r4b = solve_quartic_dlp(
                &inst.jac,
                &inst.d1,
                &inst.d2,
                inst.r,
                s_seed,
                QuarticSolverMethod::R4L2bConic3AnchorPencil,
            );

            for r in [&rec_r3, &rec_r4a, &rec_r4b] {
                assert!(
                    r.verified,
                    "{} failed at p={} si={}: {:?}",
                    r.method, p, si, r.rejected_reason
                );
                assert_eq!(r.recovered_d, Some(inst.planted_scalar_for_assert_only));
                assert!(r.all_sections_verified);
                solved_all += 1;
                disjoint_known_order_solves += 1;
            }

            r3_rel += rec_r3.rel_ops.fpm() as f64;
            r3_la += rec_r3.la_ops.fpm() as f64;
            r3_tot += rec_r3.total_fpm() as f64;
            r4a_setup += rec_r4a.setup_ops.fpm() as f64;
            r4a_rel += rec_r4a.rel_ops.fpm() as f64;
            r4a_la += rec_r4a.la_ops.fpm() as f64;
            r4a_desc += rec_r4a.descent_ops.fpm() as f64;
            r4a_ver += rec_r4a.verify_ops.fpm() as f64;
            r4a_tot += rec_r4a.total_fpm() as f64;
            r4b_rel += rec_r4b.rel_ops.fpm() as f64;
            r4b_tot += rec_r4b.total_fpm() as f64;
            r4b_conic_rels += rec_r4b.conic_relations as f64;
            fb_sum += rec_r4a.fb_size as f64;
            lp_known_sum += rec_r4a.lp_known_count as f64;
            log2_r_sum += (inst.r as f64).log2();
            sge_core_sum += rec_r4a.sge_core_cols as f64;
        }
        let n = pq_seeds as f64;
        let m_r3_rel = r3_rel / n;
        let m_r3_tot = r3_tot / n;
        let m_r4a_rel = r4a_rel / n;
        let m_r4a_tot = r4a_tot / n;
        let m_r4b_tot = r4b_tot / n;
        let hyp_r4a = primary_rows
            .iter()
            .find(|r| r.arm == HyperArm::R4L4aOddGraySgeBwB8.label() && r.p == p)
            .map(|r| r.mean_total_fpm)
            .unwrap_or(0.0);

        pq_xs.push(p as f64);
        pq_r3_ys.push(m_r3_tot);
        pq_r4a_ys.push(m_r4a_tot);
        pq_r4b_ys.push(m_r4b_tot);
        pq_r4a_rel_ys.push(m_r4a_rel);

        pq_rungs_json.push(format!(
            concat!(
                "{{\"p\":{},\"trials\":{},\"total_live_solves_verified\":{},\"mean_log2_r\":{:.3},",
                "\"mean_fb_size\":{:.2},\"mean_lp_known\":{:.2},\"mean_sge_core_cols\":{:.2},",
                "\"r3_diem_rel_fpm\":{:.2},\"r3_diem_la_fpm\":{:.2},\"r3_diem_total_fpm\":{:.2},",
                "\"r4a_setup_fpm\":{:.2},\"r4a_rel_fpm\":{:.2},\"r4a_la_fpm\":{:.2},\"r4a_descent_fpm\":{:.2},\"r4a_verify_fpm\":{:.2},\"r4a_total_fpm\":{:.2},",
                "\"r4b_rel_fpm\":{:.2},\"r4b_total_fpm\":{:.2},\"r4b_conic_relations\":{:.2},",
                "\"speedup_r4a_rel_over_r3\":{:.3},\"speedup_r4a_total_over_r3\":{:.3},",
                "\"matched_hyp_r4a_total_fpm\":{:.2}}}"
            ),
            p,
            pq_seeds,
            solved_all,
            log2_r_sum / n,
            fb_sum / n,
            lp_known_sum / n,
            sge_core_sum / n,
            m_r3_rel,
            r3_la / n,
            m_r3_tot,
            r4a_setup / n,
            m_r4a_rel,
            r4a_la / n,
            r4a_desc / n,
            r4a_ver / n,
            m_r4a_tot,
            r4b_rel / n,
            m_r4b_tot,
            r4b_conic_rels / n,
            m_r3_rel / m_r4a_rel.max(1.0),
            m_r3_tot / m_r4a_tot.max(1.0),
            hyp_r4a,
        ));
    }
    let (pq_r3_beta, pq_r3_r2) = ols_log2_slope(&pq_xs, &pq_r3_ys);
    let (pq_r4a_beta, pq_r4a_r2) = ols_log2_slope(&pq_xs, &pq_r4a_ys);
    let (pq_r4a_rel_beta, pq_r4a_rel_r2) = ols_log2_slope(&pq_xs, &pq_r4a_rel_ys);
    let (pq_r4b_beta, pq_r4b_r2) = ols_log2_slope(&pq_xs, &pq_r4b_ys);
    eprintln!(
        "[r4-g3] R4-L2 live coordinate-only QuarticJacobian3 DLP ladder done ({:.2}s elapsed, r4a beta_tot={:.3})",
        t0.elapsed().as_secs_f64(),
        pq_r4a_beta
    );

    // ── 3. Lead R4-L1: Pellet-Stickelberger Prefilter + Scaled NTT Crossover (|B|=1024..4096) ──
    let mut pellet_json = Vec::new();
    for &p in &[1031u64, 2053, 4099, 16381] {
        let pt = benchmark_pellet_prefilter(p, 1000, 4242);
        assert_eq!(pt.parity_matches, pt.candidates);
        non_dlp_benchmark_runs += 1;
        pellet_json.push(format!(
            concat!(
                "{{\"p\":{},\"candidates\":{},\"parity_matches\":{},\"split_count\":{},",
                "\"pellet_killed\":{},\"pellet_kill_rate\":{:.4},",
                "\"pellet_addchain_fpm_per_cand\":{:.2},\"pellet_zero_cz_fpm_per_cand\":{:.2},",
                "\"r3_zerocz_fpm_per_cand\":{:.2},\"speedup_pellet_over_r3_zerocz\":{:.3}}}"
            ),
            pt.p,
            pt.candidates,
            pt.parity_matches,
            pt.split_count,
            pt.pellet_killed,
            pt.pellet_kill_rate,
            pt.pellet_addchain_fpm_per_cand,
            pt.pellet_zero_cz_fpm_per_cand,
            pt.r3_zerocz_fpm_per_cand,
            pt.speedup_pellet_over_r3_zerocz,
        ));
    }

    let mut ntt_json = Vec::new();
    for &(p, fb_sz) in &[(16381u64, 1024usize), (32771, 2048), (65537, 4096)] {
        for &bm in &[256usize, 512, 1024] {
            let pt = benchmark_scaled_ntt_crossover(p, fb_sz, bm, 1337);
            assert_eq!(pt.parity_matches, pt.parity_total);
            non_dlp_benchmark_runs += 1;
            ntt_json.push(format!(
                concat!(
                    "{{\"p\":{},\"fb_size\":{},\"batch_m\":{},\"parity_matches\":{},\"parity_total\":{},",
                    "\"r4_ntt_setup_fpm\":{},\"r2_kar_setup_fpm\":{},",
                    "\"r4_ntt_batch_fpm\":{},\"r2_kar_batch_fpm\":{},\"r4_pellet_batch_fpm\":{},",
                    "\"r4_ntt_fpm_per_cand\":{:.2},\"r2_kar_fpm_per_cand\":{:.2},",
                    "\"r4_pellet_fpm_per_cand\":{:.2},\"speedup_ntt_over_kar\":{:.3}}}"
                ),
                pt.p,
                pt.fb_size,
                pt.batch_m,
                pt.parity_matches,
                pt.parity_total,
                pt.r4_ntt_setup_fpm,
                pt.r2_kar_setup_fpm,
                pt.r4_ntt_batch_fpm,
                pt.r2_kar_batch_fpm,
                pt.r4_pellet_batch_fpm,
                pt.r4_ntt_fpm_per_cand,
                pt.r2_kar_fpm_per_cand,
                pt.r4_pellet_fpm_per_cand,
                pt.speedup_ntt_over_kar,
            ));
        }
    }
    eprintln!(
        "[r4-g3] R4-L1 Pellet + Scaled NTT crossover (|B|=1024..4096) done ({:.2}s elapsed)",
        t0.elapsed().as_secs_f64()
    );

    // ── 4. Lead R4-L4c: Unimodular-SGE Order-Free (r = None) Multi-Target K in {1, 4, 16, 32} ──
    let mut mt_rows_json = Vec::new();
    let mt_primes = [127u64, 257, 521];
    let mt_seeds = 2usize;

    for &p in &mt_primes {
        let rung = &instances.iter().find(|x| x.0 == p).unwrap().1;
        let mut k1_per_target = 0.0f64;

        for &k_targets in &[1usize, 4, 16, 32] {
            let mut sum_crt_primes = 0.0;
            let mut sum_sge_orig = 0.0;
            let mut sum_sge_core = 0.0;
            let mut sum_sge_drop = 0.0;
            let mut sum_bw_pass = 0.0;
            let mut sum_sc_pass = 0.0;
            let mut sum_rel = 0.0;
            let mut sum_crt = 0.0;
            let mut sum_bw = 0.0;
            let mut sum_desc = 0.0;
            let mut sum_tot = 0.0;
            let mut verified_total = 0usize;
            let mut exact_orders = 0usize;

            for (si, inst) in rung.iter().enumerate().take(mt_seeds) {
                let mut trng = Rng64::new(9900 + (p << 8) + (si as u64) * 31 + (k_targets as u64));
                let mut tmp_op = OpCount::ZERO;
                let mut secrets = Vec::with_capacity(k_targets);
                let mut targets = Vec::with_capacity(k_targets);
                for _ in 0..k_targets {
                    let s = trng.gen_nonzero_u128(inst.r);
                    secrets.push(s);
                    targets.push(inst.curve.scalar_mul(&inst.d1, s, &mut tmp_op));
                }
                let mt = solve_r4_order_free_multi_target(
                    &inst.curve,
                    &inst.d1,
                    &targets,
                    5050 + (si as u64) * 17 + (k_targets as u64),
                    0.8,
                );
                assert_eq!(mt.base.r_recovered, Some(inst.r));
                assert_eq!(mt.base.targets_verified, k_targets);
                for (ti, &sec) in secrets.iter().enumerate() {
                    assert_eq!(mt.base.recovered_ds[ti], sec);
                }
                exact_orders += 1;
                verified_total += mt.base.targets_verified;
                disjoint_order_free_solves += mt.base.targets_verified;

                sum_crt_primes += mt.base.crt_primes_used as f64;
                sum_sge_orig += mt.z_sge_stats.orig_cols as f64;
                sum_sge_core += mt.z_sge_stats.core_cols as f64;
                sum_sge_drop += mt.z_sge_stats.dim_reduction_pct();
                sum_bw_pass += mt.base.bw_stats.total_seq_spmv_passes as f64;
                sum_sc_pass += mt.base.bw_stats.scalar_equiv_spmv_passes as f64;
                sum_rel += mt.base.rel_ops.fpm() as f64;
                sum_crt += mt.base.crt_order_ops.fpm() as f64;
                sum_bw += mt.base.kernel_bw_ops.fpm() as f64;
                sum_desc += mt.base.descent_ops.fpm() as f64;
                sum_tot += mt.base.total_fpm() as f64;
            }

            let nf = mt_seeds as f64;
            let m_tot = sum_tot / nf;
            let per_t = m_tot / (k_targets as f64);
            if k_targets == 1 {
                k1_per_target = per_t;
            }
            let amort = k1_per_target / per_t.max(1.0);

            mt_rows_json.push(format!(
                concat!(
                    "{{\"p\":{},\"k_targets\":{},\"trials\":{},\"exact_orders\":{},\"targets_verified\":{},",
                    "\"mean_crt_primes\":{:.2},\"mean_z_sge_orig_cols\":{:.2},\"mean_z_sge_core_cols\":{:.2},\"mean_z_sge_drop_pct\":{:.2},",
                    "\"mean_bw_seq_passes\":{:.2},\"mean_scalar_equiv_passes\":{:.2},\"seq_pass_reduction\":{:.3},",
                    "\"mean_rel_fpm\":{:.2},\"mean_crt_order_fpm\":{:.2},\"mean_kernel_bw_fpm\":{:.2},",
                    "\"mean_descent_fpm\":{:.2},\"mean_total_fpm\":{:.2},\"mean_fpm_per_target\":{:.2},",
                    "\"amortization_vs_k1\":{:.3}}}"
                ),
                p,
                k_targets,
                mt_seeds,
                exact_orders,
                verified_total,
                sum_crt_primes / nf,
                sum_sge_orig / nf,
                sum_sge_core / nf,
                sum_sge_drop / nf,
                sum_bw_pass / nf,
                sum_sc_pass / nf,
                (sum_sc_pass / nf) / (sum_bw_pass / nf).max(1.0),
                sum_rel / nf,
                sum_crt / nf,
                sum_bw / nf,
                sum_desc / nf,
                m_tot,
                per_t,
                amort,
            ));
        }
    }
    eprintln!(
        "[r4-g3] R4-L4c Unimodular-SGE Order-Free Multi-Target (K=1..32) done ({:.2}s elapsed)",
        t0.elapsed().as_secs_f64()
    );

    // ── 5. Mandatory Controls (Curve Rejections, Zero-Walk Independent-Seed A/A, Negatives, Replay) ──
    let mut rejected_curves = 0usize;
    if validate_elliptic_non_special(1031, 0, 7, Some(1021)).is_err() {
        rejected_curves += 1;
    }
    if validate_elliptic_non_special(1031, 5, 0, Some(1021)).is_err() {
        rejected_curves += 1;
    }
    if validate_elliptic_non_special(1031, 1028, 2, Some(1021)).is_err() {
        rejected_curves += 1;
    }
    if validate_elliptic_non_special(1031, 1, 2, Some(1032)).is_err() {
        rejected_curves += 1;
    }
    if validate_elliptic_non_special(1031, 1, 2, Some(1031)).is_err() {
        rejected_curves += 1;
    }
    if validate_elliptic_non_special(1031, 1, 2, Some(103)).is_err() {
        rejected_curves += 1;
    }
    if Genus3Curve::new_general_ordinary(127, [5, 0, 0, 0, 0, 0, 0, 1]).is_err() {
        rejected_curves += 1;
    }
    if Genus3Curve::new_general_ordinary(127, [0, 5, 0, 0, 0, 0, 0, 1]).is_err() {
        rejected_curves += 1;
    }
    if Genus3Curve::new_general_ordinary(127, [0, 3, 0, 7, 0, 11, 0, 1]).is_err() {
        rejected_curves += 1;
    }
    if Genus3Curve::new_general_ordinary(127, [0, 0, 3, 5, 7, 11, 13, 1]).is_err() {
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

    // Independent-seed paired A/A control across 3 p=257 instances using 0-walk R4-L4a:
    let aa_rung = &instances[1].1;
    let mut aa_sum_a = 0.0f64;
    let mut aa_sum_b = 0.0f64;
    for (si, inst) in aa_rung.iter().enumerate() {
        let (ra, _) = solve_r4_hyperelliptic_stack(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            4242 + (si as u64) * 101,
            1.0,
            false,
            true,
            true,
        );
        let (rb, _) = solve_r4_hyperelliptic_stack(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            9191 + (si as u64) * 101,
            1.0,
            false,
            true,
            true,
        );
        assert!(ra.verified && rb.verified);
        assert_eq!(ra.recovered_d, rb.recovered_d);
        aa_sum_a += ra.total_fpm() as f64;
        aa_sum_b += rb.total_fpm() as f64;
        disjoint_control_solves += 2;
    }
    let aa_ratio = aa_sum_a / aa_sum_b;
    let aa_rel_diff = (aa_sum_a - aa_sum_b).abs() / aa_sum_b;

    // Separate identical-seed bitwise deterministic replay control:
    let ctrl_inst = &instances[1].1[0];
    let (rep1, _) = solve_r4_hyperelliptic_stack(
        &ctrl_inst.curve,
        &ctrl_inst.d1,
        &ctrl_inst.d2,
        ctrl_inst.r,
        4242,
        1.0,
        true,
        true,
        true,
    );
    let (rep2, _) = solve_r4_hyperelliptic_stack(
        &ctrl_inst.curve,
        &ctrl_inst.d1,
        &ctrl_inst.d2,
        ctrl_inst.r,
        4242,
        1.0,
        true,
        true,
        true,
    );
    let replay_exact = rep1.verified
        && rep2.verified
        && rep1.recovered_d == rep2.recovered_d
        && rep1.total_ops == rep2.total_ops
        && rep1.la_ops == rep2.la_ops;
    assert!(replay_exact);
    disjoint_control_solves += 2;

    // 4 negative controls (all rejected):
    let mut bad_d2 = ctrl_inst.d2;
    bad_d2.v[0] = (bad_d2.v[0] + 1) % ctrl_inst.curve.p;
    let neg1 = solve_r4_hyperelliptic_stack(
        &ctrl_inst.curve,
        &ctrl_inst.d1,
        &bad_d2,
        ctrl_inst.r,
        1,
        1.0,
        false,
        true,
        true,
    )
    .0;
    let neg2 = solve_r4_hyperelliptic_stack(
        &ctrl_inst.curve,
        &MumfordDiv3::IDENTITY,
        &ctrl_inst.d2,
        ctrl_inst.r,
        1,
        1.0,
        false,
        true,
        true,
    )
    .0;
    let neg3 = solve_r4_hyperelliptic_stack(
        &ctrl_inst.curve,
        &ctrl_inst.d1,
        &ctrl_inst.d2,
        ctrl_inst.r + 2,
        1,
        1.0,
        false,
        true,
        true,
    )
    .0;
    let neg4 = solve(
        &ctrl_inst.curve,
        &ctrl_inst.d1,
        &ctrl_inst.d2,
        None,
        1,
        SolverMethod::R2L3GrayCodeSieve {
            c_base: 1.0,
            la: LaVariant::SpanningTreeGttd,
        },
    );
    let neg_all_rejected = !neg1.verified && !neg2.verified && !neg3.verified && !neg4.verified;
    assert!(neg_all_rejected);

    let total_disjoint_dlp_solves =
        disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves;

    // ── Emit strictly deterministic timestamp-free JSON receipt ──
    let primary_json: Vec<String> = primary_rows.iter().map(arm_rung_to_json).collect();
    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_pure_ic_r4_g3_20261210\",\n",
            "  \"genus\": 3,\n",
            "  \"pure_ic_only\": true,\n",
            "  \"general_ordinary_non_special_only\": true,\n",
            "  \"zero_walk_target_descent\": true,\n",
            "  \"cost_model\": \"FPM = fmul + fsqr + 10*finv (honest NTT aux-prime 1 mul = 1 fmul + sensitivity add015/inv30)\",\n",
            "  \"solve_accounting\": {{\n",
            "    \"disjoint_known_order_solves\": {},\n",
            "    \"disjoint_order_free_solves\": {},\n",
            "    \"disjoint_control_solves\": {},\n",
            "    \"total_disjoint_dlp_solves\": {},\n",
            "    \"non_dlp_benchmark_runs\": {}\n",
            "  }},\n",
            "  \"primes\": [127, 257, 521, 1031, 2053, 4099],\n",
            "  \"seeds_per_rung\": {},\n",
            "  \"primary_hyperelliptic_ladder\": [\n    {}\n  ],\n",
            "  \"primary_scaling_slopes\": [\n    {}\n  ],\n",
            "  \"r4_l2_plane_quartic_live_dlp_ladder\": {{\n",
            "    \"completion_mode\": \"live_coordinate_only_khuri_makdisi_jac_q4_d_hat_d1_eq_d2_zero_walk_algebraic_pencil_descent\",\n",
            "    \"r3_diem_beta_total\": {:.4},\n",
            "    \"r3_diem_r2_total\": {:.5},\n",
            "    \"r4a_pencil_beta_total\": {:.4},\n",
            "    \"r4a_pencil_r2_total\": {:.5},\n",
            "    \"r4a_pencil_beta_rel\": {:.4},\n",
            "    \"r4a_pencil_r2_rel\": {:.5},\n",
            "    \"r4b_conic_beta_total\": {:.4},\n",
            "    \"r4b_conic_r2_total\": {:.5},\n",
            "    \"rungs\": [\n      {}\n    ]\n",
            "  }},\n",
            "  \"r4_l1a_pellet_prefilter_sweep\": [\n    {}\n  ],\n",
            "  \"r4_l1b_scaled_ntt_crossover_sweep\": [\n    {}\n  ],\n",
            "  \"r4_l4c_order_free_multi_target_ladder\": [\n    {}\n  ],\n",
            "  \"controls\": {{\n",
            "    \"curve_eligibility_rejections_passed\": {},\n",
            "    \"aa_instances_paired\": {},\n",
            "    \"aa_independent_seed_mean_ratio\": {:.6},\n",
            "    \"aa_independent_seed_rel_diff\": {:.6},\n",
            "    \"negative_controls_all_rejected\": {},\n",
            "    \"deterministic_replay_exact\": {}\n",
            "  }}\n",
            "}}\n"
        ),
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        total_disjoint_dlp_solves,
        non_dlp_benchmark_runs,
        n_seeds,
        primary_json.join(",\n    "),
        slopes_json.join(",\n    "),
        pq_r3_beta,
        pq_r3_r2,
        pq_r4a_beta,
        pq_r4a_r2,
        pq_r4a_rel_beta,
        pq_r4a_rel_r2,
        pq_r4b_beta,
        pq_r4b_r2,
        pq_rungs_json.join(",\n      "),
        pellet_json.join(",\n    "),
        ntt_json.join(",\n    "),
        mt_rows_json.join(",\n    "),
        rejected_curves,
        aa_rung.len(),
        aa_ratio,
        aa_rel_diff,
        neg_all_rejected,
        replay_exact,
    );

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create output parent dir");
    }
    fs::write(&out_path, &json).expect("write campaign json");
    eprintln!(
        "[r4-g3] wrote {} ({} bytes) in {:.2}s (disjoint DLP solves={}, non-DLP={})",
        out_path.display(),
        json.len(),
        t0.elapsed().as_secs_f64(),
        total_disjoint_dlp_solves,
        non_dlp_benchmark_runs
    );
}

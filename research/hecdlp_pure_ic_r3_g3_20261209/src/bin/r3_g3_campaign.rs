//! Round-3 Genus-3 Pure Index Calculus Benchmark & Deterministic JSON Receipt Emitter.
//! Strictly IC-vs-IC on general ordinary non-special curves (`Aut(C) = {+-1}`, `p`-rank 3).
//! Supports `--out <path>` and emits strictly deterministic timestamp-free JSON.

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use hecdlp_pure_ic_r3_g3_20261209::block_wiedemann::solve_order_free_multi_target;
use hecdlp_pure_ic_r3_g3_20261209::curve::{
    validate_elliptic_non_special, ChallengeInstance, Genus3Curve, MumfordDiv3,
};
use hecdlp_pure_ic_r3_g3_20261209::field::{OpCount, Rng64};
use hecdlp_pure_ic_r3_g3_20261209::linalg::LaVariant;
use hecdlp_pure_ic_r3_g3_20261209::ntt::benchmark_ntt_remtree_crossover;
use hecdlp_pure_ic_r3_g3_20261209::ols_log2_slope;
use hecdlp_pure_ic_r3_g3_20261209::plane_quartic::{run_diem_plane_quartic_2lp, PlaneQuartic};
use hecdlp_pure_ic_r3_g3_20261209::plane_quartic_pencil::{
    run_pointed_line_finitediff_deg3, run_pointed_line_pencil_sieve,
};
use hecdlp_pure_ic_r3_g3_20261209::solvers::{solve, SolveReceipt, SolverMethod};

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
    mean_active_cols: f64,
    mean_matrix_nnz: f64,
    mean_row_weight: f64,
    mean_contracted_lp: f64,
}

fn summarize(arm: &str, p: u64, recs: &[SolveReceipt]) -> ArmSummary {
    let trials = recs.len();
    let verified = recs.iter().filter(|r| r.verified).count();
    let n = trials.max(1) as f64;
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
            "\"mean_rels\":{:.2},\"mean_active_cols\":{:.2},",
            "\"mean_matrix_nnz\":{:.2},\"mean_row_weight\":{:.3},\"mean_contracted_lp\":{:.2}}}"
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
        s.mean_active_cols,
        s.mean_matrix_nnz,
        s.mean_row_weight,
        s.mean_contracted_lp,
    )
}

fn parse_out_path() -> PathBuf {
    let args: Vec<String> = env::args().collect();
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            return PathBuf::from(&args[i + 1]);
        }
        i += 1;
    }
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("receipts")
        .join("r3_genus3_campaign.json")
}

fn main() {
    let t0 = Instant::now();
    let out_path = parse_out_path();
    let primes = [127u64, 257, 521, 1031, 2053];
    let n_seeds = 4usize;

    // ── Generate frozen paired general-ordinary instances across all 5 primes ──
    let mut instances: Vec<(u64, Vec<ChallengeInstance>)> = Vec::new();
    for &p in &primes {
        let mut rung = Vec::with_capacity(n_seeds);
        for s in 0..n_seeds {
            let inst = ChallengeInstance::generate_general_ordinary(p, 1000 + (s as u64) * 37, 128)
                .unwrap_or_else(|e| panic!("failed ordinary g=3 instance at p={p}: {e}"));
            assert_ne!(inst.curve.hw_det_mod_p, 0);
            rung.push(inst);
        }
        instances.push((p, rung));
    }
    eprintln!(
        "[r3-g3] generated {} general ordinary instances in {:.2}s",
        primes.len() * n_seeds,
        t0.elapsed().as_secs_f64()
    );

    // ── 1. Primary Head-to-Head Pure-IC Ladder (Frozen R2 vs Round-3 Frontier) ──
    let primary_arms: Vec<(&str, SolverMethod)> = vec![
        (
            "Frozen-R2-ZeroCZ-BatchWalk",
            SolverMethod::FrozenR1ZeroCzBatchWalk { c_base: 1.0 },
        ),
        (
            "Frozen-R2-SplitEvenPade-D3",
            SolverMethod::R2L1SplitEvenPadeSieve {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        ),
        (
            "Frozen-R2-OddGrayCodeSieve-D3",
            SolverMethod::R2L3GrayCodeSieve {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        ),
        (
            "Frozen-R2-OddGrayCodeSieve-GTTD",
            SolverMethod::R2L3GrayCodeSieve {
                c_base: 1.0,
                la: LaVariant::SpanningTreeGttd,
            },
        ),
        (
            "R3-L1-NTT-RemTree-M64-D3",
            SolverMethod::R3L1NttRemainderTree {
                c_base: 1.0,
                batch_m: 64,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        ),
        (
            "R3-L2a-SplitEvenGraySieve-D3",
            SolverMethod::R3L2aSplitEvenGraySieve {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        ),
        (
            "R3-L2a-SplitEvenGraySieve-GTTD",
            SolverMethod::R3L2aSplitEvenGraySieve {
                c_base: 1.0,
                la: LaVariant::SpanningTreeGttd,
            },
        ),
        (
            "R3-L2b-SplitEvenGrayPadeDeg3-D3",
            SolverMethod::R3L2bSplitEvenGrayPadeDeg3 {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        ),
        (
            "R3-L4a-BlockWiedemann-b4-D3",
            SolverMethod::R3L4BlockWiedemann {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        ),
        (
            "R3-L4a-BlockWiedemann-b4-GTTD",
            SolverMethod::R3L4BlockWiedemann {
                c_base: 1.0,
                la: LaVariant::SpanningTreeGttd,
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
                assert!(rec.fb_over_sqrt_r < 0.5);
                recs.push(rec);
            }
            primary_rows.push(summarize(arm_name, *p, &recs));
        }
        eprintln!(
            "[r3-g3] primary arm {:<32} done in {:.2}s",
            arm_name,
            ta.elapsed().as_secs_f64()
        );
    }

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

    // ── 2. Lead R3-L1 Multi-Prime NTT Remainder-Tree Crossover Sweep ──
    let mut ntt_sweep_json = Vec::new();
    let ntt_configs = [(1031u64, 128usize), (2053, 256), (4099, 512), (16381, 1024)];
    for &(p, fb_sz) in &ntt_configs {
        for &batch_m in &[16usize, 64, 256, 512] {
            let pt = benchmark_ntt_remtree_crossover(p, fb_sz, batch_m, 7001);
            assert_eq!(
                pt.parity_matches, pt.parity_total,
                "R3-L1 parity failed at p={p} fb={fb_sz} M={batch_m}"
            );
            ntt_sweep_json.push(format!(
                concat!(
                    "{{\"p\":{},\"fb_size\":{},\"batch_m\":{},",
                    "\"parity_matches\":{},\"parity_total\":{},",
                    "\"ntt_setup_fpm\":{},\"r2_setup_fpm\":{},",
                    "\"ntt_batch_fpm\":{},\"r2_batch_fpm\":{},\"zerocz_batch_fpm\":{},",
                    "\"ntt_fpm_per_cand\":{:.2},\"r2_fpm_per_cand\":{:.2},\"zerocz_fpm_per_cand\":{:.2},",
                    "\"speedup_ntt_over_r2_remtree\":{:.3}}}"
                ),
                pt.p,
                pt.fb_size,
                pt.batch_m,
                pt.parity_matches,
                pt.parity_total,
                pt.ntt_setup_fpm,
                pt.r2_setup_fpm,
                pt.ntt_batch_fpm,
                pt.r2_batch_fpm,
                pt.zerocz_batch_fpm,
                pt.ntt_fpm_per_cand,
                pt.r2_fpm_per_cand,
                pt.zerocz_fpm_per_cand,
                pt.speedup_ntt_over_r2_remtree,
            ));
        }
    }
    eprintln!(
        "[r3-g3] R3-L1 NTT remainder-tree crossover sweep done ({:.2}s elapsed)",
        t0.elapsed().as_secs_f64()
    );

    // ── 3. Lead R3-L3 Pointed-Line Plane-Quartic Pencil Sieve Crossover ──
    let mut pq_rungs_json = Vec::new();
    let mut pq_xs = Vec::new();
    let mut r2_pq_ys = Vec::new();
    let mut r3a_pq_ys = Vec::new();
    let mut r3a_pq_rel_ys = Vec::new();
    let mut r3b_pq_ys = Vec::new();

    for &p in &primes {
        let mut r2_tot = 0.0;
        let mut r2_rel = 0.0;
        let mut r3a_tot = 0.0;
        let mut r3a_rel = 0.0;
        let mut r3a_setup = 0.0;
        let mut r3a_la = 0.0;
        let mut r3a_lines = 0.0;
        let mut r3a_rels = 0.0;
        let mut r3b_tot = 0.0;
        let mut r3b_rel = 0.0;
        let mut fb_sum = 0.0;

        for si in 0..n_seeds {
            let q = PlaneQuartic::generate_general(p, 7000 + (si as u64) * 53)
                .unwrap_or_else(|e| panic!("plane quartic at p={p}: {e}"));
            let s_seed = 7100 + (si as u64) * 29;
            let r2 = run_diem_plane_quartic_2lp(
                &q,
                2.6,
                LaVariant::SpanningTreeGttd,
                1_000_000_007,
                s_seed,
            );
            let r3a = run_pointed_line_pencil_sieve(
                &q,
                2.6,
                LaVariant::SpanningTreeGttd,
                1_000_000_007,
                s_seed,
            );
            let r3b = run_pointed_line_finitediff_deg3(
                &q,
                2.6,
                LaVariant::SpanningTreeGttd,
                1_000_000_007,
                s_seed,
            );
            assert!(r2.la_solved && r2.all_sections_verified_collinear);
            assert!(r3a.la_solved && r3a.all_sections_verified_collinear);
            assert!(r3b.la_solved && r3b.all_sections_verified_collinear);

            r2_tot += r2.total_fpm() as f64;
            r2_rel += r2.rel_ops.fpm() as f64;
            r3a_tot += r3a.total_fpm() as f64;
            r3a_rel += r3a.rel_ops.fpm() as f64;
            r3a_setup += r3a.setup_ops.fpm() as f64;
            r3a_la += r3a.la_ops.fpm() as f64;
            r3a_lines += r3a.lines_tested as f64;
            r3a_rels += r3a.relations_collected as f64;
            r3b_tot += r3b.total_fpm() as f64;
            r3b_rel += r3b.rel_ops.fpm() as f64;
            fb_sum += r3a.fb_size as f64;
        }
        let n = n_seeds as f64;
        let m_r2_tot = r2_tot / n;
        let m_r2_rel = r2_rel / n;
        let m_r3a_tot = r3a_tot / n;
        let m_r3a_rel = r3a_rel / n;
        let m_r3b_tot = r3b_tot / n;
        let m_r3b_rel = r3b_rel / n;

        pq_xs.push(p as f64);
        r2_pq_ys.push(m_r2_tot);
        r3a_pq_ys.push(m_r3a_tot);
        r3a_pq_rel_ys.push(m_r3a_rel);
        r3b_pq_ys.push(m_r3b_tot);

        pq_rungs_json.push(format!(
            concat!(
                "{{\"p\":{},\"trials\":{},\"mean_fb_size\":{:.2},",
                "\"r2_diem_rel_fpm\":{:.2},\"r2_diem_total_fpm\":{:.2},",
                "\"r3a_pencil_setup_fpm\":{:.2},\"r3a_pencil_rel_fpm\":{:.2},\"r3a_pencil_la_fpm\":{:.2},\"r3a_pencil_total_fpm\":{:.2},",
                "\"r3a_lines_tested\":{:.2},\"r3a_rels\":{:.2},",
                "\"r3b_fd_deg3_rel_fpm\":{:.2},\"r3b_fd_deg3_total_fpm\":{:.2},",
                "\"speedup_r3a_rel_over_r2\":{:.3},\"speedup_r3a_total_over_r2\":{:.3}}}"
            ),
            p,
            n_seeds,
            fb_sum / n,
            m_r2_rel,
            m_r2_tot,
            r3a_setup / n,
            m_r3a_rel,
            r3a_la / n,
            m_r3a_tot,
            r3a_lines / n,
            r3a_rels / n,
            m_r3b_rel,
            m_r3b_tot,
            m_r2_rel / m_r3a_rel,
            m_r2_tot / m_r3a_tot,
        ));
    }
    let (r2_pq_beta, r2_pq_r2) = ols_log2_slope(&pq_xs, &r2_pq_ys);
    let (r3a_pq_beta, r3a_pq_r2) = ols_log2_slope(&pq_xs, &r3a_pq_ys);
    let (r3a_pq_rel_beta, r3a_pq_rel_r2) = ols_log2_slope(&pq_xs, &r3a_pq_rel_ys);
    let (r3b_pq_beta, r3b_pq_r2) = ols_log2_slope(&pq_xs, &r3b_pq_ys);
    eprintln!(
        "[r3-g3] R3-L3 plane-quartic pointed-line pencil done ({:.2}s elapsed, r3a beta_tot={:.3})",
        t0.elapsed().as_secs_f64(),
        r3a_pq_beta
    );

    // ── 4. Lead R3-L4b Order-Free Full-Kernel Multi-Target (K in {1, 4, 16}) Ladder ──
    let mut mt_rows_json = Vec::new();
    let mt_primes = [127u64, 257, 521];
    let mt_seeds = 3usize;
    for &p in &mt_primes {
        let rung = &instances.iter().find(|x| x.0 == p).unwrap().1;
        let mut k1_per_target = 0.0f64;
        for &k_targets in &[1usize, 4, 16] {
            let mut tot_sum = 0.0;
            let mut crt_sum = 0.0;
            let mut bw_sum = 0.0;
            let mut desc_sum = 0.0;
            let mut rel_sum = 0.0;
            let mut crt_primes_sum = 0.0;
            let mut seq_pass_sum = 0.0;
            let mut sc_pass_sum = 0.0;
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
                let rec = solve_order_free_multi_target(
                    &inst.curve,
                    &inst.d1,
                    &targets,
                    9100 + (si as u64) * 23,
                    0.8,
                );
                assert_eq!(rec.r_recovered, Some(inst.r));
                assert_eq!(rec.targets_verified, k_targets);
                assert_eq!(rec.recovered_ds, secrets);
                exact_orders += 1;
                verified_total += rec.targets_verified;
                tot_sum += rec.total_fpm() as f64;
                rel_sum += (rec.setup_ops + rec.rel_ops).fpm() as f64;
                crt_sum += rec.crt_order_ops.fpm() as f64;
                bw_sum += rec.kernel_bw_ops.fpm() as f64;
                desc_sum += rec.descent_ops.fpm() as f64;
                crt_primes_sum += rec.crt_primes_used as f64;
                seq_pass_sum += rec.bw_stats.total_seq_spmv_passes as f64;
                sc_pass_sum += rec.bw_stats.scalar_equiv_spmv_passes as f64;
            }
            let n = mt_seeds as f64;
            let mean_tot = tot_sum / n;
            let mean_per_t = mean_tot / (k_targets as f64);
            if k_targets == 1 {
                k1_per_target = mean_per_t;
            }
            mt_rows_json.push(format!(
                concat!(
                    "{{\"p\":{},\"k_targets\":{},\"trials\":{},\"exact_orders\":{},\"targets_verified\":{},",
                    "\"mean_crt_primes\":{:.2},\"mean_bw_seq_passes\":{:.2},\"mean_scalar_equiv_passes\":{:.2},",
                    "\"seq_pass_reduction\":{:.3},",
                    "\"mean_rel_fpm\":{:.2},\"mean_crt_order_fpm\":{:.2},\"mean_kernel_bw_fpm\":{:.2},",
                    "\"mean_descent_fpm\":{:.2},\"mean_total_fpm\":{:.2},\"mean_fpm_per_target\":{:.2},",
                    "\"amortization_vs_k1\":{:.3}}}"
                ),
                p,
                k_targets,
                mt_seeds,
                exact_orders,
                verified_total,
                crt_primes_sum / n,
                seq_pass_sum / n,
                sc_pass_sum / n,
                (sc_pass_sum / n) / (seq_pass_sum / n).max(1.0),
                rel_sum / n,
                crt_sum / n,
                bw_sum / n,
                desc_sum / n,
                mean_tot,
                mean_per_t,
                k1_per_target / mean_per_t,
            ));
        }
    }
    eprintln!(
        "[r3-g3] R3-L4b order-free multi-target (K=1,4,16) done ({:.2}s elapsed)",
        t0.elapsed().as_secs_f64()
    );

    // ── 5. Mandatory Scientific Controls ──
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

    // Genuine independent-seed paired A/A control across all 4 p=257 instances
    // (seed group A vs distinct seed group B on randomized walk+Wiedemann solver):
    let aa_rung = &instances[1].1;
    let aa_method = SolverMethod::FrozenR1ZeroCzBatchWalk { c_base: 1.0 };
    let mut aa_sum_a = 0.0f64;
    let mut aa_sum_b = 0.0f64;
    for (si, inst) in aa_rung.iter().enumerate() {
        let seed_a = 4242 + (si as u64) * 101;
        let seed_b = 9191 + (si as u64) * 101;
        let ra = solve(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            Some(inst.r),
            seed_a,
            aa_method,
        );
        let rb = solve(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            Some(inst.r),
            seed_b,
            aa_method,
        );
        assert!(ra.verified && rb.verified);
        assert_eq!(ra.recovered_d, rb.recovered_d);
        aa_sum_a += ra.total_fpm() as f64;
        aa_sum_b += rb.total_fpm() as f64;
    }
    let aa_ratio = aa_sum_a / aa_sum_b;
    let aa_rel_diff = (aa_sum_a - aa_sum_b).abs() / aa_sum_b;

    // Separate identical-seed bitwise deterministic replay control:
    let ctrl_inst = &instances[1].1[0];
    let ctrl_m = SolverMethod::R3L2aSplitEvenGraySieve {
        c_base: 1.0,
        la: LaVariant::Bounded2Core { d_cap: 3 },
    };
    let rep1 = solve(
        &ctrl_inst.curve,
        &ctrl_inst.d1,
        &ctrl_inst.d2,
        Some(ctrl_inst.r),
        4242,
        ctrl_m,
    );
    let rep2 = solve(
        &ctrl_inst.curve,
        &ctrl_inst.d1,
        &ctrl_inst.d2,
        Some(ctrl_inst.r),
        4242,
        ctrl_m,
    );
    let replay_exact = rep1.verified
        && rep2.verified
        && rep1.recovered_d == rep2.recovered_d
        && rep1.total_ops == rep2.total_ops
        && rep1.la_ops == rep2.la_ops;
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

    // ── Emit strictly deterministic timestamp-free JSON receipt ──
    let primary_json: Vec<String> = primary_rows.iter().map(arm_summary_to_json).collect();
    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_pure_ic_r3_g3_20261209\",\n",
            "  \"genus\": 3,\n",
            "  \"pure_ic_only\": true,\n",
            "  \"general_ordinary_non_special_only\": true,\n",
            "  \"cost_model\": \"FPM = fmul + fsqr + 10*finv (honest NTT aux-prime fmul + sensitivity add015/inv30)\",\n",
            "  \"primes\": [127, 257, 521, 1031, 2053],\n",
            "  \"seeds_per_rung\": {},\n",
            "  \"primary_hyperelliptic_ladder\": [\n    {}\n  ],\n",
            "  \"primary_scaling_slopes\": [\n    {}\n  ],\n",
            "  \"r3_l1_ntt_crossover_sweep\": [\n    {}\n  ],\n",
            "  \"r3_l3_plane_quartic_pencil_ladder\": {{\n",
            "    \"completion_mode\": \"collinearity_verified_line_sections_planted_la_mod_1000000007_no_jac_q4_target_descent\",\n",
            "    \"r2_diem_beta_total\": {:.4},\n",
            "    \"r2_diem_r2_total\": {:.5},\n",
            "    \"r3a_pencil_beta_total\": {:.4},\n",
            "    \"r3a_pencil_r2_total\": {:.5},\n",
            "    \"r3a_pencil_beta_rel\": {:.4},\n",
            "    \"r3a_pencil_r2_rel\": {:.5},\n",
            "    \"r3b_fd_deg3_beta_total\": {:.4},\n",
            "    \"r3b_fd_deg3_r2_total\": {:.5},\n",
            "    \"rungs\": [\n      {}\n    ]\n",
            "  }},\n",
            "  \"r3_l4b_order_free_multi_target_ladder\": [\n    {}\n  ],\n",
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
        n_seeds,
        primary_json.join(",\n    "),
        slopes_json.join(",\n    "),
        ntt_sweep_json.join(",\n    "),
        r2_pq_beta,
        r2_pq_r2,
        r3a_pq_beta,
        r3a_pq_r2,
        r3a_pq_rel_beta,
        r3a_pq_rel_r2,
        r3b_pq_beta,
        r3b_pq_r2,
        pq_rungs_json.join(",\n      "),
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
        "[r3-g3] wrote {} ({} bytes) in {:.2}s",
        out_path.display(),
        json.len(),
        t0.elapsed().as_secs_f64()
    );
}

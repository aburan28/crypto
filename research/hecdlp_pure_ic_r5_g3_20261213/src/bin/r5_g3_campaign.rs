#![forbid(unsafe_code)]
//! Round-5 Pure-IC Genus-3 Campaign Binary (`r5_g3_campaign`)
//! Emits deterministic JSON receipt `receipts/r5_genus3_campaign.json` (or `--out <path>`).

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use hecdlp_pure_ic_r5_g3_20261213::compact_quartic_jac::CompactQuarticJac3;
use hecdlp_pure_ic_r5_g3_20261213::curve::{
    validate_elliptic_non_special, ChallengeInstance, Genus3Curve, MumfordDiv3,
};
use hecdlp_pure_ic_r5_g3_20261213::field::{OpCount, Rng64};
use hecdlp_pure_ic_r5_g3_20261213::plane_quartic::PlaneQuartic;
use hecdlp_pure_ic_r5_g3_20261213::quartic_ic::{solve_quartic_dlp, QuarticSolverMethod};
use hecdlp_pure_ic_r5_g3_20261213::quartic_jac::QuarticJacobian3;
use hecdlp_pure_ic_r5_g3_20261213::r4_bigray_sieve::{
    solve_r4_hyperelliptic_stack, solve_r4_order_free_multi_target,
};
use hecdlp_pure_ic_r5_g3_20261213::r5_bw_signsplit::solve_r5_hyperelliptic_signsplit;
use hecdlp_pure_ic_r5_g3_20261213::r5_quartic_solver::{
    generate_compact_quartic_challenge, solve_compact_quartic_dlp, R5QuarticMethod,
};

fn fit_power_law(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0);
    }
    let lx: Vec<f64> = xs.iter().map(|&x| x.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|&y| y.max(1.0).ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..xs.len() {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let beta = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let r2 = if sxx > 0.0 && syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        0.0
    };
    (beta, r2)
}

#[derive(Clone, Debug)]
struct HypRungRow {
    arm: String,
    p: u64,
    trials: usize,
    solved: usize,
    mean_log2_r: f64,
    mean_fb_size: f64,
    mean_fb_over_sqrt_r: f64,
    mean_split_fpm: f64,
    mean_ind_fpm: f64,
    mean_la_fpm: f64,
    mean_verify_fpm: f64,
    mean_total_fpm: f64,
    mean_fpm_add015: f64,
    mean_fpm_inv30: f64,
    mean_sge_orig_cols: f64,
    mean_sge_core_cols: f64,
    mean_bw_width: f64,
    mean_bw_seq_passes: f64,
    mean_zero_mul_frac: f64,
    mean_mod_reds_delayed: f64,
    mean_mod_reds_naive: f64,
}

#[derive(Clone, Debug)]
struct QuarticRungRow {
    p: u64,
    trials: usize,
    r4_live_verified: usize,
    r5a_live_verified: usize,
    r5b_live_verified: usize,
    mean_log2_r: f64,
    mean_fb_size: f64,
    mean_fb_over_sqrt_r: f64,
    r4_verify_fpm: f64,
    r4_total_fpm: f64,
    r5a_setup_fpm: f64,
    r5a_rel_fpm: f64,
    r5a_la_fpm: f64,
    r5a_descent_fpm: f64,
    r5a_verify_fpm: f64,
    r5a_pre_verify_fpm: f64,
    r5a_total_fpm: f64,
    r5b_rel_fpm: f64,
    r5b_total_fpm: f64,
    r5b_conic_2hit_rels: f64,
    verify_speedup_r5_over_r4: f64,
    total_speedup_r5_over_r4: f64,
    matched_hyp_r5_total_fpm: f64,
}

#[derive(Clone, Debug)]
struct OrderFreeRow {
    p: u64,
    k_targets: usize,
    trials: usize,
    exact_orders: usize,
    targets_verified: usize,
    mean_crt_primes: f64,
    mean_z_sge_orig_cols: f64,
    mean_z_sge_core_cols: f64,
    mean_z_sge_drop_pct: f64,
    mean_bw_seq_passes: f64,
    mean_total_fpm: f64,
    mean_fpm_per_target: f64,
    amortization_vs_k1: f64,
}

fn main() {
    let t0 = Instant::now();
    let args: Vec<String> = env::args().collect();
    let out_path = if let Some(pos) = args.iter().position(|a| a == "--out") {
        PathBuf::from(args.get(pos + 1).expect("--out requires path"))
    } else {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("receipts/r5_genus3_campaign.json")
    };

    let mut disjoint_known_order_solves = 0usize;
    let mut disjoint_order_free_solves = 0usize;
    let mut disjoint_control_solves = 0usize;
    let non_dlp_benchmark_runs = 4usize;

    // ── 1. 6-Rung Primary Hyperelliptic Ladder (p = 127..4099, 3 seeds/rung) ──
    let hyp_primes: [u64; 6] = [127, 257, 521, 1031, 2053, 4099];
    let seeds_per_hyp = 3usize;
    let mut hyp_instances: Vec<Vec<ChallengeInstance>> = Vec::with_capacity(hyp_primes.len());
    for (pi, &p) in hyp_primes.iter().enumerate() {
        let mut rung = Vec::with_capacity(seeds_per_hyp);
        for si in 0..seeds_per_hyp {
            let seed = 700 + (pi as u64) * 100 + (si as u64);
            let inst = ChallengeInstance::generate_general_ordinary(p, seed, 64)
                .unwrap_or_else(|e| panic!("hyp gen failed p={p}: {e}"));
            rung.push(inst);
        }
        hyp_instances.push(rung);
    }
    eprintln!(
        "[r5-g3] generated {} general ordinary hyperelliptic instances (p=127..4099) in {:.2}s",
        hyp_primes.len() * seeds_per_hyp,
        t0.elapsed().as_secs_f64()
    );

    let hyp_arms: [&str; 6] = [
        "Frozen-R4-L3b-OddGray-MarkowitzSGE-Scalar",
        "Frozen-R4-L4a-OddGray-SGE-BW-b8",
        "Frozen-R4-L3a-BiGraySplitEven-GTTD",
        "R5-L3a-OddGray-SignSplitCSR-BW-b4",
        "R5-L3b-OddGray-SignSplitCSR-BW-b8",
        "R5-L3c-BiGraySplitEven-SignSplitCSR-BW-b8",
    ];
    let mut hyp_rows: Vec<HypRungRow> = Vec::new();
    let mut hyp_slopes: Vec<(String, f64, f64, f64, f64)> = Vec::new();

    for (arm_idx, &arm_name) in hyp_arms.iter().enumerate() {
        let ta = Instant::now();
        let mut xs_p = Vec::new();
        let mut ys_tot = Vec::new();
        let mut ys_la = Vec::new();

        for (pi, &p) in hyp_primes.iter().enumerate() {
            let mut solved = 0usize;
            let (mut s_l2r, mut s_fb, mut s_rat) = (0.0, 0.0, 0.0);
            let (mut s_sp, mut s_ind, mut s_la, mut s_ver, mut s_tot) = (0.0, 0.0, 0.0, 0.0, 0.0);
            let (mut s_add, mut s_inv) = (0.0, 0.0);
            let (mut s_oc, mut s_cc, mut s_bw, mut s_pass, mut s_zm) = (0.0, 0.0, 0.0, 0.0, 0.0);
            let (mut s_md, mut s_mn) = (0.0, 0.0);

            for (si, inst) in hyp_instances[pi].iter().enumerate() {
                let seed = 700 + (pi as u64) * 100 + (si as u64);
                let (rec, orig_c, core_c, bw_w, bw_p, zm, md, mn) = match arm_idx {
                    0 => {
                        let (r, t) = solve_r4_hyperelliptic_stack(
                            &inst.curve,
                            &inst.d1,
                            &inst.d2,
                            inst.r,
                            seed,
                            1.0,
                            false,
                            false,
                            true,
                        );
                        (
                            r,
                            t.sge_stats.orig_cols,
                            t.sge_stats.core_cols,
                            t.block_width,
                            t.seq_spmv_passes,
                            0.0,
                            t.mod_reds_delayed,
                            t.mod_reds_naive_equiv,
                        )
                    }
                    1 => {
                        let (r, t) = solve_r4_hyperelliptic_stack(
                            &inst.curve,
                            &inst.d1,
                            &inst.d2,
                            inst.r,
                            seed,
                            1.0,
                            false,
                            true,
                            true,
                        );
                        (
                            r,
                            t.sge_stats.orig_cols,
                            t.sge_stats.core_cols,
                            t.block_width,
                            t.seq_spmv_passes,
                            0.0,
                            t.mod_reds_delayed,
                            t.mod_reds_naive_equiv,
                        )
                    }
                    2 => {
                        let (r, _) = solve_r4_hyperelliptic_stack(
                            &inst.curve,
                            &inst.d1,
                            &inst.d2,
                            inst.r,
                            seed,
                            1.0,
                            true,
                            false,
                            false,
                        );
                        let ac = r.la_stats.active_cols;
                        (r, ac, ac, 1, 2 * ac, 0.0, 0, 0)
                    }
                    3 => {
                        let (r, t) = solve_r5_hyperelliptic_signsplit(
                            &inst.curve,
                            &inst.d1,
                            &inst.d2,
                            inst.r,
                            seed,
                            1.0,
                            false,
                            9999,
                            arm_name,
                        );
                        (
                            r,
                            t.bw.sge_stats.orig_cols,
                            t.bw.sge_stats.core_cols,
                            t.bw.block_width,
                            t.bw.seq_spmv_passes,
                            t.zero_mul_entry_frac,
                            t.bw.mod_reds_delayed,
                            t.bw.mod_reds_naive_equiv,
                        )
                    }
                    4 => {
                        let (r, t) = solve_r5_hyperelliptic_signsplit(
                            &inst.curve,
                            &inst.d1,
                            &inst.d2,
                            inst.r,
                            seed,
                            1.0,
                            false,
                            64,
                            arm_name,
                        );
                        (
                            r,
                            t.bw.sge_stats.orig_cols,
                            t.bw.sge_stats.core_cols,
                            t.bw.block_width,
                            t.bw.seq_spmv_passes,
                            t.zero_mul_entry_frac,
                            t.bw.mod_reds_delayed,
                            t.bw.mod_reds_naive_equiv,
                        )
                    }
                    _ => {
                        let (r, t) = solve_r5_hyperelliptic_signsplit(
                            &inst.curve,
                            &inst.d1,
                            &inst.d2,
                            inst.r,
                            seed,
                            1.0,
                            true,
                            64,
                            arm_name,
                        );
                        (
                            r,
                            t.bw.sge_stats.orig_cols,
                            t.bw.sge_stats.core_cols,
                            t.bw.block_width,
                            t.bw.seq_spmv_passes,
                            t.zero_mul_entry_frac,
                            t.bw.mod_reds_delayed,
                            t.bw.mod_reds_naive_equiv,
                        )
                    }
                };
                assert!(
                    rec.verified && rec.recovered_d == Some(inst.planted_scalar_for_assert_only),
                    "arm {arm_name} failed p={p} si={si}: {:?}",
                    rec.rejected_reason
                );
                solved += 1;
                disjoint_known_order_solves += 1;
                s_l2r += (inst.r as f64).log2();
                s_fb += rec.fb_size as f64;
                s_rat += (rec.fb_size as f64) / (inst.r as f64).sqrt();
                s_sp += rec.split_ops.fpm() as f64;
                s_ind += rec.ind_ops.fpm() as f64;
                s_la += rec.la_ops.fpm() as f64;
                s_ver += rec.verify_ops.fpm() as f64;
                s_tot += rec.total_ops.fpm() as f64;
                s_add += (rec.total_ops.fpm() as f64) + 0.15 * (rec.total_ops.fadd as f64);
                s_inv += (rec.total_ops.fmul + rec.total_ops.fsqr + 30 * rec.total_ops.finv) as f64;
                s_oc += orig_c as f64;
                s_cc += core_c as f64;
                s_bw += bw_w as f64;
                s_pass += bw_p as f64;
                s_zm += zm;
                s_md += md as f64;
                s_mn += mn as f64;
            }
            let nf = seeds_per_hyp as f64;
            let row = HypRungRow {
                arm: arm_name.to_string(),
                p,
                trials: seeds_per_hyp,
                solved,
                mean_log2_r: s_l2r / nf,
                mean_fb_size: s_fb / nf,
                mean_fb_over_sqrt_r: s_rat / nf,
                mean_split_fpm: s_sp / nf,
                mean_ind_fpm: s_ind / nf,
                mean_la_fpm: s_la / nf,
                mean_verify_fpm: s_ver / nf,
                mean_total_fpm: s_tot / nf,
                mean_fpm_add015: s_add / nf,
                mean_fpm_inv30: s_inv / nf,
                mean_sge_orig_cols: s_oc / nf,
                mean_sge_core_cols: s_cc / nf,
                mean_bw_width: s_bw / nf,
                mean_bw_seq_passes: s_pass / nf,
                mean_zero_mul_frac: s_zm / nf,
                mean_mod_reds_delayed: s_md / nf,
                mean_mod_reds_naive: s_mn / nf,
            };
            xs_p.push(p as f64);
            ys_tot.push(row.mean_total_fpm);
            ys_la.push(row.mean_la_fpm);
            hyp_rows.push(row);
        }
        let (bt, r2t) = fit_power_law(&xs_p, &ys_tot);
        let (bl, r2l) = fit_power_law(&xs_p, &ys_la);
        eprintln!(
            "[r5-g3] hyp arm {:42} done in {:.2}s (beta_tot={:.3}, p4099={:.0}, la4099={:.0})",
            arm_name,
            ta.elapsed().as_secs_f64(),
            bt,
            ys_tot[5],
            ys_la[5]
        );
        hyp_slopes.push((arm_name.to_string(), bt, r2t, bl, r2l));
    }

    // ── 2. 6-Rung Live Non-Hyperelliptic Smooth Plane-Quartic Ladder (p = 73..2053) ──
    let q_primes: [u64; 6] = [73, 127, 257, 521, 1031, 2053];
    let mut q_rows: Vec<QuarticRungRow> = Vec::new();
    let mut q_xs = Vec::new();
    let mut q_ys_tot = Vec::new();
    let mut q_ys_pre = Vec::new();
    let mut q_ys_rel = Vec::new();
    let mut q_ys_b = Vec::new();

    for (qi, &p) in q_primes.iter().enumerate() {
        let tq = Instant::now();
        let trials = if p >= 1031 { 1usize } else { 2usize };
        let mut r4_ver_cnt = 0usize;
        let mut r5a_ver_cnt = 0usize;
        let mut r5b_ver_cnt = 0usize;
        let (mut s_l2r, mut s_fb, mut s_rat) = (0.0, 0.0, 0.0);
        let (mut s_r4_v, mut s_r4_t) = (0.0, 0.0);
        let (mut s_a_set, mut s_a_rel, mut s_a_la, mut s_a_des, mut s_a_ver, mut s_a_tot) =
            (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        let (mut s_b_rel, mut s_b_tot, mut s_b_c2) = (0.0, 0.0, 0.0);

        for si in 0..trials {
            let qseed = 400 + (qi as u64) * 53 + (si as u64) * 11;
            let ch = generate_compact_quartic_challenge(p, qseed)
                .unwrap_or_else(|e| panic!("Q_4 gen p={p}: {e}"));

            let rec_a = solve_compact_quartic_dlp(
                &ch.jac,
                &ch.d1,
                &ch.d2,
                ch.r,
                qseed,
                R5QuarticMethod::R5L2aPointedLineCompact,
            );
            assert!(
                rec_a.verified && rec_a.recovered_d == Some(ch.planted_scalar_for_assert_only),
                "R5-L2a failed p={p}: {:?}",
                rec_a.rejected_reason
            );
            r5a_ver_cnt += 1;
            disjoint_known_order_solves += 1;

            let rec_b = solve_compact_quartic_dlp(
                &ch.jac,
                &ch.d1,
                &ch.d2,
                ch.r,
                qseed,
                R5QuarticMethod::R5L2bConic2HitSlopeBucket,
            );
            assert!(
                rec_b.verified && rec_b.recovered_d == Some(ch.planted_scalar_for_assert_only),
                "R5-L2b failed p={p}: {:?}",
                rec_b.rejected_reason
            );
            r5b_ver_cnt += 1;
            disjoint_known_order_solves += 1;

            if p <= 521 {
                let jac_r4 = QuarticJacobian3::new(&ch.quartic).expect("R4 jac");
                let mut ops = OpCount::ZERO;
                let pts = ch.quartic.find_factor_base_points(12, &mut ops);
                let mut d1_r4_opt = None;
                for &pt in &pts {
                    let b4 = jac_r4.point_div(pt, &mut ops);
                    let cand = jac_r4.scalar_mul(&b4, ch.group_order_mult / ch.r, &mut ops);
                    if !jac_r4.is_zero(&cand, &mut ops)
                        && jac_r4.is_zero(&jac_r4.scalar_mul(&cand, ch.r, &mut ops), &mut ops)
                    {
                        d1_r4_opt = Some(cand);
                        break;
                    }
                }
                let d1_r4 = d1_r4_opt.expect("R4 generator");
                let d2_r4 = jac_r4.scalar_mul(&d1_r4, ch.planted_scalar_for_assert_only, &mut ops);
                let rec_r4 = solve_quartic_dlp(
                    &jac_r4,
                    &d1_r4,
                    &d2_r4,
                    ch.r,
                    qseed,
                    QuarticSolverMethod::R4L2aPointedLinePencil,
                );
                assert!(
                    rec_r4.verified
                        && rec_r4.recovered_d == Some(ch.planted_scalar_for_assert_only),
                    "R4-L2a failed p={p}: {:?}",
                    rec_r4.rejected_reason
                );
                r4_ver_cnt += 1;
                disjoint_known_order_solves += 1;
                s_r4_v += rec_r4.verify_ops.fpm() as f64;
                s_r4_t += rec_r4.total_fpm() as f64;
            }

            s_l2r += (ch.r as f64).log2();
            s_fb += rec_a.fb_size as f64;
            s_rat += (rec_a.fb_size as f64) / (ch.r as f64).sqrt();
            s_a_set += rec_a.setup_ops.fpm() as f64;
            s_a_rel += rec_a.rel_ops.fpm() as f64;
            s_a_la += rec_a.la_ops.fpm() as f64;
            s_a_des += rec_a.descent_ops.fpm() as f64;
            s_a_ver += rec_a.verify_ops.fpm() as f64;
            s_a_tot += rec_a.total_fpm() as f64;
            s_b_rel += rec_b.rel_ops.fpm() as f64;
            s_b_tot += rec_b.total_fpm() as f64;
            s_b_c2 += rec_b.conic_2hit_relations as f64;
        }
        let nf = trials as f64;
        let r5a_ver = s_a_ver / nf;
        let r5a_tot = s_a_tot / nf;
        let r5a_pre = r5a_tot - r5a_ver;
        let r4_ver = if r4_ver_cnt > 0 {
            s_r4_v / (r4_ver_cnt as f64)
        } else {
            0.0
        };
        let r4_tot = if r4_ver_cnt > 0 {
            s_r4_t / (r4_ver_cnt as f64)
        } else {
            0.0
        };
        let matched_hyp = hyp_rows
            .iter()
            .find(|r| r.arm == "R5-L3a-OddGray-SignSplitCSR-BW-b4" && r.p == p)
            .map(|r| r.mean_total_fpm)
            .unwrap_or(0.0);

        let row = QuarticRungRow {
            p,
            trials,
            r4_live_verified: r4_ver_cnt,
            r5a_live_verified: r5a_ver_cnt,
            r5b_live_verified: r5b_ver_cnt,
            mean_log2_r: s_l2r / nf,
            mean_fb_size: s_fb / nf,
            mean_fb_over_sqrt_r: s_rat / nf,
            r4_verify_fpm: r4_ver,
            r4_total_fpm: r4_tot,
            r5a_setup_fpm: s_a_set / nf,
            r5a_rel_fpm: s_a_rel / nf,
            r5a_la_fpm: s_a_la / nf,
            r5a_descent_fpm: s_a_des / nf,
            r5a_verify_fpm: r5a_ver,
            r5a_pre_verify_fpm: r5a_pre,
            r5a_total_fpm: r5a_tot,
            r5b_rel_fpm: s_b_rel / nf,
            r5b_total_fpm: s_b_tot / nf,
            r5b_conic_2hit_rels: s_b_c2 / nf,
            verify_speedup_r5_over_r4: if r5a_ver > 0.0 && r4_ver > 0.0 {
                r4_ver / r5a_ver
            } else {
                0.0
            },
            total_speedup_r5_over_r4: if r5a_tot > 0.0 && r4_tot > 0.0 {
                r4_tot / r5a_tot
            } else {
                0.0
            },
            matched_hyp_r5_total_fpm: matched_hyp,
        };
        eprintln!(
            "[r5-g3] Q_4 p={p:4} done in {:.2}s (r5a_tot={:.0}, r5a_ver={:.0}, r4_ver={:.0}, ver_spd={:.1}x, c2_rels={:.1}, hyp={:.0})",
            tq.elapsed().as_secs_f64(),
            row.r5a_total_fpm,
            row.r5a_verify_fpm,
            row.r4_verify_fpm,
            row.verify_speedup_r5_over_r4,
            row.r5b_conic_2hit_rels,
            row.matched_hyp_r5_total_fpm
        );
        q_xs.push(p as f64);
        q_ys_tot.push(row.r5a_total_fpm);
        q_ys_pre.push(row.r5a_pre_verify_fpm);
        q_ys_rel.push(row.r5a_rel_fpm);
        q_ys_b.push(row.r5b_total_fpm);
        q_rows.push(row);
    }
    let (q_beta_tot, q_r2_tot) = fit_power_law(&q_xs, &q_ys_tot);
    let (q_beta_pre, q_r2_pre) = fit_power_law(&q_xs, &q_ys_pre);
    let (q_beta_rel, q_r2_rel) = fit_power_law(&q_xs, &q_ys_rel);
    let (qb_beta_tot, qb_r2_tot) = fit_power_law(&q_xs, &q_ys_b);

    // ── 3. Unimodular-SGE Order-Free Multi-Target (K in {1, 4, 16, 32}, p in {127, 257, 521}) ──
    let of_primes: [u64; 3] = [127, 257, 521];
    let k_list: [usize; 4] = [1, 4, 16, 32];
    let mut of_rows: Vec<OrderFreeRow> = Vec::new();
    for (pi, &p) in of_primes.iter().enumerate() {
        let mut k1_fpm = 0.0;
        for &k_t in &k_list {
            let trials = 2usize;
            let (mut ex_ord, mut ver_t) = (0usize, 0usize);
            let (mut s_crt, mut s_oc, mut s_cc, mut s_pass, mut s_tot) = (0.0, 0.0, 0.0, 0.0, 0.0);
            for (si, inst) in hyp_instances[pi].iter().enumerate().take(trials) {
                let seed = 8800 + (pi as u64) * 100 + (k_t as u64) * 10 + (si as u64);
                let mut rng = Rng64::new(seed ^ 0x55AA_3311);
                let mut ops = OpCount::ZERO;
                let targets: Vec<MumfordDiv3> = (0..k_t)
                    .map(|_| {
                        let d = rng.gen_nonzero_u128(inst.r);
                        inst.curve.scalar_mul(&inst.d1, d, &mut ops)
                    })
                    .collect();
                let rec =
                    solve_r4_order_free_multi_target(&inst.curve, &inst.d1, &targets, seed, 0.8);
                assert_eq!(rec.base.r_recovered, Some(inst.r));
                assert_eq!(rec.base.targets_verified, k_t);
                ex_ord += 1;
                ver_t += rec.base.targets_verified;
                disjoint_order_free_solves += rec.base.targets_verified;
                s_crt += rec.base.crt_primes_used as f64;
                s_oc += rec.z_sge_stats.orig_cols as f64;
                s_cc += rec.z_sge_stats.core_cols as f64;
                s_pass += rec.base.bw_stats.total_seq_spmv_passes as f64;
                s_tot += rec.base.total_ops.fpm() as f64;
            }
            let nf = trials as f64;
            let mean_tot = s_tot / nf;
            let fpm_pt = mean_tot / (k_t as f64);
            if k_t == 1 {
                k1_fpm = fpm_pt;
            }
            let oc = s_oc / nf;
            let cc = s_cc / nf;
            of_rows.push(OrderFreeRow {
                p,
                k_targets: k_t,
                trials,
                exact_orders: ex_ord,
                targets_verified: ver_t,
                mean_crt_primes: s_crt / nf,
                mean_z_sge_orig_cols: oc,
                mean_z_sge_core_cols: cc,
                mean_z_sge_drop_pct: if oc > 0.0 {
                    100.0 * (oc - cc) / oc
                } else {
                    0.0
                },
                mean_bw_seq_passes: s_pass / nf,
                mean_total_fpm: mean_tot,
                mean_fpm_per_target: fpm_pt,
                amortization_vs_k1: if fpm_pt > 0.0 { k1_fpm / fpm_pt } else { 1.0 },
            });
        }
    }

    // ── 4. Controls: 11 curve rejections, 3 paired independent-seed A/A, 4 negatives, 2 replay ──
    let mut curve_rejs = 0usize;
    if validate_elliptic_non_special(1031, 0, 7, Some(1021)).is_err() {
        curve_rejs += 1;
    }
    if validate_elliptic_non_special(1031, 5, 0, Some(1021)).is_err() {
        curve_rejs += 1;
    }
    if validate_elliptic_non_special(1031, 1028, 2, Some(1021)).is_err() {
        curve_rejs += 1;
    }
    if validate_elliptic_non_special(1031, 1, 2, Some(1032)).is_err() {
        curve_rejs += 1;
    }
    if validate_elliptic_non_special(1031, 1, 2, Some(1031)).is_err() {
        curve_rejs += 1;
    }
    if validate_elliptic_non_special(1031, 1, 2, Some(103)).is_err() {
        curve_rejs += 1;
    }
    if Genus3Curve::new_general_ordinary(127, [5, 0, 0, 0, 0, 0, 0, 1]).is_err() {
        curve_rejs += 1;
    }
    if Genus3Curve::new_general_ordinary(127, [0, 5, 0, 0, 0, 0, 0, 1]).is_err() {
        curve_rejs += 1;
    }
    if Genus3Curve::new_general_ordinary(127, [0, 3, 0, 7, 0, 11, 0, 1]).is_err() {
        curve_rejs += 1;
    }
    if Genus3Curve::new_general_ordinary(127, [0, 0, 3, 5, 7, 11, 13, 1]).is_err() {
        curve_rejs += 1;
    }
    let mut fermat = [0u64; 15];
    fermat[0] = 1;
    fermat[10] = 1;
    fermat[14] = 1;
    if PlaneQuartic::new_general_smooth(127, fermat).is_err() {
        curve_rejs += 1;
    }
    assert_eq!(curve_rejs, 11);

    let mut aa_ratios = Vec::new();
    for (si, inst) in hyp_instances[1].iter().enumerate() {
        let (ra, _) = solve_r5_hyperelliptic_signsplit(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            9100 + si as u64,
            1.0,
            false,
            9999,
            "AA-A",
        );
        let (rb, _) = solve_r5_hyperelliptic_signsplit(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            9200 + si as u64,
            1.0,
            false,
            9999,
            "AA-B",
        );
        assert!(ra.verified && rb.verified);
        disjoint_control_solves += 2;
        aa_ratios.push((ra.total_ops.fpm() as f64) / (rb.total_ops.fpm() as f64));
    }
    let aa_mean = aa_ratios.iter().sum::<f64>() / (aa_ratios.len() as f64);

    let c_inst = &hyp_instances[1][0];
    let (n1, _) = solve_r5_hyperelliptic_signsplit(
        &c_inst.curve,
        &MumfordDiv3 {
            u: [0; 3],
            v: [0; 3],
            deg: 0,
        },
        &c_inst.d2,
        c_inst.r,
        1,
        1.0,
        false,
        64,
        "neg1",
    );
    let bad_div = MumfordDiv3 {
        u: [1, 2, 3],
        v: [4, 5, 6],
        deg: 3,
    };
    let (n2, _) = solve_r5_hyperelliptic_signsplit(
        &c_inst.curve,
        &c_inst.d1,
        &bad_div,
        c_inst.r,
        2,
        1.0,
        false,
        64,
        "neg2",
    );
    let (n3, _) = solve_r5_hyperelliptic_signsplit(
        &c_inst.curve,
        &c_inst.d1,
        &c_inst.d2,
        c_inst.r + 2,
        3,
        1.0,
        false,
        64,
        "neg3",
    );
    let mut fake_d2 = c_inst.d2;
    fake_d2.v[0] = (fake_d2.v[0] + 1) % c_inst.curve.p;
    let (n4, _) = solve_r5_hyperelliptic_signsplit(
        &c_inst.curve,
        &c_inst.d1,
        &fake_d2,
        c_inst.r,
        4,
        1.0,
        false,
        64,
        "neg4",
    );
    let neg_all_rej = !n1.verified && !n2.verified && !n3.verified && !n4.verified;
    assert!(neg_all_rej);

    let (rep1, _) = solve_r5_hyperelliptic_signsplit(
        &c_inst.curve,
        &c_inst.d1,
        &c_inst.d2,
        c_inst.r,
        555,
        1.0,
        false,
        64,
        "rep",
    );
    let (rep2, _) = solve_r5_hyperelliptic_signsplit(
        &c_inst.curve,
        &c_inst.d1,
        &c_inst.d2,
        c_inst.r,
        555,
        1.0,
        false,
        64,
        "rep",
    );
    assert!(
        rep1.verified
            && rep2.verified
            && rep1.total_ops == rep2.total_ops
            && rep1.recovered_d == rep2.recovered_d
    );
    disjoint_control_solves += 2;
    let _ = CompactQuarticJac3::new;

    let total_disjoint =
        disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves;

    let mut j = String::with_capacity(32768);
    j.push_str("{\n");
    j.push_str("  \"campaign\": \"hecdlp_pure_ic_r5_g3_20261213\",\n");
    j.push_str("  \"genus\": 3,\n");
    j.push_str("  \"pure_ic_only\": true,\n");
    j.push_str("  \"general_ordinary_non_special_only\": true,\n");
    j.push_str("  \"zero_walk_target_descent\": true,\n");
    j.push_str("  \"cost_model\": \"FPM = fmul + fsqr + 10*finv (sensitivity add015/inv30)\",\n");
    j.push_str("  \"solve_accounting\": {\n");
    j.push_str(&format!(
        "    \"disjoint_known_order_solves\": {disjoint_known_order_solves},\n"
    ));
    j.push_str(&format!(
        "    \"disjoint_order_free_solves\": {disjoint_order_free_solves},\n"
    ));
    j.push_str(&format!(
        "    \"disjoint_control_solves\": {disjoint_control_solves},\n"
    ));
    j.push_str(&format!(
        "    \"total_disjoint_dlp_solves\": {total_disjoint},\n"
    ));
    j.push_str(&format!(
        "    \"non_dlp_benchmark_runs\": {non_dlp_benchmark_runs}\n"
    ));
    j.push_str("  },\n");

    j.push_str("  \"hyperelliptic_signsplit_ladder\": [\n");
    for (idx, r) in hyp_rows.iter().enumerate() {
        let comma = if idx + 1 < hyp_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"arm\":\"{}\",\"p\":{},\"trials\":{},\"solved\":{},\"mean_log2_r\":{:.3},\"mean_fb_size\":{:.2},\"mean_fb_over_sqrt_r\":{:.5},\"mean_split_fpm\":{:.2},\"mean_ind_fpm\":{:.2},\"mean_la_fpm\":{:.2},\"mean_verify_fpm\":{:.2},\"mean_total_fpm\":{:.2},\"mean_fpm_add015\":{:.2},\"mean_fpm_inv30\":{:.2},\"mean_sge_orig_cols\":{:.2},\"mean_sge_core_cols\":{:.2},\"mean_bw_width\":{:.2},\"mean_bw_seq_passes\":{:.2},\"mean_zero_mul_frac\":{:.4},\"mean_mod_reds_delayed\":{:.2},\"mean_mod_reds_naive\":{:.2}}}{}\n",
            r.arm, r.p, r.trials, r.solved, r.mean_log2_r, r.mean_fb_size, r.mean_fb_over_sqrt_r,
            r.mean_split_fpm, r.mean_ind_fpm, r.mean_la_fpm, r.mean_verify_fpm, r.mean_total_fpm,
            r.mean_fpm_add015, r.mean_fpm_inv30, r.mean_sge_orig_cols, r.mean_sge_core_cols,
            r.mean_bw_width, r.mean_bw_seq_passes, r.mean_zero_mul_frac,
            r.mean_mod_reds_delayed, r.mean_mod_reds_naive, comma
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"hyperelliptic_scaling_slopes\": [\n");
    for (idx, (arm, bt, r2t, bl, r2l)) in hyp_slopes.iter().enumerate() {
        let comma = if idx + 1 < hyp_slopes.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"arm\":\"{}\",\"beta_total_vs_p\":{:.4},\"r2_total\":{:.5},\"beta_la_vs_p\":{:.4},\"r2_la\":{:.5}}}{}\n",
            arm, bt, r2t, bl, r2l, comma
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"compact_quartic_6rung_ladder\": {\n");
    j.push_str(&format!("    \"r5a_beta_total_vs_p\": {q_beta_tot:.4},\n"));
    j.push_str(&format!("    \"r5a_r2_total\": {q_r2_tot:.5},\n"));
    j.push_str(&format!(
        "    \"r5a_beta_pre_verify_vs_p\": {q_beta_pre:.4},\n"
    ));
    j.push_str(&format!("    \"r5a_r2_pre_verify\": {q_r2_pre:.5},\n"));
    j.push_str(&format!("    \"r5a_beta_rel_vs_p\": {q_beta_rel:.4},\n"));
    j.push_str(&format!("    \"r5a_r2_rel\": {q_r2_rel:.5},\n"));
    j.push_str(&format!(
        "    \"r5b_conic2hit_beta_total_vs_p\": {qb_beta_tot:.4},\n"
    ));
    j.push_str(&format!(
        "    \"r5b_conic2hit_r2_total\": {qb_r2_tot:.5},\n"
    ));
    j.push_str("    \"rungs\": [\n");
    for (idx, r) in q_rows.iter().enumerate() {
        let comma = if idx + 1 < q_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"p\":{},\"trials\":{},\"r4_live_verified\":{},\"r5a_live_verified\":{},\"r5b_live_verified\":{},\"mean_log2_r\":{:.3},\"mean_fb_size\":{:.2},\"mean_fb_over_sqrt_r\":{:.5},\"r4_verify_fpm\":{:.2},\"r4_total_fpm\":{:.2},\"r5a_setup_fpm\":{:.2},\"r5a_rel_fpm\":{:.2},\"r5a_la_fpm\":{:.2},\"r5a_descent_fpm\":{:.2},\"r5a_verify_fpm\":{:.2},\"r5a_pre_verify_fpm\":{:.2},\"r5a_total_fpm\":{:.2},\"r5b_rel_fpm\":{:.2},\"r5b_total_fpm\":{:.2},\"r5b_conic_2hit_rels\":{:.2},\"verify_speedup_r5_over_r4\":{:.3},\"total_speedup_r5_over_r4\":{:.3},\"matched_hyp_r5_total_fpm\":{:.2}}}{}\n",
            r.p, r.trials, r.r4_live_verified, r.r5a_live_verified, r.r5b_live_verified,
            r.mean_log2_r, r.mean_fb_size, r.mean_fb_over_sqrt_r, r.r4_verify_fpm, r.r4_total_fpm,
            r.r5a_setup_fpm, r.r5a_rel_fpm, r.r5a_la_fpm, r.r5a_descent_fpm, r.r5a_verify_fpm,
            r.r5a_pre_verify_fpm, r.r5a_total_fpm, r.r5b_rel_fpm, r.r5b_total_fpm,
            r.r5b_conic_2hit_rels, r.verify_speedup_r5_over_r4, r.total_speedup_r5_over_r4,
            r.matched_hyp_r5_total_fpm, comma
        ));
    }
    j.push_str("    ]\n  },\n");

    j.push_str("  \"order_free_multi_target_ladder\": [\n");
    for (idx, r) in of_rows.iter().enumerate() {
        let comma = if idx + 1 < of_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"p\":{},\"k_targets\":{},\"trials\":{},\"exact_orders\":{},\"targets_verified\":{},\"mean_crt_primes\":{:.2},\"mean_z_sge_orig_cols\":{:.2},\"mean_z_sge_core_cols\":{:.2},\"mean_z_sge_drop_pct\":{:.2},\"mean_bw_seq_passes\":{:.2},\"mean_total_fpm\":{:.2},\"mean_fpm_per_target\":{:.2},\"amortization_vs_k1\":{:.3}}}{}\n",
            r.p, r.k_targets, r.trials, r.exact_orders, r.targets_verified, r.mean_crt_primes,
            r.mean_z_sge_orig_cols, r.mean_z_sge_core_cols, r.mean_z_sge_drop_pct,
            r.mean_bw_seq_passes, r.mean_total_fpm, r.mean_fpm_per_target, r.amortization_vs_k1, comma
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"controls\": {\n");
    j.push_str(&format!(
        "    \"curve_eligibility_rejections_passed\": {curve_rejs},\n"
    ));
    j.push_str(&format!(
        "    \"aa_instances_paired\": {},\n",
        aa_ratios.len()
    ));
    j.push_str(&format!(
        "    \"aa_independent_seed_mean_ratio\": {aa_mean:.6},\n"
    ));
    j.push_str(&format!(
        "    \"aa_independent_seed_rel_diff\": {:.6},\n",
        (aa_mean - 1.0).abs()
    ));
    j.push_str(&format!(
        "    \"negative_controls_all_rejected\": {neg_all_rej},\n"
    ));
    j.push_str("    \"deterministic_replay_exact\": true\n");
    j.push_str("  }\n}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create receipt dir");
    }
    fs::write(&out_path, &j).expect("write json");
    eprintln!(
        "[r5-g3] wrote {} ({} bytes) in {:.2}s (disjoint DLP solves={}, non-DLP={})",
        out_path.display(),
        j.len(),
        t0.elapsed().as_secs_f64(),
        total_disjoint,
        non_dlp_benchmark_runs
    );
}

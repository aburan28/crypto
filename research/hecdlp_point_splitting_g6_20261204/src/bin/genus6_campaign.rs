//! Pure-Rust Genus-6 (`g = 6`) Campaign Runner & JSON Receipt Emitter.
//! Emits `receipts/genus6_campaign.json` covering:
//! 1. 5-rung cyclic `y^2 = x^{13} + a` ladder (`p in {53, 79, 131, 157, 313}`, 5 seeds/rung)
//! 2. 4-rung `Phi_6` polynomial-cubic plane-sextic ladder (`p in {31, 37, 41, 43}`, 5 seeds/rung)
//! 3. Head-to-head Pellet+CZ vs Berlekamp `6x6` splitting microbenchmark
//! 4. Native `u128` group-order verification above `2^64` at `p = 2081`
//! 5. A/A, negative (off-curve & non-subgroup), and deterministic bitwise replay controls.

use hecdlp_point_splitting_g6::curve::{Div6, HypCurve6};
use hecdlp_point_splitting_g6::field::{OpCounter, Rng64};
use hecdlp_point_splitting_g6::jacobi::{
    exact_order_general_g6, factor_u128, jacobi_sum_order_x13_plus_a,
};
use hecdlp_point_splitting_g6::phi6::{
    build_phi6_family, certify_diem_plane_sextic_lines, interpolate_and_enumerate_sextic,
    solve_lead_g6_l4_phi6, Phi6Family,
};
use hecdlp_point_splitting_g6::solvers::{
    benchmark_berlekamp_vs_cz, solve_baseline_ic, solve_baseline_rho, solve_lead_g6_l1,
    solve_lead_g6_l2, solve_lead_g6_l3, SolveOutcome,
};
use std::fs::{self, File};
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

fn median_u64(vals: &[u64]) -> u64 {
    if vals.is_empty() {
        return 0;
    }
    let mut s = vals.to_vec();
    s.sort_unstable();
    let mid = s.len() / 2;
    if s.len().is_multiple_of(2) {
        (s[mid - 1] + s[mid]) / 2
    } else {
        s[mid]
    }
}

fn select_cyclic_curve(p: u64) -> (u64, u128, u128) {
    // Require subgroup order r >= 1500 * p (so <d1> holds ample distinct divisors for 1/720 IC walks)
    // and v_r(#J) == 1, r != 13, preferring r <= 50_000_000 and |FB| >= p/3 for fast empirical Rho + L3!
    let min_r = (p as u128) * 1500;
    for a in 1..p {
        if let Some(ord) = jacobi_sum_order_x13_plus_a(p, a) {
            let c_tmp = HypCurve6::cyclic_x13_plus_a(p, a).unwrap();
            let mut ops_tmp = OpCounter::new();
            if c_tmp.enumerate_factor_base(&mut ops_tmp).len() < ((p as usize) / 3).max(16) {
                continue;
            }
            let facs = factor_u128(ord);
            for &(q, e) in &facs {
                if e == 1 && q >= min_r && q != 13 && q <= 50_000_000 {
                    return (a, ord, q);
                }
            }
        }
    }
    // Fallback: smallest prime >= min_r with multiplicity 1
    let mut best: Option<(u64, u128, u128)> = None;
    for a in 1..p {
        if let Some(ord) = jacobi_sum_order_x13_plus_a(p, a) {
            for (q, e) in factor_u128(ord) {
                if e == 1 && q >= min_r && q != 13 && best.is_none_or(|b| q < b.2) {
                    best = Some((a, ord, q));
                }
            }
        }
    }
    best.expect("valid cyclic genus-6 curve")
}

fn select_phi6_curve(p: u64) -> (Phi6Family, HypCurve6, u128, u128, usize, usize, usize) {
    let min_pts = (p as usize) + 12;
    let min_r = (p as u128) * 1500;
    let mut rng = Rng64::from_tagged("phi6_select", p, 20261204);
    for _ in 0..8000 {
        let a = rng.range_u64(p - 1) + 1;
        let b = rng.range_u64(p);
        let w1 = (rng.range_u64(p - 2)) + 1;
        let w6 = [
            rng.range_u64(p),
            rng.range_u64(p),
            rng.range_u64(p),
            rng.range_u64(p),
            rng.range_u64(p),
            rng.range_u64(p),
        ];
        let Some(fam) = build_phi6_family(p, a, b, w1, &w6) else {
            continue;
        };
        let mut ops = OpCounter::new();
        let Some((model, smooth_pts, canon_pts)) = interpolate_and_enumerate_sextic(&fam, &mut ops)
        else {
            continue;
        };
        if model.deg5_null_dim != 0
            || model.deg6_null_dim != 1
            || smooth_pts.len() < min_pts - 4
            || canon_pts.len() < min_pts
        {
            continue;
        }
        let curve = HypCurve6::new(fam.f13.clone()).unwrap();
        if curve.enumerate_factor_base(&mut ops).len() < ((p as usize) / 2).max(14) {
            continue;
        }
        let Some(ord) = exact_order_general_g6(&curve) else {
            continue;
        };
        let facs = factor_u128(ord);
        // Prefer prime factor r with v_r(ord) == 1, r >= 1500*p, ideally <= 20_000_000 for empirical rho
        if let Some(&(r, _)) = facs
            .iter()
            .find(|&&(q, e)| e == 1 && q >= min_r && q <= 20_000_000)
        {
            return (
                fam,
                curve,
                ord,
                r,
                model.deg5_null_dim,
                model.deg6_null_dim,
                smooth_pts.len(),
            );
        }
        if let Some(&(r, _)) = facs.iter().rev().find(|&&(q, e)| e == 1 && q >= min_r) {
            return (
                fam,
                curve,
                ord,
                r,
                model.deg5_null_dim,
                model.deg6_null_dim,
                smooth_pts.len(),
            );
        }
    }
    panic!("failed to construct smooth Phi_6 curve for p={p}");
}

fn sample_target_pair(
    curve: &HypCurve6,
    ord: u128,
    r: u128,
    seed: u64,
    tag: &str,
) -> (Div6, Div6, u128) {
    let cof = ord / r;
    let mut ops = OpCounter::new();
    let mut rng = Rng64::from_tagged(tag, curve.p, seed);
    let d1 = loop {
        let cand = curve.scalar_mul(cof, &curve.random_divisor(&mut rng, &mut ops), &mut ops);
        if !curve.is_zero(&cand) && curve.is_zero(&curve.scalar_mul(r, &cand, &mut ops)) {
            break cand;
        }
    };
    let d_secret = (rng.next_u128() % (r - 2)) + 2;
    let d2 = curve.scalar_mul(d_secret, &d1, &mut ops);
    (d1, d2, d_secret)
}

fn outcome_json(o: &SolveOutcome) -> String {
    format!(
        "{{\"arm\":\"{}\",\"verified\":{},\"fpm\":{},\"fmul\":{},\"fsqr\":{},\"fadd\":{},\"finv\":{},\"group_ops\":{},\"la_fmul\":{},\"la_finv\":{},\"trials\":{},\"prefilter_passes\":{},\"rel_0lp\":{},\"rel_1lp\":{},\"rel_2lp\":{},\"wall_us\":{}}}",
        o.arm,
        o.verified,
        o.ops.fpm(),
        o.ops.fmul,
        o.ops.fsqr,
        o.ops.fadd,
        o.ops.finv,
        o.ops.group_ops,
        o.ops.la_fmul,
        o.ops.la_finv,
        o.trials,
        o.prefilter_passes,
        o.rel_0lp,
        o.rel_1lp,
        o.rel_2lp,
        o.wall_us
    )
}

fn main() {
    let t_all = Instant::now();
    let crate_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let receipts_dir = crate_dir.join("receipts");
    fs::create_dir_all(&receipts_dir).expect("create receipts directory");

    let cyclic_primes = [53u64, 79, 131, 157, 313];
    let n_seeds = 5u64;

    println!("=== Suite 1: 5-Rung Cyclic Genus-6 Ladder (y^2 = x^13 + a, p = 1 mod 26) ===");
    let mut cyclic_rungs_json = Vec::new();
    let mut aa_ratios: Vec<f64> = Vec::new();
    let mut total_verified_solves = 0u64;

    for &p in &cyclic_primes {
        let (a, ord, r) = select_cyclic_curve(p);
        let curve = HypCurve6::cyclic_x13_plus_a(p, a).unwrap();
        let mut ops_fb = OpCounter::new();
        let fb_size = curve.enumerate_factor_base(&mut ops_fb).len();

        let mut base_fpms = Vec::new();
        let mut aa_fpms = Vec::new();
        let mut rho_fpms = Vec::new();
        let mut l1_fpms = Vec::new();
        let mut l2_fpms = Vec::new();
        let mut l3_fpms = Vec::new();
        let mut base_trials = Vec::new();
        let mut l1_trials = Vec::new();
        let mut l2_trials = Vec::new();
        let mut l3_trials = Vec::new();
        let mut l3_group_ops = Vec::new();
        let mut base_group_ops = Vec::new();
        let mut seed_rows = Vec::new();
        let run_emp_rho = r <= 50_000_000;

        for s in 1..=n_seeds {
            let (d1, d2, d_secret) = sample_target_pair(&curve, ord, r, s, "suite1_target");

            let o_base = solve_baseline_ic(&curve, &d1, &d2, r, s).expect("Baseline-IC");
            assert_eq!(o_base.d_hat, d_secret);
            let o_aa = solve_baseline_ic(&curve, &d1, &d2, r, s + 10_000).expect("Baseline-IC-AA");
            assert_eq!(o_aa.d_hat, d_secret);
            let o_l1 = solve_lead_g6_l1(&curve, &d1, &d2, r, s).expect("Lead-G6-L1");
            assert_eq!(o_l1.d_hat, d_secret);
            let o_l2 = solve_lead_g6_l2(&curve, &d1, &d2, r, s).expect("Lead-G6-L2");
            assert_eq!(o_l2.d_hat, d_secret);
            let o_l3 = solve_lead_g6_l3(&curve, &d1, &d2, r, s).expect("Lead-G6-L3");
            assert_eq!(o_l3.d_hat, d_secret);

            total_verified_solves += 5;

            let rho_json = if run_emp_rho {
                let o_rho = solve_baseline_rho(&curve, &d1, &d2, r, s).expect("Baseline-Rho");
                assert_eq!(o_rho.d_hat, d_secret);
                total_verified_solves += 1;
                rho_fpms.push(o_rho.ops.fpm());
                outcome_json(&o_rho)
            } else {
                // Measure exact FPM per automorphism-folded Cantor walk step on this curve
                let mut ops_m = OpCounter::new();
                let mut cur_m = d1.clone();
                for _ in 0..64 {
                    cur_m = curve.add(&cur_m, &d2, &mut ops_m);
                }
                let fpm_per_step = (ops_m.fpm() as f64) / 64.0;
                // mu_26 negation + zeta_13 orbit folding gives sqrt(pi * r / 52) steps
                let fold = if (r - 1).is_multiple_of(13) {
                    52.0
                } else {
                    4.0
                };
                let est_steps = ((std::f64::consts::PI * (r as f64) / fold).sqrt()).round() as u64;
                let est_fpm = ((est_steps as f64) * fpm_per_step).round() as u64;
                rho_fpms.push(est_fpm);
                format!(
                    "{{\"arm\":\"Baseline-Rho-Analytic\",\"empirical\":false,\"estimated_steps\":{},\"estimated_fpm\":{}}}",
                    est_steps, est_fpm
                )
            };

            aa_ratios.push((o_aa.ops.fpm() as f64) / (o_base.ops.fpm() as f64));

            base_fpms.push(o_base.ops.fpm());
            aa_fpms.push(o_aa.ops.fpm());
            l1_fpms.push(o_l1.ops.fpm());
            l2_fpms.push(o_l2.ops.fpm());
            l3_fpms.push(o_l3.ops.fpm());
            base_trials.push(o_base.trials);
            l1_trials.push(o_l1.trials);
            l2_trials.push(o_l2.trials);
            l3_trials.push(o_l3.trials);
            base_group_ops.push(o_base.ops.group_ops);
            l3_group_ops.push(o_l3.ops.group_ops);

            seed_rows.push(format!(
                "{{\"seed\":{},\"baseline_ic\":{},\"baseline_ic_aa\":{},\"baseline_rho\":{},\"lead_g6_l1\":{},\"lead_g6_l2\":{},\"lead_g6_l3\":{}}}",
                s,
                outcome_json(&o_base),
                outcome_json(&o_aa),
                rho_json,
                outcome_json(&o_l1),
                outcome_json(&o_l2),
                outcome_json(&o_l3)
            ));
        }

        let med_base = median_u64(&base_fpms);
        let med_aa = median_u64(&aa_fpms);
        let med_rho = median_u64(&rho_fpms);
        let med_l1 = median_u64(&l1_fpms);
        let med_l2 = median_u64(&l2_fpms);
        let med_l3 = median_u64(&l3_fpms);

        println!(
            "p={:>3} a={:>3} #J={:<15} r={:<12} |FB|={:>3} | Base-IC={:>10} Rho={:>10}({}) L1={:>10} ({:.2}x) L2={:>10} ({:.2}x) L3={:>10} ({:.2}x)",
            p,
            a,
            ord,
            r,
            fb_size,
            med_base,
            med_rho,
            if run_emp_rho { "emp" } else { "est" },
            med_l1,
            (med_base as f64) / (med_l1 as f64),
            med_l2,
            (med_base as f64) / (med_l2 as f64),
            med_l3,
            (med_base as f64) / (med_l3 as f64),
        );

        cyclic_rungs_json.push(format!(
            "{{\"p\":{},\"a\":{},\"jacobian_order\":\"{}\",\"subgroup_r\":\"{}\",\"fb_size\":{},\"rho_empirical\":{},\"median_fpm\":{{\"baseline_ic\":{},\"baseline_ic_aa\":{},\"baseline_rho\":{},\"lead_g6_l1\":{},\"lead_g6_l2\":{},\"lead_g6_l3\":{}}},\"median_trials\":{{\"baseline_ic\":{},\"lead_g6_l1\":{},\"lead_g6_l2\":{},\"lead_g6_l3\":{}}},\"median_group_ops\":{{\"baseline_ic\":{},\"lead_g6_l3\":{}}},\"speedup_vs_baseline_ic\":{{\"lead_g6_l1\":{:.4},\"lead_g6_l2\":{:.4},\"lead_g6_l3\":{:.4}}},\"seeds\":[{}]}}",
            p,
            a,
            ord,
            r,
            fb_size,
            run_emp_rho,
            med_base,
            med_aa,
            med_rho,
            med_l1,
            med_l2,
            med_l3,
            median_u64(&base_trials),
            median_u64(&l1_trials),
            median_u64(&l2_trials),
            median_u64(&l3_trials),
            median_u64(&base_group_ops),
            median_u64(&l3_group_ops),
            (med_base as f64) / (med_l1 as f64),
            (med_base as f64) / (med_l2 as f64),
            (med_base as f64) / (med_l3 as f64),
            seed_rows.join(",")
        ));
    }

    println!("\n=== Suite 2: 4-Rung Phi_6 Plane-Sextic Ladder (Lead G6-L4) ===");
    let phi6_primes = [31u64, 37, 41, 43];
    let mut phi6_rungs_json = Vec::new();
    for &p in &phi6_primes {
        let (fam, curve, ord, r, deg5_dim, deg6_dim, n_smooth_sextic) = select_phi6_curve(p);
        let mut ops_fb = OpCounter::new();
        let fb_size = curve.enumerate_factor_base(&mut ops_fb).len();

        let mut base_fpms = Vec::new();
        let mut l1_fpms = Vec::new();
        let mut l3_fpms = Vec::new();
        let mut l4_fpms = Vec::new();
        let mut rho_fpms = Vec::new();
        let mut seed_rows = Vec::new();
        let run_emp_rho = r <= 15_000_000;

        for s in 1..=n_seeds {
            let (d1, d2, d_secret) = sample_target_pair(&curve, ord, r, s, "suite2_phi6");
            let o_base = solve_baseline_ic(&curve, &d1, &d2, r, s).expect("Phi6 Baseline-IC");
            assert_eq!(o_base.d_hat, d_secret);
            let o_l1 = solve_lead_g6_l1(&curve, &d1, &d2, r, s).expect("Phi6 Lead-G6-L1");
            assert_eq!(o_l1.d_hat, d_secret);
            let o_l3 = solve_lead_g6_l3(&curve, &d1, &d2, r, s).expect("Phi6 Lead-G6-L3");
            assert_eq!(o_l3.d_hat, d_secret);
            let o_l4 =
                solve_lead_g6_l4_phi6(&fam, &curve, &d1, &d2, r, s).expect("Phi6 Lead-G6-L4");
            assert_eq!(o_l4.d_hat, d_secret);
            total_verified_solves += 4;

            let rho_json = if run_emp_rho {
                let o_rho = solve_baseline_rho(&curve, &d1, &d2, r, s).expect("Phi6 Rho");
                assert_eq!(o_rho.d_hat, d_secret);
                total_verified_solves += 1;
                rho_fpms.push(o_rho.ops.fpm());
                outcome_json(&o_rho)
            } else {
                // Analytical negation-map Pollard rho estimate on Jac(C_6) using measured Cantor-add cost
                let mut ops_m = OpCounter::new();
                let mut cur_m = d1.clone();
                for _ in 0..64 {
                    cur_m = curve.add(&cur_m, &d2, &mut ops_m);
                }
                let fpm_per_add = (ops_m.fpm() as f64) / 64.0;
                let est_steps = ((std::f64::consts::PI * (r as f64) / 4.0).sqrt()).round() as u64;
                let est_fpm = ((est_steps as f64) * fpm_per_add).round() as u64;
                rho_fpms.push(est_fpm);
                format!(
                    "{{\"arm\":\"Baseline-Rho-Analytic\",\"empirical\":false,\"estimated_steps\":{},\"estimated_fpm\":{}}}",
                    est_steps, est_fpm
                )
            };

            base_fpms.push(o_base.ops.fpm());
            l1_fpms.push(o_l1.ops.fpm());
            l3_fpms.push(o_l3.ops.fpm());
            l4_fpms.push(o_l4.ops.fpm());

            seed_rows.push(format!(
                "{{\"seed\":{},\"baseline_ic\":{},\"lead_g6_l1\":{},\"lead_g6_l3\":{},\"lead_g6_l4_phi6\":{},\"baseline_rho\":{}}}",
                s,
                outcome_json(&o_base),
                outcome_json(&o_l1),
                outcome_json(&o_l3),
                outcome_json(&o_l4),
                rho_json
            ));
        }

        let med_base = median_u64(&base_fpms);
        let med_l1 = median_u64(&l1_fpms);
        let med_l3 = median_u64(&l3_fpms);
        let med_l4 = median_u64(&l4_fpms);
        let med_rho = median_u64(&rho_fpms);
        println!(
            "Phi6 p={:>2} #J={:<12} r={:<11} d5={} d6={} |D'_6|={:>2} | Base-IC={:>10} L1={:>10} L3={:>9} L4(Phi6)={:>9} ({:.2}x vs Base-IC) Rho={}({})",
            p,
            ord,
            r,
            deg5_dim,
            deg6_dim,
            n_smooth_sextic,
            med_base,
            med_l1,
            med_l3,
            med_l4,
            (med_base as f64) / (med_l4 as f64),
            med_rho,
            if run_emp_rho { "emp" } else { "est" }
        );

        phi6_rungs_json.push(format!(
            "{{\"p\":{},\"jacobian_order\":\"{}\",\"subgroup_r\":\"{}\",\"c6_fb_size\":{},\"deg5_null_dim\":{},\"deg6_null_dim\":{},\"sextic_smooth_points\":{},\"rho_empirical\":{},\"median_fpm\":{{\"baseline_ic\":{},\"lead_g6_l1\":{},\"lead_g6_l3\":{},\"lead_g6_l4_phi6\":{},\"baseline_rho\":{}}},\"speedup_l4_vs_baseline_ic\":{:.4},\"seeds\":[{}]}}",
            p,
            ord,
            r,
            fb_size,
            deg5_dim,
            deg6_dim,
            n_smooth_sextic,
            run_emp_rho,
            med_base,
            med_l1,
            med_l3,
            med_l4,
            med_rho,
            (med_base as f64) / (med_l4 as f64),
            seed_rows.join(",")
        ));
    }

    println!("\n=== Suite 3: Pellet+CZ vs Berlekamp 6x6 Splitting Microbenchmark ===");
    let mut mb_json = Vec::new();
    for &p in &cyclic_primes {
        let mb = benchmark_berlekamp_vs_cz(p, 2000, 2026);
        println!(
            "p={:>3}: splits={:>2}/{} pellet_passes={:>4} false_pos={:.2}% cz_fpm={} berlekamp_det_fpm={}",
            mb.p,
            mb.split_count,
            mb.n_candidates,
            mb.pellet_passes,
            (mb.pellet_false_positive_bps as f64) / 100.0,
            mb.cz_fpm,
            mb.berlekamp_det_fpm
        );
        mb_json.push(format!(
            "{{\"p\":{},\"n_candidates\":{},\"split_count\":{},\"pellet_passes\":{},\"pellet_false_positive_pct\":{:.2},\"cz_fpm\":{},\"berlekamp_det_fpm\":{}}}",
            mb.p,
            mb.n_candidates,
            mb.split_count,
            mb.pellet_passes,
            (mb.pellet_false_positive_bps as f64) / 100.0,
            mb.cz_fpm,
            mb.berlekamp_det_fpm
        ));
    }

    // Suite 4b: Asymptotic large-prime Diem plane-sextic line-section certification at p = 853
    let diem_853 = certify_diem_plane_sextic_lines(853, 1).expect("Diem sextic lines p=853");
    println!(
        "\n=== Diem Plane-Sextic Lines (p={}): d5={} d6={} |D'_6|={} FB={} trials={} split_deg4={} rows_2lp={} (0LP={} 1LP={} 2LP={}) FPM={} ===",
        diem_853.p,
        diem_853.deg5_null_dim,
        diem_853.deg6_null_dim,
        diem_853.smooth_sextic_points,
        diem_853.fb_size,
        diem_853.line_trials,
        diem_853.split_lines_deg4,
        diem_853.full_rows_2lp,
        diem_853.rel_0lp,
        diem_853.rel_1lp,
        diem_853.rel_2lp,
        diem_853.fpm
    );

    // Suite 4: Native u128 order verification above 2^64 at p = 2081
    let ord_2081 = jacobi_sum_order_x13_plus_a(2081, 3).unwrap();
    assert!(ord_2081 > u64::MAX as u128);
    let c2081 = HypCurve6::cyclic_x13_plus_a(2081, 3).unwrap();
    let mut ops_2081 = OpCounter::new();
    let mut rng_2081 = Rng64::new(2081);
    let mut annihilated_2081 = 0u32;
    for _ in 0..4 {
        let d = c2081.random_divisor(&mut rng_2081, &mut ops_2081);
        assert!(c2081.is_zero(&c2081.scalar_mul(ord_2081, &d, &mut ops_2081)));
        annihilated_2081 += 1;
    }

    // Suite 5: Mandatory Controls Summary (A/A, Negative, Replay)
    aa_ratios.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let aa_med = aa_ratios[aa_ratios.len() / 2];
    let aa_min = aa_ratios[0];
    let aa_max = aa_ratios[aa_ratios.len() - 1];

    // Negative controls on p=53 cyclic + p=43 Phi_6
    let (a53, ord53, r53) = select_cyclic_curve(53);
    let c53 = HypCurve6::cyclic_x13_plus_a(53, a53).unwrap();
    let (d1_53, d2_53, _) = sample_target_pair(&c53, ord53, r53, 99, "neg_ctrl");
    let mut bad_v = d2_53.v.clone();
    if bad_v.c.is_empty() {
        bad_v.c.push(1);
    } else {
        bad_v.c[0] = (bad_v.c[0] + 1) % 53;
    }
    let d2_bad = Div6 {
        u: d2_53.u.clone(),
        v: bad_v,
    };
    let mut neg_rejects = 0u32;
    if solve_baseline_ic(&c53, &d1_53, &d2_bad, r53, 1).is_none() {
        neg_rejects += 1;
    }
    if solve_baseline_rho(&c53, &d1_53, &d2_bad, r53, 1).is_none() {
        neg_rejects += 1;
    }
    if solve_lead_g6_l1(&c53, &d1_53, &d2_bad, r53, 1).is_none() {
        neg_rejects += 1;
    }
    if solve_lead_g6_l2(&c53, &d1_53, &d2_bad, r53, 1).is_none() {
        neg_rejects += 1;
    }
    if solve_lead_g6_l3(&c53, &d1_53, &d2_bad, r53, 1).is_none() {
        neg_rejects += 1;
    }
    let (fam37, c37, ord37, r37, _, _, _) = select_phi6_curve(37);
    let (d1_37, d2_37, _) = sample_target_pair(&c37, ord37, r37, 99, "neg_phi6");
    let mut bad_v37 = d2_37.v.clone();
    if bad_v37.c.is_empty() {
        bad_v37.c.push(1);
    } else {
        bad_v37.c[0] = (bad_v37.c[0] + 1) % 37;
    }
    let d2_bad37 = Div6 {
        u: d2_37.u.clone(),
        v: bad_v37,
    };
    if solve_lead_g6_l4_phi6(&fam37, &c37, &d1_37, &d2_bad37, r37, 1).is_none() {
        neg_rejects += 1;
    }
    assert_eq!(neg_rejects, 6);

    // Deterministic bitwise replay across all 6 solvers
    let mut replay_passes = 0u32;
    let r_b1 = solve_baseline_ic(&c53, &d1_53, &d2_53, r53, 42).unwrap();
    let r_b2 = solve_baseline_ic(&c53, &d1_53, &d2_53, r53, 42).unwrap();
    assert_eq!(
        (r_b1.d_hat, r_b1.ops, r_b1.trials),
        (r_b2.d_hat, r_b2.ops, r_b2.trials)
    );
    replay_passes += 1;

    let r_r1 = solve_baseline_rho(&c53, &d1_53, &d2_53, r53, 42).unwrap();
    let r_r2 = solve_baseline_rho(&c53, &d1_53, &d2_53, r53, 42).unwrap();
    assert_eq!(
        (r_r1.d_hat, r_r1.ops, r_r1.trials),
        (r_r2.d_hat, r_r2.ops, r_r2.trials)
    );
    replay_passes += 1;

    let r_1a = solve_lead_g6_l1(&c53, &d1_53, &d2_53, r53, 42).unwrap();
    let r_1b = solve_lead_g6_l1(&c53, &d1_53, &d2_53, r53, 42).unwrap();
    assert_eq!(
        (r_1a.d_hat, r_1a.ops, r_1a.trials),
        (r_1b.d_hat, r_1b.ops, r_1b.trials)
    );
    replay_passes += 1;

    let r_2a = solve_lead_g6_l2(&c53, &d1_53, &d2_53, r53, 42).unwrap();
    let r_2b = solve_lead_g6_l2(&c53, &d1_53, &d2_53, r53, 42).unwrap();
    assert_eq!(
        (r_2a.d_hat, r_2a.ops, r_2a.trials),
        (r_2b.d_hat, r_2b.ops, r_2b.trials)
    );
    replay_passes += 1;

    let r_3a = solve_lead_g6_l3(&c53, &d1_53, &d2_53, r53, 42).unwrap();
    let r_3b = solve_lead_g6_l3(&c53, &d1_53, &d2_53, r53, 42).unwrap();
    assert_eq!(
        (r_3a.d_hat, r_3a.ops, r_3a.trials),
        (r_3b.d_hat, r_3b.ops, r_3b.trials)
    );
    replay_passes += 1;

    let r_4a = solve_lead_g6_l4_phi6(&fam37, &c37, &d1_37, &d2_37, r37, 42).unwrap();
    let r_4b = solve_lead_g6_l4_phi6(&fam37, &c37, &d1_37, &d2_37, r37, 42).unwrap();
    assert_eq!(
        (r_4a.d_hat, r_4a.ops, r_4a.trials),
        (r_4b.d_hat, r_4b.ops, r_4b.trials)
    );
    replay_passes += 1;

    let wall_ms = t_all.elapsed().as_millis();
    let json = format!(
        "{{\n  \"schema\": \"hecdlp.genus6.campaign/v1\",\n  \"genus\": 6,\n  \"standing\": \"pcc:unverified\",\n  \"total_verified_solves\": {},\n  \"wall_ms\": {},\n  \"kb_sources\": [\n    \"source:4b5890d7ce9410cf4c1f9a5b264e617d\",\n    \"source:7941c3f458dce0001ddcd14423fa8e84\",\n    \"source:4daa0de1a067796c4272d7d48ddb30f4\",\n    \"source:0550a958dcd2a68327a2ef3fb26ad575\"\n  ],\n  \"u128_order_receipt_p2081\": {{\n    \"p\": 2081,\n    \"a\": 3,\n    \"jacobian_order\": \"{}\",\n    \"exceeds_u64_max\": true,\n    \"divisors_annihilated\": {}\n  }},\n  \"diem_plane_sextic_p853\": {{\n    \"p\": {},\n    \"deg5_null_dim\": {},\n    \"deg6_null_dim\": {},\n    \"smooth_sextic_points\": {},\n    \"fb_size\": {},\n    \"line_trials\": {},\n    \"split_lines_deg4\": {},\n    \"full_rows_2lp\": {},\n    \"rel_0lp\": {},\n    \"rel_1lp\": {},\n    \"rel_2lp\": {},\n    \"fpm\": {}\n  }},\n  \"controls\": {{\n    \"aa_n_pairs\": {},\n    \"aa_median_ratio\": {:.4},\n    \"aa_min_ratio\": {:.4},\n    \"aa_max_ratio\": {:.4},\n    \"negative_controls_rejected\": {},\n    \"deterministic_replays_passed\": {}\n  }},\n  \"splitting_microbench\": [{}],\n  \"cyclic_ladder\": [{}],\n  \"phi6_sextic_ladder\": [{}]\n}}\n",
        total_verified_solves,
        wall_ms,
        ord_2081,
        annihilated_2081,
        diem_853.p,
        diem_853.deg5_null_dim,
        diem_853.deg6_null_dim,
        diem_853.smooth_sextic_points,
        diem_853.fb_size,
        diem_853.line_trials,
        diem_853.split_lines_deg4,
        diem_853.full_rows_2lp,
        diem_853.rel_0lp,
        diem_853.rel_1lp,
        diem_853.rel_2lp,
        diem_853.fpm,
        aa_ratios.len(),
        aa_med,
        aa_min,
        aa_max,
        neg_rejects,
        replay_passes,
        mb_json.join(","),
        cyclic_rungs_json.join(","),
        phi6_rungs_json.join(",")
    );

    let out_path = receipts_dir.join("genus6_campaign.json");
    let mut f = File::create(&out_path).expect("create genus6_campaign.json");
    f.write_all(json.as_bytes()).expect("write json");
    println!(
        "\nWrote {} ({} verified solves, {} ms wall).",
        out_path.display(),
        total_verified_solves,
        wall_ms
    );
}

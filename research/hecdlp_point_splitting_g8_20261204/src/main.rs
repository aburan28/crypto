//! Pure-Rust Genus-8 HECDLP point-splitting and index-calculus benchmark runner.
//! Executes Track A (general monic `y^2 = f_{17}(x)`), Track B (cyclic `y^2 = x^{17} + a`,
//! 53-bit to 97-bit Jacobians), Track C (point-splitting & target-splitting microbenchmarks),
//! and Track D (A/A, negative, cross-engine L-poly, and bitwise deterministic replay controls),
//! writing `receipts/genus8_campaign.json`.

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use hecdlp_point_splitting_g8_20261204::bigint::{factor_u256, U256};
use hecdlp_point_splitting_g8_20261204::curve::{Curve8, Div8};
use hecdlp_point_splitting_g8_20261204::order::{
    certify_jacobian_order, jacobi_sum_l_poly_x17, kedlaya_l_polynomial, CertifiedOrder,
};
use hecdlp_point_splitting_g8_20261204::sample_subgroup_challenge;
use hecdlp_point_splitting_g8_20261204::solvers::{
    solve_jacobian_logarithm, SolveError, SolveOutcome, SolverMethod,
};
use hecdlp_point_splitting_g8_20261204::splitting::{benchmark_splitting_yields, FactorBase1};

fn median_f64(vals: &[f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let n = s.len();
    if n % 2 == 1 {
        s[n / 2]
    } else {
        0.5 * (s[n / 2 - 1] + s[n / 2])
    }
}

fn mean_f64(vals: &[f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.iter().sum::<f64>() / (vals.len() as f64)
}

fn sample_general_with_fb(p: u64, base_seed: u64, min_fb: usize) -> (Curve8, CertifiedOrder) {
    let mut offset = 0u64;
    loop {
        let curve = Curve8::sample_general(p, base_seed.wrapping_add(offset * 7919));
        let fb = FactorBase1::build(&curve);
        curve.reset_ops();
        if fb.places.len() >= min_fb {
            if let Ok(cert) = certify_jacobian_order(&curve, base_seed.wrapping_add(offset)) {
                return (curve, cert);
            }
        }
        offset += 1;
    }
}

fn sample_cyclic_with_r(p: u64, base_a: u64) -> (Curve8, CertifiedOrder) {
    let mut a = base_a % p;
    if a == 0 {
        a = 1;
    }
    loop {
        if let Ok(curve) = Curve8::new_cyclic_x17_plus_a(p, a) {
            if let Ok(cert) = certify_jacobian_order(&curve, p.wrapping_mul(31).wrapping_add(a)) {
                if cert.prime_subgroup_r.rem_u64(17) == 1 && cert.prime_subgroup_r.bits() >= 40 {
                    return (curve, cert);
                }
            }
        }
        a = (a % (p - 1)) + 1;
    }
}

fn format_outcome_json(out: &SolveOutcome) -> String {
    let proj_str = match out.projected_total_fpm {
        Some(v) => format!("{v:.2}"),
        None => "null".to_string(),
    };
    let d_str = match out.d_hat {
        Some(d) => format!("\"{d}\""),
        None => "null".to_string(),
    };
    format!(
        concat!(
            "{{\"method\":\"{}\",\"verified_on_jac\":{},\"censored\":{},",
            "\"d_hat\":{},\"total_fpm\":{},\"projected_total_fpm\":{},",
            "\"setup_fpm\":{},\"rel_fpm\":{},\"la_fpm\":{},\"descent_fpm\":{},\"verify_fpm\":{},",
            "\"fmul\":{},\"fsqr\":{},\"fadd\":{},\"finv\":{},",
            "\"relations\":{},\"walk_steps\":{},",
            "\"la_rows\":{},\"la_cols\":{},\"la_fb_cols\":{},\"la_lp_cols\":{},\"la_nnz\":{},\"la_max_wt\":{},",
            "\"pencils\":{},\"target_pencils\":{},\"target_pair_collisions\":{},\"target_triple_plus\":{},\"target_pole_cancels\":{}}}"
        ),
        out.method.as_str(),
        out.verified_on_jac,
        out.censored,
        d_str,
        out.total_ops.fpm(),
        proj_str,
        out.setup_ops.fpm(),
        out.rel_ops.fpm(),
        out.la_ops.fpm(),
        out.descent_ops.fpm(),
        out.verify_ops.fpm(),
        out.total_ops.fmul,
        out.total_ops.fsqr,
        out.total_ops.fadd,
        out.total_ops.finv,
        out.relations_collected,
        out.walk_steps,
        out.la_stats.num_rows,
        out.la_stats.num_cols,
        out.la_stats.num_fb_cols,
        out.la_stats.num_lp_cols,
        out.la_stats.nnz,
        out.la_stats.max_row_weight,
        out.sieve_stats.pencils_run,
        out.target_sieve_stats.pencils_run,
        out.target_sieve_stats.pair_collisions_t,
        out.target_sieve_stats.triple_plus_collisions_t,
        out.target_sieve_stats.pole_cancellations
    )
}

fn main() {
    let t_start = Instant::now();
    let out_path = env::args()
        .nth(1)
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("receipts/genus8_campaign.json"));
    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create receipts dir");
    }

    let mut total_verified_solves = 0usize;

    // -----------------------------------------------------------------------
    // Track C: Point-splitting oracle microbenchmark across S_8 cycle regimes
    // -----------------------------------------------------------------------
    let mut split_micro_entries = Vec::new();
    for (idx, p) in [23u64, 59, 103].into_iter().enumerate() {
        let curve = if p == 103 {
            Curve8::new_cyclic_x17_plus_a(103, 3).unwrap()
        } else {
            Curve8::sample_general(p, 9000 + p)
        };
        let trials = 12_000usize;
        let st = benchmark_splitting_yields(&curve, trials, 31415 + idx as u64);
        let pellet_fp_rate = if st.pellet_survivors > 0 {
            1.0 - (st.splits_pellet_b1 as f64) / (st.pellet_survivors as f64)
        } else {
            0.0
        };
        let fpm_per_cand_pellet = (st.ops_pellet_b1.fpm() as f64) / (trials as f64);
        let fpm_per_cand_q1 = (st.ops_quad_1lp.fpm() as f64) / (trials as f64);
        let fpm_per_cand_q2 = (st.ops_quad_2lp.fpm() as f64) / (trials as f64);
        let fpm_per_cand_b2 = (st.ops_full_b2.fpm() as f64) / (trials as f64);
        let fpm_per_split_q1 = if st.splits_quad_1lp > 0 {
            (st.ops_quad_1lp.fpm() as f64) / (st.splits_quad_1lp as f64)
        } else {
            0.0
        };
        let fpm_per_split_q2 = if st.splits_quad_2lp > 0 {
            (st.ops_quad_2lp.fpm() as f64) / (st.splits_quad_2lp as f64)
        } else {
            0.0
        };
        let fpm_per_split_b2 = if st.splits_full_b2 > 0 {
            (st.ops_full_b2.fpm() as f64) / (st.splits_full_b2 as f64)
        } else {
            0.0
        };
        split_micro_entries.push(format!(
            concat!(
                "{{\"p\":{},\"trials\":{},\"pellet_survivors\":{},\"pellet_fp_rate\":{:.6},",
                "\"splits_b1\":{},\"splits_pellet_b1\":{},\"splits_quad_1lp\":{},\"splits_quad_2lp\":{},\"splits_full_b2\":{},",
                "\"rate_b1\":{:.6},\"rate_quad_1lp\":{:.6},\"rate_quad_2lp\":{:.6},\"rate_full_b2\":{:.6},",
                "\"fpm_per_cand_pellet_b1\":{:.2},\"fpm_per_cand_quad_1lp\":{:.2},\"fpm_per_cand_quad_2lp\":{:.2},\"fpm_per_cand_full_b2\":{:.2},",
                "\"fpm_per_split_quad_1lp\":{:.2},\"fpm_per_split_quad_2lp\":{:.2},\"fpm_per_split_full_b2\":{:.2}}}"
            ),
            p,
            trials,
            st.pellet_survivors,
            pellet_fp_rate,
            st.splits_b1,
            st.splits_pellet_b1,
            st.splits_quad_1lp,
            st.splits_quad_2lp,
            st.splits_full_b2,
            (st.splits_b1 as f64) / (trials as f64),
            (st.splits_quad_1lp as f64) / (trials as f64),
            (st.splits_quad_2lp as f64) / (trials as f64),
            (st.splits_full_b2 as f64) / (trials as f64),
            fpm_per_cand_pellet,
            fpm_per_cand_q1,
            fpm_per_cand_q2,
            fpm_per_cand_b2,
            fpm_per_split_q1,
            fpm_per_split_q2,
            fpm_per_split_b2
        ));
    }

    // -----------------------------------------------------------------------
    // Track A: General Monic Genus-8 Curves y^2 = f_{17}(x), p in {17, 23, 31, 43, 59}
    // -----------------------------------------------------------------------
    let general_primes = [17u64, 23, 31, 43, 59];
    let seeds_per_rung = 5usize;
    let mut general_rungs_json = Vec::new();

    for &p in &general_primes {
        eprintln!(
            "[g8] Track A general p={p} at {} ms",
            t_start.elapsed().as_millis()
        );
        let min_fb = if p == 17 { 10 } else { 11 };
        let (curve, cert) = sample_general_with_fb(p, 2_026_000 + p, min_fb);
        let fb = FactorBase1::build(&curve);
        curve.reset_ops();

        let methods = [
            SolverMethod::BaselineRho,
            SolverMethod::BaselineIcB1,
            SolverMethod::BaselineIcB2Dense,
            SolverMethod::LeadG8L1Quad2Lp,
            SolverMethod::LeadG8L2PencilSieve,
            SolverMethod::LeadG8L3CollisionTarget,
        ];

        let mut method_runs: Vec<(SolverMethod, Vec<SolveOutcome>)> =
            methods.iter().map(|&m| (m, Vec::new())).collect();

        for s_idx in 0..seeds_per_rung {
            let chal_seed = 70_000 + p * 100 + s_idx as u64;
            let solver_seed = 80_000 + p * 100 + s_idx as u64;
            let (d1, d2, hidden_d) = sample_subgroup_challenge(&curve, &cert, chal_seed);

            for (m, list) in &mut method_runs {
                let out = solve_jacobian_logarithm(
                    &curve,
                    d1,
                    d2,
                    cert.prime_subgroup_r,
                    *m,
                    solver_seed,
                )
                .expect("general arm must return Ok (solved or honestly censored)");
                if !out.censored {
                    assert!(out.verified_on_jac);
                    assert_eq!(out.d_hat, Some(hidden_d));
                    total_verified_solves += 1;
                }
                list.push(out);
            }
        }

        let mut arm_summaries = Vec::new();
        for (m, runs) in &method_runs {
            let solved = runs
                .iter()
                .filter(|r| !r.censored && r.verified_on_jac)
                .count();
            let eff_fpms: Vec<f64> = runs
                .iter()
                .map(|r| {
                    if !r.censored {
                        r.total_ops.fpm() as f64
                    } else {
                        r.projected_total_fpm.unwrap_or(r.total_ops.fpm() as f64)
                    }
                })
                .collect();
            let rel_fpms: Vec<f64> = runs.iter().map(|r| r.rel_ops.fpm() as f64).collect();
            let la_fpms: Vec<f64> = runs.iter().map(|r| r.la_ops.fpm() as f64).collect();
            let desc_fpms: Vec<f64> = runs.iter().map(|r| r.descent_ops.fpm() as f64).collect();
            let runs_json: Vec<String> = runs.iter().map(format_outcome_json).collect();
            arm_summaries.push(format!(
                concat!(
                    "{{\"method\":\"{}\",\"solved_live\":{},\"seeds\":{},",
                    "\"median_effective_fpm\":{:.2},\"mean_effective_fpm\":{:.2},",
                    "\"median_rel_fpm\":{:.2},\"median_la_fpm\":{:.2},\"median_descent_fpm\":{:.2},",
                    "\"runs\":[{}]}}"
                ),
                m.as_str(),
                solved,
                runs.len(),
                median_f64(&eff_fpms),
                mean_f64(&eff_fpms),
                median_f64(&rel_fpms),
                median_f64(&la_fpms),
                median_f64(&desc_fpms),
                runs_json.join(",")
            ));
        }

        general_rungs_json.push(format!(
            concat!(
                "{{\"p\":{},\"fb_deg1_size\":{},\"order\":\"{}\",\"order_bits\":{},",
                "\"r\":\"{}\",\"r_bits\":{},\"cofactor_h\":\"{}\",\"arms\":[{}]}}"
            ),
            p,
            fb.places.len(),
            cert.order,
            cert.order.bits(),
            cert.prime_subgroup_r,
            cert.prime_subgroup_r.bits(),
            cert.cofactor_h,
            arm_summaries.join(",")
        ));
    }

    // -----------------------------------------------------------------------
    // Track B: Cyclic Genus-8 Curves y^2 = x^{17} + a (p = 1 mod 34)
    //          53.5 bits (p=103) up to 96.9 bits (p=4421)!
    // -----------------------------------------------------------------------
    let cyclic_specs: [(u64, u64, usize, bool); 6] = [
        (103, 3, 5, true),  // 53.5-bit Jacobian; also benchmark unfolded G8-L3 head-to-head
        (137, 2, 5, false), // 56.8-bit Jacobian
        (239, 2, 5, false), // 63.2-bit Jacobian
        (307, 2, 5, false), // 66.1-bit Jacobian
        (1021, 2, 5, false), // 80.0-bit Jacobian
        (4421, 2, 2, false), // 96.9-bit Jacobian (U256 subgroup!)
    ];
    let mut cyclic_rungs_json = Vec::new();

    for &(p, base_a, n_seeds, include_unfolded) in &cyclic_specs {
        eprintln!(
            "[g8] Track B cyclic p={p} at {} ms",
            t_start.elapsed().as_millis()
        );
        let (curve, cert) = sample_cyclic_with_r(p, base_a);
        let fb = FactorBase1::build(&curve);
        curve.reset_ops();

        let mut methods = vec![
            SolverMethod::BaselineRho,
            SolverMethod::LeadG8L4Zeta17Folded,
        ];
        if include_unfolded {
            methods.push(SolverMethod::LeadG8L3CollisionTarget);
        }
        let mut method_runs: Vec<(SolverMethod, Vec<SolveOutcome>)> =
            methods.iter().map(|&m| (m, Vec::new())).collect();

        for s_idx in 0..n_seeds {
            let chal_seed = 90_000 + p * 100 + s_idx as u64;
            let solver_seed = 95_000 + p * 100 + s_idx as u64;
            let (d1, d2, hidden_d) = sample_subgroup_challenge(&curve, &cert, chal_seed);
            for (m, list) in &mut method_runs {
                if *m == SolverMethod::LeadG8L3CollisionTarget && s_idx > 0 {
                    continue;
                }
                let out = solve_jacobian_logarithm(
                    &curve,
                    d1,
                    d2,
                    cert.prime_subgroup_r,
                    *m,
                    solver_seed,
                )
                .expect("cyclic arm must return Ok");
                if !out.censored {
                    assert!(out.verified_on_jac);
                    assert_eq!(out.d_hat, Some(hidden_d));
                    total_verified_solves += 1;
                }
                list.push(out);
            }
        }

        let mut arm_summaries = Vec::new();
        for (m, runs) in &method_runs {
            let solved = runs
                .iter()
                .filter(|r| !r.censored && r.verified_on_jac)
                .count();
            let eff_fpms: Vec<f64> = runs
                .iter()
                .map(|r| {
                    if !r.censored {
                        r.total_ops.fpm() as f64
                    } else {
                        r.projected_total_fpm.unwrap_or(r.total_ops.fpm() as f64)
                    }
                })
                .collect();
            let rel_fpms: Vec<f64> = runs.iter().map(|r| r.rel_ops.fpm() as f64).collect();
            let la_fpms: Vec<f64> = runs.iter().map(|r| r.la_ops.fpm() as f64).collect();
            let desc_fpms: Vec<f64> = runs.iter().map(|r| r.descent_ops.fpm() as f64).collect();
            let runs_json: Vec<String> = runs.iter().map(format_outcome_json).collect();
            arm_summaries.push(format!(
                concat!(
                    "{{\"method\":\"{}\",\"solved_live\":{},\"seeds\":{},",
                    "\"median_effective_fpm\":{:.2},\"mean_effective_fpm\":{:.2},",
                    "\"median_rel_fpm\":{:.2},\"median_la_fpm\":{:.2},\"median_descent_fpm\":{:.2},",
                    "\"runs\":[{}]}}"
                ),
                m.as_str(),
                solved,
                runs.len(),
                median_f64(&eff_fpms),
                mean_f64(&eff_fpms),
                median_f64(&rel_fpms),
                median_f64(&la_fpms),
                median_f64(&desc_fpms),
                runs_json.join(",")
            ));
        }

        cyclic_rungs_json.push(format!(
            concat!(
                "{{\"p\":{},\"a\":{},\"fb_deg1_size\":{},\"folded_fb_orbits\":{},",
                "\"order\":\"{}\",\"order_bits\":{},\"r\":\"{}\",\"r_bits\":{},\"cofactor_h\":\"{}\",\"arms\":[{}]}}"
            ),
            p,
            curve.cyclic_a.unwrap(),
            fb.places.len(),
            fb.places.len() / 17,
            cert.order,
            cert.order.bits(),
            cert.prime_subgroup_r,
            cert.prime_subgroup_r.bits(),
            cert.cofactor_h,
            arm_summaries.join(",")
        ));
    }

    // -----------------------------------------------------------------------
    // Track D: Controls (A/A paired seeds, Negative controls, Kedlaya=Jacobi,
    //          Live Small-Subgroup Rho, Bitwise Deterministic Replay)
    // -----------------------------------------------------------------------
    // D1: Live uncensored Baseline-Rho on a small prime subgroup of p=17
    let (c17, cert17) = sample_general_with_fb(17, 17_4242, 9);
    let fac17 = factor_u256(cert17.order);
    let small_r = fac17
        .iter()
        .find(|&&(q, mult)| mult == 1 && q >= U256::from_u64(257) && q < U256::from_u64(1 << 22))
        .map(|&(q, _)| q)
        .unwrap_or(cert17.prime_subgroup_r);
    let small_cert = CertifiedOrder {
        p: 17,
        order: cert17.order,
        prime_subgroup_r: small_r,
        cofactor_h: cert17.order.div_rem(small_r).0,
        l_poly: None,
        curve_counts_n1_to_n8: None,
    };
    let (sd1, sd2, shidden) = sample_subgroup_challenge(&c17, &small_cert, 17_999);
    let rho_live =
        solve_jacobian_logarithm(&c17, sd1, sd2, small_r, SolverMethod::BaselineRho, 321).unwrap();
    assert!(!rho_live.censored && rho_live.verified_on_jac && rho_live.d_hat == Some(shidden));
    total_verified_solves += 1;

    // D2: A/A Control on p=103 (`LeadG8L4Zeta17Folded`, 5 paired seeds A vs A')
    let (c103, cert103) = sample_cyclic_with_r(103, 3);
    let mut aa_a = Vec::new();
    let mut aa_b = Vec::new();
    for i in 0..5u64 {
        let (d1, d2, hd) = sample_subgroup_challenge(&c103, &cert103, 44_000 + i);
        let ra = solve_jacobian_logarithm(
            &c103,
            d1,
            d2,
            cert103.prime_subgroup_r,
            SolverMethod::LeadG8L4Zeta17Folded,
            10_000 + i,
        )
        .unwrap();
        let rb = solve_jacobian_logarithm(
            &c103,
            d1,
            d2,
            cert103.prime_subgroup_r,
            SolverMethod::LeadG8L4Zeta17Folded,
            20_000 + i,
        )
        .unwrap();
        assert_eq!(ra.d_hat, Some(hd));
        assert_eq!(rb.d_hat, Some(hd));
        aa_a.push(ra.total_ops.fpm() as f64);
        aa_b.push(rb.total_ops.fpm() as f64);
        total_verified_solves += 2;
    }
    let aa_ratio = median_f64(&aa_a) / median_f64(&aa_b);

    // D3: Negative controls (15 rejections: off-curve, identity, non-subgroup)
    let mut neg_rejected = 0usize;
    let mut neg_total = 0usize;
    for i in 0..5u64 {
        let (d1, mut d2_mut, _) = sample_subgroup_challenge(&c103, &cert103, 55_000 + i);
        d2_mut.v[0] = (d2_mut.v[0] + 1) % 103;
        neg_total += 1;
        if matches!(
            solve_jacobian_logarithm(
                &c103,
                d1,
                d2_mut,
                cert103.prime_subgroup_r,
                SolverMethod::LeadG8L4Zeta17Folded,
                i
            ),
            Err(SolveError::InvalidInput(_))
        ) {
            neg_rejected += 1;
        }
        neg_total += 1;
        if matches!(
            solve_jacobian_logarithm(
                &c103,
                Div8::IDENTITY,
                d1,
                cert103.prime_subgroup_r,
                SolverMethod::BaselineRho,
                i
            ),
            Err(SolveError::InvalidInput(_))
        ) {
            neg_rejected += 1;
        }
        neg_total += 1;
        let mut rng_neg = hecdlp_point_splitting_g8_20261204::bigint::Prng::new(66_000 + i);
        let bad_sub = if cert103.cofactor_h > U256::ONE {
            loop {
                let raw = c103.random_divisor_uncounted(&mut rng_neg);
                if !c103.mul_u256(raw, cert103.prime_subgroup_r).is_identity() {
                    break raw;
                }
            }
        } else {
            let mut m = d1;
            m.u[0] = (m.u[0] + 1) % 103;
            m
        };
        if matches!(
            solve_jacobian_logarithm(
                &c103,
                d1,
                bad_sub,
                cert103.prime_subgroup_r,
                SolverMethod::LeadG8L4Zeta17Folded,
                i
            ),
            Err(SolveError::InvalidInput(_))
        ) {
            neg_rejected += 1;
        }
    }
    assert_eq!(neg_rejected, neg_total);

    // D4: Cross-engine L(T) exact match (Kedlaya vs Jacobi-sum at p=103)
    let l_ked = kedlaya_l_polynomial(&c103);
    let l_jac = jacobi_sum_l_poly_x17(103, c103.cyclic_a.unwrap());
    let kedlaya_matches_jacobi = l_ked == l_jac;
    assert!(kedlaya_matches_jacobi);

    // D5: Bitwise deterministic replay across 4 leads
    let mut replay_checked = 0usize;
    let mut replay_exact = 0usize;
    let (c31, cert31) = sample_general_with_fb(31, 31_777, 12);
    let (rd1, rd2, _) = sample_subgroup_challenge(&c31, &cert31, 31_888);
    for method in [
        SolverMethod::LeadG8L1Quad2Lp,
        SolverMethod::LeadG8L2PencilSieve,
        SolverMethod::LeadG8L3CollisionTarget,
    ] {
        let r1 =
            solve_jacobian_logarithm(&c31, rd1, rd2, cert31.prime_subgroup_r, method, 808).unwrap();
        let r2 =
            solve_jacobian_logarithm(&c31, rd1, rd2, cert31.prime_subgroup_r, method, 808).unwrap();
        replay_checked += 1;
        if r1.d_hat == r2.d_hat
            && r1.total_ops == r2.total_ops
            && r1.rel_ops == r2.rel_ops
            && r1.la_ops == r2.la_ops
            && r1.descent_ops == r2.descent_ops
        {
            replay_exact += 1;
        }
    }
    {
        let (cd1, cd2, _) = sample_subgroup_challenge(&c103, &cert103, 103_888);
        let r1 = solve_jacobian_logarithm(
            &c103,
            cd1,
            cd2,
            cert103.prime_subgroup_r,
            SolverMethod::LeadG8L4Zeta17Folded,
            909,
        )
        .unwrap();
        let r2 = solve_jacobian_logarithm(
            &c103,
            cd1,
            cd2,
            cert103.prime_subgroup_r,
            SolverMethod::LeadG8L4Zeta17Folded,
            909,
        )
        .unwrap();
        replay_checked += 1;
        if r1.d_hat == r2.d_hat && r1.total_ops == r2.total_ops {
            replay_exact += 1;
        }
    }
    assert_eq!(replay_exact, replay_checked);

    let elapsed_ms = t_start.elapsed().as_millis();

    let json = format!(
        concat!(
            "{{\n",
            "  \"genus\": 8,\n",
            "  \"fpm_formula\": \"fmul + fsqr + 10*finv\",\n",
            "  \"elapsed_ms\": {},\n",
            "  \"total_verified_coordinate_only_solves\": {},\n",
            "  \"kb_receipts\": [\n",
            "    \"source:4b5890d7ce9410cf4c1f9a5b264e617d\",\n",
            "    \"source:7941c3f458dce0001ddcd14423fa8e84\",\n",
            "    \"source:4daa0de1a067796c4272d7d48ddb30f4\",\n",
            "    \"source:0550a958dcd2a68327a2ef3fb26ad575\"\n",
            "  ],\n",
            "  \"splitting_microbenchmark\": [\n    {}\n  ],\n",
            "  \"general_monic_ladder\": [\n    {}\n  ],\n",
            "  \"cyclic_x17_ladder\": [\n    {}\n  ],\n",
            "  \"controls\": {{\n",
            "    \"live_small_subgroup_rho\": {{\"p\": 17, \"r\": \"{}\", \"verified\": {}, \"total_fpm\": {}, \"walk_steps\": {}}},\n",
            "    \"aa_control_p103_zeta17\": {{\"seeds\": 5, \"median_arm_a_fpm\": {:.2}, \"median_arm_b_fpm\": {:.2}, \"ratio\": {:.4}}},\n",
            "    \"negative_controls\": {{\"rejected\": {}, \"total\": {}}},\n",
            "    \"kedlaya_vs_jacobi_l_poly_p103_exact\": {},\n",
            "    \"deterministic_replay\": {{\"exact\": {}, \"checked\": {}}}\n",
            "  }}\n",
            "}}\n"
        ),
        elapsed_ms,
        total_verified_solves,
        split_micro_entries.join(",\n    "),
        general_rungs_json.join(",\n    "),
        cyclic_rungs_json.join(",\n    "),
        small_r,
        rho_live.verified_on_jac,
        rho_live.total_ops.fpm(),
        rho_live.walk_steps,
        median_f64(&aa_a),
        median_f64(&aa_b),
        aa_ratio,
        neg_rejected,
        neg_total,
        kedlaya_matches_jacobi,
        replay_exact,
        replay_checked
    );

    fs::write(&out_path, json).expect("write campaign JSON");
    println!(
        "Genus-8 campaign complete in {} ms: {} verified coordinate-only solves -> {}",
        elapsed_ms,
        total_verified_solves,
        out_path.display()
    );
}

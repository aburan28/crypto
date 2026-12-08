//! Pure-Rust Genus-9 (`g = 9`) Point-Splitting & HECDLP Campaign Runner.
//! Emits `receipts/genus9_campaign.json` with zero external dependencies.

use std::fs;
use std::path::Path;
use std::time::Instant;

use hecdlp_point_splitting_g9_20261204::field::OpCounter;
use hecdlp_point_splitting_g9_20261204::jacobian::{Div9, HypCurve9};
use hecdlp_point_splitting_g9_20261204::order::{jacobi_sum_order_g9, kedlaya_order_g9};
use hecdlp_point_splitting_g9_20261204::phi9::verify_phi9_octic_and_isogeny;
use hecdlp_point_splitting_g9_20261204::poly::Poly;
use hecdlp_point_splitting_g9_20261204::solver::{
    solve, SolveError, SolveReceipt, SolverArm, SolverConfig,
};
use hecdlp_point_splitting_g9_20261204::splitting::{
    run_degree9_splitting_census, S9_B1_COUNT, S9_B2_TELEPHONE_I9, S9_B3_CUM, S9_ORDER,
    S9_QUAD_1LP_CUM, S9_QUAD_2LP_CUM,
};
use hecdlp_point_splitting_g9_20261204::u256::{is_prime_u256, ModR, Rng64, U256};
use hecdlp_point_splitting_g9_20261204::wiedemann::{
    compare_tree_vs_implicit_2core, SparseRelation,
};

fn sample_instance(curve: &HypCurve9, jac_order: U256, r: U256, seed: u64) -> (Div9, Div9, U256) {
    let (cofactor, rem) = jac_order.div_rem(&r);
    assert!(rem.is_zero());
    let mut rng = Rng64::new(seed ^ 0x5EED_0009_2026);
    let mut ops = OpCounter::default();
    let d1 = loop {
        let raw = curve.random_divisor(&mut rng, &mut ops);
        let cand = curve.scalar_mul(&cofactor, &raw, &mut ops);
        if !curve.is_zero(&cand) {
            break cand;
        }
    };
    let witness = rng.next_nonzero_mod_r(&r);
    let d2 = curve.scalar_mul(&witness, &d1, &mut ops);
    (d1, d2, witness)
}

fn median_u64(vals: &mut [u64]) -> u64 {
    if vals.is_empty() {
        return 0;
    }
    vals.sort_unstable();
    vals[vals.len() / 2]
}

fn mean_f64(vals: &[u64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.iter().map(|&v| v as f64).sum::<f64>() / (vals.len() as f64)
}

struct ArmSummary {
    arm: &'static str,
    solved: usize,
    total: usize,
    median_fpm: u64,
    mean_fpm: f64,
    median_trials: u64,
    median_rels: u64,
    median_jops: u64,
    median_la_fpm: u64,
    median_active_cols: u64,
    median_active_nnz: u64,
    orbit_factor: usize,
}

fn summarize_arm(
    arm: SolverArm,
    results: &[Result<SolveReceipt, SolveError>],
    witnesses: &[U256],
) -> ArmSummary {
    let mut solved = 0usize;
    let mut fpms = Vec::new();
    let mut trials = Vec::new();
    let mut rels = Vec::new();
    let mut jops = Vec::new();
    let mut la_fpms = Vec::new();
    let mut cols = Vec::new();
    let mut nnzs = Vec::new();
    let mut orbit = 1usize;

    for (res, w) in results.iter().zip(witnesses.iter()) {
        match res {
            Ok(rec) => {
                assert!(rec.verified);
                assert_eq!(&rec.d_hat, w, "Recovered d_hat must match exact witness");
                solved += 1;
                fpms.push(rec.ops_total.fpm());
                trials.push(rec.trials);
                rels.push(rec.relations_collected as u64);
                jops.push(rec.ops_total.jacobian_ops);
                la_fpms.push(rec.ops_la.fpm());
                cols.push(rec.active_cols as u64);
                nnzs.push(rec.active_nnz as u64);
                orbit = rec.orbit_compression_factor;
            }
            Err(SolveError::BudgetExhausted {
                trials: t,
                relations_collected: rc,
                ops,
            }) => {
                fpms.push(ops.fpm());
                trials.push(*t);
                rels.push(*rc as u64);
                jops.push(ops.jacobian_ops);
                la_fpms.push(0);
                cols.push(0);
                nnzs.push(0);
            }
            Err(other) => panic!("Unexpected solver error on valid instance: {:?}", other),
        }
    }

    let mean_fpm = mean_f64(&fpms);
    ArmSummary {
        arm: arm.label(),
        solved,
        total: results.len(),
        median_fpm: median_u64(&mut fpms),
        mean_fpm,
        median_trials: median_u64(&mut trials),
        median_rels: median_u64(&mut rels),
        median_jops: median_u64(&mut jops),
        median_la_fpm: median_u64(&mut la_fpms),
        median_active_cols: median_u64(&mut cols),
        median_active_nnz: median_u64(&mut nnzs),
        orbit_factor: orbit,
    }
}

fn arm_summary_json(s: &ArmSummary) -> String {
    format!(
        "{{\"arm\":\"{}\",\"solved\":{},\"total\":{},\"median_fpm\":{},\"mean_fpm\":{:.1},\"median_trials\":{},\"median_relations\":{},\"median_jacobian_ops\":{},\"median_la_fpm\":{},\"median_active_cols\":{},\"median_active_nnz\":{},\"orbit_compression\":{}}}",
        s.arm,
        s.solved,
        s.total,
        s.median_fpm,
        s.mean_fpm,
        s.median_trials,
        s.median_rels,
        s.median_jops,
        s.median_la_fpm,
        s.median_active_cols,
        s.median_active_nnz,
        s.orbit_factor
    )
}

fn main() {
    let wall_start = Instant::now();
    let seeds_per_rung = 5usize;

    // -------------------------------------------------------------------------
    // PART A: Degree-9 S_9 Splitting Hierarchy Census (p = 191, 5,000 trials)
    // -------------------------------------------------------------------------
    let census = run_degree9_splitting_census(191, 5_000, 2026_1205);
    println!(
        "[Part A] S_9 Census (p=191, N={}): B1={}, Quad1LP={}, Quad2LP={}, B2={}, B3={}, PelletSurv={} ({:.1}%)",
        census.trials,
        census.b1_hits,
        census.quad_1lp_hits,
        census.quad_2lp_hits,
        census.b2_hits,
        census.b3_hits,
        census.pellet_survivors,
        100.0 * (census.pellet_survivors as f64) / (census.trials as f64),
    );

    // -------------------------------------------------------------------------
    // PART B: General Monic y^2 = f_{19}(x) Ladder (5 primes: p in {19, 23, 29, 37, 47}, 5 seeds)
    // -------------------------------------------------------------------------
    let general_primes: [u64; 5] = [19, 23, 29, 37, 47];
    let mut general_rungs_json = Vec::new();
    let mut total_verified_solves = 0usize;

    for &p in &general_primes {
        // Deterministically pick first smooth general curve at `p` with a strong prime subgroup `r >= 2^28`
        // (and healthy degree-1 FB size) so all rungs sit firmly in the super-rho regime!
        let (curve, cert) = {
            let mut best = None;
            for c_try in 42u64..80 {
                let c = HypCurve9::deterministic_general(p, c_try);
                let ord = kedlaya_order_g9(&c);
                if ord.largest_prime.bits() >= 28 {
                    best = Some((c, ord));
                    break;
                }
            }
            best.unwrap_or_else(|| {
                let c = HypCurve9::deterministic_general(p, 42);
                let ord = kedlaya_order_g9(&c);
                (c, ord)
            })
        };
        let r = cert.largest_prime;
        let mut witnesses = Vec::with_capacity(seeds_per_rung);
        let mut instances = Vec::with_capacity(seeds_per_rung);
        for s_idx in 0..seeds_per_rung {
            let inst_seed = 10_000 + p * 100 + (s_idx as u64);
            let (d1, d2, w) = sample_instance(&curve, cert.jacobian_order, r, inst_seed);
            instances.push((d1, d2, inst_seed));
            witnesses.push(w);
        }

        let b1_budget = 2_000u64;
        let q2_budget = 60_000u64;
        let b2_budget = match p {
            19 => 100_000,
            23 => 130_000,
            29 => 180_000,
            37 => 260_000,
            _ => 380_000,
        };
        let rho_budget = 1_500u64;

        let mut res_b1 = Vec::new();
        let mut res_q2 = Vec::new();
        let mut res_b2 = Vec::new();
        let mut res_sieve = Vec::new();
        let mut res_rho = Vec::new();

        for (d1, d2, s_seed) in &instances {
            res_b1.push(solve(
                &curve,
                d1,
                d2,
                r,
                &SolverConfig::default_for(SolverArm::BaselineIcB1, b1_budget),
                s_seed ^ 0x1111,
            ));
            if p <= 23 {
                res_q2.push(solve(
                    &curve,
                    d1,
                    d2,
                    r,
                    &SolverConfig::default_for(SolverArm::LeadL1Quad2Lp, q2_budget),
                    s_seed ^ 0x2222,
                ));
            }
            res_b2.push(solve(
                &curve,
                d1,
                d2,
                r,
                &SolverConfig::default_for(SolverArm::LeadL1EngeGaudryB2, b2_budget),
                s_seed ^ 0x3333,
            ));
            res_sieve.push(solve(
                &curve,
                d1,
                d2,
                r,
                &SolverConfig::default_for(SolverArm::LeadL2PencilSieve, b2_budget),
                s_seed ^ 0x4444,
            ));
            res_rho.push(solve(
                &curve,
                d1,
                d2,
                r,
                &SolverConfig::default_for(SolverArm::BaselineRho, rho_budget),
                s_seed ^ 0x5555,
            ));
        }

        let sum_b1 = summarize_arm(SolverArm::BaselineIcB1, &res_b1, &witnesses);
        let sum_b2 = summarize_arm(SolverArm::LeadL1EngeGaudryB2, &res_b2, &witnesses);
        let sum_sieve = summarize_arm(SolverArm::LeadL2PencilSieve, &res_sieve, &witnesses);
        let sum_rho = summarize_arm(SolverArm::BaselineRho, &res_rho, &witnesses);

        total_verified_solves += sum_b1.solved + sum_b2.solved + sum_sieve.solved + sum_rho.solved;

        let mut arms_arr = vec![
            arm_summary_json(&sum_b1),
            arm_summary_json(&sum_b2),
            arm_summary_json(&sum_sieve),
            arm_summary_json(&sum_rho),
        ];
        if !res_q2.is_empty() {
            let sum_q2 = summarize_arm(SolverArm::LeadL1Quad2Lp, &res_q2, &witnesses);
            total_verified_solves += sum_q2.solved;
            arms_arr.insert(1, arm_summary_json(&sum_q2));
        }

        // Calibrated rho expectation: sqrt(pi * r / 4) * (fpm_per_rho_step).
        let fpm_per_rho_step = (sum_rho.median_fpm as f64) / (sum_rho.median_trials.max(1) as f64);
        let r_f64 = r.as_u128_checked().unwrap_or(u128::MAX) as f64;
        let projected_rho_fpm = (std::f64::consts::PI * r_f64 / 4.0).sqrt() * fpm_per_rho_step;

        println!(
            "[Part B] p={:2} | #J={} bits, r={} bits | B1={}/5 | B2={}/5 ({} FPM) | PencilSieve={}/5 ({} FPM) | Rho={}/5 (proj {:.2e} FPM)",
            p,
            cert.jacobian_order.bits(),
            r.bits(),
            sum_b1.solved,
            sum_b2.solved,
            sum_b2.median_fpm,
            sum_sieve.solved,
            sum_sieve.median_fpm,
            sum_rho.solved,
            projected_rho_fpm,
        );

        general_rungs_json.push(format!(
            "{{\"p\":{},\"jacobian_order\":\"{}\",\"jacobian_bits\":{},\"r\":\"{}\",\"r_bits\":{},\"projected_rho_fpm\":{:.1},\"arms\":[{}]}}",
            p,
            cert.jacobian_order.to_dec_string(),
            cert.jacobian_order.bits(),
            r.to_dec_string(),
            r.bits(),
            projected_rho_fpm,
            arms_arr.join(",")
        ));
    }

    // -------------------------------------------------------------------------
    // PART C: High-Bit Zeta_19 Automorphism-Folded Ladder (y^2 = x^{19} + a, p in {191, 229}, 5 seeds)
    // Plus certified Jacobi-sum order audit at p in {419, 457} (78-80 bits).
    // -------------------------------------------------------------------------
    let jacobi_solve_primes: [(u64, u64); 2] = [(191, 1), (229, 1)];
    let mut jacobi_rungs_json = Vec::new();
    for &(p, a) in &jacobi_solve_primes {
        let curve = HypCurve9::new_jacobi_x19(p, a);
        let cert = jacobi_sum_order_g9(p, a);
        let r = cert.largest_prime;
        let mut witnesses = Vec::with_capacity(seeds_per_rung);
        let mut instances = Vec::with_capacity(seeds_per_rung);
        for s_idx in 0..seeds_per_rung {
            let inst_seed = 20_000 + p * 100 + (s_idx as u64);
            let (d1, d2, w) = sample_instance(&curve, cert.jacobian_order, r, inst_seed);
            instances.push((d1, d2, inst_seed));
            witnesses.push(w);
        }

        let mut res_b1 = Vec::new();
        let mut res_l4 = Vec::new();
        let mut res_rho = Vec::new();
        let l4_budget = if p == 191 { 150_000u64 } else { 250_000u64 };
        for (d1, d2, s_seed) in &instances {
            res_b1.push(solve(
                &curve,
                d1,
                d2,
                r,
                &SolverConfig::default_for(SolverArm::BaselineIcB1, 2_000),
                s_seed ^ 0x1111,
            ));
            res_l4.push(solve(
                &curve,
                d1,
                d2,
                r,
                &SolverConfig::default_for(SolverArm::LeadL4Zeta19Folded, l4_budget),
                s_seed ^ 0x6666,
            ));
            res_rho.push(solve(
                &curve,
                d1,
                d2,
                r,
                &SolverConfig::default_for(SolverArm::BaselineRho, 1_000),
                s_seed ^ 0x7777,
            ));
        }
        let sum_b1 = summarize_arm(SolverArm::BaselineIcB1, &res_b1, &witnesses);
        let sum_l4 = summarize_arm(SolverArm::LeadL4Zeta19Folded, &res_l4, &witnesses);
        let sum_rho = summarize_arm(SolverArm::BaselineRho, &res_rho, &witnesses);
        total_verified_solves += sum_l4.solved;

        let fpm_per_rho_step = (sum_rho.median_fpm as f64) / (sum_rho.median_trials.max(1) as f64);
        let r_f64 = r.as_u128_checked().unwrap_or(u128::MAX) as f64;
        // Automorphism-folded rho on 38-element orbit (negation x zeta_19): expected steps sqrt(pi * r / (2 * 38)).
        let projected_rho38_fpm = (std::f64::consts::PI * r_f64 / 76.0).sqrt() * fpm_per_rho_step;

        println!(
            "[Part C] x^19+{} p={} | #J={} bits, r={} bits | B1={}/5 | G9-L4-Zeta19={}/5 ({} FPM, {} cols) | Rho38={}/5 (proj {:.2e} FPM)",
            a,
            p,
            cert.jacobian_order.bits(),
            r.bits(),
            sum_b1.solved,
            sum_l4.solved,
            sum_l4.median_fpm,
            sum_l4.median_active_cols,
            sum_rho.solved,
            projected_rho38_fpm,
        );

        jacobi_rungs_json.push(format!(
            "{{\"p\":{},\"a\":{},\"jacobian_order\":\"{}\",\"jacobian_bits\":{},\"r\":\"{}\",\"r_bits\":{},\"projected_rho38_fpm\":{:.1},\"arms\":[{},{},{}]}}",
            p,
            a,
            cert.jacobian_order.to_dec_string(),
            cert.jacobian_order.bits(),
            r.to_dec_string(),
            r.bits(),
            projected_rho38_fpm,
            arm_summary_json(&sum_b1),
            arm_summary_json(&sum_l4),
            arm_summary_json(&sum_rho),
        ));
    }

    let mut high_order_certs_json = Vec::new();
    for &p in &[419u64, 457u64] {
        let cert = jacobi_sum_order_g9(p, 1);
        high_order_certs_json.push(format!(
            "{{\"p\":{},\"a\":1,\"jacobian_order\":\"{}\",\"jacobian_bits\":{},\"largest_prime\":\"{}\",\"largest_prime_bits\":{}}}",
            p,
            cert.jacobian_order.to_dec_string(),
            cert.jacobian_order.bits(),
            cert.largest_prime.to_dec_string(),
            cert.largest_prime.bits(),
        ));
    }

    // -------------------------------------------------------------------------
    // PART D: Matched Small-Subgroup Baseline-Rho Calibration Ladder (p in {19, 23, 29, 191}, 5 seeds)
    // -------------------------------------------------------------------------
    let mut small_rho_json = Vec::new();
    for &p in &[19u64, 23, 29] {
        let mut found = None;
        for s in 1u64..100 {
            let curve = HypCurve9::deterministic_general(p, s);
            let cert = kedlaya_order_g9(&curve);
            if let Some(&(rf, _)) = cert
                .prime_factors
                .iter()
                .find(|&&(pf, _)| pf >= U256::from_u64(300) && pf <= U256::from_u64(30_000))
            {
                found = Some((s, curve, cert.jacobian_order, rf));
                break;
            }
        }
        let (c_seed, curve, j_ord, r) = found.expect("small prime subgroup found");
        let mut witnesses = Vec::new();
        let mut res_rho = Vec::new();
        let mut res_ic = Vec::new();
        for s_idx in 0..seeds_per_rung {
            let inst_seed = 30_000 + p * 100 + (s_idx as u64);
            let (d1, d2, w) = sample_instance(&curve, j_ord, r, inst_seed);
            witnesses.push(w);
            res_rho.push(solve(
                &curve,
                &d1,
                &d2,
                r,
                &SolverConfig::default_for(SolverArm::BaselineRho, 30_000),
                inst_seed ^ 0x8888,
            ));
            res_ic.push(solve(
                &curve,
                &d1,
                &d2,
                r,
                &SolverConfig::default_for(SolverArm::LeadL2PencilSieve, 160_000),
                inst_seed ^ 0x9999,
            ));
        }
        let sum_rho = summarize_arm(SolverArm::BaselineRho, &res_rho, &witnesses);
        let sum_ic = summarize_arm(SolverArm::LeadL2PencilSieve, &res_ic, &witnesses);
        total_verified_solves += sum_rho.solved + sum_ic.solved;
        let fpm_per_step = (sum_rho.median_fpm as f64) / (sum_rho.median_trials.max(1) as f64);
        println!(
            "[Part D] Small-Subgroup Calibration p={} (seed={}, r={}): Rho={}/5 ({} FPM, {:.1} FPM/step) | PencilSieve={}/5 ({} FPM)",
            p, c_seed, r, sum_rho.solved, sum_rho.median_fpm, fpm_per_step, sum_ic.solved, sum_ic.median_fpm
        );
        small_rho_json.push(format!(
            "{{\"p\":{},\"curve_seed\":{},\"r\":\"{}\",\"rho_fpm_per_step\":{:.1},\"rho\":{},\"ic\":{}}}",
            p,
            c_seed,
            r.to_dec_string(),
            fpm_per_step,
            arm_summary_json(&sum_rho),
            arm_summary_json(&sum_ic)
        ));
    }

    // -------------------------------------------------------------------------
    // PART E: Lead G9-L3 Polynomial-Cubic (2^9)-Isogeny Phi_9 & Plane Octic d(9)=8 Verification
    // -------------------------------------------------------------------------
    let phi9_primes: [(u64, u64); 3] = [(199, 7), (257, 11), (521, 13)];
    let mut phi9_json = Vec::new();
    for &(p, seed) in &phi9_primes {
        let rec = verify_phi9_octic_and_isogeny(p, seed).expect("Phi_9 verification must succeed");
        println!(
            "[Part E] Phi_9 p={}: deg_W={}, deg_F20={}, plane_d={}, octic_mons={}, heldout={}/{}, dual_2x={}/{}, add_homo={}/{}, 8pt_line_pb={}/{}, deg6_Quad2LP={}/{} ({:.2}%)",
            rec.p,
            rec.deg_w,
            rec.deg_f20,
            rec.exact_plane_degree,
            rec.octic_monomials,
            rec.heldout_octic_vanish_count,
            rec.heldout_points_d9,
            rec.dual_composition_passed,
            rec.dual_composition_checks,
            rec.homomorphism_add_passed,
            rec.homomorphism_add_checks,
            rec.line_section_pullback_passed,
            rec.line_section_8pt_found.saturating_sub(1),
            rec.line_deg6_quad2lp_hits,
            rec.line_deg6_trials,
            100.0 * rec.line_deg6_quad2lp_rate
        );
        let null_str: Vec<String> = rec
            .nullities_deg_1_to_8
            .iter()
            .map(|&(d, n)| format!("[{},{}]", d, n))
            .collect();
        phi9_json.push(format!(
            "{{\"p\":{},\"deg_w\":{},\"deg_f20\":{},\"deg_f19\":{},\"exact_plane_degree\":{},\"octic_monomials\":{},\"nullities_deg_1_to_8\":[{}],\"heldout_vanish\":{},\"heldout_total\":{},\"heldout_smooth\":{},\"dual_composition_passed\":{},\"dual_composition_checks\":{},\"homomorphism_add_passed\":{},\"homomorphism_add_checks\":{},\"line_section_8pt_found\":{},\"line_section_pullback_passed\":{},\"line_deg6_trials\":{},\"line_deg6_quad2lp_hits\":{},\"line_deg6_quad2lp_rate\":{:.6},\"total_fpm\":{}}}",
            rec.p,
            rec.deg_w,
            rec.deg_f20,
            rec.deg_f19,
            rec.exact_plane_degree,
            rec.octic_monomials,
            null_str.join(","),
            rec.heldout_octic_vanish_count,
            rec.heldout_points_d9,
            rec.heldout_octic_smooth_count,
            rec.dual_composition_passed,
            rec.dual_composition_checks,
            rec.homomorphism_add_passed,
            rec.homomorphism_add_checks,
            rec.line_section_8pt_found,
            rec.line_section_pullback_passed,
            rec.line_deg6_trials,
            rec.line_deg6_quad2lp_hits,
            rec.line_deg6_quad2lp_rate,
            rec.total_fpm,
        ));
    }

    // -------------------------------------------------------------------------
    // PART F: Implicit 2-Core Wiedemann vs 2LP-Tree Fill Audit + Controls (A/A, Negative, Replay)
    // -------------------------------------------------------------------------
    let la_audit = {
        let r_la = U256::from_u128(1_180_591_620_717_411_303_449u128);
        assert!(is_prime_u256(r_la));
        let mod_r = ModR::new(r_la);
        let mut rng = Rng64::new(0xFA11_0009);
        let secret_d = rng.next_nonzero_mod_r(&r_la);
        let num_fb = 12usize;
        let num_lp = 40usize;
        let vals: Vec<U256> = (0..(num_fb + num_lp))
            .map(|_| rng.next_nonzero_mod_r(&r_la))
            .collect();
        let mut rels = Vec::new();
        for i in 0..90usize {
            let mut terms = Vec::new();
            for t in 0..4 {
                let fbc = (i * 7 + t * 3) % num_fb;
                terms.push((fbc, U256::from_u64(1)));
            }
            let l1 = num_fb + (i % num_lp);
            let l2 = num_fb + ((i * 5 + 3) % num_lp);
            terms.push((l1, U256::ONE));
            if l2 != l1 {
                terms.push((l2, mod_r.neg(U256::ONE)));
            }
            let beta = if i < 6 {
                rng.next_nonzero_mod_r(&r_la)
            } else {
                U256::ZERO
            };
            let mut sum = mod_r.mul(beta, secret_d);
            for &(c, w) in &terms {
                sum = mod_r.add(sum, mod_r.mul(w, vals[c]));
            }
            rels.push(SparseRelation {
                alpha: mod_r.neg(sum),
                beta,
                terms,
            });
        }
        compare_tree_vs_implicit_2core(&rels, num_fb, &mod_r, 42_009)
            .expect("2LP-Tree vs Implicit-2Core audit must succeed")
    };

    // Controls on p = 191 (Zeta_19) and p = 23 (General): A/A paired ratio, negative rejections, bitwise replay.
    let c191 = HypCurve9::new_jacobi_x19(191, 1);
    let cert191 = jacobi_sum_order_g9(191, 1);
    let r191 = cert191.largest_prime;
    let mut aa_ratios = Vec::new();
    let mut replay_exact = 0usize;
    let mut negative_rejected = 0usize;
    let mut negative_total = 0usize;

    for s_idx in 0..seeds_per_rung {
        let seed_base = 50_000 + (s_idx as u64);
        let (d1, d2, w) = sample_instance(&c191, cert191.jacobian_order, r191, seed_base);
        let cfg = SolverConfig::default_for(SolverArm::LeadL4Zeta19Folded, 150_000);
        let a1 = solve(&c191, &d1, &d2, r191, &cfg, seed_base ^ 0xAAAA).expect("A/A arm 1");
        let a2 = solve(&c191, &d1, &d2, r191, &cfg, seed_base ^ 0xBBBB).expect("A/A arm 2");
        let rep = solve(&c191, &d1, &d2, r191, &cfg, seed_base ^ 0xAAAA).expect("replay");
        assert_eq!(a1.d_hat, w);
        assert_eq!(a2.d_hat, w);
        if rep.d_hat == a1.d_hat && rep.ops_total == a1.ops_total && rep.trials == a1.trials {
            replay_exact += 1;
        }
        aa_ratios.push((a1.ops_total.fpm() as f64) / (a2.ops_total.fpm().max(1) as f64));
        total_verified_solves += 3;

        // Negative control 1: mutated polynomial.
        let mut mut_d2 = d2.clone();
        mut_d2.v = Poly::from_vec(vec![(mut_d2.v.coeff(0) + 1) % 191], 191);
        negative_total += 1;
        if matches!(
            solve(&c191, &d1, &mut_d2, r191, &cfg, seed_base),
            Err(SolveError::InvalidDivisor)
        ) {
            negative_rejected += 1;
        }

        // Negative control 2: non-subgroup cofactor-shifted divisor.
        let mut rng_n = Rng64::new(seed_base ^ 0xF00D);
        let mut ops_n = OpCounter::default();
        let non_sub = loop {
            let cand = c191.random_divisor(&mut rng_n, &mut ops_n);
            if !c191.is_zero(&c191.scalar_mul(&r191, &cand, &mut ops_n)) {
                break cand;
            }
        };
        let shifted = c191.add(&d2, &non_sub, &mut ops_n);
        negative_total += 1;
        if matches!(
            solve(&c191, &d1, &shifted, r191, &cfg, seed_base),
            Err(SolveError::NotInPrimeSubgroup)
        ) {
            negative_rejected += 1;
        }
    }

    let aa_mean_ratio = aa_ratios.iter().sum::<f64>() / (aa_ratios.len() as f64);
    let wall_secs = wall_start.elapsed().as_secs_f64();

    let json = format!(
        concat!(
            "{{\n",
            "  \"schema\": \"hecdlp.genus9.campaign/v1\",\n",
            "  \"genus\": 9,\n",
            "  \"wall_seconds\": {:.3},\n",
            "  \"total_verified_coordinate_solves\": {},\n",
            "  \"s9_splitting_census\": {{\n",
            "    \"p\": {},\n",
            "    \"trials\": {},\n",
            "    \"s9_order\": {},\n",
            "    \"theory_counts\": {{\"b1\": {}, \"quad_1lp\": {}, \"quad_2lp\": {}, \"b2\": {}, \"b3\": {}}},\n",
            "    \"empirical_hits\": {{\"b1\": {}, \"quad_1lp\": {}, \"quad_2lp\": {}, \"b2\": {}, \"b3\": {}, \"pellet_survivors\": {}}},\n",
            "    \"fpm_per_trial\": {{\"b1_pellet\": {}, \"quad_2lp\": {}, \"b2\": {}}}\n",
            "  }},\n",
            "  \"general_monic_ladder\": [\n    {}\n  ],\n",
            "  \"jacobi_zeta19_ladder\": [\n    {}\n  ],\n",
            "  \"high_bit_jacobi_order_certificates\": [\n    {}\n  ],\n",
            "  \"small_subgroup_rho_calibration\": [\n    {}\n  ],\n",
            "  \"phi9_octic_verification\": [\n    {}\n  ],\n",
            "  \"la_tree_vs_implicit_audit\": {{\n",
            "    \"implicit_rows\": {},\n",
            "    \"implicit_cols\": {},\n",
            "    \"implicit_nnz\": {},\n",
            "    \"implicit_la_fpm\": {},\n",
            "    \"tree_rows\": {},\n",
            "    \"tree_cols\": {},\n",
            "    \"tree_nnz\": {},\n",
            "    \"tree_la_fpm\": {},\n",
            "    \"d_hat_match\": {}\n",
            "  }},\n",
            "  \"controls\": {{\n",
            "    \"aa_p191_mean_fpm_ratio\": {:.4},\n",
            "    \"aa_p191_pairs\": {},\n",
            "    \"negative_rejected\": {},\n",
            "    \"negative_total\": {},\n",
            "    \"replay_bitwise_exact\": {},\n",
            "    \"replay_total\": {}\n",
            "  }}\n",
            "}}\n"
        ),
        wall_secs,
        total_verified_solves,
        census.p,
        census.trials,
        S9_ORDER,
        S9_B1_COUNT,
        S9_QUAD_1LP_CUM,
        S9_QUAD_2LP_CUM,
        S9_B2_TELEPHONE_I9,
        S9_B3_CUM,
        census.b1_hits,
        census.quad_1lp_hits,
        census.quad_2lp_hits,
        census.b2_hits,
        census.b3_hits,
        census.pellet_survivors,
        census.b1_pellet_fpm_per_trial,
        census.quad_2lp_fpm_per_trial,
        census.b2_fpm_per_trial,
        general_rungs_json.join(",\n    "),
        jacobi_rungs_json.join(",\n    "),
        high_order_certs_json.join(",\n    "),
        small_rho_json.join(",\n    "),
        phi9_json.join(",\n    "),
        la_audit.implicit_rows,
        la_audit.implicit_cols,
        la_audit.implicit_nnz,
        la_audit.implicit_la_fpm,
        la_audit.tree_rows,
        la_audit.tree_cols,
        la_audit.tree_nnz,
        la_audit.tree_la_fpm,
        la_audit.d_hat_match,
        aa_mean_ratio,
        seeds_per_rung,
        negative_rejected,
        negative_total,
        replay_exact,
        seeds_per_rung,
    );

    let out_path = Path::new(env!("CARGO_MANIFEST_DIR")).join("receipts/genus9_campaign.json");
    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create receipts dir");
    }
    fs::write(&out_path, &json).expect("write genus9_campaign.json");
    println!(
        "[DONE] Wrote {} in {:.2}s ({} verified coordinate-only solves; A/A={:.4}; neg={}/{}; replay={}/{})",
        out_path.display(),
        wall_secs,
        total_verified_solves,
        aa_mean_ratio,
        negative_rejected,
        negative_total,
        replay_exact,
        seeds_per_rung,
    );
}

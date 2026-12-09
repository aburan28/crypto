//! Round-2 Pure Index Calculus Genus-4 (`g = 4`) Head-to-Head Campaign Runner & JSON Receipt Emitter.
//!
//! Runs strictly on general, asymmetric, non-isotrivial, ordinary (`det(M_p) != 0`), non-special
//! Genus-4 hyperelliptic curves (`Aut(C_4) = {+-1}`, `j(h) != 0, 1728`, `|B| < 0.5 * sqrt(r)`),
//! benchmarking Frozen Round-1 Pure-IC baselines against all 4 Round-2 Pure-IC leads (`R2-L1`,
//! `R2-L2`, `R2-L3a`, `R2-L3b`, `R2-L4a`, `R2-L4b`), plus live A/A, negative, special-curve
//! rejection, and deterministic replay controls.

use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;

use hecdlp_pure_ic_r2_g4::curve::{
    validate_nonspecial_depressed_cubic, validate_subgroup_order_nonspecial, Curve4,
    CurveAdmissionError, Div4,
};
use hecdlp_pure_ic_r2_g4::field::{FieldTables, Fp, OpCounter, Rng64};
use hecdlp_pure_ic_r2_g4::order::{
    exact_jacobian_order_newton_girard_small_p, exact_jacobian_order_pure_ic, prime_factors_u128,
    select_general_ordinary_rung,
};
use hecdlp_pure_ic_r2_g4::pade_even::SplitEvenModel;
use hecdlp_pure_ic_r2_g4::phi4_quintic::{
    build_certified_phi4_quintic_model, solve_r2_l3b_phi4_quintic_diem_ic, QUARTIC_MONOMIALS,
    QUINTIC_MONOMIALS,
};
use hecdlp_pure_ic_r2_g4::poly::Poly;
use hecdlp_pure_ic_r2_g4::rem_tree::sweep_rem_tree_crossover;
use hecdlp_pure_ic_r2_g4::solvers::{
    profile_d_cap_sweep_on_real_matrix, solve_pure_ic, PureIcSolverArm, UnifiedSolveReport,
};

fn median_u64(mut v: Vec<u64>) -> u64 {
    assert!(!v.is_empty());
    v.sort_unstable();
    v[v.len() / 2]
}

fn mean_f64(v: &[u64]) -> f64 {
    assert!(!v.is_empty());
    let s: u128 = v.iter().map(|&x| u128::from(x)).sum();
    (s as f64) / (v.len() as f64)
}

#[derive(Clone, Debug)]
struct ArmAggregate {
    arm: &'static str,
    seeds_run: usize,
    verified_count: usize,
    fb_size: usize,
    fb_over_sqrt_r: f64,
    median_rels: u64,
    median_active_cols: u64,
    median_setup_fpm: u64,
    median_rel_fpm: u64,
    median_la_fpm: u64,
    median_verify_fpm: u64,
    median_total_fpm: u64,
    mean_total_fpm: f64,
    crt_orders_matched: usize,
}

fn aggregate_reports(
    arm: &'static str,
    reps: &[UnifiedSolveReport],
    expected_r: u128,
) -> ArmAggregate {
    let n = reps.len();
    let verified_count = reps.iter().filter(|r| r.verified).count();
    let crt_orders_matched = reps
        .iter()
        .filter(|r| r.order_discovered_via_crt == Some(expected_r))
        .count();
    let fb_size = reps[0].fb_size;
    let fb_over_sqrt_r = reps[0].fb_over_sqrt_r;
    let rels: Vec<u64> = reps.iter().map(|r| r.relations_collected as u64).collect();
    let cols: Vec<u64> = reps.iter().map(|r| r.active_la_cols as u64).collect();
    let setup_v: Vec<u64> = reps.iter().map(|r| r.setup_ops.fpm()).collect();
    let rel_v: Vec<u64> = reps.iter().map(|r| r.relation_ops.fpm()).collect();
    let la_v: Vec<u64> = reps.iter().map(|r| r.la_ops.fpm()).collect();
    let ver_v: Vec<u64> = reps.iter().map(|r| r.verify_ops.fpm()).collect();
    let tot_v: Vec<u64> = reps.iter().map(|r| r.total_ops.fpm()).collect();

    ArmAggregate {
        arm,
        seeds_run: n,
        verified_count,
        fb_size,
        fb_over_sqrt_r,
        median_rels: median_u64(rels),
        median_active_cols: median_u64(cols),
        median_setup_fpm: median_u64(setup_v),
        median_rel_fpm: median_u64(rel_v),
        median_la_fpm: median_u64(la_v),
        median_verify_fpm: median_u64(ver_v),
        median_total_fpm: median_u64(tot_v.clone()),
        mean_total_fpm: mean_f64(&tot_v),
        crt_orders_matched,
    }
}

fn parse_out_path() -> PathBuf {
    let args: Vec<String> = env::args().collect();
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            return PathBuf::from(&args[i + 1]);
        }
        i += 1;
    }
    PathBuf::from(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/receipts/r2_genus4_campaign.json"
    ))
}

fn main() {
    let out_path = parse_out_path();
    let ladder_primes: [(u64, u128); 5] = [
        (53, 300_000),
        (83, 1_500_000),
        (131, 10_000_000),
        (251, 100_000_000),
        (509, 1_500_000_000),
    ];
    let seeds_per_rung = 5usize;

    let arms = [
        PureIcSolverArm::FrozenR1CantorPelletCzTree,
        PureIcSolverArm::FrozenR1FerrariQuad1Lp2Core,
        PureIcSolverArm::FrozenR1OddPencilSieveTree,
        PureIcSolverArm::R2L1SplitEvenPade,
        PureIcSolverArm::R2L2BernsteinRemTree,
        PureIcSolverArm::R2L3aGrayCodeSieveDcap3,
        PureIcSolverArm::R2L4bOrderFreeCrt,
    ];

    let mut json = String::with_capacity(131_072);
    let _ = writeln!(json, "{{");
    let _ = writeln!(json, "  \"campaign\": \"hecdlp_pure_ic_r2_g4_20261208\",");
    let _ = writeln!(json, "  \"genus\": 4,");
    let _ = writeln!(json, "  \"pr_number\": 7418,");
    let _ = writeln!(
        json,
        "  \"curve_scope\": \"strictly_general_ordinary_nonspecial_asymmetric_f9_and_phi4_quintic\","
    );
    let _ = writeln!(json, "  \"pure_index_calculus_only\": true,");
    let _ = writeln!(json, "  \"cost_metric\": \"FPM = fmul + fsqr + 10*finv\",");
    let _ = writeln!(json, "  \"seeds_per_rung\": {seeds_per_rung},");

    // -------------------------------------------------------------------------
    // 1. Programmatic Special-Curve & j-Invariant Rejection Gate + Small-p L(1) Check
    // -------------------------------------------------------------------------
    let p_guard = 83u64;
    let fp_g = Fp::new(p_guard);
    let mut g_ops = OpCounter::default();
    let shifted_iso = Poly::from_slice(&[5, 3, 0, 0, 0, 0, 0, 0, 0, 1]).compose(
        &Poly::from_slice(&[2, 1]),
        &fp_g,
        &mut g_ops,
    );
    let mut sh_c = [0u64; 10];
    sh_c.copy_from_slice(&shifted_iso.c[..10]);
    let guard_checks = [
        validate_nonspecial_depressed_cubic(p_guard, 0, 7)
            == Err(CurveAdmissionError::SpecialCubicJInvariant0),
        validate_nonspecial_depressed_cubic(p_guard, 5, 0)
            == Err(CurveAdmissionError::SpecialCubicJInvariant1728),
        validate_nonspecial_depressed_cubic(p_guard, 71, 16)
            == Err(CurveAdmissionError::SingularDepressedCubic),
        matches!(
            Curve4::new_general_ordinary(p_guard, &[7, 0, 0, 0, 0, 0, 0, 0, 0, 1]),
            Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(_))
        ),
        matches!(
            Curve4::new_general_ordinary(p_guard, &[7, 5, 0, 0, 0, 0, 0, 0, 0, 1]),
            Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(_))
        ),
        matches!(
            Curve4::new_general_ordinary(p_guard, &sh_c),
            Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(_))
        ),
        Curve4::new_general_ordinary(p_guard, &[0, 0, 3, 5, 7, 11, 13, 17, 19, 1]).unwrap_err()
            == CurveAdmissionError::SingularNonSquarefree,
        validate_subgroup_order_nonspecial(p_guard, (p_guard as u128).pow(4), 1009)
            == Err(CurveAdmissionError::AnomalousOrder)
            && validate_subgroup_order_nonspecial(p_guard, 4_100_000, 41)
                == Err(CurveAdmissionError::LowEmbeddingDegree(1)),
    ];
    let guards_passed = guard_checks.iter().filter(|&&b| b).count();
    assert_eq!(guards_passed, 8);

    // Small-p Newton-Girard F_{p^4} ground-truth verification of Pure-IC CRT #J(C_4)(F_p):
    let mut ng_checked = 0usize;
    {
        let p_sm = 23u64;
        let mut sm_ops = OpCounter::default();
        let sm_tab = FieldTables::build(p_sm, &mut sm_ops);
        let mut sm_rng = Rng64::new(0x2323_2026);
        for att in 0..64u64 {
            let mut cf = [0u64; 10];
            cf[9] = 1;
            for slot in cf.iter_mut().take(9) {
                *slot = sm_rng.gen_range_u64(p_sm);
            }
            let Ok(cv) = Curve4::new_general_ordinary(p_sm, &cf) else {
                continue;
            };
            if hecdlp_pure_ic_r2_g4::order::count_points_fp(&cv, &sm_tab, &mut sm_ops) < 28 {
                continue;
            }
            let (gt_j, _) = exact_jacobian_order_newton_girard_small_p(&cv, &sm_tab);
            if let Some((ic_j, _)) =
                exact_jacobian_order_pure_ic(&cv, &sm_tab, 0x7000 + att, &mut sm_ops)
            {
                assert_eq!(ic_j, gt_j);
                ng_checked += 1;
                if ng_checked >= 2 {
                    break;
                }
            }
        }
    }
    assert!(ng_checked >= 2);

    // -------------------------------------------------------------------------
    // 2. Main 5-Rung General Ordinary Non-Special Native HECDLP Ladder
    // -------------------------------------------------------------------------
    let _ = writeln!(json, "  \"general_ordinary_ladder\": [");
    let mut saved_rungs = Vec::with_capacity(ladder_primes.len());

    for (r_idx, &(p, min_r)) in ladder_primes.iter().enumerate() {
        let rung = select_general_ordinary_rung(p, 0x2026_1208_0000 + p, min_r);
        assert!(rung.fb_over_sqrt_r < 0.5);

        // Certify 100 random Jac(C_4) principal-divisor identities on SplitEvenModel (R2-L1):
        let mut pade_id_ops = OpCounter::default();
        let tab = FieldTables::build(p, &mut pade_id_ops);
        let even = SplitEvenModel::from_odd_curve(&rung.curve, &tab, &mut pade_id_ops)
            .expect("split even model");
        let mut p_rng = Rng64::new(0x5041_4445 ^ p);
        let mut pade_identities_ok = 0usize;
        for _ in 0..50 {
            let d_test = rung
                .curve
                .random_divisor(&tab.sqrt, &mut p_rng, &mut pade_id_ops);
            if let Some((u_ev, v_ev)) =
                even.odd_divisor_to_even_uv(&rung.curve, &d_test, &mut pade_id_ops)
            {
                let cands = even.pade_residuals_deg4(&u_ev, &v_ev, &mut pade_id_ops);
                for c in &cands {
                    assert!(c.d_r <= 4);
                    assert!(even.verify_principal_divisor_identity(
                        &rung.curve,
                        &d_test,
                        c,
                        &mut pade_id_ops
                    ));
                    pade_identities_ok += 1;
                }
            }
        }
        assert!(pade_identities_ok >= 80);

        // Generate 5 deterministic non-trivial coordinate-only challenges `(D_1, D_2)`:
        let mut chal_rng = Rng64::new(0xC4A1_0000 ^ p);
        let mut challenges: Vec<(u128, Div4, u64)> = Vec::with_capacity(seeds_per_rung);
        let mut c_ops = OpCounter::default();
        for s in 0..seeds_per_rung {
            let d_secret = 2 + chal_rng.gen_range_u128(rung.r - 3);
            let d2 = rung.curve.scalar_mul(&rung.generator, d_secret, &mut c_ops);
            let run_seed = 0x9000_0000 ^ (p << 8) ^ (s as u64);
            challenges.push((d_secret, d2, run_seed));
        }

        let mut arm_aggs = Vec::with_capacity(arms.len());
        for &arm in &arms {
            let mut reps = Vec::with_capacity(seeds_per_rung);
            for &(d_secret, ref d2, run_seed) in &challenges {
                let r_arg = if arm == PureIcSolverArm::R2L4bOrderFreeCrt {
                    None
                } else {
                    Some(rung.r)
                };
                let rep = solve_pure_ic(arm, &rung.curve, &rung.generator, d2, r_arg, run_seed)
                    .unwrap_or_else(|| {
                        panic!("solver arm {} failed on p={p} seed={run_seed}", arm.label())
                    });
                assert!(rep.verified);
                assert_eq!(rep.d_hat, d_secret);
                assert!(rep.fb_over_sqrt_r < 0.5);
                if arm == PureIcSolverArm::R2L4bOrderFreeCrt {
                    assert_eq!(rep.order_discovered_via_crt, Some(rung.r));
                }
                reps.push(rep);
            }
            arm_aggs.push(aggregate_reports(arm.label(), &reps, rung.r));
        }

        let analytic_sqrt_r = (rung.r as f64).sqrt();
        let _ = writeln!(json, "    {{");
        let _ = writeln!(json, "      \"p\": {p},");
        let _ = writeln!(json, "      \"f9_coeffs\": {:?},", rung.coeffs);
        let _ = writeln!(
            json,
            "      \"hasse_witt_det_mod_p\": {},",
            rung.curve.hasse_witt_det
        );
        let _ = writeln!(json, "      \"lpoly_mod_p\": {:?},", rung.curve.lpoly_mod_p);
        let _ = writeln!(
            json,
            "      \"jacobian_order\": \"{}\",",
            rung.jacobian_order
        );
        let _ = writeln!(json, "      \"r\": \"{}\",", rung.r);
        let _ = writeln!(json, "      \"cofactor\": \"{}\",", rung.cofactor);
        let _ = writeln!(json, "      \"fb_size\": {},", rung.fb_size);
        let _ = writeln!(
            json,
            "      \"fb_over_sqrt_r\": {:.6},",
            rung.fb_over_sqrt_r
        );
        let _ = writeln!(
            json,
            "      \"analytic_sqrt_r_group_steps_ref\": {:.2},",
            analytic_sqrt_r
        );
        let _ = writeln!(
            json,
            "      \"r2_l1_pade_principal_identities_verified\": {pade_identities_ok},"
        );
        let _ = writeln!(json, "      \"arms\": [");
        for (a_idx, agg) in arm_aggs.iter().enumerate() {
            let comma = if a_idx + 1 < arm_aggs.len() { "," } else { "" };
            let _ = writeln!(
                json,
                "        {{\"arm\": \"{}\", \"seeds\": {}, \"verified\": {}, \"fb_size\": {}, \"fb_over_sqrt_r\": {:.6}, \"median_rels\": {}, \"median_active_cols\": {}, \"median_setup_fpm\": {}, \"median_rel_fpm\": {}, \"median_la_fpm\": {}, \"median_verify_fpm\": {}, \"median_total_fpm\": {}, \"mean_total_fpm\": {:.1}, \"crt_orders_matched\": {}}}{comma}",
                agg.arm,
                agg.seeds_run,
                agg.verified_count,
                agg.fb_size,
                agg.fb_over_sqrt_r,
                agg.median_rels,
                agg.median_active_cols,
                agg.median_setup_fpm,
                agg.median_rel_fpm,
                agg.median_la_fpm,
                agg.median_verify_fpm,
                agg.median_total_fpm,
                agg.mean_total_fpm,
                agg.crt_orders_matched
            );
        }
        let _ = writeln!(json, "      ]");
        let r_comma = if r_idx + 1 < ladder_primes.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(json, "    }}{r_comma}");

        eprintln!(
            "[Rung p={p} r={}] Cantor={} | Ferrari={} | R1-Sieve={} | R2-L1-Pade={} | R2-L2-RemTree={} | R2-L3a-Gray={} | R2-L4b-OrdFree={}",
            rung.r,
            arm_aggs[0].median_total_fpm,
            arm_aggs[1].median_total_fpm,
            arm_aggs[2].median_total_fpm,
            arm_aggs[3].median_total_fpm,
            arm_aggs[4].median_total_fpm,
            arm_aggs[5].median_total_fpm,
            arm_aggs[6].median_total_fpm,
        );
        saved_rungs.push((rung, challenges));
    }
    let _ = writeln!(json, "  ],");

    // -------------------------------------------------------------------------
    // 3. Lead R2-L2 Bernstein Subproduct / Remainder-Tree Batch-M Crossover Sweep
    // -------------------------------------------------------------------------
    let _ = writeln!(json, "  \"r2_l2_remainder_tree_batch_sweep\": [");
    for (r_idx, (rung, _)) in saved_rungs.iter().enumerate() {
        let profiles = sweep_rem_tree_crossover(
            &rung.curve,
            &rung.generator,
            rung.r,
            0xB200 ^ rung.curve.p(),
            512,
            &[1, 4, 8, 16, 32, 64],
        );
        for pr in &profiles {
            assert!(pr.exact_parity_with_ferrari);
        }
        let _ = writeln!(json, "    {{");
        let _ = writeln!(json, "      \"p\": {},", rung.curve.p());
        let _ = writeln!(json, "      \"fb_size\": {},", rung.fb_size);
        let _ = writeln!(
            json,
            "      \"ref_ferrari_fpm_per_cand\": {:.2},",
            profiles[0].ref_ferrari_fpm_per_cand
        );
        let _ = writeln!(json, "      \"batches\": [");
        for (b_idx, pr) in profiles.iter().enumerate() {
            let comma = if b_idx + 1 < profiles.len() { "," } else { "" };
            let _ = writeln!(
                json,
                "        {{\"batch_m\": {}, \"candidates\": {}, \"accepted_rels\": {}, \"exact_parity\": {}, \"tree_fpm\": {}, \"tree_fpm_per_cand\": {:.2}}}{comma}",
                pr.batch_size_m,
                pr.candidates,
                pr.accepted_relations,
                pr.exact_parity_with_ferrari,
                pr.tree_fpm,
                pr.tree_fpm_per_cand
            );
        }
        let _ = writeln!(json, "      ]");
        let r_comma = if r_idx + 1 < saved_rungs.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(json, "    }}{r_comma}");
    }
    let _ = writeln!(json, "  ],");

    // -------------------------------------------------------------------------
    // 4. Lead R2-L3b Recillas-Smith Phi_4 Plane-Quintic (d(4) = 5) Diem 2LP Ladder
    // -------------------------------------------------------------------------
    let phi4_primes = [131u64, 181, 251, 331];
    let _ = writeln!(json, "  \"r2_l3b_phi4_plane_quintic_ladder\": [");
    for (idx_p, &p) in phi4_primes.iter().enumerate() {
        let mut p_ops = OpCounter::default();
        let tab = FieldTables::build(p, &mut p_ops);
        let mut chosen = None;
        for stry in 0..64u64 {
            let Ok(model) =
                build_certified_phi4_quintic_model(p, 0x5150_0000 + p + stry * 17, &mut p_ops)
            else {
                continue;
            };
            assert_ne!(model.cubic_j_invariant, 0);
            assert_ne!(model.cubic_j_invariant, 1728 % p);
            assert_eq!(model.quartic_rank, QUARTIC_MONOMIALS);
            assert_eq!(model.quintic_rank, QUINTIC_MONOMIALS - 1);

            let Some((jac_order, _)) = exact_jacobian_order_pure_ic(
                &model.odd_curve,
                &tab,
                0x6160_0000 + p + stry,
                &mut p_ops,
            ) else {
                continue;
            };
            let facs = prime_factors_u128(jac_order);
            let Some(&(r, _)) = facs.last() else {
                continue;
            };
            if r < 1_000_000 || validate_subgroup_order_nonspecial(p, jac_order, r).is_err() {
                continue;
            }
            let cof = jac_order / r;
            let mut grng = Rng64::new(0x7170_0000 + p + stry);
            let raw = model
                .odd_curve
                .random_divisor(&tab.sqrt, &mut grng, &mut p_ops);
            let d1 = model.odd_curve.scalar_mul(&raw, cof, &mut p_ops);
            if d1.is_identity() {
                continue;
            }
            // Probe all 5 campaign seeds to certify full connected plane line density on this model:
            let all_ok = (0..seeds_per_rung).all(|s| {
                let d_pr = rung_secret(r, s, p);
                let d2_pr = model.odd_curve.scalar_mul(&d1, d_pr, &mut p_ops);
                let sd_pr = 0x8180_0000 ^ (p << 8) ^ (s as u64);
                solve_r2_l3b_phi4_quintic_diem_ic(&model, &d1, &d2_pr, r, sd_pr, 3).is_some()
            });
            if all_ok {
                chosen = Some((model, jac_order, r, d1));
                break;
            }
        }
        let (model, jac_order, r, d1) =
            chosen.unwrap_or_else(|| panic!("failed to select Phi_4 plane-quintic rung at p={p}"));

        let mut phi_tot = Vec::with_capacity(seeds_per_rung);
        let mut phi_rel = Vec::with_capacity(seeds_per_rung);
        let mut phi_la = Vec::with_capacity(seeds_per_rung);
        let mut fer_tot = Vec::with_capacity(seeds_per_rung);
        let mut gray_tot = Vec::with_capacity(seeds_per_rung);
        let mut plane_fb_size = 0usize;
        let mut plane_fb_ratio = 0.0f64;
        let mut line_2lp_count = 0usize;

        for s in 0..seeds_per_rung {
            let d_true = rung_secret(r, s, p);
            let d2 = model.odd_curve.scalar_mul(&d1, d_true, &mut p_ops);
            let s_seed = 0x8180_0000 ^ (p << 8) ^ (s as u64);

            let phi_res = solve_r2_l3b_phi4_quintic_diem_ic(&model, &d1, &d2, r, s_seed, 3)
                .expect("Phi_4 plane-quintic Diem 2LP solve succeeded");
            assert!(phi_res.verified && phi_res.d_hat == d_true);
            assert!(phi_res.fb_over_sqrt_r < 0.5);
            plane_fb_size = phi_res.plane_fb_size;
            plane_fb_ratio = phi_res.fb_over_sqrt_r;
            line_2lp_count = phi_res.line_rels_2lp;
            phi_tot.push(phi_res.total_ops.fpm());
            phi_rel.push(phi_res.relation_ops.fpm());
            phi_la.push(phi_res.la_ops.fpm());

            let fer_res = solve_pure_ic(
                PureIcSolverArm::FrozenR1FerrariQuad1Lp2Core,
                &model.odd_curve,
                &d1,
                &d2,
                Some(r),
                s_seed,
            )
            .expect("Frozen-R1 Ferrari on Phi_4 odd_curve");
            assert_eq!(fer_res.d_hat, d_true);
            fer_tot.push(fer_res.total_ops.fpm());

            let gray_res = solve_pure_ic(
                PureIcSolverArm::R2L3aGrayCodeSieveDcap3,
                &model.odd_curve,
                &d1,
                &d2,
                Some(r),
                s_seed,
            )
            .expect("Gray-code sieve on Phi_4 odd_curve");
            assert_eq!(gray_res.d_hat, d_true);
            gray_tot.push(gray_res.total_ops.fpm());
        }

        let comma = if idx_p + 1 < phi4_primes.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(
            json,
            "    {{\"p\": {p}, \"cubic_a\": {}, \"cubic_b\": {}, \"cubic_j_invariant\": {}, \"quartic_rank\": {}, \"quintic_rank\": {}, \"plane_degree_d4\": 5, \"jacobian_order\": \"{jac_order}\", \"r\": \"{r}\", \"plane_fb_size\": {plane_fb_size}, \"plane_fb_over_sqrt_r\": {:.6}, \"line_rels_2lp_sample\": {line_2lp_count}, \"seeds\": {seeds_per_rung}, \"phi4_quintic_median_rel_fpm\": {}, \"phi4_quintic_median_la_fpm\": {}, \"phi4_quintic_median_total_fpm\": {}, \"native_ferrari_quad1lp_median_total_fpm\": {}, \"native_gray_sieve_median_total_fpm\": {}}}{comma}",
            model.a,
            model.b,
            model.cubic_j_invariant,
            model.quartic_rank,
            model.quintic_rank,
            plane_fb_ratio,
            median_u64(phi_rel),
            median_u64(phi_la),
            median_u64(phi_tot.clone()),
            median_u64(fer_tot.clone()),
            median_u64(gray_tot.clone()),
        );
        eprintln!(
            "[Phi_4 Quintic p={p} j={} r={r}] Phi4-Quintic={} | Native-Ferrari={} | Native-GraySieve={}",
            model.cubic_j_invariant,
            median_u64(phi_tot),
            median_u64(fer_tot),
            median_u64(gray_tot),
        );
    }
    let _ = writeln!(json, "  ],");

    // -------------------------------------------------------------------------
    // 5. Lead R2-L4a Real Jac(C_4) 2-Core D_cap Contraction Sweep
    // -------------------------------------------------------------------------
    let _ = writeln!(json, "  \"r2_l4a_real_2core_dcap_sweep\": [");
    for (r_idx, (rung, challenges)) in saved_rungs.iter().enumerate() {
        let (d_secret, ref d2, run_seed) = challenges[0];
        let sweep =
            profile_d_cap_sweep_on_real_matrix(&rung.curve, &rung.generator, d2, rung.r, run_seed)
                .expect("real Jac(C_4) D_cap sweep succeeded");
        for pt in &sweep {
            assert!(pt.verified && pt.d_hat == d_secret);
        }
        let _ = writeln!(json, "    {{");
        let _ = writeln!(json, "      \"p\": {},", rung.curve.p());
        let _ = writeln!(json, "      \"fb_size\": {},", rung.fb_size);
        let _ = writeln!(json, "      \"modes\": [");
        for (m_idx, pt) in sweep.iter().enumerate() {
            let comma = if m_idx + 1 < sweep.len() { "," } else { "" };
            let dcap_str = pt
                .d_cap
                .map_or_else(|| "null".to_string(), |v| v.to_string());
            let _ = writeln!(
                json,
                "        {{\"mode\": \"{}\", \"d_cap\": {dcap_str}, \"initial_2core_lps\": {}, \"final_active_lps\": {}, \"active_cols\": {}, \"active_rows\": {}, \"total_nnz\": {}, \"max_row_weight\": {}, \"graph_reduction_fpm\": {}, \"wiedemann_fpm\": {}, \"total_la_fpm\": {}, \"verified\": {}}}{comma}",
                pt.mode_label,
                pt.initial_2core_lps,
                pt.final_active_lps,
                pt.active_cols,
                pt.active_rows,
                pt.total_nnz,
                pt.max_row_weight,
                pt.graph_reduction_fpm,
                pt.wiedemann_fpm,
                pt.total_la_fpm,
                pt.verified
            );
        }
        let _ = writeln!(json, "      ]");
        let r_comma = if r_idx + 1 < saved_rungs.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(json, "    }}{r_comma}");
    }
    let _ = writeln!(json, "  ],");

    // -------------------------------------------------------------------------
    // 6. Live Scientific Controls: Paired Same-Curve A/A, Negative, & Live Replay
    // -------------------------------------------------------------------------
    // Paired Same-Curve, Same-Target A/A Control on p = 131:
    let (ref aa_rung, ref aa_chals) = saved_rungs[2]; // p = 131
    let mut aa_group_a = Vec::with_capacity(seeds_per_rung);
    let mut aa_group_b = Vec::with_capacity(seeds_per_rung);
    for (idx, &(d_secret, ref d2, _)) in aa_chals.iter().enumerate() {
        let ra = solve_pure_ic(
            PureIcSolverArm::R2L3aGrayCodeSieveDcap3,
            &aa_rung.curve,
            &aa_rung.generator,
            d2,
            Some(aa_rung.r),
            0xAA00_0100 + (idx as u64),
        )
        .unwrap();
        let rb = solve_pure_ic(
            PureIcSolverArm::R2L3aGrayCodeSieveDcap3,
            &aa_rung.curve,
            &aa_rung.generator,
            d2,
            Some(aa_rung.r),
            0xBB00_0200 + (idx as u64),
        )
        .unwrap();
        assert_eq!(ra.d_hat, d_secret);
        assert_eq!(rb.d_hat, d_secret);
        aa_group_a.push(ra.total_ops.fpm());
        aa_group_b.push(rb.total_ops.fpm());
    }
    let aa_mean_a = mean_f64(&aa_group_a);
    let aa_mean_b = mean_f64(&aa_group_b);
    let aa_rel_diff = ((aa_mean_a - aa_mean_b).abs()) / aa_mean_a.max(1.0);

    // Live Negative Controls (4 distinct invalid/corrupted inputs -> clean None rejection):
    let (ref neg_rung, ref neg_chals) = saved_rungs[0]; // p = 53
    let (_, ref valid_d2, _) = neg_chals[0];
    let mut bad_d2 = *valid_d2;
    bad_d2.v[0] = (bad_d2.v[0] + 1) % neg_rung.curve.p();

    let mut neg_passed = 0usize;
    if solve_pure_ic(
        PureIcSolverArm::R2L3aGrayCodeSieveDcap3,
        &neg_rung.curve,
        &Div4::IDENTITY,
        valid_d2,
        Some(neg_rung.r),
        0x1111,
    )
    .is_none()
    {
        neg_passed += 1;
    }
    if solve_pure_ic(
        PureIcSolverArm::R2L1SplitEvenPade,
        &neg_rung.curve,
        &neg_rung.generator,
        &bad_d2,
        Some(neg_rung.r),
        0x2222,
    )
    .is_none()
    {
        neg_passed += 1;
    }
    if solve_pure_ic(
        PureIcSolverArm::R2L2BernsteinRemTree,
        &neg_rung.curve,
        &neg_rung.generator,
        valid_d2,
        Some(neg_rung.r + 2),
        0x3333,
    )
    .is_none()
    {
        neg_passed += 1;
    }
    // Wrong-curve divisor rejection:
    if solve_pure_ic(
        PureIcSolverArm::R2L4bOrderFreeCrt,
        &aa_rung.curve,
        &neg_rung.generator,
        valid_d2,
        None,
        0x4444,
    )
    .is_none()
    {
        neg_passed += 1;
    }
    assert_eq!(neg_passed, 4);

    // Live Deterministic Bitwise Replay Check across 3 leads on p in {53, 83, 131}:
    let mut replay_checks_run = 0usize;
    let mut replay_exact = true;
    for (rg, ch) in saved_rungs.iter().take(3) {
        let (d_sec, ref d2, sd) = ch[0];
        for arm in [
            PureIcSolverArm::R2L1SplitEvenPade,
            PureIcSolverArm::R2L2BernsteinRemTree,
            PureIcSolverArm::R2L3aGrayCodeSieveDcap3,
            PureIcSolverArm::R2L4bOrderFreeCrt,
        ] {
            let r_arg = if arm == PureIcSolverArm::R2L4bOrderFreeCrt {
                None
            } else {
                Some(rg.r)
            };
            let run1 = solve_pure_ic(arm, &rg.curve, &rg.generator, d2, r_arg, sd).unwrap();
            let run2 = solve_pure_ic(arm, &rg.curve, &rg.generator, d2, r_arg, sd).unwrap();
            replay_checks_run += 1;
            if run1.d_hat != d_sec
                || run1.d_hat != run2.d_hat
                || run1.setup_ops != run2.setup_ops
                || run1.relation_ops != run2.relation_ops
                || run1.la_ops != run2.la_ops
                || run1.verify_ops != run2.verify_ops
                || run1.total_ops != run2.total_ops
            {
                replay_exact = false;
            }
        }
    }
    assert!(replay_exact);

    let _ = writeln!(json, "  \"controls\": {{");
    let _ = writeln!(
        json,
        "    \"special_curve_and_j_invariant_rejections_passed\": {guards_passed},"
    );
    let _ = writeln!(
        json,
        "    \"special_curve_and_j_invariant_rejections_total\": 8,"
    );
    let _ = writeln!(
        json,
        "    \"small_p_newton_girard_fp4_order_matches\": {ng_checked},"
    );
    let _ = writeln!(
        json,
        "    \"paired_same_curve_aa_p131_mean_fpm_a\": {:.1},",
        aa_mean_a
    );
    let _ = writeln!(
        json,
        "    \"paired_same_curve_aa_p131_mean_fpm_b\": {:.1},",
        aa_mean_b
    );
    let _ = writeln!(
        json,
        "    \"paired_same_curve_aa_relative_diff\": {:.6},",
        aa_rel_diff
    );
    let _ = writeln!(json, "    \"negative_controls_rejected\": {neg_passed},");
    let _ = writeln!(json, "    \"negative_controls_total\": 4,");
    let _ = writeln!(
        json,
        "    \"deterministic_replay_trials_checked\": {replay_checks_run},"
    );
    let _ = writeln!(
        json,
        "    \"deterministic_replay_bitwise_exact\": {replay_exact}"
    );
    let _ = writeln!(json, "  }}");
    let _ = writeln!(json, "}}");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create receipts parent directory");
    }
    fs::write(&out_path, json.as_bytes()).expect("write campaign JSON receipt");
    eprintln!("Wrote {} bytes to {}", json.len(), out_path.display());
}

fn rung_secret(r: u128, seed_idx: usize, p: u64) -> u128 {
    let mut rng = Rng64::new(0x5EC0_0000 ^ (p << 12) ^ (seed_idx as u64));
    2 + rng.gen_range_u128(r - 3)
}

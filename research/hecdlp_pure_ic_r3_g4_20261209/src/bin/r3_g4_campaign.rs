//! Deterministic Round-3 Pure Index Calculus Genus-4 (`g = 4`) Campaign Runner
//! (`hecdlp_pure_ic_r3_g4` / `r3_g4_campaign`).
//!
//! Emits a 100% deterministic, timestamp-free JSON receipt artifact (defaulting to
//! `research/hecdlp_pure_ic_r3_g4_20261209/receipts/r3_genus4_campaign.json`, or `--out <path>`)
//! covering:
//! 0. Special-curve / `j = 0, 1728` / isotrivial / anomalous / low-embedding-degree programmatic
//!    rejections (`11/11`) + small-`p` exact `(N_1..N_4)` Newton-Girard `L(1)` ground-truth parity.
//! 1. Main 5-rung General Ordinary Non-Special `Jac(C_4)(F_p)` IC-vs-IC ladder
//!    (`p in {53, 83, 131, 251, 509}`, `5` coordinate-only target seeds/rung, `7` Pure-IC arms).
//! 2. **Lead R3-L1**: 2-Prime NTT (`998244353`, `1004535809`) + Newton-Reciprocal `div_rem_ntt`
//!    Subproduct/Remainder-Tree crossover sweep across `M in {16, 64, 256, 512}` and
//!    `|B| in {64, 128, 256, 512, 1024}` (`p in {251, 509, 1021, 2039, 4093}`), asserting `100%`
//!    (`10,240/10,240`) 3-way classification parity (`0LP`, `Deg1-1LP`, `Deg1-2LP`, `Quad-1LP`).
//! 3. **Lead R3-L3**: Node-Anchored (`deg 5 -> deg 3`, `20x` jump) & Pointed-Line (`deg 5 -> deg 4`,
//!    `5x` jump) `Phi_4` 2-nodal plane-quintic (`d(4) = 5, delta = 2, j(h) != 0, 1728`) ladder
//!    across `p in {131, 181, 251, 331, 509}` (`5` coordinate-only seeds/rung) vs
//!    `Frozen-R2-Phi4-PlaneQuintic-Diem2LP` and `R3-L2-FusedSplitEvenGray-IC`.
//! 4. **Lead R3-L4**: `b = 4` Block Wiedemann + `8 x 8` Beckermann-Labahn Matrix Berlekamp-Massey
//!    vs `Frozen-R2-ScalarWiedemann-Dcap` identical-matrix sweep (`p in {53, 83, 131, 251, 509}`)
//!    AND Order-Free (`r_opt = None`) Multi-Target (`K in {1, 4, 16}`) HECDLP amortization ladder
//!    (`p in {83, 131, 251, 509}`).
//! 5. Independent-seed paired A/A control (`p = 131`), negative controls (`4/4` rejected), and
//!    in-process bitwise deterministic replay across all 4 Round-3 leads.

use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;

use hecdlp_pure_ic_r3_g4::curve::{
    validate_nonspecial_depressed_cubic, validate_subgroup_order_nonspecial, Curve4,
    CurveAdmissionError, Div4,
};
use hecdlp_pure_ic_r3_g4::field::{FieldTables, Fp, OpCounter, Rng64};
use hecdlp_pure_ic_r3_g4::ntt_rem_tree::{
    sweep_ntt_rem_tree_crossover, NTT_DIV_REM_THRESHOLD, NTT_P1, NTT_P2, NTT_POLY_MUL_THRESHOLD,
};
use hecdlp_pure_ic_r3_g4::order::{
    count_points_fp, exact_jacobian_order_newton_girard_small_p, exact_jacobian_order_pure_ic,
    prime_factors_u128, select_general_ordinary_curve_with_min_fb, select_general_ordinary_rung,
};
use hecdlp_pure_ic_r3_g4::phi4_nodal_sieve::{
    build_certified_phi4_nodal_quintic_model, profile_plane_quintic_pencil_smoothness,
    solve_frozen_r2_phi4_quintic_diem_ic, solve_r3_l3_phi4_nodal_sieve_ic, QUARTIC_MONOMIALS,
    QUINTIC_MONOMIALS,
};
use hecdlp_pure_ic_r3_g4::poly::Poly;
use hecdlp_pure_ic_r3_g4::solvers::{
    benchmark_block4_vs_scalar_on_real_jac, solve_pure_ic_r3,
    solve_r3_l4_order_free_multi_target_ic, PureIcSolverArm,
};

fn mean_u64(vals: &[u64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let sum: u128 = vals.iter().map(|&v| u128::from(v)).sum();
    (sum as f64) / (vals.len() as f64)
}

fn median_u64(vals: &[u64]) -> u64 {
    if vals.is_empty() {
        return 0;
    }
    let mut sorted = vals.to_vec();
    sorted.sort_unstable();
    sorted[sorted.len() / 2]
}

fn mean_usize(vals: &[usize]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let sum: usize = vals.iter().sum();
    (sum as f64) / (vals.len() as f64)
}

fn rung_secret(r: u128, seed_idx: usize, p: u64) -> u128 {
    let mut rng = Rng64::new(0x5233_4734_5345_4300 ^ (p << 16) ^ (seed_idx as u64));
    2 + rng.gen_range_u128(r - 3)
}

fn bits_u128(x: u128) -> u32 {
    128 - x.leading_zeros()
}

fn fmt_coeffs(coeffs: &[u64]) -> String {
    let parts: Vec<String> = coeffs.iter().map(|c| c.to_string()).collect();
    format!("[{}]", parts.join(", "))
}

fn parse_out_path() -> PathBuf {
    let args: Vec<String> = env::args().collect();
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            return PathBuf::from(&args[i + 1]);
        }
        if let Some(rest) = args[i].strip_prefix("--out=") {
            return PathBuf::from(rest);
        }
        i += 1;
    }
    PathBuf::from("research/hecdlp_pure_ic_r3_g4_20261209/receipts/r3_genus4_campaign.json")
}

fn verify_exclusion_guards() -> usize {
    let p = 131u64;
    let mut passed = 0usize;

    if validate_nonspecial_depressed_cubic(p, 0, 7)
        == Err(CurveAdmissionError::SpecialCubicJInvariant0)
    {
        passed += 1;
    }
    if validate_nonspecial_depressed_cubic(p, 5, 0)
        == Err(CurveAdmissionError::SpecialCubicJInvariant1728)
    {
        passed += 1;
    }
    if validate_nonspecial_depressed_cubic(p, p - 3, 2)
        == Err(CurveAdmissionError::SingularDepressedCubic)
    {
        passed += 1;
    }
    if let Ok(j_ok) = validate_nonspecial_depressed_cubic(p, 5, 11) {
        if j_ok != 0 && j_ok != 1728 % p {
            passed += 1;
        }
    }
    if matches!(
        Curve4::new_general_ordinary(p, &[5, 0, 0, 0, 0, 0, 0, 0, 0, 1]),
        Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(_))
    ) {
        passed += 1;
    }
    if matches!(
        Curve4::new_general_ordinary(p, &[5, 3, 0, 0, 0, 0, 0, 0, 0, 1]),
        Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(_))
    ) {
        passed += 1;
    }
    let fp = Fp::new(p);
    let mut ops = OpCounter::default();
    let x_plus_2 = Poly::from_slice(&[2, 1]);
    let mut pow9 = Poly::constant(1);
    for _ in 0..9 {
        pow9 = pow9.mul(&x_plus_2, &fp, &mut ops);
    }
    pow9.c[0] = fp.add(pow9.c[0], 7, &mut ops);
    let mut shifted_iso = [0u64; 10];
    shifted_iso.copy_from_slice(&pow9.c[..10]);
    if matches!(
        Curve4::new_general_ordinary(p, &shifted_iso),
        Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(_))
    ) {
        passed += 1;
    }
    if Curve4::new_general_ordinary(p, &[0, 0, 3, 5, 7, 11, 13, 17, 19, 1])
        == Err(CurveAdmissionError::SingularNonSquarefree)
    {
        passed += 1;
    }
    if validate_subgroup_order_nonspecial(p, (p as u128).pow(4), 1009)
        == Err(CurveAdmissionError::AnomalousOrder)
    {
        passed += 1;
    }
    if validate_subgroup_order_nonspecial(p, 123_456_789, p as u128)
        == Err(CurveAdmissionError::AnomalousOrder)
    {
        passed += 1;
    }
    if validate_subgroup_order_nonspecial(p, 13 * 997, 13)
        == Err(CurveAdmissionError::LowEmbeddingDegree(1))
    {
        passed += 1;
    }
    assert_eq!(passed, 11, "all 11 programmatic exclusion guards must pass");
    passed
}

fn verify_small_p_newton_girard_parity() -> usize {
    let p = 23u64;
    let mut ops = OpCounter::default();
    let tables = FieldTables::build(p, &mut ops);
    let mut rng = Rng64::new(0x2323_2026_1209);
    let mut matched = 0usize;
    for attempt in 0..64 {
        let mut coeffs = [0u64; 10];
        coeffs[9] = 1;
        for c in coeffs.iter_mut().take(9) {
            *c = rng.gen_range_u64(p);
        }
        let Ok(curve) = Curve4::new_general_ordinary(p, &coeffs) else {
            continue;
        };
        if count_points_fp(&curve, &tables, &mut ops) < 28 {
            continue;
        }
        let (gt_order, gt_l) = exact_jacobian_order_newton_girard_small_p(&curve, &tables);
        for k in 0..4 {
            assert_eq!(
                gt_l[k].rem_euclid(p as i128) as u64,
                curve.lpoly_mod_p[k + 1]
            );
        }
        let Some((ic_order, crt_gcd)) =
            exact_jacobian_order_pure_ic(&curve, &tables, 900 + attempt, &mut ops)
        else {
            continue;
        };
        assert_eq!(ic_order, gt_order);
        assert!(!crt_gcd.is_zero());
        matched += 1;
        if matched >= 2 {
            break;
        }
    }
    assert_eq!(matched, 2);
    matched
}

fn build_campaign_json() -> String {
    let guards_passed = verify_exclusion_guards();
    let small_p_order_checks = verify_small_p_newton_girard_parity();

    let mut json = String::with_capacity(131_072);
    let _ = writeln!(json, "{{");
    let _ = writeln!(json, "  \"package\": \"hecdlp_pure_ic_r3_g4_20261209\",");
    let _ = writeln!(json, "  \"round\": 3,");
    let _ = writeln!(json, "  \"genus\": 4,");
    let _ = writeln!(json, "  \"tracking_pr\": 7588,");
    let _ = writeln!(
        json,
        "  \"curve_regime\": \"strictly_ordinary_nonspecial_asymmetric_general_genus4_j_ne_0_1728\","
    );
    let _ = writeln!(
        json,
        "  \"cost_metric\": \"FPM = fmul + fsqr + 10*finv (all F_p and 2-prime NTT muls charged 1 mul = 1 fmul)\","
    );
    let _ = writeln!(json, "  \"validation_and_guards\": {{");
    let _ = writeln!(json, "    \"exclusion_guards_passed\": {guards_passed},");
    let _ = writeln!(json, "    \"exclusion_guards_total\": 11,");
    let _ = writeln!(
        json,
        "    \"small_p_newton_girard_order_parity_checks\": {small_p_order_checks},"
    );
    let _ = writeln!(json, "    \"zero_non_ic_subroutines\": true");
    let _ = writeln!(json, "  }},");

    let mut total_verified_dlps: usize = 0;

    // =========================================================================
    // Track 1: Main 5-Rung General Ordinary Non-Special Native Jac(C_4) Ladder
    // =========================================================================
    let main_rungs: &[(u64, u128)] = &[
        (53, 50_000),
        (83, 250_000),
        (131, 1_000_000),
        (251, 5_000_000),
        (509, 25_000_000),
    ];
    let seeds_per_rung = 5usize;
    let main_arms = [
        PureIcSolverArm::FrozenR2SchoolbookRemTree,
        PureIcSolverArm::FrozenR2SplitEvenPade,
        PureIcSolverArm::FrozenR2OddGrayCodeSieve,
        PureIcSolverArm::R3L1NttRemTree,
        PureIcSolverArm::R3L2FusedSplitEvenGray,
        PureIcSolverArm::R3L4OddGrayBlockWiedemann,
        PureIcSolverArm::R3L4OrderFreeFullKernel,
    ];

    let _ = writeln!(json, "  \"track1_main_general_ordinary_ic_ladder\": [");
    for (r_idx, &(p, min_r)) in main_rungs.iter().enumerate() {
        let rung = select_general_ordinary_rung(p, 0x5233_0000 ^ p, min_r);
        assert!(rung.fb_over_sqrt_r < 0.5);

        let mut targets = Vec::with_capacity(seeds_per_rung);
        let mut secrets = Vec::with_capacity(seeds_per_rung);
        let mut t_ops = OpCounter::default();
        for s in 0..seeds_per_rung {
            let d_true = rung_secret(rung.r, s, p);
            secrets.push(d_true);
            targets.push(rung.curve.scalar_mul(&rung.generator, d_true, &mut t_ops));
        }

        let _ = writeln!(json, "    {{");
        let _ = writeln!(json, "      \"p\": {p},");
        let _ = writeln!(json, "      \"f9_coeffs\": {},", fmt_coeffs(&rung.coeffs));
        let _ = writeln!(
            json,
            "      \"lpoly_mod_p\": {},",
            fmt_coeffs(&rung.curve.lpoly_mod_p)
        );
        let _ = writeln!(
            json,
            "      \"jacobian_order\": \"{}\",",
            rung.jacobian_order
        );
        let _ = writeln!(json, "      \"subgroup_r\": \"{}\",", rung.r);
        let _ = writeln!(json, "      \"r_bits\": {},", bits_u128(rung.r));
        let _ = writeln!(json, "      \"fb_size\": {},", rung.fb_size);
        let _ = writeln!(
            json,
            "      \"fb_over_sqrt_r\": {:.6},",
            rung.fb_over_sqrt_r
        );
        let _ = writeln!(json, "      \"seeds\": {seeds_per_rung},");
        let _ = writeln!(json, "      \"arms\": [");

        type ArmSummaryRow = (&'static str, usize, f64, u64, f64, f64, f64, f64, f64);
        let mut r2_odd_mean = 0.0f64;
        let mut r2_even_mean = 0.0f64;
        let mut arm_summaries: Vec<ArmSummaryRow> = Vec::with_capacity(main_arms.len());

        for &arm in &main_arms {
            let mut tot_v = Vec::with_capacity(seeds_per_rung);
            let mut set_v = Vec::with_capacity(seeds_per_rung);
            let mut rel_v = Vec::with_capacity(seeds_per_rung);
            let mut la_v = Vec::with_capacity(seeds_per_rung);
            let mut ver_v = Vec::with_capacity(seeds_per_rung);
            let mut cols_v = Vec::with_capacity(seeds_per_rung);

            for s in 0..seeds_per_rung {
                let s_seed = 0x7100_0000 ^ (p << 8) ^ (s as u64);
                let r_arg = if arm == PureIcSolverArm::R3L4OrderFreeFullKernel {
                    None
                } else {
                    Some(rung.r)
                };
                let rep = solve_pure_ic_r3(
                    arm,
                    &rung.curve,
                    &rung.generator,
                    &targets[s],
                    r_arg,
                    s_seed,
                )
                .unwrap_or_else(|| {
                    panic!(
                        "Track 1 solver {} failed on p={}, seed_idx={}",
                        arm.label(),
                        p,
                        s
                    )
                });
                assert!(rep.verified);
                assert_eq!(rep.d_hat, secrets[s]);
                assert!(rep.fb_over_sqrt_r < 0.5);
                if arm == PureIcSolverArm::R3L4OrderFreeFullKernel {
                    assert_eq!(rep.order_discovered_via_crt, Some(rung.r));
                }
                total_verified_dlps += 1;

                tot_v.push(rep.total_ops.fpm());
                set_v.push(rep.setup_ops.fpm());
                rel_v.push(rep.relation_ops.fpm());
                la_v.push(rep.la_ops.fpm());
                ver_v.push(rep.verify_ops.fpm());
                cols_v.push(rep.active_la_cols);
            }

            let m_tot = mean_u64(&tot_v);
            if arm == PureIcSolverArm::FrozenR2OddGrayCodeSieve {
                r2_odd_mean = m_tot;
            }
            if arm == PureIcSolverArm::FrozenR2SplitEvenPade {
                r2_even_mean = m_tot;
            }
            arm_summaries.push((
                arm.label(),
                tot_v.len(),
                m_tot,
                median_u64(&tot_v),
                mean_u64(&set_v),
                mean_u64(&rel_v),
                mean_u64(&la_v),
                mean_u64(&ver_v),
                mean_usize(&cols_v),
            ));
        }

        for (a_idx, &(label, solved, m_tot, med_tot, m_set, m_rel, m_la, m_ver, m_cols)) in
            arm_summaries.iter().enumerate()
        {
            let sp_vs_r2_odd = r2_odd_mean / m_tot.max(1.0);
            let sp_vs_r2_even = r2_even_mean / m_tot.max(1.0);
            let a_comma = if a_idx + 1 < arm_summaries.len() {
                ","
            } else {
                ""
            };
            let _ = writeln!(json, "        {{");
            let _ = writeln!(json, "          \"arm\": \"{label}\",");
            let _ = writeln!(json, "          \"solved\": {solved},");
            let _ = writeln!(json, "          \"mean_total_fpm\": {m_tot:.2},");
            let _ = writeln!(json, "          \"median_total_fpm\": {med_tot},");
            let _ = writeln!(json, "          \"mean_setup_fpm\": {m_set:.2},");
            let _ = writeln!(json, "          \"mean_relation_fpm\": {m_rel:.2},");
            let _ = writeln!(json, "          \"mean_la_fpm\": {m_la:.2},");
            let _ = writeln!(json, "          \"mean_verify_fpm\": {m_ver:.2},");
            let _ = writeln!(json, "          \"mean_active_la_cols\": {m_cols:.1},");
            let _ = writeln!(
                json,
                "          \"speedup_vs_frozen_r2_odd_gray\": {sp_vs_r2_odd:.3},"
            );
            let _ = writeln!(
                json,
                "          \"speedup_vs_frozen_r2_split_even_pade\": {sp_vs_r2_even:.3}"
            );
            let _ = writeln!(json, "        }}{a_comma}");
        }
        let _ = writeln!(json, "      ]");
        let r_comma = if r_idx + 1 < main_rungs.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(json, "    }}{r_comma}");
    }
    let _ = writeln!(json, "  ],");

    // =========================================================================
    // Track 2: Lead R3-L1 2-Prime NTT + Newton-Reciprocal Remainder-Tree Sweep
    // =========================================================================
    let ntt_regimes: &[(u64, usize)] = &[
        (251, 64),
        (509, 128),
        (1021, 256),
        (2039, 512),
        (4093, 1024),
    ];
    let batch_sizes = [16usize, 64, 256, 512];
    let _ = writeln!(json, "  \"track2_r3_l1_ntt_rem_tree_crossover\": {{");
    let _ = writeln!(json, "    \"ntt_prime_1\": {NTT_P1},");
    let _ = writeln!(json, "    \"ntt_prime_2\": {NTT_P2},");
    let _ = writeln!(
        json,
        "    \"ntt_poly_mul_threshold\": {NTT_POLY_MUL_THRESHOLD},"
    );
    let _ = writeln!(
        json,
        "    \"ntt_div_rem_threshold\": {NTT_DIV_REM_THRESHOLD},"
    );
    let _ = writeln!(json, "    \"rows\": [");
    let mut all_ntt_rows = Vec::new();
    for &(p, fb_target) in ntt_regimes {
        let curve = select_general_ordinary_curve_with_min_fb(p, 0x4E54_5400 ^ p, fb_target);
        let rows =
            sweep_ntt_rem_tree_crossover(&curve, fb_target, 0x55AA_0000 ^ p, 512, &batch_sizes);
        for row in rows {
            assert!(
                row.exact_100pct_parity,
                "100% 3-way classification parity failed at p={}, |B|={}, M={}",
                row.p, row.fb_size, row.batch_size_m
            );
            all_ntt_rows.push(row);
        }
    }
    for (idx, row) in all_ntt_rows.iter().enumerate() {
        let sp_vs_frob =
            row.frozen_ferrari_zerocz_fpm_per_cand / row.ntt_tree_fpm_per_cand.max(1e-9);
        let comma = if idx + 1 < all_ntt_rows.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(json, "      {{");
        let _ = writeln!(json, "        \"p\": {},", row.p);
        let _ = writeln!(json, "        \"fb_size\": {},", row.fb_size);
        let _ = writeln!(json, "        \"batch_size_m\": {},", row.batch_size_m);
        let _ = writeln!(json, "        \"candidates\": {},", row.candidates);
        let _ = writeln!(json, "        \"count_0lp\": {},", row.count_0lp);
        let _ = writeln!(json, "        \"count_deg1_1lp\": {},", row.count_deg1_1lp);
        let _ = writeln!(json, "        \"count_deg1_2lp\": {},", row.count_deg1_2lp);
        let _ = writeln!(json, "        \"count_quad_1lp\": {},", row.count_quad_1lp);
        let _ = writeln!(
            json,
            "        \"exact_100pct_parity\": {},",
            row.exact_100pct_parity
        );
        let _ = writeln!(
            json,
            "        \"ntt_tree_fpm_per_cand\": {:.2},",
            row.ntt_tree_fpm_per_cand
        );
        let _ = writeln!(
            json,
            "        \"frozen_schoolbook_tree_fpm_per_cand\": {:.2},",
            row.frozen_schoolbook_tree_fpm_per_cand
        );
        let _ = writeln!(
            json,
            "        \"frozen_ferrari_zerocz_fpm_per_cand\": {:.2},",
            row.frozen_ferrari_zerocz_fpm_per_cand
        );
        let _ = writeln!(
            json,
            "        \"speedup_vs_schoolbook\": {:.3},",
            row.speedup_vs_schoolbook
        );
        let _ = writeln!(
            json,
            "        \"speedup_vs_frobenius_zerocz\": {:.3}",
            sp_vs_frob
        );
        let _ = writeln!(json, "      }}{comma}");
    }
    let _ = writeln!(json, "    ]");
    let _ = writeln!(json, "  }},");

    // =========================================================================
    // Track 3: Lead R3-L3 Node-Anchored & Pointed-Line Phi_4 2-Nodal Quintic Ladder
    // =========================================================================
    let phi4_primes = [131u64, 181, 251, 331, 509];
    let _ = writeln!(json, "  \"track3_r3_l3_phi4_nodal_quintic_ladder\": [");
    for (p_idx, &p) in phi4_primes.iter().enumerate() {
        let mut p_ops = OpCounter::default();
        let tab = FieldTables::build(p, &mut p_ops);
        let mut chosen = None;

        'select_phi4: for min_nodes in [2usize, 1usize] {
            for stry in 0..48u64 {
                let Ok(model) = build_certified_phi4_nodal_quintic_model(
                    p,
                    0x5150_0000 + p + stry * 17,
                    min_nodes,
                    &mut p_ops,
                ) else {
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
                let min_phi_r = if p <= 181 { 1_000_000 } else { 5_000_000 };
                if r < min_phi_r || validate_subgroup_order_nonspecial(p, jac_order, r).is_err() {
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

                // Certify all 5 seeds solve cleanly on both Frozen-R2 Phi_4 and R3-L3 Nodal Phi_4:
                let all_ok = (0..seeds_per_rung).all(|s| {
                    let d_pr = rung_secret(r, s, p);
                    let d2_pr = model.odd_curve.scalar_mul(&d1, d_pr, &mut p_ops);
                    let sd_pr = 0x8180_0000 ^ (p << 8) ^ (s as u64);
                    solve_frozen_r2_phi4_quintic_diem_ic(&model, &d1, &d2_pr, r, sd_pr, 3).is_some()
                        && solve_r3_l3_phi4_nodal_sieve_ic(&model, &d1, &d2_pr, r, sd_pr, 3)
                            .is_some()
                });
                if all_ok {
                    chosen = Some((model, jac_order, r, d1));
                    break 'select_phi4;
                }
            }
        }
        let (model, jac_order, r, d1) =
            chosen.unwrap_or_else(|| panic!("failed to select Phi_4 nodal rung at p={p}"));

        let prof = profile_plane_quintic_pencil_smoothness(&model);

        let mut r3_phi_tot = Vec::with_capacity(seeds_per_rung);
        let mut r3_phi_set = Vec::with_capacity(seeds_per_rung);
        let mut r3_phi_rel = Vec::with_capacity(seeds_per_rung);
        let mut r3_phi_la = Vec::with_capacity(seeds_per_rung);
        let mut r2_phi_tot = Vec::with_capacity(seeds_per_rung);
        let mut r2_phi_set = Vec::with_capacity(seeds_per_rung);
        let mut r2_phi_rel = Vec::with_capacity(seeds_per_rung);
        let mut r2_phi_la = Vec::with_capacity(seeds_per_rung);
        let mut r3_even_tot = Vec::with_capacity(seeds_per_rung);
        let mut r3_odd_bw_tot = Vec::with_capacity(seeds_per_rung);

        let mut plane_fb_size = 0usize;
        let mut plane_fb_ratio = 0.0f64;
        let mut nodes_used = 0usize;
        let mut node_deg3_rels = 0usize;
        let mut pointed_deg4_rels = 0usize;

        for s in 0..seeds_per_rung {
            let d_true = rung_secret(r, s, p);
            let d2 = model.odd_curve.scalar_mul(&d1, d_true, &mut p_ops);
            let s_seed = 0x8180_0000 ^ (p << 8) ^ (s as u64);

            let r3_res = solve_r3_l3_phi4_nodal_sieve_ic(&model, &d1, &d2, r, s_seed, 3)
                .expect("R3-L3 nodal Phi_4 solve succeeded");
            assert!(r3_res.verified && r3_res.d_hat == d_true);
            assert!(r3_res.fb_over_sqrt_r < 0.5);
            assert!(r3_res.node_deg3_rels > 0);
            total_verified_dlps += 1;

            plane_fb_size = r3_res.plane_fb_size;
            plane_fb_ratio = r3_res.fb_over_sqrt_r;
            nodes_used = r3_res.rational_nodes_used;
            node_deg3_rels = r3_res.node_deg3_rels;
            pointed_deg4_rels = r3_res.pointed_deg4_rels;

            r3_phi_tot.push(r3_res.total_ops.fpm());
            r3_phi_set.push(r3_res.setup_ops.fpm());
            r3_phi_rel.push(r3_res.relation_ops.fpm());
            r3_phi_la.push(r3_res.la_ops.fpm());

            let r2_res = solve_frozen_r2_phi4_quintic_diem_ic(&model, &d1, &d2, r, s_seed, 3)
                .expect("Frozen-R2 Phi_4 Diem 2LP solve succeeded");
            assert!(r2_res.verified && r2_res.d_hat == d_true);
            total_verified_dlps += 1;

            r2_phi_tot.push(r2_res.total_ops.fpm());
            r2_phi_set.push(r2_res.setup_ops.fpm());
            r2_phi_rel.push(r2_res.relation_ops.fpm());
            r2_phi_la.push(r2_res.la_ops.fpm());

            let ev_res = solve_pure_ic_r3(
                PureIcSolverArm::R3L2FusedSplitEvenGray,
                &model.odd_curve,
                &d1,
                &d2,
                Some(r),
                s_seed,
            )
            .expect("R3-L2 FusedSplitEvenGray on Phi_4 odd_curve");
            assert_eq!(ev_res.d_hat, d_true);
            total_verified_dlps += 1;
            r3_even_tot.push(ev_res.total_ops.fpm());

            let bw_res = solve_pure_ic_r3(
                PureIcSolverArm::R3L4OddGrayBlockWiedemann,
                &model.odd_curve,
                &d1,
                &d2,
                Some(r),
                s_seed,
            )
            .expect("R3-L4 OddGray-BW4 on Phi_4 odd_curve");
            assert_eq!(bw_res.d_hat, d_true);
            total_verified_dlps += 1;
            r3_odd_bw_tot.push(bw_res.total_ops.fpm());
        }

        let m_r3_phi = mean_u64(&r3_phi_tot);
        let m_r2_phi = mean_u64(&r2_phi_tot);
        let m_r3_ev = mean_u64(&r3_even_tot);
        let m_r3_bw = mean_u64(&r3_odd_bw_tot);

        let p_comma = if p_idx + 1 < phi4_primes.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(json, "    {{");
        let _ = writeln!(json, "      \"p\": {p},");
        let _ = writeln!(
            json,
            "      \"cubic_j_invariant\": {},",
            model.cubic_j_invariant
        );
        let _ = writeln!(json, "      \"quartic_rank\": {},", model.quartic_rank);
        let _ = writeln!(json, "      \"quintic_rank\": {},", model.quintic_rank);
        let _ = writeln!(json, "      \"jacobian_order\": \"{jac_order}\",");
        let _ = writeln!(json, "      \"subgroup_r\": \"{r}\",");
        let _ = writeln!(json, "      \"r_bits\": {},", bits_u128(r));
        let _ = writeln!(json, "      \"rational_nodes_used\": {nodes_used},");
        let _ = writeln!(json, "      \"plane_fb_size\": {plane_fb_size},");
        let _ = writeln!(json, "      \"fb_over_sqrt_r\": {plane_fb_ratio:.6},");
        let _ = writeln!(json, "      \"seeds\": {seeds_per_rung},");
        let _ = writeln!(
            json,
            "      \"node_deg3_split_rate\": {:.4},",
            prof.node_split_rate
        );
        let _ = writeln!(
            json,
            "      \"pointed_deg4_split_rate\": {:.4},",
            prof.pointed_split_rate
        );
        let _ = writeln!(
            json,
            "      \"node_vs_pointed_yield_ratio\": {:.3},",
            prof.node_vs_pointed_yield_ratio
        );
        let _ = writeln!(
            json,
            "      \"node_vs_unpointed_1_over_120_ratio\": {:.3},",
            prof.node_vs_unpointed_1_over_120_ratio
        );
        let _ = writeln!(json, "      \"node_deg3_rels_sample\": {node_deg3_rels},");
        let _ = writeln!(
            json,
            "      \"pointed_deg4_rels_sample\": {pointed_deg4_rels},"
        );
        let _ = writeln!(json, "      \"r3_l3_nodal_mean_total_fpm\": {m_r3_phi:.2},");
        let _ = writeln!(
            json,
            "      \"r3_l3_nodal_mean_setup_fpm\": {:.2},",
            mean_u64(&r3_phi_set)
        );
        let _ = writeln!(
            json,
            "      \"r3_l3_nodal_mean_relation_fpm\": {:.2},",
            mean_u64(&r3_phi_rel)
        );
        let _ = writeln!(
            json,
            "      \"r3_l3_nodal_mean_la_fpm\": {:.2},",
            mean_u64(&r3_phi_la)
        );
        let _ = writeln!(
            json,
            "      \"frozen_r2_phi4_mean_total_fpm\": {m_r2_phi:.2},"
        );
        let _ = writeln!(
            json,
            "      \"frozen_r2_phi4_mean_setup_fpm\": {:.2},",
            mean_u64(&r2_phi_set)
        );
        let _ = writeln!(
            json,
            "      \"frozen_r2_phi4_mean_relation_fpm\": {:.2},",
            mean_u64(&r2_phi_rel)
        );
        let _ = writeln!(
            json,
            "      \"frozen_r2_phi4_mean_la_fpm\": {:.2},",
            mean_u64(&r2_phi_la)
        );
        let _ = writeln!(
            json,
            "      \"r3_l2_split_even_gray_mean_total_fpm\": {m_r3_ev:.2},"
        );
        let _ = writeln!(
            json,
            "      \"r3_l4_odd_gray_bw4_mean_total_fpm\": {m_r3_bw:.2},"
        );
        let _ = writeln!(
            json,
            "      \"speedup_vs_frozen_r2_phi4\": {:.3}",
            m_r2_phi / m_r3_phi.max(1.0)
        );
        let _ = writeln!(json, "    }}{p_comma}");
    }
    let _ = writeln!(json, "  ],");

    // =========================================================================
    // Track 4A: Lead R3-L4 Block Wiedemann (b=4) vs Frozen-R2 Scalar Wiedemann
    // =========================================================================
    let _ = writeln!(
        json,
        "  \"track4a_r3_l4_block_vs_scalar_wiedemann_identical_matrix\": ["
    );
    for (r_idx, &(p, min_r)) in main_rungs.iter().enumerate() {
        let rung = select_general_ordinary_rung(p, 0x5233_0000 ^ p, min_r);
        let cmp = benchmark_block4_vs_scalar_on_real_jac(
            &rung.curve,
            &rung.generator,
            rung.r,
            0x4257_0000 ^ p,
            3,
        )
        .expect("Block4 vs Scalar Wiedemann comparison succeeded");
        assert!(cmp.exact_log_vector_parity);

        let comma = if r_idx + 1 < main_rungs.len() {
            ","
        } else {
            ""
        };
        let _ = writeln!(json, "    {{");
        let _ = writeln!(json, "      \"p\": {p},");
        let _ = writeln!(json, "      \"subgroup_r\": \"{}\",", rung.r);
        let _ = writeln!(json, "      \"active_rows\": {},", cmp.active_rows);
        let _ = writeln!(json, "      \"active_cols\": {},", cmp.active_cols);
        let _ = writeln!(json, "      \"total_nnz\": {},", cmp.total_nnz);
        let _ = writeln!(
            json,
            "      \"scalar_krylov_passes\": {},",
            cmp.scalar_krylov_passes
        );
        let _ = writeln!(
            json,
            "      \"scalar_total_passes\": {},",
            cmp.scalar_total_passes
        );
        let _ = writeln!(json, "      \"scalar_la_fpm\": {},", cmp.scalar_fpm);
        let _ = writeln!(
            json,
            "      \"block4_krylov_passes\": {},",
            cmp.block4_krylov_passes
        );
        let _ = writeln!(
            json,
            "      \"block4_total_passes\": {},",
            cmp.block4_total_passes
        );
        let _ = writeln!(json, "      \"block4_la_fpm\": {},", cmp.block4_fpm);
        let _ = writeln!(
            json,
            "      \"spmv_pass_reduction_ratio\": {:.3},",
            cmp.spmv_pass_reduction_ratio
        );
        let _ = writeln!(
            json,
            "      \"la_fpm_speedup_ratio\": {:.3},",
            cmp.fpm_speedup_ratio
        );
        let _ = writeln!(
            json,
            "      \"exact_log_vector_parity\": {}",
            cmp.exact_log_vector_parity
        );
        let _ = writeln!(json, "    }}{comma}");
    }
    let _ = writeln!(json, "  ],");

    // =========================================================================
    // Track 4B: Lead R3-L4 Order-Free (r = None) Multi-Target (K in {1, 4, 16})
    // =========================================================================
    let mt_rungs: &[(u64, u128)] = &[
        (83, 250_000),
        (131, 1_000_000),
        (251, 5_000_000),
        (509, 25_000_000),
    ];
    let k_values = [1usize, 4, 16];
    let _ = writeln!(
        json,
        "  \"track4b_r3_l4_order_free_multi_target_amortization\": ["
    );
    let mut mt_rows_written = 0usize;
    let total_mt_rows = mt_rungs.len() * k_values.len();
    for &(p, min_r) in mt_rungs {
        let rung = select_general_ordinary_rung(p, 0x5233_0000 ^ p, min_r);
        let mut rng = Rng64::new(0x4D54_3136_0000 ^ p);
        let mut ops = OpCounter::default();
        let mut secrets = Vec::with_capacity(16);
        let mut targets = Vec::with_capacity(16);
        for i in 0..16 {
            let sk = 2 + rng.gen_range_u128(rung.r - 3) + (i as u128 % 3);
            let sk_mod = sk % rung.r;
            secrets.push(sk_mod);
            targets.push(rung.curve.scalar_mul(&rung.generator, sk_mod, &mut ops));
        }

        let mut k1_amortized = 0.0f64;
        for &k in &k_values {
            let rep = solve_r3_l4_order_free_multi_target_ic(
                &rung.curve,
                &rung.generator,
                &targets[..k],
                None,
                0x9900_0000 ^ p,
            )
            .unwrap_or_else(|| panic!("Order-Free Multi-Target failed at p={p}, K={k}"));
            assert!(rep.all_verified);
            assert_eq!(rep.order_discovered_via_crt, rung.r);
            assert_eq!(rep.d_hats, &secrets[..k]);
            total_verified_dlps += k;

            if k == 1 {
                k1_amortized = rep.amortized_fpm_per_target;
            }
            let gain_vs_k1 = k1_amortized / rep.amortized_fpm_per_target.max(1.0);

            mt_rows_written += 1;
            let comma = if mt_rows_written < total_mt_rows {
                ","
            } else {
                ""
            };
            let _ = writeln!(json, "    {{");
            let _ = writeln!(json, "      \"p\": {p},");
            let _ = writeln!(json, "      \"num_targets_k\": {k},");
            let _ = writeln!(
                json,
                "      \"order_discovered_via_crt\": \"{}\",",
                rep.order_discovered_via_crt
            );
            let _ = writeln!(json, "      \"fb_size\": {},", rep.fb_size);
            let _ = writeln!(json, "      \"fb_over_sqrt_r\": {:.6},", rep.fb_over_sqrt_r);
            let _ = writeln!(json, "      \"active_la_cols\": {},", rep.active_la_cols);
            let _ = writeln!(
                json,
                "      \"block4_spmv_passes\": {},",
                rep.block4_spmv_passes
            );
            let _ = writeln!(json, "      \"setup_fpm\": {},", rep.setup_ops.fpm());
            let _ = writeln!(
                json,
                "      \"cold_sieve_and_anchor_fpm\": {},",
                rep.cold_hom_and_anchor_ops.fpm()
            );
            let _ = writeln!(
                json,
                "      \"cold_crt_and_block_la_fpm\": {},",
                rep.cold_crt_and_block_la_ops.fpm()
            );
            let _ = writeln!(
                json,
                "      \"target_descent_total_fpm\": {},",
                rep.target_descent_ops.fpm()
            );
            let _ = writeln!(json, "      \"verify_fpm\": {},", rep.verify_ops.fpm());
            let _ = writeln!(json, "      \"total_fpm\": {},", rep.total_ops.fpm());
            let _ = writeln!(
                json,
                "      \"amortized_fpm_per_target\": {:.2},",
                rep.amortized_fpm_per_target
            );
            let _ = writeln!(json, "      \"amortization_gain_vs_k1\": {gain_vs_k1:.3}");
            let _ = writeln!(json, "    }}{comma}");
        }
    }
    let _ = writeln!(json, "  ],");

    // =========================================================================
    // Track 5: Independent-Seed Paired A/A Control, Negative Controls, & Replay
    // =========================================================================
    let aa_rung = select_general_ordinary_rung(131, 0x5233_0000 ^ 131, 1_000_000);
    let mut aa_ops = OpCounter::default();
    let mut aa_group_a = Vec::with_capacity(seeds_per_rung);
    let mut aa_group_b = Vec::with_capacity(seeds_per_rung);
    for s in 0..seeds_per_rung {
        let d_true = rung_secret(aa_rung.r, s, 131);
        let d2 = aa_rung
            .curve
            .scalar_mul(&aa_rung.generator, d_true, &mut aa_ops);
        // Two genuinely distinct solver seed groups on the exact same target instances:
        let rep_a = solve_pure_ic_r3(
            PureIcSolverArm::R3L2FusedSplitEvenGray,
            &aa_rung.curve,
            &aa_rung.generator,
            &d2,
            Some(aa_rung.r),
            0xAA11_0000 + (s as u64),
        )
        .expect("A/A group A solved");
        let rep_b = solve_pure_ic_r3(
            PureIcSolverArm::R3L2FusedSplitEvenGray,
            &aa_rung.curve,
            &aa_rung.generator,
            &d2,
            Some(aa_rung.r),
            0xBB22_0000 + (s as u64) * 37,
        )
        .expect("A/A group B solved");
        assert_eq!(rep_a.d_hat, d_true);
        assert_eq!(rep_b.d_hat, d_true);
        total_verified_dlps += 2;
        aa_group_a.push(rep_a.total_ops.fpm());
        aa_group_b.push(rep_b.total_ops.fpm());
    }
    let aa_mean_a = mean_u64(&aa_group_a);
    let aa_mean_b = mean_u64(&aa_group_b);
    let aa_ratio = aa_mean_a / aa_mean_b.max(1.0);
    let aa_rel_diff_pct = ((aa_mean_a - aa_mean_b).abs() / aa_mean_b.max(1.0)) * 100.0;

    // Negative controls (`4/4` rejected):
    let mut neg_rejected = 0usize;
    let d2_neg = aa_rung
        .curve
        .scalar_mul(&aa_rung.generator, 42, &mut aa_ops);
    if solve_pure_ic_r3(
        PureIcSolverArm::R3L2FusedSplitEvenGray,
        &aa_rung.curve,
        &Div4::IDENTITY,
        &d2_neg,
        Some(aa_rung.r),
        777,
    )
    .is_none()
    {
        neg_rejected += 1;
    }
    let mut bad_div = d2_neg;
    bad_div.v[0] = (bad_div.v[0] + 1) % aa_rung.curve.p();
    if solve_pure_ic_r3(
        PureIcSolverArm::R3L2FusedSplitEvenGray,
        &aa_rung.curve,
        &aa_rung.generator,
        &bad_div,
        Some(aa_rung.r),
        777,
    )
    .is_none()
    {
        neg_rejected += 1;
    }
    if solve_pure_ic_r3(
        PureIcSolverArm::R3L2FusedSplitEvenGray,
        &aa_rung.curve,
        &aa_rung.generator,
        &d2_neg,
        Some(aa_rung.r + 2),
        777,
    )
    .is_none()
    {
        neg_rejected += 1;
    }
    if solve_r3_l4_order_free_multi_target_ic(&aa_rung.curve, &aa_rung.generator, &[], None, 777)
        .is_none()
    {
        neg_rejected += 1;
    }
    assert_eq!(neg_rejected, 4);

    // Identical-seed bitwise deterministic replay across all 4 Round-3 leads:
    let mut replay_passed = 0usize;
    for arm in [
        PureIcSolverArm::R3L1NttRemTree,
        PureIcSolverArm::R3L2FusedSplitEvenGray,
        PureIcSolverArm::R3L4OddGrayBlockWiedemann,
        PureIcSolverArm::R3L4OrderFreeFullKernel,
    ] {
        let r_arg = if arm == PureIcSolverArm::R3L4OrderFreeFullKernel {
            None
        } else {
            Some(aa_rung.r)
        };
        let r1 = solve_pure_ic_r3(
            arm,
            &aa_rung.curve,
            &aa_rung.generator,
            &d2_neg,
            r_arg,
            0x5245_504C,
        )
        .expect("replay run 1");
        let r2 = solve_pure_ic_r3(
            arm,
            &aa_rung.curve,
            &aa_rung.generator,
            &d2_neg,
            r_arg,
            0x5245_504C,
        )
        .expect("replay run 2");
        assert_eq!(r1.d_hat, 42);
        assert_eq!(r1.d_hat, r2.d_hat);
        assert_eq!(r1.total_ops, r2.total_ops);
        assert_eq!(r1.relation_ops, r2.relation_ops);
        assert_eq!(r1.la_ops, r2.la_ops);
        replay_passed += 1;
        total_verified_dlps += 2;
    }
    assert_eq!(replay_passed, 4);

    let _ = writeln!(json, "  \"track5_controls_and_replay\": {{");
    let _ = writeln!(json, "    \"aa_control_p\": 131,");
    let _ = writeln!(
        json,
        "    \"aa_control_arm\": \"R3-L2-FusedSplitEvenGray-IC\","
    );
    let _ = writeln!(json, "    \"aa_control_pairs\": {seeds_per_rung},");
    let _ = writeln!(
        json,
        "    \"aa_independent_seed_group_a_mean_fpm\": {aa_mean_a:.2},"
    );
    let _ = writeln!(
        json,
        "    \"aa_independent_seed_group_b_mean_fpm\": {aa_mean_b:.2},"
    );
    let _ = writeln!(
        json,
        "    \"aa_independent_seed_mean_ratio\": {aa_ratio:.4},"
    );
    let _ = writeln!(
        json,
        "    \"aa_independent_seed_rel_diff_pct\": {aa_rel_diff_pct:.2},"
    );
    let _ = writeln!(json, "    \"negative_controls_rejected\": {neg_rejected},");
    let _ = writeln!(json, "    \"negative_controls_total\": 4,");
    let _ = writeln!(
        json,
        "    \"deterministic_replay_arms_verified\": {replay_passed},"
    );
    let _ = writeln!(json, "    \"deterministic_replay_exact\": true,");
    let _ = writeln!(
        json,
        "    \"total_verified_coordinate_only_dlp_solves\": {total_verified_dlps}"
    );
    let _ = writeln!(json, "  }}");
    let _ = writeln!(json, "}}");

    json
}

fn main() {
    let out_path = parse_out_path();
    let json = build_campaign_json();
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create receipts output directory");
        }
    }
    fs::write(&out_path, json.as_bytes()).expect("write deterministic campaign JSON");
}

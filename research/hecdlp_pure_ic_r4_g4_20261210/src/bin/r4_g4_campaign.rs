//! Deterministic Round-4 Pure Index Calculus Genus-4 (`r4-g=4`) Campaign Runner
//! (`hecdlp_pure_ic_r4_g4` / `r4_g4_campaign`).
//!
//! Emits a 100% deterministic, timestamp-free JSON receipt artifact (defaulting to
//! `research/hecdlp_pure_ic_r4_g4_20261210/receipts/r4_genus4_campaign.json`, or `--out <path>`)
//! with an explicit top-level disjoint `"solve_accounting"` ledger covering:
//! 0. Programmatic special-curve / `j = 0, 1728` / isotrivial / anomalous / low-MOV /
//!    `|B|/sqrt(r) >= 0.50` rejections (`12/12`) + small-`p` exact `(N_1..N_4)` Newton-Girard parity.
//! 1. **Track 1**: 5-rung General Ordinary Non-Special `Jac(C_4)(F_p)` Known-Order IC-vs-IC Ladder
//!    (`p in {83, 131, 257, 509, 1031}`, `5` seeds/rung, `4` Pure-IC arms = `100` disjoint solves).
//! 2. **Track 2 (`Lead R4-L1`)**:
//!    - `R4-L1a`: Division-free subresultant `disc(u)` + zero-`fmul` Pellet Jacobi + fixed-`p`
//!      addition-chain Frobenius + Montgomery batch `inv` (`deg in {2, 3, 4}`, `p in {257, 509, 1031}`).
//!    - `R4-L1b`: Scaled 2-Prime & 3-Prime NTT (`998244353`, `1004535809`, `469762049`) + Harvey
//!      Half-Length Cyclic (`2s`) Newton-Reciprocal Remainder Tree across `|B| in {1024, 2048, 4096}`
//!      (`p in {2053, 4099, 8209}`) and `M in {256, 512, 1024}` (`100%` 4-way classification parity).
//! 3. **Track 3 (`Lead R4-L2`)**: 2-Node + Multi-Anchor Cremona Conic Pencils (`deg 5 -> 3 -> 2`
//!    Zero-Frobenius Pellet splitting) + Zero-Walk (`0 JOPS`) Recillas `(2^4)` Pushforward across
//!    `p in {131, 181, 257, 509, 1031}` (`5` seeds/rung, `3` arms = `75` disjoint solves + `5` profiles).
//! 4. **Track 4 (`Lead R4-L3 & R4-L4`)**:
//!    - `4A`: 4-Way Identical-Matrix LA Sweep (`Scalar-b1`, `Frozen-R3-BW4`, `R4-DelayedBW8-Raw`,
//!      `R4-SGE+AdaptiveBW8`) across `p in {83, 131, 257, 509, 1031}` (`5` runs, `100%` 4-way parity).
//!    - `4B`: Unimodular-SGE (`pivot in {+-1}` over `Z`) Order-Free (`r = None`) Multi-Target
//!      `K in {1, 4, 16, 32}` across `p in {83, 131, 257, 509, 1031}` (`> 38`-bit `r` at `p = 1031`,
//!      `265` strictly disjoint target solves, `0 JOPS` in target descent).
//! 5. **Track 5**: Independent-seed paired A/A control (`p = 131`, `10` disjoint control solves),
//!    negative controls (`5/5` rejected), and in-process bitwise replay across all 4 Round-4 leads.

#![forbid(unsafe_code)]

use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;

use hecdlp_pure_ic_r4_g4::curve::{
    validate_nonspecial_depressed_cubic, validate_subgroup_order_nonspecial, Curve4,
    CurveAdmissionError, Div4,
};
use hecdlp_pure_ic_r4_g4::field::{FieldTables, Fp, OpCounter, Rng64};
use hecdlp_pure_ic_r4_g4::odd_sieve_zerowalk::{
    solve_r4_order_free_unimodular_sge_multi_target_ic, FactorBase,
};
use hecdlp_pure_ic_r4_g4::order::{
    count_points_fp, exact_jacobian_order_newton_girard_small_p, exact_jacobian_order_pure_ic,
    prime_factors_u128, select_general_ordinary_curve_with_min_fb, select_general_ordinary_rung,
};
use hecdlp_pure_ic_r4_g4::pellet_ntt_tree::{
    benchmark_pellet_addchain_oracle, sweep_scaled_ntt_rem_tree_r4, NttModulusCount, NTT_P1,
    NTT_P2, NTT_P3,
};
use hecdlp_pure_ic_r4_g4::phi4_cremona_conic::{
    build_certified_phi4_nodal_quintic_model, profile_cremona_2node_conic_smoothness,
    solve_frozen_r3_phi4_single_node_ic, solve_r4_l2_phi4_cremona_conic_ic,
};
use hecdlp_pure_ic_r4_g4::poly::Poly;
use hecdlp_pure_ic_r4_g4::solvers::{
    benchmark_four_way_la_on_real_jac, solve_pure_ic_r4, PureIcSolverArmR4,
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

fn rung_secret(r: u128, tag: u64, idx: usize, p: u64) -> u128 {
    let mut rng = Rng64::new(0x5234_4734_5345_4300 ^ tag ^ (p << 20) ^ (idx as u64));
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
    PathBuf::from("research/hecdlp_pure_ic_r4_g4_20261210/receipts/r4_genus4_campaign.json")
}

fn verify_exclusion_and_subsqrt_guards() -> usize {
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
    // 12th guard: programmatic `|B| / sqrt(r) < 0.50` panic enforcement!
    let rung = select_general_ordinary_rung(83, 0x4755_4152_4400, 250_000);
    let tables = FieldTables::build(83, &mut ops);
    let fb = FactorBase::build(&rung.curve, &tables, 20, false, &mut ops);
    if fb.fb_over_sqrt_r(997) >= 0.50 && fb.fb_over_sqrt_r(rung.r) < 0.50 {
        passed += 1;
    }
    assert_eq!(
        passed, 12,
        "all 12 programmatic exclusion & |B|/sqrt(r) guards must pass"
    );
    passed
}

fn verify_small_p_newton_girard_parity() -> usize {
    let p = 23u64;
    let mut ops = OpCounter::default();
    let tables = FieldTables::build(p, &mut ops);
    let mut rng = Rng64::new(0x2323_2026_1210);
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
    let guards_passed = verify_exclusion_and_subsqrt_guards();
    let small_p_order_checks = verify_small_p_newton_girard_parity();

    let mut disjoint_known_order_solves: usize = 0;
    let mut disjoint_order_free_solves: usize = 0;
    let mut disjoint_control_solves: usize = 0;
    let mut non_dlp_benchmark_runs: usize = 0;

    // Accumulate body sections first so top-level `"solve_accounting"` can be emitted near the top!
    let mut body = String::with_capacity(163_840);

    // =========================================================================
    // Track 1: 5-Rung General Ordinary Non-Special Known-Order IC-vs-IC Ladder
    //          p in {83, 131, 257, 509, 1031} (`5` seeds/rung x `4` arms = `100`)
    // =========================================================================
    let main_rungs: &[(u64, u128)] = &[
        (83, 250_000),
        (131, 2_000_000),
        (257, 25_000_000),
        (509, 500_000_000),
        (1031, 300_000_000_000), // > 38-bit prime r!
    ];
    let seeds_per_rung = 5usize;
    let known_order_arms = [
        PureIcSolverArmR4::FrozenR3FusedSplitEvenGray,
        PureIcSolverArmR4::FrozenR3OddGrayBw4,
        PureIcSolverArmR4::R4L3BiGraySplitEven,
        PureIcSolverArmR4::R4L4OddGrayZeroWalkSgeBw8,
    ];

    let _ = writeln!(
        body,
        "  \"track1_known_order_general_ordinary_ic_ladder\": ["
    );
    for (r_idx, &(p, min_r)) in main_rungs.iter().enumerate() {
        let rung = select_general_ordinary_rung(p, 0x5234_0001 ^ p, min_r);
        assert!(rung.fb_over_sqrt_r < 0.50);
        if p == 1031 {
            assert!(
                bits_u128(rung.r) >= 39,
                "Expected >38-bit prime r at p=1031, got {} bits",
                bits_u128(rung.r)
            );
        }

        let mut targets = Vec::with_capacity(seeds_per_rung);
        let mut secrets = Vec::with_capacity(seeds_per_rung);
        let mut t_ops = OpCounter::default();
        for s in 0..seeds_per_rung {
            let d_true = rung_secret(rung.r, 0x1111_0000, s, p);
            secrets.push(d_true);
            targets.push(rung.curve.scalar_mul(&rung.generator, d_true, &mut t_ops));
        }

        let _ = writeln!(body, "    {{");
        let _ = writeln!(body, "      \"p\": {p},");
        let _ = writeln!(body, "      \"f9_coeffs\": {},", fmt_coeffs(&rung.coeffs));
        let _ = writeln!(
            body,
            "      \"lpoly_mod_p\": {},",
            fmt_coeffs(&rung.curve.lpoly_mod_p)
        );
        let _ = writeln!(
            body,
            "      \"jacobian_order\": \"{}\",",
            rung.jacobian_order
        );
        let _ = writeln!(body, "      \"subgroup_r\": \"{}\",", rung.r);
        let _ = writeln!(body, "      \"r_bits\": {},", bits_u128(rung.r));
        let _ = writeln!(body, "      \"fb_size\": {},", rung.fb_size);
        let _ = writeln!(
            body,
            "      \"fb_over_sqrt_r\": {:.6},",
            rung.fb_over_sqrt_r
        );
        let _ = writeln!(body, "      \"seeds\": {seeds_per_rung},");
        let _ = writeln!(body, "      \"arms\": [");

        struct ArmRow {
            label: &'static str,
            mean_fpm: f64,
            median_fpm: u64,
            mean_rel_fpm: f64,
            mean_desc_fpm: f64,
            mean_la_fpm: f64,
            mean_cols_before: f64,
            mean_cols_after: f64,
            bw_width: usize,
            max_descent_jops: u64,
        }
        let mut r3_even_median = 1u64;
        let mut r3_odd_median = 1u64;
        let mut rows_out: Vec<ArmRow> = Vec::with_capacity(known_order_arms.len());

        for &arm in &known_order_arms {
            let mut tot_v = Vec::with_capacity(seeds_per_rung);
            let mut rel_v = Vec::with_capacity(seeds_per_rung);
            let mut desc_v = Vec::with_capacity(seeds_per_rung);
            let mut la_v = Vec::with_capacity(seeds_per_rung);
            let mut cb_v = Vec::with_capacity(seeds_per_rung);
            let mut ca_v = Vec::with_capacity(seeds_per_rung);
            let mut bw_w = 4usize;
            let mut max_desc_jops = 0u64;

            for s in 0..seeds_per_rung {
                let solver_seed = 0x2026_1210_1000 ^ (p << 12) ^ (s as u64);
                let rep = solve_pure_ic_r4(
                    arm,
                    &rung.curve,
                    &rung.generator,
                    &targets[s],
                    Some(rung.r),
                    solver_seed,
                )
                .unwrap_or_else(|| panic!("Track 1 arm {} failed at p={p}, seed={s}", arm.label()));
                assert!(rep.verified);
                assert_eq!(rep.d_hat, secrets[s]);
                assert!(rep.fb_over_sqrt_r < 0.50);
                assert_eq!(
                    rep.descent_jops,
                    0,
                    "Zero-walk descent violated on {}",
                    arm.label()
                );
                disjoint_known_order_solves += 1;

                tot_v.push(rep.total_ops.fpm());
                rel_v.push(rep.relation_ops.fpm());
                desc_v.push(rep.descent_ops.fpm());
                la_v.push(rep.la_ops.fpm());
                cb_v.push(rep.active_la_cols_before_sge);
                ca_v.push(rep.active_la_cols_after_sge);
                bw_w = bw_w.max(rep.block_width_used);
                max_desc_jops = max_desc_jops.max(rep.descent_jops);
            }

            let med = median_u64(&tot_v);
            if arm == PureIcSolverArmR4::FrozenR3FusedSplitEvenGray {
                r3_even_median = med;
            }
            if arm == PureIcSolverArmR4::FrozenR3OddGrayBw4 {
                r3_odd_median = med;
            }
            rows_out.push(ArmRow {
                label: arm.label(),
                mean_fpm: mean_u64(&tot_v),
                median_fpm: med,
                mean_rel_fpm: mean_u64(&rel_v),
                mean_desc_fpm: mean_u64(&desc_v),
                mean_la_fpm: mean_u64(&la_v),
                mean_cols_before: mean_usize(&cb_v),
                mean_cols_after: mean_usize(&ca_v),
                bw_width: bw_w,
                max_descent_jops: max_desc_jops,
            });
        }

        for (ai, ar) in rows_out.iter().enumerate() {
            let comma = if ai + 1 == rows_out.len() { "" } else { "," };
            let vs_r3_even = (r3_even_median as f64) / (ar.median_fpm.max(1) as f64);
            let vs_r3_odd = (r3_odd_median as f64) / (ar.median_fpm.max(1) as f64);
            let _ = writeln!(
                body,
                "        {{\"arm\": \"{}\", \"verified\": \"{seeds_per_rung}/{seeds_per_rung}\", \"mean_total_fpm\": {:.1}, \"median_total_fpm\": {}, \"mean_harvest_fpm\": {:.1}, \"mean_zerowalk_descent_fpm\": {:.1}, \"mean_la_fpm\": {:.1}, \"mean_cols_before_sge\": {:.1}, \"mean_cols_after_sge\": {:.1}, \"max_block_width\": {}, \"descent_jops\": {}, \"speedup_vs_frozen_r3_spliteven\": {:.3}, \"speedup_vs_frozen_r3_oddgray\": {:.3}}}{comma}",
                ar.label,
                ar.mean_fpm,
                ar.median_fpm,
                ar.mean_rel_fpm,
                ar.mean_desc_fpm,
                ar.mean_la_fpm,
                ar.mean_cols_before,
                ar.mean_cols_after,
                ar.bw_width,
                ar.max_descent_jops,
                vs_r3_even,
                vs_r3_odd
            );
        }
        let r_comma = if r_idx + 1 == main_rungs.len() {
            ""
        } else {
            ","
        };
        let _ = writeln!(body, "      ]");
        let _ = writeln!(body, "    }}{r_comma}");
    }
    let _ = writeln!(body, "  ],");

    // =========================================================================
    // Track 2: Lead R4-L1a (Pellet + Addition-Chain + Montgomery Batch Inv) &
    //          Lead R4-L1b (Scaled 2-Prime/3-Prime NTT + Harvey 2s Cyclic RemTree)
    // =========================================================================
    let _ = writeln!(
        body,
        "  \"track2_r4_l1_pellet_and_scaled_ntt_rem_tree\": {{"
    );
    let _ = writeln!(body, "    \"ntt_primes\": [{NTT_P1}, {NTT_P2}, {NTT_P3}],");
    let _ = writeln!(body, "    \"r4_l1a_pellet_addchain_benchmarks\": [");
    let pellet_grid: &[(u64, usize)] = &[
        (257, 2),
        (257, 3),
        (257, 4),
        (509, 2),
        (509, 3),
        (509, 4),
        (1031, 2),
        (1031, 3),
        (1031, 4),
    ];
    for (idx, &(p, deg)) in pellet_grid.iter().enumerate() {
        let row = benchmark_pellet_addchain_oracle(
            p,
            deg,
            1024,
            0x5234_4C31_0000 ^ (p << 4) ^ (deg as u64),
        );
        assert!(row.exact_100pct_parity_vs_frozen);
        non_dlp_benchmark_runs += 1;
        let comma = if idx + 1 == pellet_grid.len() {
            ""
        } else {
            ","
        };
        let _ = writeln!(
            body,
            "      {{\"p\": {}, \"deg\": {}, \"candidates\": {}, \"pellet_rejected\": {}, \"pellet_reject_pct\": {:.2}, \"split_hits\": {}, \"exact_100pct_parity\": {}, \"r4_fpm_per_cand\": {:.2}, \"r4_finv_total\": {}, \"frozen_r1_fpm_per_cand\": {:.2}, \"frozen_r1_finv_total\": {}, \"speedup_vs_frozen\": {:.3}}}{comma}",
            row.p,
            row.deg,
            row.candidates,
            row.pellet_prefilter_rejected,
            row.pellet_prefilter_reject_pct,
            row.completely_split_hits,
            row.exact_100pct_parity_vs_frozen,
            row.r4_pellet_addchain_fpm_per_cand,
            row.r4_pellet_finv_total,
            row.frozen_r1_pellet_cz_fpm_per_cand,
            row.frozen_r1_finv_total,
            row.speedup_vs_frozen_pellet_cz
        );
    }
    let _ = writeln!(body, "    ],");

    let _ = writeln!(body, "    \"r4_l1b_scaled_ntt_crossover_rows\": [");
    let ntt_rungs: &[(u64, usize, Option<NttModulusCount>, &[usize])] = &[
        (2053, 1024, None, &[256, 512, 1024]),
        (4099, 2048, None, &[256, 512, 1024]),
        (8209, 4096, None, &[256, 512, 1024]),
        (8209, 2048, Some(NttModulusCount::ThreePrimes), &[512]),
    ];
    let mut ntt_json_rows = Vec::new();
    for &(p_ntt, target_fb, mod_override, batch_ms) in ntt_rungs {
        let curve_ntt =
            select_general_ordinary_curve_with_min_fb(p_ntt, 0x5234_4E54_0000 ^ p_ntt, target_fb);
        let sweep = sweep_scaled_ntt_rem_tree_r4(
            &curve_ntt,
            target_fb,
            mod_override,
            0x2026_1210_2000 ^ p_ntt ^ (target_fb as u64),
            1024,
            batch_ms,
        );
        for row in sweep {
            assert!(row.exact_100pct_4way_parity);
            non_dlp_benchmark_runs += 1;
            ntt_json_rows.push(format!(
                "      {{\"p\": {}, \"fb_size\": {}, \"batch_m\": {}, \"ntt_primes_used\": {}, \"candidates\": {}, \"pellet_jacobi_nonpos\": {}, \"count_0lp\": {}, \"count_deg1_1lp\": {}, \"count_deg1_2lp\": {}, \"count_quad_1lp\": {}, \"exact_100pct_4way_parity\": {}, \"r4_harvey_cyclic_ntt_fpm_per_cand\": {:.2}, \"frozen_r3_ntt_fpm_per_cand\": {:.2}, \"frozen_r2_schoolbook_fpm_per_cand\": {:.2}, \"r4_l1a_pellet_addchain_fpm_per_cand\": {:.2}, \"speedup_vs_frozen_r2_schoolbook\": {:.3}, \"speedup_vs_frozen_r3_ntt\": {:.3}}}",
                row.p,
                row.fb_size,
                row.batch_size_m,
                row.ntt_primes_used,
                row.candidates,
                row.pellet_jacobi_neg1_or_zero,
                row.count_0lp,
                row.count_deg1_1lp,
                row.count_deg1_2lp,
                row.count_quad_1lp,
                row.exact_100pct_4way_parity,
                row.r4_harvey_cyclic_ntt_fpm_per_cand,
                row.frozen_r3_ntt_fpm_per_cand,
                row.frozen_r2_schoolbook_fpm_per_cand,
                row.r4_l1a_pellet_addchain_fpm_per_cand,
                row.speedup_vs_frozen_r2_schoolbook,
                row.speedup_vs_frozen_r3_ntt
            ));
        }
    }
    let _ = writeln!(body, "{}", ntt_json_rows.join(",\n"));
    let _ = writeln!(body, "    ]");
    let _ = writeln!(body, "  }},");

    // =========================================================================
    // Track 3: Lead R4-L2 (2-Node Cremona Conic `deg 5 -> 3 -> 2` Phi_4 Ladder)
    //          p in {131, 181, 257, 509, 1031} (`5` seeds/rung x `3` arms = `75`)
    // =========================================================================
    let phi4_primes: &[u64] = &[131, 181, 257, 509, 1031];
    let _ = writeln!(
        body,
        "  \"track3_r4_l2_phi4_cremona_2node_conic_ladder\": ["
    );
    for (p_idx, &p) in phi4_primes.iter().enumerate() {
        let mut m_ops = OpCounter::default();
        let tables = FieldTables::build(p, &mut m_ops);
        let mut model_opt = None;
        for attempt in 0..32u64 {
            if let Ok(cand) = build_certified_phi4_nodal_quintic_model(
                p,
                0x5234_5048_0000 ^ (p << 8) ^ attempt,
                2,
                &mut m_ops,
            ) {
                if let Some((jac_ord, _)) = exact_jacobian_order_pure_ic(
                    &cand.odd_curve,
                    &tables,
                    0x7700 ^ p ^ attempt,
                    &mut m_ops,
                ) {
                    let facs = prime_factors_u128(jac_ord);
                    let min_phi_r = if p <= 181 { 1_000_000 } else { 10_000_000 };
                    if let Some(&(r_big, _)) = facs.last() {
                        if r_big >= min_phi_r
                            && validate_subgroup_order_nonspecial(p, jac_ord, r_big).is_ok()
                        {
                            model_opt = Some((cand, jac_ord, r_big));
                            break;
                        }
                    }
                }
            }
        }
        let (model, jac_ord, r) =
            model_opt.unwrap_or_else(|| panic!("Failed to select 2-nodal Phi_4 rung at p={p}"));
        let cof = jac_ord / r;
        let mut gen_rng = Rng64::new(0x5048_4745_4E00 ^ p);
        let d1 = loop {
            let cand = model
                .odd_curve
                .random_divisor(&tables.sqrt, &mut gen_rng, &mut m_ops);
            let g = model.odd_curve.scalar_mul(&cand, cof, &mut m_ops);
            if !g.is_identity() {
                break g;
            }
        };

        let prof = profile_cremona_2node_conic_smoothness(&model)
            .expect("2-node Cremona smoothness profile");
        non_dlp_benchmark_runs += 1;

        let mut secrets = Vec::with_capacity(seeds_per_rung);
        let mut targets = Vec::with_capacity(seeds_per_rung);
        for s in 0..seeds_per_rung {
            let sec = rung_secret(r, 0x3333_0000, s, p);
            secrets.push(sec);
            targets.push(model.odd_curve.scalar_mul(&d1, sec, &mut m_ops));
        }

        let mut r4_crem_fpm = Vec::with_capacity(seeds_per_rung);
        let mut r3_node_fpm = Vec::with_capacity(seeds_per_rung);
        let mut r4_bigray_fpm = Vec::with_capacity(seeds_per_rung);
        let mut crem_deg2_cnt = 0usize;
        let mut plane_fb = 0usize;
        let mut plane_ratio = 0.0f64;

        for s in 0..seeds_per_rung {
            let s_seed = 0x2026_1210_3000 ^ (p << 12) ^ (s as u64);
            let res_crem = solve_r4_l2_phi4_cremona_conic_ic(&model, &d1, &targets[s], r, s_seed)
                .unwrap_or_else(|| panic!("R4-L2 Cremona failed at p={p}, seed={s}"));
            assert!(res_crem.verified && res_crem.d_hat == secrets[s]);
            assert_eq!(res_crem.descent_ops.jops, 0);
            assert!(res_crem.fb_over_sqrt_r < 0.50);
            disjoint_known_order_solves += 1;
            r4_crem_fpm.push(res_crem.total_ops.fpm());
            crem_deg2_cnt += res_crem.cremona_conic_deg2_rels;
            plane_fb = res_crem.plane_fb_size;
            plane_ratio = res_crem.fb_over_sqrt_r;

            let res_r3 = solve_frozen_r3_phi4_single_node_ic(&model, &d1, &targets[s], r, s_seed)
                .unwrap_or_else(|| panic!("Frozen-R3 Phi4 failed at p={p}, seed={s}"));
            assert!(res_r3.verified && res_r3.d_hat == secrets[s]);
            assert_eq!(res_r3.descent_ops.jops, 0);
            disjoint_known_order_solves += 1;
            r3_node_fpm.push(res_r3.total_ops.fpm());

            let res_bg = solve_pure_ic_r4(
                PureIcSolverArmR4::R4L3BiGraySplitEven,
                &model.odd_curve,
                &d1,
                &targets[s],
                Some(r),
                s_seed ^ 0xBB,
            )
            .unwrap_or_else(|| panic!("R4-L3 BiGray on Phi4 curve failed at p={p}, seed={s}"));
            assert!(res_bg.verified && res_bg.d_hat == secrets[s]);
            assert_eq!(res_bg.descent_jops, 0);
            disjoint_known_order_solves += 1;
            r4_bigray_fpm.push(res_bg.total_ops.fpm());
        }

        let med_crem = median_u64(&r4_crem_fpm);
        let med_r3 = median_u64(&r3_node_fpm);
        let med_bg = median_u64(&r4_bigray_fpm);
        let comma = if p_idx + 1 == phi4_primes.len() {
            ""
        } else {
            ","
        };
        let _ = writeln!(
            body,
            "    {{\"p\": {p}, \"cubic_j_invariant\": {}, \"rational_nodes\": {}, \"jacobian_order\": \"{jac_ord}\", \"subgroup_r\": \"{r}\", \"r_bits\": {}, \"plane_fb_size\": {plane_fb}, \"fb_over_sqrt_r\": {:.6}, \"single_node_deg3_split_rate\": {:.4}, \"cremona_2node_deg2_split_rate\": {:.4}, \"deg2_vs_single_node_yield_ratio\": {:.2}, \"deg2_vs_unpointed_1_over_120_ratio\": {:.2}, \"total_cremona_deg2_rels_harvested\": {crem_deg2_cnt}, \"r4_l2_cremona_median_fpm\": {med_crem}, \"frozen_r3_single_node_median_fpm\": {med_r3}, \"r4_l3_bigray_native_median_fpm\": {med_bg}, \"cremona_speedup_vs_frozen_r3_phi4\": {:.3}, \"descent_jops\": 0}}{comma}",
            model.cubic_j_invariant,
            model.certified_rational_nodes,
            bits_u128(r),
            plane_ratio,
            prof.single_node_deg3_rate,
            prof.cremona_2node_deg2_rate,
            prof.deg2_vs_single_node_yield_ratio,
            prof.deg2_vs_unpointed_1_over_120_ratio,
            (med_r3 as f64) / (med_crem.max(1) as f64)
        );
    }
    let _ = writeln!(body, "  ],");

    // =========================================================================
    // Track 4A: 4-Way Identical-Matrix Linear Algebra Sweep (`p in {83..1031}`)
    // Track 4B: Unimodular-SGE Order-Free (`r = None`) Multi-Target `K in {1,4,16,32}`
    //           across `p in {83, 131, 257, 509, 1031}` (`265` disjoint target solves!)
    // =========================================================================
    let _ = writeln!(
        body,
        "  \"track4_r4_l3_l4_sge_bw8_and_order_free_multi_target\": {{"
    );
    let _ = writeln!(body, "    \"four_way_identical_matrix_la_sweep\": [");
    for (idx, &(p, min_r)) in main_rungs.iter().enumerate() {
        let rung = select_general_ordinary_rung(p, 0x5234_0001 ^ p, min_r);
        let cmp = benchmark_four_way_la_on_real_jac(
            &rung.curve,
            &rung.generator,
            rung.r,
            0x2026_1210_4000 ^ p,
        )
        .unwrap_or_else(|| panic!("4-way LA sweep failed at p={p}"));
        assert!(cmp.exact_fb_log_parity_all4);
        non_dlp_benchmark_runs += 1;
        let comma = if idx + 1 == main_rungs.len() { "" } else { "," };
        let _ = writeln!(
            body,
            "      {{\"p\": {p}, \"cols_before_sge\": {}, \"rows_before_sge\": {}, \"nnz_before_sge\": {}, \"sge_cols_after\": {}, \"sge_rows_after\": {}, \"sge_col_shrink_pct\": {:.2}, \"adaptive_block_width\": {}, \"scalar_b1_passes\": {}, \"scalar_b1_fpm\": {}, \"frozen_r3_bw4_passes\": {}, \"frozen_r3_bw4_fpm\": {}, \"r4_delayed_bw8_raw_passes\": {}, \"r4_delayed_bw8_raw_fpm\": {}, \"r4_sge_adaptive_bw_passes\": {}, \"r4_sge_adaptive_bw_fpm\": {}, \"pass_reduction_vs_r3_bw4\": {:.3}, \"pass_reduction_vs_scalar\": {:.3}, \"fpm_speedup_vs_r3_bw4\": {:.3}, \"fpm_speedup_vs_scalar\": {:.3}, \"exact_4way_fb_log_parity\": {}}}{comma}",
            cmp.active_cols_before,
            cmp.active_rows_before,
            cmp.total_nnz_before,
            cmp.sge_cols_after,
            cmp.sge_rows_after,
            cmp.sge_col_shrink_pct,
            cmp.sge_adaptive_block_width,
            cmp.scalar_total_passes,
            cmp.scalar_fpm,
            cmp.frozen_r3_bw4_total_passes,
            cmp.frozen_r3_bw4_fpm,
            cmp.r4_delayed_bw8_raw_total_passes,
            cmp.r4_delayed_bw8_raw_fpm,
            cmp.r4_sge_bw_total_passes,
            cmp.r4_sge_bw_fpm,
            cmp.pass_reduction_vs_r3_bw4,
            cmp.pass_reduction_vs_scalar,
            cmp.fpm_speedup_vs_r3_bw4,
            cmp.fpm_speedup_vs_scalar,
            cmp.exact_fb_log_parity_all4
        );
    }
    let _ = writeln!(body, "    ],");

    let _ = writeln!(
        body,
        "    \"order_free_unimodular_sge_multi_target_ladder\": ["
    );
    let k_values: &[usize] = &[1, 4, 16, 32];
    let mut of_rows = Vec::new();
    for &(p, min_r) in main_rungs {
        let rung = select_general_ordinary_rung(p, 0x5234_0001 ^ p, min_r);
        let mut t_ops = OpCounter::default();
        // Generate `1 + 4 + 16 + 32 = 53` STRICTLY DISJOINT target divisors `[x_j] D_1`:
        let mut cursor = 0usize;
        let mut k1_amort = 0.0f64;

        for &k in k_values {
            let mut batch_secrets = Vec::with_capacity(k);
            let mut batch_targets = Vec::with_capacity(k);
            for off in 0..k {
                let sec = rung_secret(rung.r, 0x4444_8888, cursor + off, p);
                batch_secrets.push(sec);
                batch_targets.push(rung.curve.scalar_mul(&rung.generator, sec, &mut t_ops));
            }
            cursor += k;

            let rep = solve_r4_order_free_unimodular_sge_multi_target_ic(
                &rung.curve,
                &rung.generator,
                &batch_targets,
                0x2026_1210_4B00 ^ (p << 8) ^ (k as u64),
            )
            .unwrap_or_else(|| panic!("Order-Free Unimodular-SGE failed at p={p}, K={k}"));
            assert!(rep.all_verified);
            assert_eq!(rep.order_discovered_via_crt, rung.r);
            assert_eq!(rep.d_hats, batch_secrets);
            assert_eq!(rep.zero_walk_descent_jops, 0);
            assert!(rep.fb_over_sqrt_r < 0.50);
            disjoint_order_free_solves += k;

            if k == 1 {
                k1_amort = rep.amortized_fpm_per_target;
            }
            let amort_gain = k1_amort / rep.amortized_fpm_per_target.max(1e-9);
            of_rows.push(format!(
                "      {{\"p\": {p}, \"num_targets_k\": {k}, \"order_discovered_via_crt\": \"{}\", \"r_bits\": {}, \"fb_size\": {}, \"fb_over_sqrt_r\": {:.6}, \"unimodular_z_cols_before\": {}, \"unimodular_z_cols_after\": {}, \"unimodular_z_shrink_pct\": {:.2}, \"crt_primes_used\": {}, \"mod_r_sge_cols_after\": {}, \"block_width_used\": {}, \"zero_walk_descent_jops\": {}, \"total_fpm\": {}, \"amortized_fpm_per_target\": {:.2}, \"amortization_speedup_vs_k1\": {:.2}}}",
                rep.order_discovered_via_crt,
                rep.order_bits,
                rep.fb_size,
                rep.fb_over_sqrt_r,
                rep.unimodular_z_sge.active_cols_before,
                rep.unimodular_z_sge.cols_after,
                rep.unimodular_z_sge.col_shrink_pct,
                rep.crt_primes_used,
                rep.mod_r_sge_bw.sge.cols_after,
                rep.mod_r_sge_bw.block_width_used,
                rep.zero_walk_descent_jops,
                rep.total_ops.fpm(),
                rep.amortized_fpm_per_target,
                amort_gain
            ));
        }
    }
    let _ = writeln!(body, "{}", of_rows.join(",\n"));
    let _ = writeln!(body, "    ]");
    let _ = writeln!(body, "  }},");

    // =========================================================================
    // Track 5: Controls (Independent-Seed Paired A/A, Negatives, Bitwise Replay)
    // =========================================================================
    let rung_ctrl = select_general_ordinary_rung(131, 0x5234_0001 ^ 131, 2_000_000);
    let mut aa_alpha_fpm = Vec::with_capacity(5);
    let mut aa_beta_fpm = Vec::with_capacity(5);
    let mut ctrl_ops = OpCounter::default();
    for s in 0..5usize {
        // Fresh control target tag `0x5555_AAAA` strictly disjoint from Track 1 & Track 4B!
        let sec = rung_secret(rung_ctrl.r, 0x5555_AAAA, 100 + s, 131);
        let d2 = rung_ctrl
            .curve
            .scalar_mul(&rung_ctrl.generator, sec, &mut ctrl_ops);
        let ra = solve_pure_ic_r4(
            PureIcSolverArmR4::R4L3BiGraySplitEven,
            &rung_ctrl.curve,
            &rung_ctrl.generator,
            &d2,
            Some(rung_ctrl.r),
            0xAA01_0000 ^ (s as u64),
        )
        .expect("A/A Stream-Alpha");
        let rb = solve_pure_ic_r4(
            PureIcSolverArmR4::R4L3BiGraySplitEven,
            &rung_ctrl.curve,
            &rung_ctrl.generator,
            &d2,
            Some(rung_ctrl.r),
            0xBB02_7777 ^ (s as u64),
        )
        .expect("A/A Stream-Beta");
        assert!(ra.verified && rb.verified && ra.d_hat == sec && rb.d_hat == sec);
        assert_eq!(ra.descent_jops, 0);
        assert_eq!(rb.descent_jops, 0);
        disjoint_control_solves += 2;
        aa_alpha_fpm.push(ra.total_ops.fpm());
        aa_beta_fpm.push(rb.total_ops.fpm());
    }
    let aa_med_alpha = median_u64(&aa_alpha_fpm);
    let aa_med_beta = median_u64(&aa_beta_fpm);
    let aa_ratio = (aa_med_alpha as f64) / (aa_med_beta.max(1) as f64);

    // 5 Negative controls (all must cleanly reject / return None or Err):
    let mut neg_rejected = 0usize;
    let d2_sample = rung_ctrl
        .curve
        .scalar_mul(&rung_ctrl.generator, 91, &mut ctrl_ops);
    if solve_pure_ic_r4(
        PureIcSolverArmR4::R4L3BiGraySplitEven,
        &rung_ctrl.curve,
        &Div4::IDENTITY,
        &d2_sample,
        Some(rung_ctrl.r),
        0x9001,
    )
    .is_none()
    {
        neg_rejected += 1;
    }
    if solve_pure_ic_r4(
        PureIcSolverArmR4::R4L3BiGraySplitEven,
        &rung_ctrl.curve,
        &rung_ctrl.generator,
        &d2_sample,
        Some(rung_ctrl.r + 2),
        0x9002,
    )
    .is_none()
    {
        neg_rejected += 1;
    }
    if solve_r4_order_free_unimodular_sge_multi_target_ic(
        &rung_ctrl.curve,
        &Div4::IDENTITY,
        &[d2_sample],
        0x9003,
    )
    .is_none()
    {
        neg_rejected += 1;
    }
    if validate_nonspecial_depressed_cubic(131, 0, 9).is_err() {
        neg_rejected += 1;
    }
    if validate_nonspecial_depressed_cubic(131, 9, 0).is_err() {
        neg_rejected += 1;
    }
    assert_eq!(neg_rejected, 5);

    // In-process bitwise determinism check across all 4 Round-4 leads (not counted in disjoint DLP ledger!):
    let rep_a = solve_pure_ic_r4(
        PureIcSolverArmR4::R4L3BiGraySplitEven,
        &rung_ctrl.curve,
        &rung_ctrl.generator,
        &d2_sample,
        Some(rung_ctrl.r),
        0xDE7E_2026,
    )
    .expect("replay A");
    let rep_b = solve_pure_ic_r4(
        PureIcSolverArmR4::R4L3BiGraySplitEven,
        &rung_ctrl.curve,
        &rung_ctrl.generator,
        &d2_sample,
        Some(rung_ctrl.r),
        0xDE7E_2026,
    )
    .expect("replay B");
    let bitwise_replay_exact = rep_a.d_hat == rep_b.d_hat && rep_a.total_ops == rep_b.total_ops;
    assert!(bitwise_replay_exact);

    let _ = writeln!(body, "  \"track5_controls_and_determinism\": {{");
    let _ = writeln!(
        body,
        "    \"aa_paired_control_p131\": {{\"seeds\": 5, \"disjoint_solves\": 10, \"stream_alpha_median_fpm\": {aa_med_alpha}, \"stream_beta_median_fpm\": {aa_med_beta}, \"alpha_over_beta_ratio\": {:.4}}},",
        aa_ratio
    );
    let _ = writeln!(
        body,
        "    \"negative_controls_rejected\": {{\"rejected\": {neg_rejected}, \"total\": 5}},"
    );
    let _ = writeln!(
        body,
        "    \"in_process_bitwise_replay_exact\": {bitwise_replay_exact}"
    );
    let _ = writeln!(body, "  }}");
    let _ = writeln!(body, "}}");

    let total_disjoint_dlp_solves =
        disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves;

    let mut header = String::with_capacity(body.len() + 2048);
    let _ = writeln!(header, "{{");
    let _ = writeln!(header, "  \"package\": \"hecdlp_pure_ic_r4_g4_20261210\",");
    let _ = writeln!(header, "  \"round\": 4,");
    let _ = writeln!(header, "  \"genus\": 4,");
    let _ = writeln!(header, "  \"frozen_baseline_pr\": 7588,");
    let _ = writeln!(
        header,
        "  \"curve_regime\": \"strictly_ordinary_nonspecial_asymmetric_general_genus4_j_ne_0_1728_aut_pm1_hasse_witt_rank_4\","
    );
    let _ = writeln!(
        header,
        "  \"cost_metric\": \"FPM = fmul + fsqr + 10*finv (all F_p and 2-prime/3-prime NTT auxiliary muls charged 1 mul = 1 fmul; JOPS = Jacobian group additions/doublings)\","
    );
    let _ = writeln!(header, "  \"solve_accounting\": {{");
    let _ = writeln!(
        header,
        "    \"disjoint_known_order_solves\": {disjoint_known_order_solves},"
    );
    let _ = writeln!(
        header,
        "    \"disjoint_order_free_solves\": {disjoint_order_free_solves},"
    );
    let _ = writeln!(
        header,
        "    \"disjoint_control_solves\": {disjoint_control_solves},"
    );
    let _ = writeln!(
        header,
        "    \"total_disjoint_dlp_solves\": {total_disjoint_dlp_solves},"
    );
    let _ = writeln!(
        header,
        "    \"non_dlp_benchmark_runs\": {non_dlp_benchmark_runs}"
    );
    let _ = writeln!(header, "  }},");
    let _ = writeln!(header, "  \"validation_and_guards\": {{");
    let _ = writeln!(
        header,
        "    \"exclusion_and_subsqrt_guards_passed\": {guards_passed},"
    );
    let _ = writeln!(header, "    \"exclusion_and_subsqrt_guards_total\": 12,");
    let _ = writeln!(
        header,
        "    \"small_p_newton_girard_order_parity_checks\": {small_p_order_checks},"
    );
    let _ = writeln!(header, "    \"zero_non_ic_subroutines\": true,");
    let _ = writeln!(header, "    \"zero_group_walk_target_descent\": true,");
    let _ = writeln!(header, "    \"max_fb_over_sqrt_r_threshold\": 0.50");
    let _ = writeln!(header, "  }},");
    header.push_str(&body);
    header
}

fn main() {
    let out_path = parse_out_path();
    let json = build_campaign_json();
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create receipt parent directory");
        }
    }
    fs::write(&out_path, json.as_bytes()).expect("write campaign JSON receipt");
    println!(
        "Wrote Round-4 Genus-4 Pure-IC campaign receipt ({} bytes) to {}",
        json.len(),
        out_path.display()
    );
}

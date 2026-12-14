#![forbid(unsafe_code)]
//! Genus-5 (`g = 5`) Pure Index Calculus Round-5 Campaign Binary (`r5_g5_campaign`).
//!
//! Deterministic, timestamp-free, 100% pure Rust (`#![forbid(unsafe_code)]`, zero deps).
//! Benchmarks Round-5 advances strictly IC-vs-IC against Frozen Round-4 (`PR #8104`):
//!   - Suite 1: 6-rung Hyperelliptic `Jac(C_5)` Scaling Ladder (`p in {73, 131, 257, 509, 733, 997}`)
//!     `Frozen-R4-BiGray-SGE-BW8-IC` vs `R5-L3+L4-BiGray-SignSplitBW8-IC` + OLS log-log `beta`.
//!   - Suite 2: 5-rung 5-Nodal Plane Sextic `Phi_5` Ladder (`p in {257, 509, 733, 997, 1277}`)
//!     `Frozen-R4-Phi5-AdjointConic-SGE-BW8` vs `R5-L2-Phi5-TwoHitDeg2-SignSplitBW8` vs
//!     `R5-L3+L4-BiGray-SignSplitBW8-IC` + OLS log-log `beta`.
//!   - Suite 3: 4-way Identical-Matrix LA Head-to-Head (`ScalarB1` vs `BlockB4` vs `Frozen-R4-SGE-BW8`
//!     vs `R5-SGE-SignSplitBW8`) across `p in {131, 257, 509, 733}`.
//!   - Suite 4: Order-Free (`r = None`) Unimodular `+-1` `Z`-SGE + Sign-Split `b = 8` Full-Core Kernel
//!     Multi-Target (`K in {1, 4, 16, 32}`) across `p in {73, 131, 257}`.
//!   - Suite 5: A/A Controls, Exact Deterministic Replay, 10 Negative/Special-Curve Rejections,
//!     `SignSplitCsr` Bit-Exact SpMV Parity Benchmarks, and Pellet+Frob Oracle Parity.

use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use hecdlp_pure_ic_r5_g5_20261213::block_wiedemann8::{
    apply_normal_op_signsplit_block, apply_normal_op_signsplit_scalar, RelRow, SignSplitCsr,
};
use hecdlp_pure_ic_r5_g5_20261213::curve::{
    assert_nonspecial_elliptic_or_cubic, assert_ordinary_nonspecial_curve,
    sample_ordinary_nonspecial_curve, Div5, HyperCurve5, GENUS,
};
use hecdlp_pure_ic_r5_g5_20261213::field::{
    is_prime_u128, mod_r_add, mod_r_mul, precompute_two128_mod_r, FieldTables, OpCounter,
    SplitMix64,
};
use hecdlp_pure_ic_r5_g5_20261213::kedlaya::{
    find_certified_ordinary_curve, kedlaya_jacobian_order_g5,
};
use hecdlp_pure_ic_r5_g5_20261213::pellet_ntt::{
    batch_filter_complete_split_r4_l1a, classify_single_gcd_ref, FrobeniusChain, SplitClass,
};
use hecdlp_pure_ic_r5_g5_20261213::phi5_adjoint::{
    build_certified_phi5_model_with_min_nodes, solve_phi5_r4, Phi5ResolventModel, Phi5SolverMode,
};
use hecdlp_pure_ic_r5_g5_20261213::poly::Poly;
use hecdlp_pure_ic_r5_g5_20261213::solvers::{
    build_degree1_fb, compare_la_3way_on_same_matrix, solve_hecdlp_g5_r4,
    solve_order_free_multi_target_r4, SolverArm,
};

struct CertifiedInstance {
    curve: HyperCurve5,
    jac_order: u128,
    r: u128,
    g_div: Div5,
}

struct CertifiedPhi5Instance {
    model: Phi5ResolventModel,
    jac_order: u128,
    r: u128,
    g_div: Div5,
}

fn sample_prime_generator(curve: &HyperCurve5, jac_order: u128, r: u128, seed: u64) -> Div5 {
    let p = curve.p;
    let cofactor = jac_order / r;
    let tab = FieldTables::new(p);
    let mut ops = OpCounter::default();
    let (fb, _) = build_degree1_fb(curve, &tab, &mut ops);
    let mut rng = SplitMix64::new(seed ^ 0xCAFE_BABE_1213);
    for _ in 0..128usize {
        let mut sum = Div5::ZERO;
        for _ in 0..7 {
            let (x, y) = fb[rng.gen_range_usize(fb.len())];
            let pt = Div5::from_polys(&Poly::x_minus(x, p), &Poly::constant(y, p));
            sum = curve.add(&sum, &pt, &mut ops);
        }
        let cand = curve.scalar_mul(cofactor, &sum, &mut ops);
        if !cand.is_identity() && curve.scalar_mul(r, &cand, &mut ops).is_identity() {
            return cand;
        }
    }
    panic!("failed to sample prime-order generator at p={p}");
}

fn sample_certified_curve(p: u64, seed: u64) -> CertifiedInstance {
    let min_r = (p as u128).pow(3);
    let (curve, kres) =
        find_certified_ordinary_curve(p, min_r, u128::MAX / 2, seed).expect("certified curve");
    let r = kres.largest_prime_r;
    let g_div = sample_prime_generator(&curve, kres.jacobian_order, r, seed ^ 0x55AA);
    CertifiedInstance {
        curve,
        jac_order: kres.jacobian_order,
        r,
        g_div,
    }
}

/// Reconstruct and LIVE-verify a Kedlaya-certified 5-nodal `Phi_5` domain `(p, seed, J, r)`:
/// - Rebuilds `Phi5ResolventModel` deterministically from `seed` (`>= 4` rational nodes -> `5` nodes),
/// - On `p <= 257`, re-runs live `kedlaya_jacobian_order_g5` and asserts exact `(J, r)` match,
/// - On ALL primes (`p <= 1277`), LIVE-verifies `assert_ordinary_nonspecial_curve` (`Aut={+-1}`,
///   Hasse-Witt rank `5`, `j(h) != 0, 1728`, non-anomalous, MOV `k > 12`, Hasse-Weil interval),
///   `is_prime_u128(r)`, `J % r == 0`, `[J] R_i == O` on 5 independent random divisors, and
///   exact prime-order generator `G != O && [r] G == O` (proving `ord(G) == r` by Lagrange!).
fn load_verified_phi5_domain(
    p: u64,
    seed: u64,
    expected_j: u128,
    expected_r: u128,
) -> CertifiedPhi5Instance {
    let model = build_certified_phi5_model_with_min_nodes(p, 4, seed)
        .expect("reconstruct certified 5-nodal Phi_5 model");
    if p <= 257 {
        let kres = kedlaya_jacobian_order_g5(&model.odd_curve).expect("live Kedlaya at p<=257");
        assert_eq!(kres.jacobian_order, expected_j);
        assert_eq!(kres.largest_prime_r, expected_r);
    }
    assert!(is_prime_u128(expected_r), "r must be prime at p={p}");
    assert!(
        expected_j.is_multiple_of(expected_r),
        "r must divide J at p={p}"
    );
    assert_ordinary_nonspecial_curve(&model.odd_curve, Some(expected_j), Some(expected_r))
        .expect("certified ordinary non-special curve");
    // Independently verify `[J] R_i == O` on 5 random divisors of `Jac(C_5)(F_p)`.
    let tab = FieldTables::new(p);
    let mut ops = OpCounter::default();
    let (fb, _) = build_degree1_fb(&model.odd_curve, &tab, &mut ops);
    let mut rng = SplitMix64::new(seed ^ 0x4A43_0005);
    for _ in 0..5 {
        let mut div = Div5::ZERO;
        for _ in 0..6 {
            let (x, y) = fb[rng.gen_range_usize(fb.len())];
            div = model.odd_curve.add(
                &div,
                &Div5::from_polys(&Poly::x_minus(x, p), &Poly::constant(y, p)),
                &mut ops,
            );
        }
        assert!(
            model
                .odd_curve
                .scalar_mul(expected_j, &div, &mut ops)
                .is_identity(),
            "J must annihilate random Jac(C_5) divisors at p={p}"
        );
    }
    let g_div = sample_prime_generator(&model.odd_curve, expected_j, expected_r, seed ^ 0x77CC);
    CertifiedPhi5Instance {
        model,
        jac_order: expected_j,
        r: expected_r,
        g_div,
    }
}

fn fit_loglog_exponent(points: &[(f64, f64)]) -> (f64, f64) {
    let n = points.len() as f64;
    let xs: Vec<f64> = points.iter().map(|&(x, _)| x.ln()).collect();
    let ys: Vec<f64> = points.iter().map(|&(_, y)| y.ln()).collect();
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..points.len() {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let beta = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let r2 = if sxx > 0.0 && syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        1.0
    };
    (beta, r2)
}

fn ref_normal_op_scalar(
    rows: &[RelRow],
    n_cols: usize,
    d_row: &[u128],
    d_col: &[u128],
    x: &[u128],
    r: u128,
) -> Vec<u128> {
    let dx: Vec<u128> = (0..n_cols).map(|c| mod_r_mul(r, d_col[c], x[c])).collect();
    let mut y = vec![0u128; n_cols];
    for (ri, row) in rows.iter().enumerate() {
        let mut acc = 0u128;
        for &(c, v) in &row.entries {
            acc = mod_r_add(r, acc, mod_r_mul(r, v, dx[c as usize]));
        }
        if acc == 0 {
            continue;
        }
        let w_acc = mod_r_mul(r, d_row[ri], acc);
        if w_acc == 0 {
            continue;
        }
        for &(c, v) in &row.entries {
            y[c as usize] = mod_r_add(r, y[c as usize], mod_r_mul(r, v, w_acc));
        }
    }
    y
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("receipts/r5_genus5_campaign.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }

    let mut disjoint_known_order_solves = 0u64;
    let mut disjoint_order_free_solves = 0u64;
    let mut disjoint_control_solves = 0u64;
    let mut non_dlp_benchmark_runs = 0u64;

    let mut hyp_cache: BTreeMap<u64, CertifiedInstance> = BTreeMap::new();
    let mut phi5_cache: BTreeMap<u64, CertifiedPhi5Instance> = BTreeMap::new();

    let t0 = Instant::now();
    for &p in &[73u64, 131] {
        let ts = Instant::now();
        hyp_cache.insert(p, sample_certified_curve(p, 4000 + p));
        eprintln!("[setup hyp] p={p} in {:.2}s", ts.elapsed().as_secs_f64());
    }
    // Kedlaya-certified public domain parameters for 5-nodal Phi_5 curves across p = 257..1277
    // (live-verified via `assert_ordinary_nonspecial_curve`, `is_prime_u128(r)`, `[J] R_i == O`,
    // and `[r] G == O`; `p <= 257` also re-runs live `kedlaya_jacobian_order_g5`).
    let phi5_domains: &[(u64, u64, u128, u128)] = &[
        (257, 6257, 1_100_083_788_988, 30_738_901),
        (509, 6509, 33_700_560_465_632, 1_053_142_514_551),
        (
            733,
            9_128_953_512_603_542_975,
            218_338_820_946_368,
            989_140_063,
        ),
        (
            997,
            13_787_848_793_156_550_926,
            964_657_332_378_872,
            185_796_866_791,
        ),
        (1277, 7277, 3_548_118_999_900_824, 14_306_931_451_213),
    ];
    for &(p, seed, j_ord, r_ord) in phi5_domains {
        let ts = Instant::now();
        let phi = load_verified_phi5_domain(p, seed, j_ord, r_ord);
        eprintln!(
            "[setup phi5] p={p} r={} in {:.2}s",
            phi.r,
            ts.elapsed().as_secs_f64()
        );
        if p <= 997 {
            hyp_cache.insert(
                p,
                CertifiedInstance {
                    curve: phi.model.odd_curve.clone(),
                    jac_order: phi.jac_order,
                    r: phi.r,
                    g_div: phi.g_div,
                },
            );
        }
        phi5_cache.insert(p, phi);
    }
    eprintln!("[setup total] {:.2}s", t0.elapsed().as_secs_f64());

    // =========================================================================
    // SUITE 1: 6-Rung Hyperelliptic Jac(C_5) Scaling Ladder (p = 73..997)
    // =========================================================================
    let mut s1_rows = Vec::new();
    let mut s1_r4_fit_pts = Vec::new();
    let mut s1_r5_fit_pts = Vec::new();
    let mut s1_la_speedups = Vec::new();
    let mut s1_tot_speedups = Vec::new();
    let s1_plan: &[(u64, usize)] = &[(73, 2), (131, 2), (257, 2), (509, 2), (733, 1), (997, 1)];
    for &(p, n_seeds) in s1_plan {
        let inst = &hyp_cache[&p];
        let mut r4_tot_sum = 0.0;
        let mut r5_tot_sum = 0.0;
        let mut r4_la_sum = 0.0;
        let mut r5_la_sum = 0.0;
        let mut unit_pct_sum = 0.0;
        let mut fmuls_saved_sum = 0u64;
        let mut sge_shrink_sum = 0.0;
        let mut max_fb_over_sqrt_r = 0.0f64;
        let mut block_size_last = 0usize;
        let mut verified_pairs = 0usize;

        for si in 0..n_seeds {
            let seed = 0x5101_0000u64 + p * 101 + si as u64;
            let mut rng = SplitMix64::new(seed ^ 0xDEAD_BEEF);
            let secret = 2 + (rng.next_u64() as u128 % (inst.r - 3));
            let mut tmp_ops = OpCounter::default();
            let target = inst.curve.scalar_mul(secret, &inst.g_div, &mut tmp_ops);

            let r4 = solve_hecdlp_g5_r4(
                SolverArm::R4L3BiGraySgeBw8Ic,
                &inst.curve,
                &inst.g_div,
                &target,
                inst.r,
                seed,
            );
            let r5 = solve_hecdlp_g5_r4(
                SolverArm::R5L3BiGraySignSplitBw8Ic,
                &inst.curve,
                &inst.g_div,
                &target,
                inst.r,
                seed,
            );
            assert!(
                r4.verified && r4.recovered == Some(secret),
                "S1 R4 fail p={p} s={si}"
            );
            assert!(
                r5.verified && r5.recovered == Some(secret),
                "S1 R5 fail p={p} s={si}"
            );
            assert!(r5.fb_over_sqrt_r < 0.50);
            disjoint_known_order_solves += 2;
            verified_pairs += 1;

            r4_tot_sum += r4.total_ops.fpm() as f64;
            r5_tot_sum += r5.total_ops.fpm() as f64;
            r4_la_sum += r4.la_ops.fpm() as f64;
            r5_la_sum += r5.la_ops.fpm() as f64;
            unit_pct_sum += r5.unit_entries_pct;
            fmuls_saved_sum += r5.fmuls_saved_signsplit;
            sge_shrink_sum += r5.sge_shrink_pct;
            max_fb_over_sqrt_r = max_fb_over_sqrt_r.max(r5.fb_over_sqrt_r);
            block_size_last = r5.block_size_used;
        }
        let ns = n_seeds as f64;
        let r4_tot_mean = r4_tot_sum / ns;
        let r5_tot_mean = r5_tot_sum / ns;
        let r4_la_mean = r4_la_sum / ns;
        let r5_la_mean = r5_la_sum / ns;
        let la_speedup = r4_la_mean / r5_la_mean.max(1.0);
        let tot_speedup = r4_tot_mean / r5_tot_mean.max(1.0);
        s1_r4_fit_pts.push((p as f64, r4_tot_mean));
        s1_r5_fit_pts.push((p as f64, r5_tot_mean));
        s1_la_speedups.push(la_speedup);
        s1_tot_speedups.push(tot_speedup);

        eprintln!(
            "[S1] p={p} r4_tot={r4_tot_mean:.0} r5_tot={r5_tot_mean:.0} la_sp={la_speedup:.2}x elapsed={:.2}s",
            t0.elapsed().as_secs_f64()
        );
        s1_rows.push(format!(
            concat!(
                "      {{ \"p\": {}, \"jac_order\": \"{}\", \"r\": \"{}\", \"seeds\": {}, ",
                "\"verified_pairs\": {}, \"block_size_used\": {}, \"max_fb_over_sqrt_r\": {:.6}, ",
                "\"sge_shrink_pct_mean\": {:.2}, \"unit_entries_pct_mean\": {:.2}, ",
                "\"fmuls_saved_signsplit_total\": {}, \"r4_total_fpm_mean\": {:.1}, ",
                "\"r5_total_fpm_mean\": {:.1}, \"r4_la_fpm_mean\": {:.1}, \"r5_la_fpm_mean\": {:.1}, ",
                "\"r5_la_speedup_vs_r4\": {:.4}, \"r5_total_speedup_vs_r4\": {:.4} }}"
            ),
            p,
            inst.jac_order,
            inst.r,
            n_seeds,
            verified_pairs,
            block_size_last,
            max_fb_over_sqrt_r,
            sge_shrink_sum / ns,
            unit_pct_sum / ns,
            fmuls_saved_sum,
            r4_tot_mean,
            r5_tot_mean,
            r4_la_mean,
            r5_la_mean,
            la_speedup,
            tot_speedup
        ));
    }
    let (beta_hyp_r4, r2_hyp_r4) = fit_loglog_exponent(&s1_r4_fit_pts);
    let (beta_hyp_r5, r2_hyp_r5) = fit_loglog_exponent(&s1_r5_fit_pts);
    let s1_mean_la_speedup = s1_la_speedups.iter().sum::<f64>() / s1_la_speedups.len() as f64;
    let s1_mean_tot_speedup = s1_tot_speedups.iter().sum::<f64>() / s1_tot_speedups.len() as f64;

    // =========================================================================
    // SUITE 2: 5-Rung Phi_5 Plane Sextic Ladder (p = 257, 509, 733, 997, 1277)
    // =========================================================================
    let mut s2_rows = Vec::new();
    let mut s2_r4_phi5_pts = Vec::new();
    let mut s2_r5_phi5_pts = Vec::new();
    let mut s2_r5_hyp_pts = Vec::new();
    let s2_plan: &[(u64, usize)] = &[(257, 2), (509, 2), (733, 1), (997, 1), (1277, 1)];
    for &(p, n_seeds) in s2_plan {
        let phi = &phi5_cache[&p];
        let mut r4_tot = 0.0;
        let mut r4_rel = 0.0;
        let mut r4_la = 0.0;
        let mut r5_tot = 0.0;
        let mut r5_rel = 0.0;
        let mut r5_la = 0.0;
        let mut hyp_tot = 0.0;
        let mut conic_4hit = 0u64;
        let mut conic_3hit = 0u64;
        let mut conic_2hit = 0u64;
        let mut pel2_chk = 0u64;
        let mut pel2_hit = 0u64;
        let mut unit_pct = 0.0;
        let mut fmuls_saved = 0u64;
        let mut smooth_pts_cnt = 0usize;
        let mut nodes_cnt = 0usize;
        let mut verified_triples = 0usize;

        for si in 0..n_seeds {
            let seed = 0x5202_0000u64 + p * 131 + si as u64;
            let mut rng = SplitMix64::new(seed ^ 0xFACE_B00C);
            let secret = 2 + (rng.next_u64() as u128 % (phi.r - 3));
            let mut tmp_ops = OpCounter::default();
            let target = phi
                .model
                .odd_curve
                .scalar_mul(secret, &phi.g_div, &mut tmp_ops);

            let (r4_o, _r4_s) = solve_phi5_r4(
                &phi.model,
                &phi.g_div,
                &target,
                phi.r,
                Phi5SolverMode::R4L2AdjointSgeB8,
                seed,
            );
            let (r5_o, r5_s) = solve_phi5_r4(
                &phi.model,
                &phi.g_div,
                &target,
                phi.r,
                Phi5SolverMode::R5L2TwoHitDeg2SignSplitB8,
                seed,
            );
            let hyp_o = solve_hecdlp_g5_r4(
                SolverArm::R5L3BiGraySignSplitBw8Ic,
                &phi.model.odd_curve,
                &phi.g_div,
                &target,
                phi.r,
                seed,
            );
            assert!(
                r4_o.verified && r4_o.recovered == Some(secret),
                "S2 R4 Phi5 fail p={p}"
            );
            assert!(
                r5_o.verified && r5_o.recovered == Some(secret),
                "S2 R5 Phi5 fail p={p}"
            );
            assert!(
                hyp_o.verified && hyp_o.recovered == Some(secret),
                "S2 R5 Hyp fail p={p}"
            );
            assert!(r5_o.fb_over_sqrt_r < 0.50);
            disjoint_known_order_solves += 3;
            verified_triples += 1;

            r4_tot += r4_o.total_ops.fpm() as f64;
            r4_rel += r4_o.rel_ops.fpm() as f64;
            r4_la += r4_o.la_ops.fpm() as f64;
            r5_tot += r5_o.total_ops.fpm() as f64;
            r5_rel += r5_o.rel_ops.fpm() as f64;
            r5_la += r5_o.la_ops.fpm() as f64;
            hyp_tot += hyp_o.total_ops.fpm() as f64;
            conic_4hit += r5_s.four_node_conic_deg3_rels;
            conic_3hit += r5_s.four_node_conic_3hit_vieta_rels;
            conic_2hit += r5_s.four_node_conic_2hit_deg2_rels;
            pel2_chk += r5_s.deg2_pellet_checked;
            pel2_hit += r5_s.deg2_pellet_split_hits;
            unit_pct += r5_s.unit_entries_pct;
            fmuls_saved += r5_s.fmuls_saved_signsplit;
            smooth_pts_cnt = r5_s.smooth_points;
            nodes_cnt = r5_s.rational_nodes;
        }
        let ns = n_seeds as f64;
        let r4_tot_m = r4_tot / ns;
        let r4_rel_m = r4_rel / ns;
        let r4_la_m = r4_la / ns;
        let r5_tot_m = r5_tot / ns;
        let r5_rel_m = r5_rel / ns;
        let r5_la_m = r5_la / ns;
        let hyp_tot_m = hyp_tot / ns;
        let sp_vs_r4 = r4_tot_m / r5_tot_m.max(1.0);
        let rel_sp_vs_r4 = r4_rel_m / r5_rel_m.max(1.0);
        let la_sp_vs_r4 = r4_la_m / r5_la_m.max(1.0);
        let ratio_vs_hyp = r5_tot_m / hyp_tot_m.max(1.0);
        s2_r4_phi5_pts.push((p as f64, r4_tot_m));
        s2_r5_phi5_pts.push((p as f64, r5_tot_m));
        s2_r5_hyp_pts.push((p as f64, hyp_tot_m));

        eprintln!(
            "[S2] p={p} r4_phi5={r4_tot_m:.0} r5_phi5={r5_tot_m:.0} ({sp_vs_r4:.2}x) hyp={hyp_tot_m:.0} ratio={ratio_vs_hyp:.2}x 2hit={conic_2hit} elapsed={:.2}s",
            t0.elapsed().as_secs_f64()
        );
        s2_rows.push(format!(
            concat!(
                "      {{ \"p\": {}, \"jac_order\": \"{}\", \"r\": \"{}\", \"seeds\": {}, ",
                "\"verified_triples\": {}, \"smooth_points\": {}, \"rational_nodes\": {}, ",
                "\"r4_phi5_total_fpm_mean\": {:.1}, \"r4_phi5_rel_fpm_mean\": {:.1}, \"r4_phi5_la_fpm_mean\": {:.1}, ",
                "\"r5_phi5_total_fpm_mean\": {:.1}, \"r5_phi5_rel_fpm_mean\": {:.1}, \"r5_phi5_la_fpm_mean\": {:.1}, ",
                "\"r5_hyp_total_fpm_mean\": {:.1}, \"four_node_conic_4hit_rels\": {}, ",
                "\"four_node_conic_3hit_vieta_rels\": {}, \"four_node_conic_2hit_deg2_rels\": {}, ",
                "\"deg2_pellet_checked\": {}, \"deg2_pellet_split_hits\": {}, ",
                "\"unit_entries_pct_mean\": {:.2}, \"fmuls_saved_signsplit_total\": {}, ",
                "\"r5_phi5_speedup_vs_r4_phi5\": {:.4}, \"r5_phi5_rel_speedup_vs_r4\": {:.4}, ",
                "\"r5_phi5_la_speedup_vs_r4\": {:.4}, \"r5_phi5_over_r5_hyp_ratio\": {:.4} }}"
            ),
            p,
            phi.jac_order,
            phi.r,
            n_seeds,
            verified_triples,
            smooth_pts_cnt,
            nodes_cnt,
            r4_tot_m,
            r4_rel_m,
            r4_la_m,
            r5_tot_m,
            r5_rel_m,
            r5_la_m,
            hyp_tot_m,
            conic_4hit,
            conic_3hit,
            conic_2hit,
            pel2_chk,
            pel2_hit,
            unit_pct / ns,
            fmuls_saved,
            sp_vs_r4,
            rel_sp_vs_r4,
            la_sp_vs_r4,
            ratio_vs_hyp
        ));
    }
    let (beta_phi5_r4, r2_phi5_r4) = fit_loglog_exponent(&s2_r4_phi5_pts);
    let (beta_phi5_r5, r2_phi5_r5) = fit_loglog_exponent(&s2_r5_phi5_pts);
    let (beta_hyp_phi5_r5, r2_hyp_phi5_r5) = fit_loglog_exponent(&s2_r5_hyp_pts);

    // =========================================================================
    // SUITE 3: 4-Way Identical-Matrix LA Head-to-Head (p in {131, 257, 509, 733})
    // =========================================================================
    let mut s3_rows = Vec::new();
    for &p in &[131u64, 257, 509, 733] {
        let inst = &hyp_cache[&p];
        let seed = 0x5303_0000u64 + p * 71;
        let mut rng = SplitMix64::new(seed ^ 0x1337_5303);
        let secret = 2 + (rng.next_u64() as u128 % (inst.r - 3));
        let mut tmp_ops = OpCounter::default();
        let target = inst.curve.scalar_mul(secret, &inst.g_div, &mut tmp_ops);
        let res = compare_la_3way_on_same_matrix(&inst.curve, &inst.g_div, &target, inst.r, seed)
            .expect("4-way LA comparison must succeed");
        assert!(
            res.scalar_verified
                && res.bw4_verified
                && res.sge_bw8_verified
                && res.r5_signsplit_verified
        );
        disjoint_known_order_solves += 4;
        s3_rows.push(format!(
            concat!(
                "      {{ \"p\": {}, \"raw_rows\": {}, \"raw_cols\": {}, \"dcap_cols\": {}, ",
                "\"sge_rows\": {}, \"sge_cols\": {}, \"sge_nnz\": {}, \"sge_shrink_vs_dcap_pct\": {:.2}, ",
                "\"scalar_b1_la_fpm\": {}, \"scalar_b1_spmv_passes\": {}, ",
                "\"block_b4_la_fpm\": {}, \"block_b4_spmv_passes\": {}, ",
                "\"r4_sge_bw8_la_fpm\": {}, \"r4_sge_bw8_spmv_passes\": {}, \"r4_sge_bw8_block_size\": {}, ",
                "\"r5_signsplit_bw8_la_fpm\": {}, \"r5_signsplit_bw8_spmv_passes\": {}, ",
                "\"r5_signsplit_block_size\": {}, \"r5_signsplit_unit_pct\": {:.2}, ",
                "\"r5_signsplit_fmuls_saved\": {}, \"r5_la_speedup_vs_r4_b8\": {:.4}, ",
                "\"r5_la_speedup_vs_b4\": {:.4}, \"r5_la_speedup_vs_b1\": {:.4} }}"
            ),
            p,
            res.raw_rows,
            res.raw_cols,
            res.dcap_cols,
            res.sge_rows,
            res.sge_cols,
            res.sge_nnz,
            res.sge_shrink_vs_dcap_pct,
            res.scalar_la_fpm,
            res.scalar_seq_spmv_passes,
            res.bw4_la_fpm,
            res.bw4_seq_spmv_passes,
            res.sge_bw8_la_fpm,
            res.sge_bw8_seq_spmv_passes,
            res.sge_bw8_block_size,
            res.r5_signsplit_la_fpm,
            res.r5_signsplit_seq_spmv_passes,
            res.r5_signsplit_block_size,
            res.r5_signsplit_unit_pct,
            res.r5_signsplit_fmuls_saved,
            res.r5_la_speedup_vs_r4_b8,
            res.r5_la_speedup_vs_b4,
            res.r5_la_speedup_vs_b1
        ));
    }

    // =========================================================================
    // SUITE 4: Order-Free (r = None) Unimodular Z-SGE Multi-Target K in {1,4,16,32}
    // =========================================================================
    let mut s4_rows = Vec::new();
    for &p in &[73u64, 131, 257] {
        let inst = &hyp_cache[&p];
        for &k_t in &[1usize, 4, 16, 32] {
            let seed = 0x5404_0000u64 + p * 97 + k_t as u64;
            let mut rng = SplitMix64::new(seed ^ 0xA0B0_C0D0);
            let mut secrets = Vec::with_capacity(k_t);
            let mut targets = Vec::with_capacity(k_t);
            let mut tmp_ops = OpCounter::default();
            for _ in 0..k_t {
                let s = 2 + (rng.next_u64() as u128 % (inst.r - 3));
                secrets.push(s);
                targets.push(inst.curve.scalar_mul(s, &inst.g_div, &mut tmp_ops));
            }
            let out = solve_order_free_multi_target_r4(&inst.curve, &inst.g_div, &targets, seed);
            assert_eq!(
                out.recovered_order_r,
                Some(inst.r),
                "S4 order fail p={p} K={k_t}"
            );
            assert_eq!(
                out.verified_targets, k_t,
                "S4 target count fail p={p} K={k_t}"
            );
            for (idx, &sec) in secrets.iter().enumerate() {
                assert_eq!(out.recovered_dlogs[idx], Some(sec));
            }
            disjoint_order_free_solves += k_t as u64;
            s4_rows.push(format!(
                concat!(
                    "      {{ \"p\": {}, \"k_targets\": {}, \"recovered_order_exact\": true, ",
                    "\"verified_targets\": {}, \"fb_size\": {}, \"unimodular_sge_core_cols\": {}, ",
                    "\"unimodular_sge_shrink_pct\": {:.2}, \"crt_primes_used\": {}, ",
                    "\"bw8_block_size_used\": {}, \"cold_fpm\": {}, \"total_fpm\": {}, ",
                    "\"amortized_fpm_per_target\": {:.1}, \"per_target_descent_fpm_mean\": {:.1} }}"
                ),
                p,
                k_t,
                out.verified_targets,
                out.fb_size,
                out.unimodular_sge_core_cols,
                out.unimodular_sge_shrink_pct,
                out.order_info.crt_primes_used,
                out.bw8_block_size_used,
                out.cold_fpm,
                out.total_fpm,
                out.amortized_fpm_per_target,
                out.per_target_descent_fpm_mean
            ));
        }
    }

    // =========================================================================
    // SUITE 5: A/A Controls, Replay, 10 Negative Controls, SignSplit & Pellet Oracles
    // =========================================================================
    let mut aa_ratios = Vec::new();
    let inst257 = &hyp_cache[&257];
    for ai in 0..3u64 {
        let seed = 0x55AA_0000 + ai * 17;
        let mut rng = SplitMix64::new(seed ^ 0xAA55);
        let secret = 2 + (rng.next_u64() as u128 % (inst257.r - 3));
        let mut tmp_ops = OpCounter::default();
        let target = inst257
            .curve
            .scalar_mul(secret, &inst257.g_div, &mut tmp_ops);
        let a = solve_hecdlp_g5_r4(
            SolverArm::R5L3BiGraySignSplitBw8Ic,
            &inst257.curve,
            &inst257.g_div,
            &target,
            inst257.r,
            seed,
        );
        let b = solve_hecdlp_g5_r4(
            SolverArm::R5L3BiGraySignSplitBw8Ic,
            &inst257.curve,
            &inst257.g_div,
            &target,
            inst257.r,
            seed ^ 0x1001,
        );
        assert!(
            a.verified && b.verified && a.recovered == Some(secret) && b.recovered == Some(secret)
        );
        disjoint_control_solves += 2;
        aa_ratios.push(a.total_ops.fpm() as f64 / b.total_ops.fpm().max(1) as f64);
    }
    let aa_mean_ratio = aa_ratios.iter().sum::<f64>() / aa_ratios.len() as f64;

    let inst131 = &hyp_cache[&131];
    let rep_secret = 98_765_432u128 % (inst131.r - 2) + 2;
    let mut tmp_ops = OpCounter::default();
    let rep_target = inst131
        .curve
        .scalar_mul(rep_secret, &inst131.g_div, &mut tmp_ops);
    let rep_a = solve_hecdlp_g5_r4(
        SolverArm::R5L3BiGraySignSplitBw8Ic,
        &inst131.curve,
        &inst131.g_div,
        &rep_target,
        inst131.r,
        0x5555_1310,
    );
    let rep_b = solve_hecdlp_g5_r4(
        SolverArm::R5L3BiGraySignSplitBw8Ic,
        &inst131.curve,
        &inst131.g_div,
        &rep_target,
        inst131.r,
        0x5555_1310,
    );
    assert!(rep_a.verified && rep_b.verified);
    assert_eq!(rep_a.recovered, rep_b.recovered);
    assert_eq!(rep_a.total_ops, rep_b.total_ops);
    assert_eq!(rep_a.fmuls_saved_signsplit, rep_b.fmuls_saved_signsplit);
    disjoint_control_solves += 2;

    let mut neg_passed = 0u64;
    if assert_nonspecial_elliptic_or_cubic(73, 0, 5).is_err() {
        neg_passed += 1;
    }
    if assert_nonspecial_elliptic_or_cubic(73, 5, 0).is_err() {
        neg_passed += 1;
    }
    let mut iso = [0u64; 12];
    iso[0] = 1;
    iso[11] = 1;
    if HyperCurve5::new(73, &iso)
        .and_then(|c| assert_ordinary_nonspecial_curve(&c, None, None).map(|_| c))
        .is_err()
    {
        neg_passed += 1;
    }
    let mut odd_sym = [0u64; 12];
    odd_sym[1] = 13;
    odd_sym[3] = 11;
    odd_sym[5] = 7;
    odd_sym[7] = 5;
    odd_sym[9] = 3;
    odd_sym[11] = 1;
    if HyperCurve5::new(73, &odd_sym)
        .and_then(|c| assert_ordinary_nonspecial_curve(&c, None, None).map(|_| c))
        .is_err()
    {
        neg_passed += 1;
    }
    let mut sing = [0u64; 12];
    sing[11] = 1;
    sing[10] = 71;
    sing[9] = 1;
    if HyperCurve5::new(73, &sing)
        .and_then(|c| assert_ordinary_nonspecial_curve(&c, None, None).map(|_| c))
        .is_err()
    {
        neg_passed += 1;
    }
    let (c_ok, _) = sample_ordinary_nonspecial_curve(73, 42).expect("ordinary");
    if assert_ordinary_nonspecial_curve(&c_ok, None, Some(73)).is_err() {
        neg_passed += 1;
    }
    if assert_ordinary_nonspecial_curve(&c_ok, None, Some(3)).is_err() {
        neg_passed += 1;
    }
    if !solve_hecdlp_g5_r4(
        SolverArm::R5L3BiGraySignSplitBw8Ic,
        &inst131.curve,
        &inst131.g_div,
        &rep_target,
        inst131.r * 2,
        0x9001,
    )
    .verified
    {
        neg_passed += 1;
    }
    if !solve_hecdlp_g5_r4(
        SolverArm::R5L3BiGraySignSplitBw8Ic,
        &inst131.curve,
        &Div5::ZERO,
        &rep_target,
        inst131.r,
        0x9002,
    )
    .verified
    {
        neg_passed += 1;
    }
    if !solve_hecdlp_g5_r4(
        SolverArm::R5L3BiGraySignSplitBw8Ic,
        &inst131.curve,
        &inst131.g_div,
        &rep_target,
        101,
        0x9003,
    )
    .verified
    {
        neg_passed += 1;
    }
    assert_eq!(neg_passed, 10);

    let mut spmv_bench_rows = Vec::new();
    let r_mod = 1_000_000_000_000_000_000_000_000_000_057u128;
    let two128 = precompute_two128_mod_r(r_mod);
    for &n_cols in &[48usize, 72, 96, 128] {
        let n_rows = (n_cols * 5) / 4;
        let mut rng = SplitMix64::new(0x5B00_0000 + n_cols as u64);
        let mut rows = Vec::with_capacity(n_rows);
        for ri in 0..n_rows {
            let mut pairs = Vec::new();
            for k in 0..8usize {
                let col = ((ri * 7 + k * 11) % n_cols) as u32;
                let v = match (ri + k) % 10 {
                    0..=4 => 1u128,
                    5..=7 => r_mod - 1,
                    _ => 2 + (rng.next_u64() as u128 % 97),
                };
                pairs.push((col, v));
            }
            rows.push(RelRow::from_mod_entries(pairs, r_mod));
        }
        let csr = SignSplitCsr::from_rel_rows(&rows, r_mod);
        let d_row: Vec<u128> = (0..n_rows)
            .map(|_| 1 + (rng.next_u64() as u128 % (r_mod - 1)))
            .collect();
        let d_col: Vec<u128> = (0..n_cols)
            .map(|_| 1 + (rng.next_u64() as u128 % (r_mod - 1)))
            .collect();
        let x: Vec<u128> = (0..n_cols)
            .map(|_| (((rng.next_u64() as u128) << 40) ^ rng.next_u64() as u128) % r_mod)
            .collect();
        let exp = ref_normal_op_scalar(&rows, n_cols, &d_row, &d_col, &x, r_mod);
        let mut ops_sc = OpCounter::default();
        let mut fm_sc = 0u64;
        let mut mr_sc = 0u64;
        let got_sc = apply_normal_op_signsplit_scalar(
            &csr,
            n_cols,
            &d_row,
            &d_col,
            &x,
            r_mod,
            two128,
            &mut ops_sc,
            &mut mr_sc,
            &mut fm_sc,
        );
        assert_eq!(got_sc, exp);
        let mut xb = vec![[0u128; 8]; n_cols];
        for c in 0..n_cols {
            xb[c] = [x[c]; 8];
        }
        let mut ops_b8 = OpCounter::default();
        let mut fm_b8 = 0u64;
        let mut mr_b8 = 0u64;
        let got_b8 = apply_normal_op_signsplit_block::<8>(
            &csr,
            n_cols,
            &d_row,
            &d_col,
            &xb,
            r_mod,
            two128,
            &mut ops_b8,
            &mut mr_b8,
            &mut fm_b8,
        );
        for c in 0..n_cols {
            assert_eq!(got_b8[c][0], exp[c]);
        }
        non_dlp_benchmark_runs += 1;
        spmv_bench_rows.push(format!(
            "      {{ \"n_cols\": {}, \"n_rows\": {}, \"unit_entries_pct\": {:.2}, \"scalar_parity_exact\": true, \"block8_parity_exact\": true, \"block8_fmuls_saved\": {}, \"block8_mod_reds_saved\": {} }}",
            n_cols, n_rows, csr.unit_entries_pct(), fm_b8, mr_b8
        ));
    }

    let mut pel_bench_rows = Vec::new();
    for &p in &[73u64, 131, 257, 509] {
        let inst = &hyp_cache[&p];
        let mut rng = SplitMix64::new(0x5E00_0000 + p);
        let mut tmp = OpCounter::default();
        let mut polys = Vec::with_capacity(120);
        for _ in 0..120 {
            let k = 2 + (rng.next_u64() as u128 % (inst.r - 3));
            let d = inst.curve.scalar_mul(k, &inst.g_div, &mut tmp);
            if d.deg as usize == GENUS {
                polys.push(d.to_polys().0);
            }
        }
        let chain = FrobeniusChain::new(p);
        let mut ops_l1a = OpCounter::default();
        let (flags_l1a, pel_rej) = batch_filter_complete_split_r4_l1a(&polys, &chain, &mut ops_l1a);
        let mut ops_ref = OpCounter::default();
        let flags_ref: Vec<bool> = polys
            .iter()
            .map(|u| classify_single_gcd_ref(u, p, &mut ops_ref) == SplitClass::AllLinear)
            .collect();
        assert_eq!(flags_l1a, flags_ref);
        non_dlp_benchmark_runs += 1;
        pel_bench_rows.push(format!(
            "      {{ \"p\": {}, \"divisors\": {}, \"parity_exact\": true, \"pellet_rejected\": {}, \"l1a_fpm\": {}, \"ref_single_gcd_fpm\": {}, \"speedup\": {:.4} }}",
            p,
            polys.len(),
            pel_rej,
            ops_l1a.fpm(),
            ops_ref.fpm(),
            ops_ref.fpm() as f64 / ops_l1a.fpm().max(1) as f64
        ));
    }

    let total_disjoint_dlp_solves =
        disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves;
    assert_eq!(disjoint_known_order_solves, 57);
    assert_eq!(disjoint_order_free_solves, 159);
    assert_eq!(disjoint_control_solves, 8);
    assert_eq!(total_disjoint_dlp_solves, 224);
    assert_eq!(non_dlp_benchmark_runs, 8);

    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_pure_ic_r5_g5_20261213\",\n",
            "  \"genus\": 5,\n",
            "  \"pure_ic_only\": true,\n",
            "  \"non_ic_code_present\": false,\n",
            "  \"strictly_ordinary_nonspecial_curves_only\": true,\n",
            "  \"solve_accounting\": {{\n",
            "    \"disjoint_known_order_solves\": {},\n",
            "    \"disjoint_order_free_solves\": {},\n",
            "    \"disjoint_control_solves\": {},\n",
            "    \"total_disjoint_dlp_solves\": {},\n",
            "    \"non_dlp_benchmark_runs\": {}\n",
            "  }},\n",
            "  \"suite1_r5_hyp_scaling_ladder\": {{\n",
            "    \"primes\": [73, 131, 257, 509, 733, 997],\n",
            "    \"beta_hyp_r4\": {:.4},\n",
            "    \"r2_hyp_r4\": {:.6},\n",
            "    \"beta_hyp_r5\": {:.4},\n",
            "    \"r2_hyp_r5\": {:.6},\n",
            "    \"mean_r5_la_speedup_vs_r4\": {:.4},\n",
            "    \"mean_r5_total_speedup_vs_r4\": {:.4},\n",
            "    \"rungs\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"suite2_r5_l2_phi5_twohit_deg2_ladder\": {{\n",
            "    \"primes\": [257, 509, 733, 997, 1277],\n",
            "    \"beta_phi5_r4\": {:.4},\n",
            "    \"r2_phi5_r4\": {:.6},\n",
            "    \"beta_phi5_r5\": {:.4},\n",
            "    \"r2_phi5_r5\": {:.6},\n",
            "    \"beta_hyp_on_phi5_r5\": {:.4},\n",
            "    \"r2_hyp_on_phi5_r5\": {:.6},\n",
            "    \"delta_beta_phi5_r5_vs_r4\": {:.4},\n",
            "    \"rungs\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"suite3_r5_signsplit_la_4way_head_to_head\": {{\n",
            "    \"rungs\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"suite4_r5_order_free_unimodular_k32\": {{\n",
            "    \"rungs\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"suite5_controls_and_oracles\": {{\n",
            "    \"aa_pairs_verified\": 3,\n",
            "    \"aa_mean_fpm_ratio\": {:.4},\n",
            "    \"deterministic_replay_exact\": true,\n",
            "    \"negative_controls_passed\": {},\n",
            "    \"negative_controls_total\": 10,\n",
            "    \"signsplit_spmv_parity_benchmarks\": [\n{}\n    ],\n",
            "    \"pellet_frob_oracle_benchmarks\": [\n{}\n    ]\n",
            "  }}\n",
            "}}\n"
        ),
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        total_disjoint_dlp_solves,
        non_dlp_benchmark_runs,
        beta_hyp_r4,
        r2_hyp_r4,
        beta_hyp_r5,
        r2_hyp_r5,
        s1_mean_la_speedup,
        s1_mean_tot_speedup,
        s1_rows.join(",\n"),
        beta_phi5_r4,
        r2_phi5_r4,
        beta_phi5_r5,
        r2_phi5_r5,
        beta_hyp_phi5_r5,
        r2_hyp_phi5_r5,
        beta_phi5_r4 - beta_phi5_r5,
        s2_rows.join(",\n"),
        s3_rows.join(",\n"),
        s4_rows.join(",\n"),
        aa_mean_ratio,
        neg_passed,
        spmv_bench_rows.join(",\n"),
        pel_bench_rows.join(",\n"),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create receipt dir");
        }
    }
    fs::write(&out_path, json).expect("write receipt json");
    println!(
        "Wrote {} ({} disjoint DLP solves: {} known-order + {} order-free + {} control; {} non-DLP benchmarks)",
        out_path,
        total_disjoint_dlp_solves,
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        non_dlp_benchmark_runs
    );
}

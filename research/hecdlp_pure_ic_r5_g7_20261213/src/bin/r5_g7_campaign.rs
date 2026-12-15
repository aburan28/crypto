//! Round-5 Pure Index Calculus Frontier (`g = 7`) Benchmark Campaign Runner.
//! Strictly ordinary general asymmetric curves (`Cartier-Manin rank = 7`, zero non-IC code, zero group walks).
#![forbid(unsafe_code)]

use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::PathBuf;

use hecdlp_pure_ic_r5_g7_20261213::adjoint_cubic::AdjointCubicPencil7;
use hecdlp_pure_ic_r5_g7_20261213::curve::{
    assert_ordinary_nonspecial_elliptic, sample_mixed_random_divisor, sample_random_divisor,
    Curve7, CurveRejectReason, Divisor7,
};
use hecdlp_pure_ic_r5_g7_20261213::fast_km_jac7::{solve_fast_km_jacobian7_dlp, FastKmJac7};
use hecdlp_pure_ic_r5_g7_20261213::field::{FieldTables, OpCounter, Rng64};
use hecdlp_pure_ic_r5_g7_20261213::kedlaya::select_canonical_kedlaya_rung;
use hecdlp_pure_ic_r5_g7_20261213::khuri_makdisi::{solve_km_jacobian7_dlp, KmJacobian7};
use hecdlp_pure_ic_r5_g7_20261213::linalg::{
    block_wiedemann_delayed_solve, prune_2core, solve_bounded_dcap_block_wiedemann_b4,
    solve_markowitz_sge_delayed_bw, LpRelation,
};
use hecdlp_pure_ic_r5_g7_20261213::ntt::NttRemainderOracle;
use hecdlp_pure_ic_r5_g7_20261213::pellet::pellet_allows_even_parity_split;
use hecdlp_pure_ic_r5_g7_20261213::plane_septic::PlaneSeptic7;
use hecdlp_pure_ic_r5_g7_20261213::solvers::{
    algebraic_reduce_8tuple_fb, harvest_zero_walk_d1_anchors, solve_order_free_crt_multi_target,
    solve_pure_ic, PureIcMethod,
};
use hecdlp_pure_ic_r5_g7_20261213::splitting::{
    try_split_divisor, BernsteinRemainderOracle, FactorBase7, SplitMode,
};

fn median_u64(vals: &[u64]) -> u64 {
    let mut s = vals.to_vec();
    s.sort_unstable();
    let n = s.len();
    if n % 2 == 1 {
        s[n / 2]
    } else {
        (s[n / 2 - 1] + s[n / 2]) / 2
    }
}

fn fit_log_log_beta(pts: &[(f64, f64)]) -> f64 {
    if pts.len() < 2 {
        return 0.0;
    }
    let n = pts.len() as f64;
    let xs: Vec<f64> = pts.iter().map(|&(x, _)| x.ln()).collect();
    let ys: Vec<f64> = pts.iter().map(|&(_, y)| y.ln()).collect();
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for i in 0..pts.len() {
        let dx = xs[i] - mx;
        num += dx * (ys[i] - my);
        den += dx * dx;
    }
    if den.abs() < 1e-18 {
        0.0
    } else {
        num / den
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("receipts/r5_g7_campaign.json");
    let mut i = 1;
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

    // ── 1. R5-L2a & R5-L2b: Multi-Prime Live `FastKmJac7` (`d_0 = 15, dim=(9,24,39)`) `J(D'_7)` DLP Ladder
    //        across `p in {89, 107, 127, 149}` (Order-Free + Known-Order = 8 live DLPs!) +
    //        2-Hit 8-Node Adjoint Cubic Slope Bucketing (`deg 7 -> 5 -> 3` + Pellet `deg 3`) +
    //        Direct Head-to-Head vs Frozen-R4 `KmJacobian7` (`d_0 = 19, dim=(13,32,51)`) at `p = 127`! ──
    let mut fast_km_ladder_blocks = Vec::new();
    let mut fast_km_scaling_pts: Vec<(f64, f64)> = Vec::new();
    let mut r4_vs_r5_km_p127_block = String::new();

    for &p in &[89u64, 107, 127, 149] {
        let (septic, km, setup_fpm) = {
            let mut found = None;
            for salt in 0..16u64 {
                let mut s_ops = OpCounter::new();
                let sep = PlaneSeptic7::construct_nodal_septic(p, (0x7700 ^ p) + salt, &mut s_ops);
                if let Some(fkm) = FastKmJac7::build(&sep, &mut s_ops) {
                    found = Some((sep, fkm, s_ops.fpm()));
                    break;
                }
            }
            found.expect("FastKmJac7 must construct on canonical 8-nodal septic")
        };

        let pencil = AdjointCubicPencil7::build(&septic).expect("8-node adjoint cubic pencil");
        let (ac_rep, _) = pencil.run_sieve(&septic);
        non_dlp_benchmark_runs += 1;

        let mut grp_ops = OpCounter::new();
        let pt_a = km.divisor_from_eval_point(0, &mut grp_ops).unwrap();
        let pt_b = km.divisor_from_eval_point(25, &mut grp_ops).unwrap();
        let mut add_ops = OpCounter::new();
        let d1 = km.add(&pt_a, &pt_b, &mut add_ops).unwrap();
        let single_add_fpm = add_ops.fpm();
        let ba = km.add(&pt_b, &pt_a, &mut grp_ops).unwrap();
        let neg_a = km.neg(&pt_a, &mut grp_ops).unwrap();
        let z_chk = km.add(&pt_a, &neg_a, &mut grp_ops).unwrap();
        assert!(
            km.equal(&d1, &ba, &mut grp_ops) && km.is_zero(&z_chk, &mut grp_ops),
            "FastKmJac7 axioms must hold at p={p}"
        );

        let sec_of = (17u128 + (p as u128 % 19)) | 1;
        let mut plant_ops = OpCounter::new();
        let d2_of = km.scalar_mul(&d1, sec_of, &mut plant_ops).unwrap();
        let mut of_ops = OpCounter::new();
        let out_of =
            solve_fast_km_jacobian7_dlp(&septic, &km, &d1, &d2_of, None, 0x5500 ^ p, &mut of_ops);
        assert!(
            out_of.solved,
            "Order-Free FastKmJac7 DLP must solve at p={p} (rank={}, ord={})",
            out_of.pic0_basis_rank, out_of.recovered_order_multiple
        );
        let w_of = out_of.witness.unwrap();
        assert!(km.equal(
            &km.scalar_mul(&d1, w_of, &mut plant_ops).unwrap(),
            &d2_of,
            &mut plant_ops
        ));
        disjoint_order_free_solves += 1;

        let ord_cert = out_of.recovered_order_multiple;
        let sec_ko = (29u128 + (p as u128 % 23)) | 1;
        let d2_ko = km.scalar_mul(&d1, sec_ko, &mut plant_ops).unwrap();
        let mut ko_ops = OpCounter::new();
        let out_ko = solve_fast_km_jacobian7_dlp(
            &septic,
            &km,
            &d1,
            &d2_ko,
            Some(ord_cert),
            0x5600 ^ p,
            &mut ko_ops,
        );
        assert!(
            out_ko.solved,
            "Known-Order FastKmJac7 DLP must solve at p={p}"
        );
        let w_ko = out_ko.witness.unwrap();
        assert!(km.equal(
            &km.scalar_mul(&d1, w_ko, &mut plant_ops).unwrap(),
            &d2_ko,
            &mut plant_ops
        ));
        disjoint_known_order_solves += 1;

        fast_km_scaling_pts.push((p as f64, out_of.total_fpm as f64));
        eprintln!(
            "R5-L2 FastKmJac7 p={:>3} m_eval={} | add_fpm={} | OF_fpm={} KO_fpm={} | 2hit={} deg3={} pel_rej={} | ord={}",
            p,
            km.m_eval,
            single_add_fpm,
            out_of.total_fpm,
            out_ko.total_fpm,
            ac_rep.two_hit_buckets,
            ac_rep.deg3_residuals_certified,
            ac_rep.deg3_pellet_rejected,
            ord_cert
        );
        fast_km_ladder_blocks.push(format!(
            "    {{\"p\": {}, \"d0\": 15, \"dims\": [9, 24, 39], \"m_eval\": {}, \"pic0_rank\": {}, \"setup_fpm\": {}, \"single_add_fpm\": {}, \"order_free_dlp_verified\": true, \"order_free_dlp_fpm\": {}, \"known_order_dlp_verified\": true, \"known_order_dlp_fpm\": {}, \"recovered_ord_mult\": \"{}\", \"adjoint_two_hit_buckets\": {}, \"adjoint_deg3_certified\": {}, \"adjoint_deg3_pellet_rejected\": {}, \"adjoint_deg3_splits\": {}}}",
            p,
            km.m_eval,
            out_of.pic0_basis_rank,
            setup_fpm,
            single_add_fpm,
            out_of.total_fpm,
            out_ko.total_fpm,
            ord_cert,
            ac_rep.two_hit_buckets,
            ac_rep.deg3_residuals_certified,
            ac_rep.deg3_pellet_rejected,
            ac_rep.deg3_split_hits
        ));

        if p == 127 {
            let mut r4_setup = OpCounter::new();
            let km_r4 = KmJacobian7::build(&septic, &mut r4_setup).unwrap();
            let a4 = km_r4.divisor_from_eval_point(0, &mut r4_setup).unwrap();
            let b4 = km_r4.divisor_from_eval_point(25, &mut r4_setup).unwrap();
            let mut r4_add_ops = OpCounter::new();
            let d1_r4 = km_r4.add(&a4, &b4, &mut r4_add_ops).unwrap();
            let r4_single_add_fpm = r4_add_ops.fpm();

            let mut r4_plant = OpCounter::new();
            let d2_r4 = km_r4.scalar_mul(&d1_r4, sec_of, &mut r4_plant).unwrap();
            let mut r4_dlp_ops = OpCounter::new();
            let out_r4 = solve_km_jacobian7_dlp(
                &septic,
                &km_r4,
                &d1_r4,
                &d2_r4,
                0x5500 ^ p,
                &mut r4_dlp_ops,
            );
            assert!(
                out_r4.solved,
                "Frozen-R4 KmJacobian7 baseline DLP must solve at p=127"
            );
            let w_r4 = out_r4.witness.unwrap();
            assert!(km_r4.equal(
                &km_r4.scalar_mul(&d1_r4, w_r4, &mut r4_plant).unwrap(),
                &d2_r4,
                &mut r4_plant
            ));
            disjoint_order_free_solves += 1;

            let add_speedup = r4_single_add_fpm as f64 / single_add_fpm.max(1) as f64;
            let of_dlp_speedup = out_r4.total_fpm as f64 / out_of.total_fpm.max(1) as f64;
            let ko_dlp_speedup = out_r4.total_fpm as f64 / out_ko.total_fpm.max(1) as f64;
            eprintln!(
                "R5-vs-R4 KmJac7 p=127 | add: {} vs {} ({:.2}x) | OF DLP: {} vs {} ({:.2}x) | KO DLP: {} ({:.2}x)",
                r4_single_add_fpm, single_add_fpm, add_speedup,
                out_r4.total_fpm, out_of.total_fpm, of_dlp_speedup,
                out_ko.total_fpm, ko_dlp_speedup
            );
            r4_vs_r5_km_p127_block = format!(
                "  \"r5_vs_r4_km_p127\": {{\n    \"p\": 127,\n    \"r4_d0\": 19,\n    \"r4_dims\": [13, 32, 51],\n    \"r4_m_eval\": {},\n    \"r4_single_add_fpm\": {},\n    \"r4_order_free_dlp_fpm\": {},\n    \"r5_d0\": 15,\n    \"r5_dims\": [9, 24, 39],\n    \"r5_m_eval\": {},\n    \"r5_single_add_fpm\": {},\n    \"r5_order_free_dlp_fpm\": {},\n    \"r5_known_order_dlp_fpm\": {},\n    \"add_speedup_r5_vs_r4\": {:.3},\n    \"order_free_dlp_speedup_r5_vs_r4\": {:.3},\n    \"known_order_dlp_speedup_r5_vs_r4\": {:.3}\n  }}",
                km_r4.m_eval,
                r4_single_add_fpm,
                out_r4.total_fpm,
                km.m_eval,
                single_add_fpm,
                out_of.total_fpm,
                out_ko.total_fpm,
                add_speedup,
                of_dlp_speedup,
                ko_dlp_speedup
            );
        }
    }
    let beta_fast_km = fit_log_log_beta(&fast_km_scaling_pts);

    // ── 2. R5-L1: Division-Free Pellet–Stickelberger + Scaled 2-Prime NTT Remainder Tree (`p in {1009, 2053, 4099}`) ──
    let mut r5_l1_blocks = Vec::new();
    for &p in &[1009u64, 2053, 4099] {
        let curve = Curve7::select_canonical_general(p);
        let mut ops_t = OpCounter::new();
        let tables = FieldTables::build(p, &mut ops_t);
        let fb = FactorBase7::build(&curve, &tables, &mut ops_t);

        let mut sb_setup = OpCounter::new();
        let sb_oracle = BernsteinRemainderOracle::build(&fb, &mut sb_setup);
        let mut ntt_setup = OpCounter::new();
        let ntt_oracle = NttRemainderOracle::build(&fb, &mut ntt_setup);

        let mut rng_d = Rng64::new(0x5100 ^ p);
        let mut ops_d = OpCounter::new();
        let divs: Vec<Divisor7> = (0..1024)
            .map(|_| sample_mixed_random_divisor(&curve, &mut rng_d, &mut ops_d))
            .collect();

        let mut ops_pel = OpCounter::new();
        let mut pel_rejected = 0usize;
        for d in &divs {
            if !pellet_allows_even_parity_split(&d.u, p, &mut ops_pel) {
                pel_rejected += 1;
            }
        }
        non_dlp_benchmark_runs += 1;

        let mut ops_sb = OpCounter::new();
        let mut ops_ntt = OpCounter::new();
        let mut r_sb = Rng64::new(0xF001 ^ p);
        let mut r_ntt = Rng64::new(0xF001 ^ p);
        let rs = sb_oracle.classify_batch(&divs, &fb, &tables, &mut r_sb, &mut ops_sb);
        let rn = ntt_oracle.classify_batch(&divs, &fb, &tables, &mut r_ntt, &mut ops_ntt);
        let mut hits = 0usize;
        for (a, b) in rs.iter().zip(rn.iter()) {
            assert_eq!(a.is_some(), b.is_some());
            if b.is_some() {
                hits += 1;
            }
        }
        non_dlp_benchmark_runs += 2;
        let speedup = ops_sb.fpm() as f64 / ops_ntt.fpm().max(1) as f64;
        r5_l1_blocks.push(format!(
            "    {{\"p\": {}, \"fb1_size\": {}, \"pellet_rejected_of_1024\": {}, \"pellet_fpm\": {}, \"m\": 1024, \"hits\": {}, \"schoolbook_fpm\": {}, \"ntt_fpm\": {}, \"ntt_speedup_vs_schoolbook\": {:.3}}}",
            p,
            fb.len(),
            pel_rejected,
            ops_pel.fpm(),
            hits,
            ops_sb.fpm(),
            ops_ntt.fpm(),
            speedup
        ));
    }

    // ── 3. R5-L3/L4: Zero-Walk Multi-Rung Kedlaya Hyperelliptic `Jac(C_7)` Ladder (`p in {17, 23, 31, 41, 53}`) ──
    let mut kedlaya_blocks = Vec::new();
    let mut kedlaya_scaling_pts: Vec<(f64, f64)> = Vec::new();
    for &p in &[17u64, 23, 31, 41, 53] {
        let rung = select_canonical_kedlaya_rung(p);
        let mut ops_k = OpCounter::new();
        let mut rng_k = Rng64::new(0x7000 ^ p);
        let cof = rung.jac_order / rung.r;
        let d1 =
            loop {
                let cand = sample_random_divisor(&rung.curve, &mut rng_k, &mut ops_k)
                    .scalar_mul_u128(cof, &rung.curve, &mut ops_k);
                if !cand.is_identity() {
                    break cand;
                }
            };
        let secret_d = (12345u128 + p as u128 * 97) % rung.r;
        let d2 = d1.scalar_mul_u128(secret_d, &rung.curve, &mut ops_k);
        let out = solve_pure_ic(
            PureIcMethod::R4L4MarkowitzDelayedBw(4),
            &rung.curve,
            &d1,
            &d2,
            Some(rung.r),
            0x7000 ^ p,
        );
        assert!(out.solved && out.witness == Some(secret_d));
        disjoint_known_order_solves += 1;
        kedlaya_scaling_pts.push((p as f64, out.phase_ops.total().fpm() as f64));
        kedlaya_blocks.push(format!(
            "    {{\"p\": {}, \"jac_order\": \"{}\", \"r\": {}, \"fb1_size\": {}, \"verified\": true, \"total_fpm\": {}, \"linalg_fpm\": {}}}",
            p,
            rung.jac_order,
            rung.r,
            rung.fb1_size,
            out.phase_ops.total().fpm(),
            out.phase_ops.linalg.fpm()
        ));
    }
    let beta_kedlaya_r5 = fit_log_log_beta(&kedlaya_scaling_pts);

    // ── 4. Head-to-Head at `p = 41` + Real `Jac(C_7)(F_41)` 2-Core SGE & Adaptive `b = 4 / 8 / 16` Delayed BW ──
    let rung41 = select_canonical_kedlaya_rung(41);
    let mut ops41 = OpCounter::new();
    let mut rng41 = Rng64::new(0x4141_0007);
    let cof41 = rung41.jac_order / rung41.r;
    let d1_41 =
        loop {
            let cand = sample_random_divisor(&rung41.curve, &mut rng41, &mut ops41)
                .scalar_mul_u128(cof41, &rung41.curve, &mut ops41);
            if !cand.is_identity() {
                break cand;
            }
        };
    let secret_d41 = 12345u128 % rung41.r;
    let d2_41 = d1_41.scalar_mul_u128(secret_d41, &rung41.curve, &mut ops41);

    let mut h2h_blocks = Vec::new();
    for method in [
        PureIcMethod::R2L4BoundedDcap(3),
        PureIcMethod::R3L4BlockWiedemannB4(3),
        PureIcMethod::R4L3BiGraySplitEvenSieve,
        PureIcMethod::R4L4MarkowitzDelayedBw(4),
    ] {
        let mut totals = Vec::new();
        let mut las = Vec::new();
        for s in 0..3u64 {
            let out = solve_pure_ic(
                method,
                &rung41.curve,
                &d1_41,
                &d2_41,
                Some(rung41.r),
                0x5400 + s,
            );
            assert!(out.solved && out.witness == Some(secret_d41));
            disjoint_known_order_solves += 1;
            totals.push(out.phase_ops.total().fpm());
            las.push(out.phase_ops.linalg.fpm());
        }
        h2h_blocks.push(format!(
            "    {{\"method\": \"{}\", \"p\": 41, \"r\": {}, \"seeds\": 3, \"all_verified\": true, \"median_total_fpm\": {}, \"median_linalg_fpm\": {}}}",
            method.name(),
            rung41.r,
            median_u64(&totals),
            median_u64(&las)
        ));
    }

    let mut ops_h = OpCounter::new();
    let tables41 = FieldTables::build(41, &mut ops_h);
    let fb41 = FactorBase7::build(&rung41.curve, &tables41, &mut ops_h);
    let kz41: Vec<bool> = fb41.points.iter().map(|&(_, y)| y == 0).collect();
    let act_idx41: Vec<usize> = (0..fb41.len()).filter(|&i| !kz41[i]).collect();
    let num_act41 = act_idx41.len();
    let mut rng_h = Rng64::new(0xDC41);
    let mut real_rels41: Vec<LpRelation> = Vec::new();
    let mut seen41: HashSet<u64> = HashSet::new();
    let (mut h_0lp, mut h_1lp, mut h_cands) = (0usize, 0usize, 0u64);
    harvest_zero_walk_d1_anchors(
        &rung41.curve,
        &fb41,
        &tables41,
        &d1_41,
        rung41.r,
        3,
        &mut real_rels41,
        &mut seen41,
        &mut h_0lp,
        &mut h_1lp,
        &mut h_cands,
        &mut ops_h,
    );
    let mut inv_buf41 = Vec::with_capacity(16);
    let mut picked41 = vec![false; fb41.len()];
    loop {
        let mut pts8 = [(0usize, 1i8); 8];
        let mut cnt = 0usize;
        while cnt < 8 {
            let idx = act_idx41[rng_h.gen_range_usize(num_act41)];
            if !picked41[idx] {
                picked41[idx] = true;
                let sgn = if cnt == 0 || (rng_h.next_u64() & 1) == 0 {
                    1i8
                } else {
                    -1i8
                };
                pts8[cnt] = (idx, sgn);
                cnt += 1;
            }
        }
        for &(idx, _) in &pts8 {
            picked41[idx] = false;
        }
        let w_div41 =
            algebraic_reduce_8tuple_fb(&rung41.curve, &fb41, &pts8, &mut inv_buf41, &mut ops_h);
        if let Some(dec) = try_split_divisor(
            &w_div41,
            SplitMode::Quad2Lp,
            &fb41,
            &tables41,
            &mut rng_h,
            &mut ops_h,
        ) {
            let mut fb_terms: Vec<(usize, u128)> = Vec::with_capacity(8 + dec.linear_hits.len());
            for &(idx, sgn) in &pts8 {
                fb_terms.push((idx, if sgn > 0 { 1 } else { rung41.r - 1 }));
            }
            for &(i, s) in &dec.linear_hits {
                if s == 1 {
                    fb_terms.push((i, 1));
                } else if s == -1 {
                    fb_terms.push((i, rung41.r - 1));
                }
            }
            let lp_terms: Vec<(u64, u128)> = dec
                .quad_hits
                .iter()
                .filter_map(|q| {
                    if q.sign == 1 {
                        Some((q.q2_key, 1))
                    } else if q.sign == -1 {
                        Some((q.q2_key, rung41.r - 1))
                    } else {
                        None
                    }
                })
                .collect();
            if let Some(rel) = LpRelation::canonicalize(fb_terms, lp_terms, 0, rung41.r) {
                if seen41.insert(rel.dedup_signature(rung41.r)) {
                    real_rels41.push(rel);
                    if real_rels41.len() >= num_act41 + 24 {
                        let (kept, lps) = prune_2core(&real_rels41);
                        if kept.len() >= num_act41 + lps.len() + 8 {
                            break;
                        }
                    }
                }
            }
        }
    }
    let mut ops_r3_bw = OpCounter::new();
    let mut r_r3 = Rng64::new(0x4444);
    let (sol_r3, r3_passes) = solve_bounded_dcap_block_wiedemann_b4(
        &real_rels41,
        fb41.len(),
        &kz41,
        3,
        rung41.r,
        &mut r_r3,
        &mut ops_r3_bw,
    )
    .expect("R3 BW D_cap=3 must solve");
    let mut ops_r5_bw = OpCounter::new();
    let mut r_r5 = Rng64::new(0x4444);
    let (sol_r5, sge_stats) = solve_markowitz_sge_delayed_bw(
        &real_rels41,
        fb41.len(),
        &kz41,
        4,
        rung41.r,
        &mut r_r5,
        &mut ops_r5_bw,
    )
    .expect("R5 Markowitz+DelayedBW must solve");
    assert_eq!(sol_r3.fb_logs, sol_r5.fb_logs);
    non_dlp_benchmark_runs += 2;

    let mut bw_scale_blocks = Vec::new();
    let r_mod = 1_000_000_007u128;
    for &(n_dim, exp_b) in &[(64usize, 8usize), (128usize, 16usize)] {
        let mut rng_m = Rng64::new(0x55B8 ^ n_dim as u64);
        let true_x: Vec<u128> = (0..n_dim).map(|k| 131 + (k as u128) * 19).collect();
        let mut rows = Vec::with_capacity(n_dim + 12);
        for ri in 0..(n_dim + 12) {
            let mut entries = Vec::with_capacity(6);
            let mut rhs = 0u128;
            for k in 0..5 {
                let col = (ri + k * 11) % n_dim;
                let c = if k < 3 { 1 } else { r_mod - 1 };
                entries.push((col, c));
                rhs = (rhs + c * true_x[col]) % r_mod;
            }
            entries.sort_unstable_by_key(|&(c, _)| c);
            entries.dedup_by(|b, a| {
                if a.0 == b.0 {
                    a.1 = (a.1 + b.1) % r_mod;
                    true
                } else {
                    false
                }
            });
            entries.retain(|&(_, c)| c != 0);
            rows.push((entries, rhs));
        }
        let mut ops_b = OpCounter::new();
        let (sol_b, passes_b, b_used) =
            block_wiedemann_delayed_solve(&rows, n_dim, r_mod, &mut rng_m, &mut ops_b)
                .expect("b=8/b=16 sign-split delayed BW must solve");
        assert_eq!(sol_b, true_x);
        assert_eq!(b_used, exp_b);
        non_dlp_benchmark_runs += 1;
        bw_scale_blocks.push(format!(
            "    {{\"ncols\": {}, \"block_size\": {}, \"spmv_passes\": {}, \"la_fpm\": {}}}",
            n_dim,
            b_used,
            passes_b,
            ops_b.fpm()
        ));
    }

    // ── 5. R5-L4: Zero-Walk Unimodular `Z`-SGE Order-Free (`r = None`) Multi-Target `K in {1, 4, 16, 32}` ──
    let rung17 = select_canonical_kedlaya_rung(17);
    let cof17 = rung17.jac_order / rung17.r;
    let d1_17 =
        loop {
            let cand = sample_random_divisor(&rung17.curve, &mut rng41, &mut ops41)
                .scalar_mul_u128(cof17, &rung17.curve, &mut ops41);
            if !cand.is_identity() {
                break cand;
            }
        };
    let mut mt_blocks = Vec::new();
    for &k_cnt in &[1usize, 4, 16, 32] {
        let targets: Vec<Divisor7> = (0..k_cnt)
            .map(|idx| {
                let s = (101u128 + (idx as u128) * 313) % rung17.r;
                d1_17.scalar_mul_u128(s, &rung17.curve, &mut ops41)
            })
            .collect();
        let mt = solve_order_free_crt_multi_target(
            &rung17.curve,
            &d1_17,
            &targets,
            0x1700 + k_cnt as u64,
        );
        assert_eq!(mt.solved_count, k_cnt);
        disjoint_order_free_solves += k_cnt;
        mt_blocks.push(format!(
            "    {{\"k_targets\": {}, \"solved_count\": {}, \"cold_basis_fpm\": {}, \"total_fpm\": {}, \"fpm_per_target\": {:.2}}}",
            mt.k_targets, mt.solved_count, mt.cold_basis_fpm, mt.total_fpm, mt.fpm_per_target
        ));
    }

    // ── 6. Controls: Paired-Seed A/A, 6/6 Negatives, & Deterministic Bitwise Replay ──
    let mut aa_a = Vec::new();
    let mut aa_b = Vec::new();
    for s in 0..3u64 {
        let oa = solve_pure_ic(
            PureIcMethod::R4L4MarkowitzDelayedBw(4),
            &rung41.curve,
            &d1_41,
            &d2_41,
            Some(rung41.r),
            0xAA00 + s,
        );
        let ob = solve_pure_ic(
            PureIcMethod::R4L4MarkowitzDelayedBw(4),
            &rung41.curve,
            &d1_41,
            &d2_41,
            Some(rung41.r),
            0xBB00 + s,
        );
        assert!(oa.solved && ob.solved);
        disjoint_control_solves += 2;
        aa_a.push(oa.phase_ops.total().fpm());
        aa_b.push(ob.phase_ops.total().fpm());
    }
    let aa_ratio = median_u64(&aa_a) as f64 / median_u64(&aa_b).max(1) as f64;

    let mut neg_rejected = 0usize;
    if assert_ordinary_nonspecial_elliptic(61, 0, 5)
        == Err(CurveRejectReason::SpecialEllipticJInvariant)
    {
        neg_rejected += 1;
    }
    if assert_ordinary_nonspecial_elliptic(61, 5, 0)
        == Err(CurveRejectReason::SpecialEllipticJInvariant)
    {
        neg_rejected += 1;
    }
    let mut cyc = [0u64; 16];
    cyc[0] = 3;
    cyc[15] = 1;
    if Curve7::try_new_ordinary_general(31, &cyc).is_err() {
        neg_rejected += 1;
    }
    if rung41
        .curve
        .validate_order_non_degenerate(None, 41)
        .is_err()
    {
        neg_rejected += 1;
    }
    if rung41
        .curve
        .validate_order_non_degenerate(None, 40)
        .is_err()
    {
        neg_rejected += 1;
    }
    let bad_div = Divisor7 {
        u: d1_41.u,
        v: d1_41.v.add(
            &hecdlp_pure_ic_r5_g7_20261213::poly::Poly::constant(1, 41),
            41,
            &mut ops41,
        ),
    };
    if !solve_pure_ic(
        PureIcMethod::R4L4MarkowitzDelayedBw(4),
        &rung41.curve,
        &d1_41,
        &bad_div,
        Some(rung41.r),
        0x9999,
    )
    .solved
    {
        neg_rejected += 1;
    }
    assert_eq!(neg_rejected, 6);

    let rep1 = solve_pure_ic(
        PureIcMethod::R4L4MarkowitzDelayedBw(4),
        &rung41.curve,
        &d1_41,
        &d2_41,
        Some(rung41.r),
        0xDE7E,
    );
    let rep2 = solve_pure_ic(
        PureIcMethod::R4L4MarkowitzDelayedBw(4),
        &rung41.curve,
        &d1_41,
        &d2_41,
        Some(rung41.r),
        0xDE7E,
    );
    let replay_exact =
        rep1.solved && rep1.witness == rep2.witness && rep1.phase_ops == rep2.phase_ops;
    assert!(replay_exact);
    disjoint_control_solves += 2;

    let total_disjoint_dlp_solves =
        disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves;

    let json = format!(
        "{{\n\
  \"campaign\": \"hecdlp_pure_ic_r5_g7_20261213\",\n\
  \"genus\": 7,\n\
  \"pure_index_calculus_only\": true,\n\
  \"strictly_ordinary_general_curves_only\": true,\n\
  \"solve_accounting\": {{\n\
    \"disjoint_known_order_solves\": {},\n\
    \"disjoint_order_free_solves\": {},\n\
    \"disjoint_control_solves\": {},\n\
    \"total_disjoint_dlp_solves\": {},\n\
    \"non_dlp_benchmark_runs\": {}\n\
  }},\n\
  \"r5_l2_fast_km_jac7_multi_prime_ladder\": [\n{}\n  ],\n\
  \"r5_l2_fast_km_beta_p\": {:.4},\n\
{},\n\
  \"r5_l1_pellet_and_scaled_ntt\": [\n{}\n  ],\n\
  \"r5_kedlaya_multi_rung_e2e\": [\n{}\n  ],\n\
  \"r5_kedlaya_beta_p\": {:.4},\n\
  \"r5_h2h_p41\": [\n{}\n  ],\n\
  \"r5_l3_l4_markowitz_sge_p41\": {{\n\
    \"cols_before\": {},\n\
    \"cols_core\": {},\n\
    \"cols_eliminated\": {},\n\
    \"r3_bw_la_fpm\": {},\n\
    \"r3_bw_passes\": {},\n\
    \"r5_sge_delayed_bw_la_fpm\": {},\n\
    \"r5_sge_delayed_bw_passes\": {},\n\
    \"r5_block_size_used\": {}\n\
  }},\n\
  \"r5_l4_sign_split_bw_b8_b16\": [\n{}\n  ],\n\
  \"r5_l4_order_free_crt_multi_target_p17\": [\n{}\n  ],\n\
  \"controls\": {{\n\
    \"aa_control\": {{\"p\": 41, \"same_curve_same_target\": true, \"paired_seeds\": 3, \"ratio_a_over_b\": {:.4}}},\n\
    \"negative_controls\": {{\"total\": 6, \"cleanly_rejected\": {}}},\n\
    \"deterministic_replay_exact\": {}\n\
  }}\n\
}}\n",
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        total_disjoint_dlp_solves,
        non_dlp_benchmark_runs,
        fast_km_ladder_blocks.join(",\n"),
        beta_fast_km,
        r4_vs_r5_km_p127_block,
        r5_l1_blocks.join(",\n"),
        kedlaya_blocks.join(",\n"),
        beta_kedlaya_r5,
        h2h_blocks.join(",\n"),
        sge_stats.cols_before,
        sge_stats.cols_core,
        sge_stats.cols_eliminated,
        ops_r3_bw.fpm(),
        r3_passes,
        ops_r5_bw.fpm(),
        sge_stats.spmv_passes,
        sge_stats.block_size_used,
        bw_scale_blocks.join(",\n"),
        mt_blocks.join(",\n"),
        aa_ratio,
        neg_rejected,
        replay_exact
    );

    if let Some(parent) = out_path.parent() {
        let _ = fs::create_dir_all(parent);
    }
    fs::write(&out_path, json).expect("failed to write r5 campaign receipt");
    eprintln!("Wrote {}.", out_path.display());
}

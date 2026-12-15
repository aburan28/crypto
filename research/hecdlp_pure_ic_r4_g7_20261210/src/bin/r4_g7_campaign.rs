//! Round-4 Pure Index Calculus Frontier (`g = 7`) Benchmark Campaign Runner.
//! Strictly ordinary general asymmetric curves (`Cartier-Manin rank = 7`, zero non-IC code).

use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::PathBuf;

use hecdlp_pure_ic_r4_g7_20261210::adjoint_cubic::AdjointCubicPencil7;
use hecdlp_pure_ic_r4_g7_20261210::curve::{
    assert_ordinary_nonspecial_elliptic, sample_mixed_random_divisor, sample_random_divisor,
    Curve7, CurveRejectReason, Divisor7,
};
use hecdlp_pure_ic_r4_g7_20261210::field::{FieldTables, OpCounter, Rng64};
use hecdlp_pure_ic_r4_g7_20261210::kedlaya::select_canonical_kedlaya_rung;
use hecdlp_pure_ic_r4_g7_20261210::khuri_makdisi::{solve_km_jacobian7_dlp, KmJacobian7};
use hecdlp_pure_ic_r4_g7_20261210::linalg::{
    prune_2core, solve_bounded_dcap_block_wiedemann_b4, solve_markowitz_sge_delayed_bw, LpRelation,
};
use hecdlp_pure_ic_r4_g7_20261210::ntt::NttRemainderOracle;
use hecdlp_pure_ic_r4_g7_20261210::pellet::pellet_allows_even_parity_split;
use hecdlp_pure_ic_r4_g7_20261210::plane_septic::PlaneSeptic7;
use hecdlp_pure_ic_r4_g7_20261210::solvers::{
    algebraic_reduce_8tuple_fb, harvest_zero_walk_d1_anchors, solve_order_free_crt_multi_target,
    solve_pure_ic, PureIcMethod,
};
use hecdlp_pure_ic_r4_g7_20261210::splitting::{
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

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("receipts/r4_genus7_campaign.json");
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

    // ── 1. R4-L1: Pellet-Stickelberger Prefilter + Scaled 2-Prime NTT Remainder Tree ──
    let mut r4_l1_blocks = Vec::new();
    for &p in &[1009u64, 2053, 4099] {
        let curve = Curve7::select_canonical_general(p);
        let mut ops_t = OpCounter::new();
        let tables = FieldTables::build(p, &mut ops_t);
        let fb = FactorBase7::build(&curve, &tables, &mut ops_t);

        let mut sb_setup = OpCounter::new();
        let sb_oracle = BernsteinRemainderOracle::build(&fb, &mut sb_setup);
        let mut ntt_setup = OpCounter::new();
        let ntt_oracle = NttRemainderOracle::build(&fb, &mut ntt_setup);

        let mut rng_d = Rng64::new(0x4100 ^ p);
        let mut ops_d = OpCounter::new();
        let divs: Vec<Divisor7> = (0..1024)
            .map(|_| sample_mixed_random_divisor(&curve, &mut rng_d, &mut ops_d))
            .collect();

        // Pellet-Stickelberger discriminant-parity prefilter rejection rate on 1024 mixed divisors
        let mut ops_pel = OpCounter::new();
        let mut pel_rejected = 0usize;
        for d in &divs {
            if !pellet_allows_even_parity_split(&d.u, p, &mut ops_pel) {
                pel_rejected += 1;
            }
        }

        let mut m_entries = Vec::new();
        for &m in &[256usize, 512, 1024] {
            let mut ops_sb = OpCounter::new();
            let mut ops_ntt = OpCounter::new();
            let mut r_sb = Rng64::new(0xF001 ^ p);
            let mut r_ntt = Rng64::new(0xF001 ^ p);
            let mut hits = 0usize;
            for chunk in divs.chunks(m) {
                let rs = sb_oracle.classify_batch(chunk, &fb, &tables, &mut r_sb, &mut ops_sb);
                let rn = ntt_oracle.classify_batch(chunk, &fb, &tables, &mut r_ntt, &mut ops_ntt);
                for (a, b) in rs.iter().zip(rn.iter()) {
                    assert_eq!(a.is_some(), b.is_some());
                    if b.is_some() {
                        hits += 1;
                    }
                }
            }
            non_dlp_benchmark_runs += 2;
            let speedup = ops_sb.fpm() as f64 / ops_ntt.fpm().max(1) as f64;
            m_entries.push(format!(
                "{{\"m\": {}, \"hits\": {}, \"schoolbook_fpm\": {}, \"ntt_fpm\": {}, \"ntt_speedup_vs_schoolbook\": {:.3}}}",
                m, hits, ops_sb.fpm(), ops_ntt.fpm(), speedup
            ));
        }
        eprintln!(
            "R4-L1 p={:>4} |FB|={:>4} | pellet_rejected={}/1024 ({:.1}%) | {}",
            p,
            fb.len(),
            pel_rejected,
            100.0 * pel_rejected as f64 / 1024.0,
            m_entries.last().unwrap()
        );
        r4_l1_blocks.push(format!(
            "    {{\"p\": {}, \"fb1_size\": {}, \"pellet_rejected_of_1024\": {}, \"pellet_fpm\": {}, \"sb_setup_fpm\": {}, \"ntt_setup_fpm\": {}, \"batches\": [{}]}}",
            p,
            fb.len(),
            pel_rejected,
            ops_pel.fpm(),
            sb_setup.fpm(),
            ntt_setup.fpm(),
            m_entries.join(", ")
        ));
    }

    // ── 2. R4-L2: 8-Node Adjoint Cubic Pencil (`deg 7 -> deg 5 -> deg 4`) + Genuine `KmJacobian7` ──
    let mut phi7_blocks = Vec::new();
    for &p in &[31u64, 47, 61, 89, 127] {
        let mut setup_ops = OpCounter::new();
        let septic = PlaneSeptic7::construct_nodal_septic(p, 0x7700 ^ p, &mut setup_ops);
        let (r3_rep, _) = septic.run_node_anchored_pencil_sieve(setup_ops.fpm());
        let pencil = AdjointCubicPencil7::build(&septic).expect("8-node adjoint cubic pencil");
        let (r4_rep, _) = pencil.run_sieve(&septic);
        non_dlp_benchmark_runs += 2;

        let mut km_ops = OpCounter::new();
        let (km_verified, km_live_dlp_solves, km_basis_rank, km_ord_mult) = if p == 127 {
            let km = KmJacobian7::build(&septic, &mut km_ops).expect("KmJacobian7 at p=127");
            let a = km.divisor_from_eval_point(0, &mut km_ops).unwrap();
            let b = km.divisor_from_eval_point(25, &mut km_ops).unwrap();
            let ab = km.add(&a, &b, &mut km_ops).unwrap();
            let ba = km.add(&b, &a, &mut km_ops).unwrap();
            let neg_a = km.neg(&a, &mut km_ops).unwrap();
            let a_minus_a = km.add(&a, &neg_a, &mut km_ops).unwrap();
            let ok = km.equal(&ab, &ba, &mut km_ops) && km.is_zero(&a_minus_a, &mut km_ops);
            assert!(ok, "KmJacobian7 group axioms must verify at p=127");

            // Live coordinate-only `[d_hat] D_1 == D_2` DLP solves on `KmJacobian7` `J(D'_7)(F_127)`!
            let mut solved_km = 0usize;
            let mut last_rank = 0usize;
            let mut last_ord = 0u128;
            for (t_idx, &sec_km) in [19u128, 37u128].iter().enumerate() {
                let d2_km = km
                    .scalar_mul(&ab, sec_km, &mut km_ops)
                    .expect("KmJacobian7 target scalar_mul");
                let out_km = solve_km_jacobian7_dlp(
                    &septic,
                    &km,
                    &ab,
                    &d2_km,
                    0x1270 + t_idx as u64,
                    &mut km_ops,
                );
                assert!(out_km.solved, "Live KmJacobian7 DLP must solve at p=127");
                let d_hat = out_km.witness.unwrap();
                let lhs_km = km.scalar_mul(&ab, d_hat, &mut km_ops).unwrap();
                assert!(
                    km.equal(&lhs_km, &d2_km, &mut km_ops),
                    "[d_hat] D_1 == D_2 must verify on KmJacobian7"
                );
                solved_km += 1;
                disjoint_order_free_solves += 1;
                last_rank = out_km.pic0_basis_rank;
                last_ord = out_km.recovered_order_multiple;
            }
            (ok, solved_km, last_rank, last_ord)
        } else {
            (false, 0, 0, 0)
        };
        eprintln!(
            "R4-L2 Phi_7 p={:>3} | R3_NodeLine={:.1} FPM/rel ({} hits) vs R4_AdjointCubic={:.1} FPM/rel ({} deg5, {} 4hit) | KmVerified={} KmLiveSolves={}",
            p,
            r3_rep.fpm_per_relation,
            r3_rep.deg5_full_hits,
            r4_rep.fpm_per_relation,
            r4_rep.deg5_full_hits,
            r4_rep.deg5_4hit_vieta,
            km_verified,
            km_live_dlp_solves
        );
        phi7_blocks.push(format!(
            "    {{\"p\": {}, \"r3_node_deg5_hits\": {}, \"r3_fpm_per_rel\": {:.2}, \"r4_cubic_deg5_hits\": {}, \"r4_cubic_4hit_vieta\": {}, \"r4_cubic_fpm_per_rel\": {:.2}, \"km_verified\": {}, \"km_live_dlp_solves\": {}, \"km_pic0_basis_rank\": {}, \"km_recovered_ord_mult\": \"{}\", \"km_ops_fpm\": {}}}",
            p,
            r3_rep.deg5_full_hits,
            r3_rep.fpm_per_relation,
            r4_rep.deg5_full_hits,
            r4_rep.deg5_4hit_vieta,
            r4_rep.fpm_per_relation,
            km_verified,
            km_live_dlp_solves,
            km_basis_rank,
            km_ord_mult,
            km_ops.fpm()
        ));
    }

    // ── 3. Multi-Rung Kedlaya Live Coordinate-Only E2E HECDLP (`p in {17, 23, 31, 41, 53}`) ──
    let mut kedlaya_blocks = Vec::new();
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
        eprintln!(
            "KEDLAYA E2E p={:>2} r={:>10} |FB|={:>2} | solved=true | total_fpm={}",
            p,
            rung.r,
            rung.fb1_size,
            out.phase_ops.total().fpm()
        );
        kedlaya_blocks.push(format!(
            "    {{\"p\": {}, \"jac_order\": \"{}\", \"r\": {}, \"fb1_size\": {}, \"verified\": true, \"total_fpm\": {}}}",
            p,
            rung.jac_order,
            rung.r,
            rung.fb1_size,
            out.phase_ops.total().fpm()
        ));
    }

    // ── 4. Head-to-Head R4-L4 vs Frozen-R3 & Markowitz SGE on Real `Jac(C_7)(F_41)` ──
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
                0x4400 + s,
            );
            assert!(
                out.solved && out.witness == Some(secret_d41),
                "h2h p=41 failed: method={} seed={} status={} solved={} witness={:?} expected={} rels={} cands={}",
                method.name(),
                0x4400 + s,
                out.status,
                out.solved,
                out.witness,
                secret_d41,
                out.relations_collected,
                out.candidates_tested
            );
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

    // Real harvested `Jac(C_7)(F_41)` 2-core Markowitz SGE shrink & Delayed-BW comparison (zero group walks!)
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
    let mut ops_r4_bw = OpCounter::new();
    let mut r_r4 = Rng64::new(0x4444);
    let (sol_r4, sge_stats) = solve_markowitz_sge_delayed_bw(
        &real_rels41,
        fb41.len(),
        &kz41,
        4,
        rung41.r,
        &mut r_r4,
        &mut ops_r4_bw,
    )
    .expect("R4 Markowitz+DelayedBW must solve");
    assert_eq!(sol_r3.fb_logs, sol_r4.fb_logs);
    non_dlp_benchmark_runs += 2;

    // ── 5. R4-L4: Order-Free (`r = None`) Multi-Target `K in {1, 4, 16, 32}` on `Jac(C_7)(F_17)` ──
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
        eprintln!(
            "R4-L4 OrderFree-CRT p=17 K={:>2} | solved={}/{} | fpm_per_target={:.1}",
            k_cnt, mt.solved_count, k_cnt, mt.fpm_per_target
        );
        mt_blocks.push(format!(
            "    {{\"k_targets\": {}, \"solved_count\": {}, \"cold_basis_fpm\": {}, \"total_fpm\": {}, \"fpm_per_target\": {:.2}}}",
            k_cnt, mt.solved_count, mt.cold_basis_fpm, mt.total_fpm, mt.fpm_per_target
        ));
    }

    // ── 6. Controls: Paired-Seed A/A, 6/6 Negatives, Bitwise Replay ──
    let mut aa_a = Vec::new();
    let mut aa_b = Vec::new();
    for s in 0..3u64 {
        let oa = solve_pure_ic(
            PureIcMethod::R4L4MarkowitzDelayedBw(4),
            &rung41.curve,
            &d1_41,
            &d2_41,
            Some(rung41.r),
            0xAA01 + s,
        );
        let ob = solve_pure_ic(
            PureIcMethod::R4L4MarkowitzDelayedBw(4),
            &rung41.curve,
            &d1_41,
            &d2_41,
            Some(rung41.r),
            0xBB01 + s,
        );
        assert!(oa.solved && ob.solved);
        disjoint_control_solves += 2;
        aa_a.push(oa.phase_ops.total().fpm());
        aa_b.push(ob.phase_ops.total().fpm());
    }
    let aa_ratio = median_u64(&aa_a) as f64 / median_u64(&aa_b) as f64;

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
    disjoint_control_solves += 2;
    let replay_exact = rep1.solved
        && rep1.witness == rep2.witness
        && rep1.phase_ops == rep2.phase_ops
        && rep1.candidates_tested == rep2.candidates_tested;
    assert!(replay_exact);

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
    let mut bad_d2 = d2_41;
    bad_d2.v.c[0] = (bad_d2.v.c[0] + 1) % 41;
    bad_d2.v.normalize();
    if !solve_pure_ic(
        PureIcMethod::R4L4MarkowitzDelayedBw(4),
        &rung41.curve,
        &d1_41,
        &bad_d2,
        Some(rung41.r),
        1,
    )
    .solved
    {
        neg_rejected += 1;
    }
    if !solve_pure_ic(
        PureIcMethod::R4L4MarkowitzDelayedBw(4),
        &rung41.curve,
        &Divisor7::identity(41),
        &d1_41,
        Some(rung41.r),
        1,
    )
    .solved
    {
        neg_rejected += 1;
    }
    if !solve_pure_ic(
        PureIcMethod::R4L4MarkowitzDelayedBw(4),
        &rung41.curve,
        &d1_41,
        &d1_41,
        Some(41),
        1,
    )
    .solved
    {
        neg_rejected += 1;
    }
    assert_eq!(neg_rejected, 6);

    let total_disjoint =
        disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves;

    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_pure_ic_r4_g7_20261210\",\n",
            "  \"genus\": 7,\n",
            "  \"pure_index_calculus_only\": true,\n",
            "  \"strictly_ordinary_general_curves_only\": true,\n",
            "  \"solve_accounting\": {{\n",
            "    \"disjoint_known_order_solves\": {},\n",
            "    \"disjoint_order_free_solves\": {},\n",
            "    \"disjoint_control_solves\": {},\n",
            "    \"total_disjoint_dlp_solves\": {},\n",
            "    \"non_dlp_benchmark_runs\": {}\n",
            "  }},\n",
            "  \"r4_l1_pellet_and_scaled_ntt\": [\n",
            "{}\n",
            "  ],\n",
            "  \"r4_l2_adjoint_cubic_and_km_jacobian\": [\n",
            "{}\n",
            "  ],\n",
            "  \"kedlaya_multi_rung_e2e\": [\n",
            "{}\n",
            "  ],\n",
            "  \"r4_h2h_p41\": [\n",
            "{}\n",
            "  ],\n",
            "  \"r4_l3_l4_markowitz_sge_p41\": {{\n",
            "    \"cols_before\": {},\n",
            "    \"cols_core\": {},\n",
            "    \"cols_eliminated\": {},\n",
            "    \"r3_bw_la_fpm\": {},\n",
            "    \"r3_bw_passes\": {},\n",
            "    \"r4_sge_delayed_bw_la_fpm\": {},\n",
            "    \"r4_sge_delayed_bw_passes\": {},\n",
            "    \"r4_block_size_used\": {}\n",
            "  }},\n",
            "  \"r4_l4_order_free_crt_multi_target_p17\": [\n",
            "{}\n",
            "  ],\n",
            "  \"controls\": {{\n",
            "    \"aa_control\": {{\"p\": 41, \"same_curve_same_target\": true, \"paired_seeds\": 3, \"ratio_a_over_b\": {:.4}}},\n",
            "    \"negative_controls\": {{\"total\": 6, \"cleanly_rejected\": {}}},\n",
            "    \"deterministic_replay_exact\": {}\n",
            "  }}\n",
            "}}\n"
        ),
        disjoint_known_order_solves,
        disjoint_order_free_solves,
        disjoint_control_solves,
        total_disjoint,
        non_dlp_benchmark_runs,
        r4_l1_blocks.join(",\n"),
        phi7_blocks.join(",\n"),
        kedlaya_blocks.join(",\n"),
        h2h_blocks.join(",\n"),
        sge_stats.cols_before,
        sge_stats.cols_core,
        sge_stats.cols_eliminated,
        ops_r3_bw.fpm(),
        r3_passes,
        ops_r4_bw.fpm(),
        sge_stats.spmv_passes,
        sge_stats.block_size_used,
        mt_blocks.join(",\n"),
        aa_ratio,
        neg_rejected,
        replay_exact
    );

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create receipts directory");
        }
    }
    fs::write(&out_path, json).expect("write Round-4 campaign JSON");
    eprintln!("Wrote {}.", out_path.display());
}

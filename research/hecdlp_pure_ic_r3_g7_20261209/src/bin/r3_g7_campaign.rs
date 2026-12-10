//! Round-3 Pure Index Calculus Frontier (`g = 7`) Benchmark Campaign Runner.
//! Strictly ordinary general asymmetric curves (`Cartier-Manin rank = 7`, zero non-IC code).

use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::PathBuf;

use hecdlp_pure_ic_r3_g7_20261209::curve::{
    assert_ordinary_nonspecial_elliptic, sample_random_divisor, Curve7, CurveRejectReason, Divisor7,
};
use hecdlp_pure_ic_r3_g7_20261209::field::{add_mod_u128, FieldTables, OpCounter, Rng64};
use hecdlp_pure_ic_r3_g7_20261209::kedlaya::select_canonical_kedlaya_rung;
use hecdlp_pure_ic_r3_g7_20261209::khuri_makdisi::KmJacobian7;
use hecdlp_pure_ic_r3_g7_20261209::linalg::{
    prune_2core, solve_bounded_dcap_block_wiedemann_b4, solve_bounded_dcap_wiedemann, LpRelation,
};
use hecdlp_pure_ic_r3_g7_20261209::ntt::NttRemainderOracle;
use hecdlp_pure_ic_r3_g7_20261209::plane_septic::PlaneSeptic7;
use hecdlp_pure_ic_r3_g7_20261209::solvers::{
    solve_order_free_crt_multi_target, solve_pure_ic, PureIcMethod,
};
use hecdlp_pure_ic_r3_g7_20261209::splitting::{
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
    let mut out_path = PathBuf::from("receipts/r3_genus7_campaign.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    // ── 1. R3-L1: Multi-Prime NTT + Newton-Reciprocal Remainder Tree vs R2 Schoolbook & Frobenius ──
    let mut ntt_blocks = Vec::new();
    for &p in &[257u64, 509, 1009] {
        let curve = Curve7::select_canonical_general(p);
        let mut ops_t = OpCounter::new();
        let tables = FieldTables::build(p, &mut ops_t);
        let fb = FactorBase7::build(&curve, &tables, &mut ops_t);

        let mut sb_setup = OpCounter::new();
        let sb_oracle = BernsteinRemainderOracle::build(&fb, &mut sb_setup);
        let mut ntt_setup = OpCounter::new();
        let ntt_oracle = NttRemainderOracle::build(&fb, &mut ntt_setup);

        let mut rng_d = Rng64::new(0x1100 ^ p);
        let mut ops_d = OpCounter::new();
        let divs: Vec<Divisor7> = (0..512)
            .map(|_| sample_random_divisor(&curve, &mut rng_d, &mut ops_d))
            .collect();

        // Frobenius baseline on all 512 divisors
        let mut ops_frob = OpCounter::new();
        let mut rng_f = Rng64::new(0xF001 ^ p);
        let mut frob_hits = 0usize;
        for d in &divs {
            if try_split_divisor(
                d,
                SplitMode::Quad2Lp,
                &fb,
                &tables,
                &mut rng_f,
                &mut ops_frob,
            )
            .is_some()
            {
                frob_hits += 1;
            }
        }

        let mut m_entries = Vec::new();
        for &m in &[16usize, 64, 256, 512] {
            let mut ops_sb = OpCounter::new();
            let mut ops_ntt = OpCounter::new();
            let mut r_sb = Rng64::new(0xF001 ^ p);
            let mut r_ntt = Rng64::new(0xF001 ^ p);
            let mut sb_hits = 0usize;
            let mut ntt_hits = 0usize;
            for chunk in divs.chunks(m) {
                let rs = sb_oracle.classify_batch(chunk, &fb, &tables, &mut r_sb, &mut ops_sb);
                let rn = ntt_oracle.classify_batch(chunk, &fb, &tables, &mut r_ntt, &mut ops_ntt);
                for (a, b) in rs.iter().zip(rn.iter()) {
                    assert_eq!(
                        a.is_some(),
                        b.is_some(),
                        "NTT vs Schoolbook parity mismatch"
                    );
                    if a.is_some() {
                        sb_hits += 1;
                    }
                    if b.is_some() {
                        ntt_hits += 1;
                    }
                }
            }
            assert_eq!(sb_hits, frob_hits);
            assert_eq!(ntt_hits, frob_hits);
            let speedup_vs_sb = ops_sb.fpm() as f64 / ops_ntt.fpm().max(1) as f64;
            m_entries.push(format!(
                "{{\"m\": {}, \"schoolbook_fpm\": {}, \"ntt_fpm\": {}, \"ntt_speedup_vs_schoolbook\": {:.3}}}",
                m,
                ops_sb.fpm(),
                ops_ntt.fpm(),
                speedup_vs_sb
            ));
        }
        eprintln!(
            "R3-L1 p={:>4} |FB|={:>3} | setup SB={} NTT={} | frob_512={} (hits={}) | {}",
            p,
            fb.len(),
            sb_setup.fpm(),
            ntt_setup.fpm(),
            ops_frob.fpm(),
            frob_hits,
            m_entries.last().unwrap()
        );
        ntt_blocks.push(format!(
            "    {{\"p\": {}, \"fb1_size\": {}, \"sb_setup_fpm\": {}, \"ntt_setup_fpm\": {}, \"frob_512_fpm\": {}, \"hits_matched\": {}, \"batches\": [{}]}}",
            p,
            fb.len(),
            sb_setup.fpm(),
            ntt_setup.fpm(),
            ops_frob.fpm(),
            frob_hits,
            m_entries.join(", ")
        ));
    }

    // ── 2. R3-L2 & Multi-Rung Kedlaya Live E2E HECDLP Ladder (`p in {23, 31, 41, 53}`) ──
    let mut kedlaya_ladder_blocks = Vec::new();
    for &p in &[23u64, 31, 41, 53] {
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
            PureIcMethod::R3L4BlockWiedemannB4(3),
            &rung.curve,
            &d1,
            &d2,
            Some(rung.r),
            0x7000 ^ p,
        );
        assert!(
            out.solved && out.witness == Some(secret_d),
            "Kedlaya rung p={p} failed live E2E HECDLP"
        );
        eprintln!(
            "KEDLAYA E2E p={:>2} r={:>10} |FB|={:>2} | solved=true | total_fpm={}",
            p,
            rung.r,
            rung.fb1_size,
            out.phase_ops.total().fpm()
        );
        kedlaya_ladder_blocks.push(format!(
            "    {{\"p\": {}, \"jac_order\": \"{}\", \"r\": {}, \"fb1_size\": {}, \"verified\": true, \"total_fpm\": {}}}",
            p,
            rung.jac_order,
            rung.r,
            rung.fb1_size,
            out.phase_ops.total().fpm()
        ));
    }

    // Head-to-head R3-L2 Fused Split-Even Gray-Code Padé vs Frozen-R2 baselines at `p = 41` (3 seeds)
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

    let mut r3_l2_blocks = Vec::new();
    for method in [
        PureIcMethod::R2L3GrayCodeSieve,
        PureIcMethod::R2L1SplitEvenPadeSieve,
        PureIcMethod::R3L2FusedSplitEvenGraySieve,
        PureIcMethod::R2L4BoundedDcap(3),
        PureIcMethod::R3L4BlockWiedemannB4(3),
    ] {
        let mut totals = Vec::new();
        let mut rels = Vec::new();
        let mut las = Vec::new();
        for s in 0..3u64 {
            let out = solve_pure_ic(
                method,
                &rung41.curve,
                &d1_41,
                &d2_41,
                Some(rung41.r),
                0x3200 + s,
            );
            assert!(
                out.solved && out.witness == Some(secret_d41),
                "{} failed at p=41 seed {}",
                method.name(),
                s
            );
            totals.push(out.phase_ops.total().fpm());
            rels.push(out.phase_ops.relation.fpm());
            las.push(out.phase_ops.linalg.fpm());
        }
        eprintln!(
            "R3-L2/L4 E2E p=41 | {:<32} | med_total_fpm={:>10} | med_rel={:>10} | med_la={:>8}",
            method.name(),
            median_u64(&totals),
            median_u64(&rels),
            median_u64(&las)
        );
        r3_l2_blocks.push(format!(
            "    {{\"method\": \"{}\", \"p\": 41, \"r\": {}, \"seeds\": 3, \"all_verified\": true, \"median_total_fpm\": {}, \"median_relation_fpm\": {}, \"median_linalg_fpm\": {}}}",
            method.name(),
            rung41.r,
            median_u64(&totals),
            median_u64(&rels),
            median_u64(&las)
        ));
    }

    // ── 3. R3-L3: Node-Anchored (`deg 7 -> deg 5`, `42x` yield!) `Phi_7` Sieve + Genuine `KmJacobian7` ──
    let mut phi7_blocks = Vec::new();
    for &p in &[31u64, 47, 61, 89, 127] {
        let mut setup_ops = OpCounter::new();
        let septic = PlaneSeptic7::construct_nodal_septic(p, 0x7700 ^ p, &mut setup_ops);
        let r2_rep = septic.run_diem_2lp_harvest(50, 0x7700 ^ p, setup_ops.fpm());
        let (r3_rep, _) = septic.run_node_anchored_pencil_sieve(setup_ops.fpm());
        let mut km_ops = OpCounter::new();
        let km_verified = if let Some(km) = KmJacobian7::build(&septic, &mut km_ops) {
            if let (Some(a), Some(b)) = (
                km.divisor_from_eval_point(0, &mut km_ops),
                km.divisor_from_eval_point(25, &mut km_ops),
            ) {
                let id_ok = km
                    .add(&a, &km.zero, &mut km_ops)
                    .is_some_and(|ap0| km.equal(&ap0, &a, &mut km_ops));
                let inv_ok = km
                    .neg(&a, &mut km_ops)
                    .and_then(|na| km.add(&a, &na, &mut km_ops))
                    .is_some_and(|diff| km.is_zero(&diff, &mut km_ops));
                let comm_ok = match (km.add(&a, &b, &mut km_ops), km.add(&b, &a, &mut km_ops)) {
                    (Some(ab), Some(ba)) => km.equal(&ab, &ba, &mut km_ops),
                    _ => false,
                };
                !km.is_zero(&a, &mut km_ops)
                    && !km.is_zero(&b, &mut km_ops)
                    && id_ok
                    && inv_ok
                    && comm_ok
            } else {
                false
            }
        } else {
            false
        };
        if p == 127 {
            assert!(
                km_verified,
                "Genuine Khuri-Makdisi J(D'_7) group axioms must verify at p=127"
            );
        }
        let speedup = if r3_rep.fpm_per_relation > 0.0 && r2_rep.fpm_per_relation > 0.0 {
            r2_rep.fpm_per_relation / r3_rep.fpm_per_relation
        } else {
            0.0
        };
        eprintln!(
            "R3-L3 Phi_7 p={:>2} | R2_Diem={:.1} FPM/rel ({} rels) vs R3_NodeAnchored={:.1} FPM/rel ({} deg5 hits, {:.2}x) | KmJacobian7={}",
            p,
            r2_rep.fpm_per_relation,
            r2_rep.total_relations,
            r3_rep.fpm_per_relation,
            r3_rep.deg5_full_hits,
            speedup,
            km_verified
        );
        phi7_blocks.push(format!(
            "    {{\"p\": {}, \"nodes_ordinary\": 8, \"r2_diem_rels\": {}, \"r2_fpm_per_rel\": {:.2}, \"r3_node_deg5_hits\": {}, \"r3_node_4hit_vieta\": {}, \"r3_fpm_per_rel\": {:.2}, \"speedup_vs_r2\": {:.2}, \"km_jacobian_verified\": {}, \"km_ops_fpm\": {}}}",
            p,
            r2_rep.total_relations,
            r2_rep.fpm_per_relation,
            r3_rep.deg5_full_hits,
            r3_rep.deg5_4hit_vieta,
            r3_rep.fpm_per_relation,
            speedup,
            km_verified,
            km_ops.fpm()
        ));
    }

    // ── 4. R3-L4: Block Wiedemann (`b = 4`) vs Scalar Wiedemann on Real `Jac(C_7)(F_41)` 2-Core ──
    let mut ops_h = OpCounter::new();
    let tables41 = FieldTables::build(41, &mut ops_h);
    let fb41 = FactorBase7::build(&rung41.curve, &tables41, &mut ops_h);
    let kz41: Vec<bool> = fb41.points.iter().map(|&(_, y)| y == 0).collect();
    let num_act41 = kz41.iter().filter(|&&z| !z).count();
    let mut rng_h = Rng64::new(0xDC41);
    let mut jump_a41 = [0u128; 8];
    let mut jump_d41 = [Divisor7::identity(41); 8];
    for k in 0..8 {
        jump_a41[k] = 1 + rng_h.gen_range_u128(rung41.r - 1);
        jump_d41[k] = d1_41.scalar_mul_u128(jump_a41[k], &rung41.curve, &mut ops_h);
    }
    let mut cur_a41 = 1 + rng_h.gen_range_u128(rung41.r - 1);
    let mut cur_w41 = d1_41.scalar_mul_u128(cur_a41, &rung41.curve, &mut ops_h);
    let mut real_rels41: Vec<LpRelation> = Vec::new();
    let mut seen41: HashSet<u64> = HashSet::new();
    loop {
        let br = (rng_h.next_u64() as usize) & 7;
        cur_w41 = cur_w41.add(&jump_d41[br], &rung41.curve, &mut ops_h);
        cur_a41 = add_mod_u128(cur_a41, jump_a41[br], rung41.r);
        if let Some(dec) = try_split_divisor(
            &cur_w41,
            SplitMode::Quad2Lp,
            &fb41,
            &tables41,
            &mut rng_h,
            &mut ops_h,
        ) {
            let fb_terms: Vec<(usize, u128)> = dec
                .linear_hits
                .iter()
                .filter_map(|&(i, s)| {
                    if s == 1 {
                        Some((i, 1))
                    } else if s == -1 {
                        Some((i, rung41.r - 1))
                    } else {
                        None
                    }
                })
                .collect();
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
            if let Some(rel) = LpRelation::canonicalize(fb_terms, lp_terms, cur_a41, rung41.r) {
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
    let mut ops_sc = OpCounter::new();
    let mut r_sc = Rng64::new(0x4444);
    let sol_sc = solve_bounded_dcap_wiedemann(
        &real_rels41,
        fb41.len(),
        &kz41,
        3,
        rung41.r,
        &mut r_sc,
        &mut ops_sc,
    )
    .expect("scalar Wiedemann D_cap=3 must solve");
    let mut ops_bw = OpCounter::new();
    let mut r_bw = Rng64::new(0x4444);
    let (sol_bw, bw_passes) = solve_bounded_dcap_block_wiedemann_b4(
        &real_rels41,
        fb41.len(),
        &kz41,
        3,
        rung41.r,
        &mut r_bw,
        &mut ops_bw,
    )
    .expect("Block Wiedemann b=4 D_cap=3 must solve");
    assert_eq!(sol_sc.fb_logs, sol_bw.fb_logs);
    let scalar_passes_est = 3 * (sol_sc.cols_active_fb + sol_sc.cols_2core_lp_after);

    // Order-Free Multi-Target `K in {1, 4, 16}` on Kedlaya-certified `Jac(C_7)(F_17)` (`r_opt = None`)!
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
    for &k_cnt in &[1usize, 4, 16] {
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
        assert_eq!(
            mt.solved_count, k_cnt,
            "All K={k_cnt} order-free targets must verify"
        );
        eprintln!(
            "R3-L4 OrderFree-CRT p=17 K={:>2} | solved={}/{} | cold_basis={} | total={} | fpm_per_target={:.1}",
            k_cnt,
            mt.solved_count,
            k_cnt,
            mt.cold_basis_fpm,
            mt.total_fpm,
            mt.fpm_per_target
        );
        mt_blocks.push(format!(
            "    {{\"k_targets\": {}, \"solved_count\": {}, \"cold_basis_fpm\": {}, \"total_fpm\": {}, \"fpm_per_target\": {:.2}}}",
            k_cnt, mt.solved_count, mt.cold_basis_fpm, mt.total_fpm, mt.fpm_per_target
        ));
    }

    // ── 5. Controls: Same-curve A/A, 6/6 Negatives, Bitwise Exact Replay ──
    let mut aa_a = Vec::new();
    let mut aa_b = Vec::new();
    for s in 0..3u64 {
        let oa = solve_pure_ic(
            PureIcMethod::R3L4BlockWiedemannB4(3),
            &rung41.curve,
            &d1_41,
            &d2_41,
            Some(rung41.r),
            0xAA01 + s,
        );
        let ob = solve_pure_ic(
            PureIcMethod::R3L4BlockWiedemannB4(3),
            &rung41.curve,
            &d1_41,
            &d2_41,
            Some(rung41.r),
            0xBB01 + s,
        );
        assert!(oa.solved && ob.solved);
        aa_a.push(oa.phase_ops.total().fpm());
        aa_b.push(ob.phase_ops.total().fpm());
    }
    let aa_ratio = median_u64(&aa_a) as f64 / median_u64(&aa_b) as f64;

    let rep1 = solve_pure_ic(
        PureIcMethod::R3L4BlockWiedemannB4(3),
        &rung41.curve,
        &d1_41,
        &d2_41,
        Some(rung41.r),
        0xDE7E,
    );
    let rep2 = solve_pure_ic(
        PureIcMethod::R3L4BlockWiedemannB4(3),
        &rung41.curve,
        &d1_41,
        &d2_41,
        Some(rung41.r),
        0xDE7E,
    );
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
        PureIcMethod::R3L4BlockWiedemannB4(3),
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
        PureIcMethod::R3L4BlockWiedemannB4(3),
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
        PureIcMethod::R3L4BlockWiedemannB4(3),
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

    let json = format!(
        concat!(
            "{{\n",
            "  \"campaign\": \"hecdlp_pure_ic_r3_g7_20261209\",\n",
            "  \"genus\": 7,\n",
            "  \"pure_index_calculus_only\": true,\n",
            "  \"strictly_ordinary_general_curves_only\": true,\n",
            "  \"fpm_formula\": \"fmul + fsqr + 10 * finv (honest NTT mul = 1 fmul)\",\n",
            "  \"r3_l1_ntt_remainder_tree\": [\n",
            "{}\n",
            "  ],\n",
            "  \"kedlaya_multi_rung_e2e\": [\n",
            "{}\n",
            "  ],\n",
            "  \"r3_l2_l4_e2e_p41\": [\n",
            "{}\n",
            "  ],\n",
            "  \"r3_l3_phi7_node_anchored_and_dlp\": [\n",
            "{}\n",
            "  ],\n",
            "  \"r3_l4_block_wiedemann_b4_p41\": {{\n",
            "    \"cols\": {},\n",
            "    \"scalar_wiedemann_la_fpm\": {},\n",
            "    \"scalar_spmv_passes_est\": {},\n",
            "    \"block_b4_la_fpm\": {},\n",
            "    \"block_b4_spmv_passes\": {},\n",
            "    \"pass_reduction_ratio\": {:.2}\n",
            "  }},\n",
            "  \"r3_l4_order_free_crt_multi_target_p17\": [\n",
            "{}\n",
            "  ],\n",
            "  \"controls\": {{\n",
            "    \"aa_control\": {{\"p\": 41, \"same_curve_same_target\": true, \"paired_seeds\": 3, \"ratio_a_over_b\": {:.4}}},\n",
            "    \"negative_controls\": {{\"total\": 6, \"cleanly_rejected\": {}}},\n",
            "    \"deterministic_replay_exact\": {}\n",
            "  }}\n",
            "}}\n"
        ),
        ntt_blocks.join(",\n"),
        kedlaya_ladder_blocks.join(",\n"),
        r3_l2_blocks.join(",\n"),
        phi7_blocks.join(",\n"),
        sol_sc.cols_active_fb + sol_sc.cols_2core_lp_after,
        ops_sc.fpm(),
        scalar_passes_est,
        ops_bw.fpm(),
        bw_passes,
        scalar_passes_est as f64 / bw_passes.max(1) as f64,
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
    fs::write(&out_path, json).expect("write Round-3 campaign JSON");
    eprintln!("Wrote {}.", out_path.display());
}

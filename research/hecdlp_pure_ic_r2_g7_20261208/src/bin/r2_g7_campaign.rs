//! Round-2 Pure Index Calculus (`IC-vs-IC`) Genus-7 (`g = 7`) Benchmark Campaign Runner.
//! Strictly general ordinary asymmetric curves (`Cartier-Manin rank = 7`, zero non-IC code).

use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::PathBuf;

use hecdlp_pure_ic_r2_g7_20261208::curve::{
    assert_ordinary_nonspecial_elliptic, sample_random_divisor, Curve7, CurveRejectReason,
    Divisor7, SplitEvenModel7, GENUS,
};
use hecdlp_pure_ic_r2_g7_20261208::field::{
    add_mod_u128, fp_batch_inv, fp_mul, fp_sub, FieldTables, OpCounter, Rng64,
};
use hecdlp_pure_ic_r2_g7_20261208::kedlaya::select_canonical_kedlaya_rung;
use hecdlp_pure_ic_r2_g7_20261208::linalg::{
    prune_2core, solve_bounded_dcap_wiedemann, LpRelation,
};
use hecdlp_pure_ic_r2_g7_20261208::plane_septic::PlaneSeptic7;
use hecdlp_pure_ic_r2_g7_20261208::poly::{interpolate_points, Poly};
use hecdlp_pure_ic_r2_g7_20261208::solvers::{solve_pure_ic, PureIcMethod};
use hecdlp_pure_ic_r2_g7_20261208::splitting::{
    try_split_divisor, BernsteinRemainderOracle, FactorBase7, SplitMode,
};

const RUNG_PRIMES: [u64; 4] = [31, 47, 61, 89];
const SEEDS_PER_RUNG: usize = 5;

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
    let out_path = if args.len() >= 3 && args[1] == "--out" {
        PathBuf::from(&args[2])
    } else {
        PathBuf::from("receipts/r2_genus7_campaign.json")
    };

    let mut rung_blocks = Vec::new();
    for &p in &RUNG_PRIMES {
        let curve = Curve7::select_canonical_general(p);
        assert_eq!(curve.cartier_manin_rank, GENUS);
        let mut setup_base = OpCounter::new();
        let tables = FieldTables::build(p, &mut setup_base);
        let fb = FactorBase7::build(&curve, &tables, &mut setup_base);

        // 1. R2-L1: Split Even-Model (`Y^2 = F_{16}(X)`) Pade degree-7 residual norm vs Odd-Model deg-8!
        let (x0, y0) = fb.points.iter().copied().find(|&(_, y)| y != 0).unwrap();
        let mut even_setup = OpCounter::new();
        let even = SplitEvenModel7::from_odd_curve(&curve, x0, y0, &mut even_setup);
        let mut even_pts = Vec::new();
        for &(x, y) in &fb.points {
            if x != x0 {
                if let Some(pt) = even.odd_to_even_point(x, y, &mut even_setup) {
                    even_pts.push(pt);
                }
            }
        }
        let mut pade_fpms = Vec::new();
        let mut pade_deg7_splits = 0usize;
        let mut pade_trials = 0usize;
        for seed_i in 0..SEEDS_PER_RUNG {
            let mut rng = Rng64::new(0x1100 ^ (p << 8) ^ (seed_i as u64));
            let mut ops = OpCounter::new();
            let mut inv_buf = Vec::new();
            for _ in 0..40 {
                let mut exs = [0u64; GENUS];
                let mut eys = [0u64; GENUS];
                let mut used = Vec::new();
                while used.len() < GENUS {
                    let idx = rng.gen_range_usize(even_pts.len());
                    if !used.contains(&idx) {
                        exs[used.len()] = even_pts[idx].0;
                        eys[used.len()] = even_pts[idx].1;
                        used.push(idx);
                    }
                }
                let (u_ev, v_ev) = interpolate_points(&exs, &eys, p, &mut inv_buf, &mut ops);
                let (_b, _vp, r_pade) = even.pade_residual_deg7(&u_ev, &v_ev, &mut ops);
                pade_trials += 1;
                assert!(r_pade.deg() <= GENUS as isize);
                let r_mon = r_pade.make_monic(p, &mut ops);
                if r_mon.is_squarefree(p, &mut ops) {
                    let h1 = r_mon.x_pow_p_mod(p, &mut ops);
                    let g1 = r_mon.gcd(&h1.sub(&Poly::x_poly(), p, &mut ops), p, &mut ops);
                    if r_mon.deg() - g1.deg() <= 2 {
                        pade_deg7_splits += 1;
                    }
                }
            }
            pade_fpms.push(ops.fpm());
        }

        // 2. R2-L2: Bernstein Subproduct/Remainder-Tree batch crossover `M in {8, 16, 32, 64}` vs Frozen-R1-Quad2LP-IC!
        let mut bern_setup = OpCounter::new();
        let oracle = BernsteinRemainderOracle::build(&fb, &mut bern_setup);
        let mut rng_b = Rng64::new(0x2200 ^ p);
        let mut ops_gen = OpCounter::new();
        let step = sample_random_divisor(&curve, &mut rng_b, &mut ops_gen);
        let mut cur = sample_random_divisor(&curve, &mut rng_b, &mut ops_gen);
        let mut cand_divs = Vec::with_capacity(256);
        for _ in 0..256 {
            cur = cur.add(&step, &curve, &mut ops_gen);
            cand_divs.push(cur);
        }
        let mut ops_r1_quad = OpCounter::new();
        let mut r_r1 = Rng64::new(0x2222);
        let mut r1_hits = 0usize;
        for d in &cand_divs {
            if try_split_divisor(
                d,
                SplitMode::Quad2Lp,
                &fb,
                &tables,
                &mut r_r1,
                &mut ops_r1_quad,
            )
            .is_some()
            {
                r1_hits += 1;
            }
        }
        let mut bern_m_results = Vec::new();
        for &m in &[8usize, 16, 32, 64] {
            let mut ops_m = OpCounter::new();
            let mut rm = Rng64::new(0x2222);
            let mut m_hits = 0usize;
            for chunk in cand_divs.chunks(m) {
                let res = oracle.classify_batch(chunk, &fb, &tables, &mut rm, &mut ops_m);
                m_hits += res.into_iter().filter(|x| x.is_some()).count();
            }
            assert_eq!(
                m_hits, r1_hits,
                "Bernstein tree must match Frobenius Quad2LP hits"
            );
            bern_m_results.push((m, ops_m.fpm(), m_hits));
        }

        // 3. R2-L3: Rank-1 Gray-Code sliding-window eval cost vs fresh Horner + Plane-Septic `Phi_7` Diem `2LP`!
        let mut ops_fresh = OpCounter::new();
        let mut ops_gray = OpCounter::new();
        let mut xs: Vec<u64> = fb.points.iter().take(GENUS).map(|&(x, _)| x).collect();
        let mut u_cur = Poly::constant(1, p);
        for &x in &xs {
            u_cur = u_cur.mul_linear(x, p, &mut ops_gray);
        }
        let mut gray_evals: Vec<u64> = fb
            .points
            .iter()
            .map(|&(xm, _)| u_cur.eval(xm, p, &mut ops_gray))
            .collect();
        let mut den_buf = vec![0u64; fb.len()];
        let mut inv_buf = Vec::new();
        let mut rng_g = Rng64::new(0x3300 ^ p);
        for swap_i in 0..32usize {
            let slot = swap_i % GENUS;
            let x_old = xs[slot];
            let x_new = loop {
                let cand = fb.points[rng_g.gen_range_usize(fb.len())].0;
                if !xs.contains(&cand) {
                    break cand;
                }
            };
            xs[slot] = x_new;
            let (ut, _) = u_cur.div_linear(x_old, p, &mut ops_gray);
            u_cur = ut.mul_linear(x_new, p, &mut ops_gray);
            // Fresh Horner baseline
            for &(xm, _) in &fb.points {
                let _ = u_cur.eval(xm, p, &mut ops_fresh);
            }
            // Rank-1 Gray-Code update
            for (m, &(xm, _)) in fb.points.iter().enumerate() {
                den_buf[m] = fp_sub(p, xm, x_old, &mut ops_gray);
            }
            fp_batch_inv(p, &mut den_buf, &mut inv_buf, &mut ops_gray);
            for (m, &(xm, _)) in fb.points.iter().enumerate() {
                gray_evals[m] = if xm == x_old {
                    u_cur.eval(xm, p, &mut ops_gray)
                } else {
                    let num = fp_sub(p, xm, x_new, &mut ops_gray);
                    fp_mul(
                        p,
                        gray_evals[m],
                        fp_mul(p, num, den_buf[m], &mut ops_gray),
                        &mut ops_gray,
                    )
                };
            }
        }
        let mut sep_setup = OpCounter::new();
        let septic = PlaneSeptic7::construct_nodal_septic(p, 0x7700 ^ p, &mut sep_setup);
        let sep_rep = septic.run_diem_2lp_harvest(50, 0x7700 ^ p, sep_setup.fpm());

        let block = format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"cartier_manin_rank\": {},\n",
                "      \"fb1_size\": {},\n",
                "      \"r2_l1_split_even_pade\": {{\n",
                "        \"setup_fpm\": {},\n",
                "        \"median_40_trials_fpm\": {},\n",
                "        \"trials\": {},\n",
                "        \"deg7_quad1lp_hits\": {}\n",
                "      }},\n",
                "      \"r2_l2_bernstein_vs_r1_quad2lp\": {{\n",
                "        \"cold_tree_setup_fpm\": {},\n",
                "        \"frozen_r1_quad2lp_256_fpm\": {},\n",
                "        \"hits_matched\": {},\n",
                "        \"m8_fpm\": {},\n",
                "        \"m16_fpm\": {},\n",
                "        \"m32_fpm\": {},\n",
                "        \"m64_fpm\": {}\n",
                "      }},\n",
                "      \"r2_l3_gray_and_phi7_plane_septic\": {{\n",
                "        \"fresh_horner_32_swaps_fpm\": {},\n",
                "        \"gray_code_32_swaps_fpm\": {},\n",
                "        \"plane_septic_nodes_ordinary\": {},\n",
                "        \"plane_septic_smooth_fb\": {},\n",
                "        \"plane_septic_lines_tested\": {},\n",
                "        \"plane_septic_relations\": {},\n",
                "        \"plane_septic_fpm_per_rel\": {:.2},\n",
                "        \"diem_delta_alpha\": {:.6}\n",
                "      }}\n",
                "    }}"
            ),
            p,
            curve.cartier_manin_rank,
            fb.len(),
            even_setup.fpm(),
            median_u64(&pade_fpms),
            pade_trials,
            pade_deg7_splits,
            bern_setup.fpm(),
            ops_r1_quad.fpm(),
            r1_hits,
            bern_m_results[0].1,
            bern_m_results[1].1,
            bern_m_results[2].1,
            bern_m_results[3].1,
            ops_fresh.fpm(),
            ops_gray.fpm(),
            sep_rep.nodes_verified_ordinary,
            sep_rep.smooth_fb_size,
            sep_rep.lines_tested,
            sep_rep.total_relations,
            sep_rep.fpm_per_relation,
            sep_rep.diem_exponent_delta_alpha,
        );
        eprintln!(
            "p={:>2} CM=7 FB={:>2} | R2-L1 PadeHits={:>2}/{} | R2-L2 R1={} vs M64={} | R2-L3 Gray={} vs Fresh={} Phi7={:.0} FPM/rel ({} rels)",
            p,
            fb.len(),
            pade_deg7_splits,
            pade_trials,
            ops_r1_quad.fpm(),
            bern_m_results[3].1,
            ops_gray.fpm(),
            ops_fresh.fpm(),
            sep_rep.fpm_per_relation,
            sep_rep.total_relations,
        );
        rung_blocks.push(block);
    }

    // ── Live Coordinate-Only E2E HECDLP Ladder on Kedlaya-Certified Ordinary General Curves ──
    let rung41 = select_canonical_kedlaya_rung(41);
    let mut ops_e2e = OpCounter::new();
    let mut rng_e2e = Rng64::new(0x4141_0007);
    let cof41 = rung41.jac_order / rung41.r;
    let d1_41 = loop {
        let cand = sample_random_divisor(&rung41.curve, &mut rng_e2e, &mut ops_e2e)
            .scalar_mul_u128(cof41, &rung41.curve, &mut ops_e2e);
        if !cand.is_identity() {
            break cand;
        }
    };
    let secret_d41 = 12345u128 % rung41.r;
    let d2_41 = d1_41.scalar_mul_u128(secret_d41, &rung41.curve, &mut ops_e2e);

    let e2e_methods = [
        PureIcMethod::FrozenR1Quad2LpIc,
        PureIcMethod::FrozenR1OddPencilSieveIc,
        PureIcMethod::R2L1SplitEvenPadeSieve,
        PureIcMethod::R2L2BernsteinRemainder(16),
        PureIcMethod::R2L3GrayCodeSieve,
        PureIcMethod::R2L4BoundedDcap(3),
    ];
    let mut e2e_blocks = Vec::new();
    for method in e2e_methods {
        let mut total_fpms = Vec::new();
        let mut rel_fpms = Vec::new();
        let mut la_fpms = Vec::new();
        let mut rels_med = Vec::new();
        for s in 0..3u64 {
            let out = solve_pure_ic(
                method,
                &rung41.curve,
                &d1_41,
                &d2_41,
                Some(rung41.r),
                0xE2E0 + s,
            );
            assert!(
                out.solved && out.witness == Some(secret_d41),
                "{} failed live E2E HECDLP at p=41 seed {}: {}",
                method.name(),
                s,
                out.status
            );
            total_fpms.push(out.phase_ops.total().fpm());
            rel_fpms.push(out.phase_ops.relation.fpm());
            la_fpms.push(out.phase_ops.linalg.fpm());
            rels_med.push(out.relations_collected as u64);
        }
        eprintln!(
            "LIVE E2E p=41 r={} | {:<28} | med_total_fpm={:>10} | rel_fpm={:>10} | la_fpm={:>8} | med_rels={}",
            rung41.r,
            method.name(),
            median_u64(&total_fpms),
            median_u64(&rel_fpms),
            median_u64(&la_fpms),
            median_u64(&rels_med),
        );
        e2e_blocks.push(format!(
            "    {{\"method\": \"{}\", \"p\": 41, \"r\": {}, \"seeds\": 3, \"all_verified\": true, \"median_total_fpm\": {}, \"median_relation_fpm\": {}, \"median_linalg_fpm\": {}, \"median_relations\": {}}}",
            method.name(),
            rung41.r,
            median_u64(&total_fpms),
            median_u64(&rel_fpms),
            median_u64(&la_fpms),
            median_u64(&rels_med),
        ));
    }

    // Live Order-Free CRT (`r_opt = None`) on Kedlaya-certified ordinary general `Jac(C_7)(F_17)`!
    let rung17 = select_canonical_kedlaya_rung(17);
    let cof17 = rung17.jac_order / rung17.r;
    let d1_17 = loop {
        let cand = sample_random_divisor(&rung17.curve, &mut rng_e2e, &mut ops_e2e)
            .scalar_mul_u128(cof17, &rung17.curve, &mut ops_e2e);
        if !cand.is_identity() {
            break cand;
        }
    };
    let secret_d17 = 4219u128 % rung17.r;
    let d2_17 = d1_17.scalar_mul_u128(secret_d17, &rung17.curve, &mut ops_e2e);
    let crt_out = solve_pure_ic(
        PureIcMethod::R2L4OrderFreeCrt,
        &rung17.curve,
        &d1_17,
        &d2_17,
        None,
        0x1417,
    );
    assert!(
        crt_out.solved
            && d1_17.scalar_mul_u128(crt_out.witness.unwrap(), &rung17.curve, &mut ops_e2e)
                == d2_17,
        "Live Order-Free CRT failed on Jac(C_7)(F_17): {}",
        crt_out.status
    );
    eprintln!(
        "LIVE E2E p=17 (r=None Order-Free CRT) | solved=true | total_fpm={} | rels={}",
        crt_out.phase_ops.total().fpm(),
        crt_out.relations_collected
    );

    // ── Real Harvested Jac(C_7) 2-Core Relation Matrix `D_cap in {0, 2, 3, 4}` Sweep (p = 41) ──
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
    let mut real_dcap_blocks = Vec::new();
    for &d_cap in &[0usize, 2, 3, 4] {
        let mut ops_d = OpCounter::new();
        let mut r_d = Rng64::new(0x4444);
        let sol = solve_bounded_dcap_wiedemann(
            &real_rels41,
            fb41.len(),
            &kz41,
            d_cap,
            rung41.r,
            &mut r_d,
            &mut ops_d,
        )
        .expect("real Jac(C_7) D_cap sweep must solve");
        real_dcap_blocks.push(format!(
            "    {{\"d_cap\": {}, \"lp_before\": {}, \"lp_after\": {}, \"raw_nnz\": {}, \"op_nnz\": {}, \"la_fpm\": {}}}",
            d_cap,
            sol.cols_2core_lp_before,
            sol.cols_2core_lp_after,
            sol.raw_2core_nnz,
            sol.operator_nnz,
            ops_d.fpm(),
        ));
    }

    // Controls: Same-curve/same-target paired-seed A/A control, Negative controls, Bitwise Replay!
    let mut aa_a = Vec::new();
    let mut aa_b = Vec::new();
    for s in 0..3u64 {
        let oa = solve_pure_ic(
            PureIcMethod::FrozenR1Quad2LpIc,
            &rung41.curve,
            &d1_41,
            &d2_41,
            Some(rung41.r),
            0xAA01 + s,
        );
        let ob = solve_pure_ic(
            PureIcMethod::FrozenR1Quad2LpIc,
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

    // Actual bitwise deterministic replay of `solve_pure_ic`!
    let rep1 = solve_pure_ic(
        PureIcMethod::FrozenR1Quad2LpIc,
        &rung41.curve,
        &d1_41,
        &d2_41,
        Some(rung41.r),
        0xDE7E,
    );
    let rep2 = solve_pure_ic(
        PureIcMethod::FrozenR1Quad2LpIc,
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
    assert!(replay_exact, "deterministic replay must be bitwise exact");

    let curve61 = Curve7::select_canonical_general(61);

    // Negative controls (6 checks: j=0, j=1728, isotrivial x^15+a, anomalous r=p, off-curve d2, identity d1).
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
    let mut dummy = OpCounter::new();
    let mut rng_n = Rng64::new(0x9999);
    let d1 = sample_random_divisor(&curve61, &mut rng_n, &mut dummy);
    let mut bad_d2 = d1.scalar_mul_u128(11, &curve61, &mut dummy);
    bad_d2.v.c[0] = (bad_d2.v.c[0] + 1) % 61;
    bad_d2.v.normalize();
    if !solve_pure_ic(
        PureIcMethod::FrozenR1Quad2LpIc,
        &curve61,
        &d1,
        &bad_d2,
        Some(1009),
        1,
    )
    .solved
    {
        neg_rejected += 1;
    }
    if !solve_pure_ic(
        PureIcMethod::FrozenR1Quad2LpIc,
        &curve61,
        &Divisor7::identity(61),
        &d1,
        Some(1009),
        1,
    )
    .solved
    {
        neg_rejected += 1;
    }
    if !solve_pure_ic(
        PureIcMethod::FrozenR1Quad2LpIc,
        &curve61,
        &d1,
        &d1,
        Some(61),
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
            "  \"campaign\": \"hecdlp_pure_ic_r2_g7_20261208\",\n",
            "  \"genus\": 7,\n",
            "  \"pure_index_calculus_only\": true,\n",
            "  \"strictly_ordinary_general_curves_only\": true,\n",
            "  \"fpm_formula\": \"fmul + fsqr + 10 * finv\",\n",
            "  \"kb_receipts\": [\n",
            "    \"source:4b5890d7ce9410cf4c1f9a5b264e617d\",\n",
            "    \"source:7941c3f458dce0001ddcd14423fa8e84\",\n",
            "    \"source:4daa0de1a067796c4272d7d48ddb30f4\",\n",
            "    \"source:0550a958dcd2a68327a2ef3fb26ad575\"\n",
            "  ],\n",
            "  \"round1_reference_pr\": \"crypto#6929 (merged in crypto#7208..7314)\",\n",
            "  \"live_e2e_hecdlp_p41\": [\n",
            "{}\n",
            "  ],\n",
            "  \"live_order_free_crt_p17\": {{\n",
            "    \"p\": 17,\n",
            "    \"r_passed_to_solver\": null,\n",
            "    \"solved_and_verified\": true,\n",
            "    \"total_fpm\": {},\n",
            "    \"relations_collected\": {}\n",
            "  }},\n",
            "  \"real_jac_dcap_sweep_p41\": [\n",
            "{}\n",
            "  ],\n",
            "  \"rungs\": [\n",
            "{}\n",
            "  ],\n",
            "  \"controls\": {{\n",
            "    \"aa_control\": {{\"p\": 41, \"same_curve_same_target\": true, \"paired_seeds\": 3, \"ratio_a_over_b\": {:.4}}},\n",
            "    \"negative_controls\": {{\"total\": 6, \"cleanly_rejected\": {}}},\n",
            "    \"order_free_crt_real_jac_verified\": true,\n",
            "    \"deterministic_replay_exact\": {}\n",
            "  }}\n",
            "}}\n"
        ),
        e2e_blocks.join(",\n"),
        crt_out.phase_ops.total().fpm(),
        crt_out.relations_collected,
        real_dcap_blocks.join(",\n"),
        rung_blocks.join(",\n"),
        aa_ratio,
        neg_rejected,
        replay_exact
    );

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create receipts directory");
        }
    }
    fs::write(&out_path, json).expect("write Round-2 campaign JSON");
    eprintln!("Wrote {}.", out_path.display());
}

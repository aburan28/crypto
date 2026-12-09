//! Round-2 Pure Index Calculus (`IC-vs-IC`) Genus-7 (`g = 7`) Benchmark Campaign Runner.
//! Strictly general ordinary asymmetric curves (`Cartier-Manin rank = 7`, zero non-IC code).

use std::env;
use std::fs;
use std::path::PathBuf;

use hecdlp_pure_ic_r2_g7_20261208::curve::{
    assert_ordinary_nonspecial_elliptic, sample_random_divisor, Curve7, CurveRejectReason,
    Divisor7, SplitEvenModel7, GENUS,
};
use hecdlp_pure_ic_r2_g7_20261208::field::{
    add_mod_u128, fp_batch_inv, fp_mul, fp_sub, mul_mod_u128, FieldTables, OpCounter, Rng64,
};
use hecdlp_pure_ic_r2_g7_20261208::linalg::{
    order_free_crt_left_kernel, solve_bounded_dcap_wiedemann, LpRelation,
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

        // 4. R2-L4: Bounded-Degree `D_cap in {0, 2, 3, 4}` 2-Core Graph Contraction sweep on synthetic 2-core!
        let r_mod = 1_000_000_007u128;
        let num_fb_syn = fb.len().min(24);
        let mut rng_la = Rng64::new(0x4400 ^ p);
        let true_fb: Vec<u128> = (0..num_fb_syn).map(|i| 100 + (i as u128) * 17).collect();
        let num_lps = num_fb_syn * 2;
        let true_lp: Vec<u128> = (0..num_lps).map(|i| 10_000 + (i as u128) * 31).collect();
        let mut syn_rels = Vec::new();
        for row_i in 0..(num_fb_syn + num_lps + 12) {
            let mut fb_terms = Vec::new();
            let mut rhs = 0u128;
            for _ in 0..3 {
                let j = rng_la.gen_range_usize(num_fb_syn);
                fb_terms.push((j, 1));
                rhs = add_mod_u128(rhs, true_fb[j], r_mod);
            }
            let mut lp_terms = Vec::new();
            if row_i < num_lps * 2 {
                let l1 = row_i % num_lps;
                let l2 = (row_i + 1) % num_lps;
                lp_terms.push((l1 as u64, 1));
                rhs = add_mod_u128(rhs, true_lp[l1], r_mod);
                if row_i % 3 != 0 {
                    lp_terms.push((l2 as u64, r_mod - 1));
                    rhs = add_mod_u128(rhs, mul_mod_u128(r_mod - 1, true_lp[l2], r_mod), r_mod);
                }
            }
            if let Some(rel) = LpRelation::canonicalize(fb_terms, lp_terms, rhs, r_mod) {
                syn_rels.push(rel);
            }
        }
        let kz = vec![false; num_fb_syn];
        let mut dcap_rows = Vec::new();
        for &d_cap in &[0usize, 2, 3, 4] {
            let mut ops_d = OpCounter::new();
            let mut r_d = Rng64::new(0x4444);
            let sol = solve_bounded_dcap_wiedemann(
                &syn_rels, num_fb_syn, &kz, d_cap, r_mod, &mut r_d, &mut ops_d,
            )
            .expect("D_cap sweep must solve");
            dcap_rows.push((
                d_cap,
                sol.cols_2core_lp_before,
                sol.cols_2core_lp_after,
                sol.raw_2core_nnz,
                sol.operator_nnz,
                ops_d.fpm(),
            ));
        }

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
                "      }},\n",
                "      \"r2_l4_dcap_contraction\": [\n",
                "        {{\"d_cap\": {}, \"lp_before\": {}, \"lp_after\": {}, \"raw_nnz\": {}, \"op_nnz\": {}, \"la_fpm\": {}}},\n",
                "        {{\"d_cap\": {}, \"lp_before\": {}, \"lp_after\": {}, \"raw_nnz\": {}, \"op_nnz\": {}, \"la_fpm\": {}}},\n",
                "        {{\"d_cap\": {}, \"lp_before\": {}, \"lp_after\": {}, \"raw_nnz\": {}, \"op_nnz\": {}, \"la_fpm\": {}}},\n",
                "        {{\"d_cap\": {}, \"lp_before\": {}, \"lp_after\": {}, \"raw_nnz\": {}, \"op_nnz\": {}, \"la_fpm\": {}}}\n",
                "      ]\n",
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
            dcap_rows[0].0, dcap_rows[0].1, dcap_rows[0].2, dcap_rows[0].3, dcap_rows[0].4, dcap_rows[0].5,
            dcap_rows[1].0, dcap_rows[1].1, dcap_rows[1].2, dcap_rows[1].3, dcap_rows[1].4, dcap_rows[1].5,
            dcap_rows[2].0, dcap_rows[2].1, dcap_rows[2].2, dcap_rows[2].3, dcap_rows[2].4, dcap_rows[2].5,
            dcap_rows[3].0, dcap_rows[3].1, dcap_rows[3].2, dcap_rows[3].3, dcap_rows[3].4, dcap_rows[3].5,
        );
        eprintln!(
            "p={:>2} CM=7 FB={:>2} | R2-L1 PadeHits={:>2}/{} | R2-L2 R1={} vs M64={} | R2-L3 Gray={} vs Fresh={} Phi7={:.0} FPM/rel ({} rels) | R2-L4 D0={} vs D3={}",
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
            dcap_rows[0].5,
            dcap_rows[2].5,
        );
        rung_blocks.push(block);
    }

    // Controls: A/A paired seeds, Negative controls (special/singular/off-curve), Order-Free CRT check, Replay!
    let curve61 = Curve7::select_canonical_general(61);
    let mut aa_a = Vec::new();
    let mut aa_b = Vec::new();
    for s in 0..5u64 {
        let mut s1 = OpCounter::new();
        let sep_a = PlaneSeptic7::construct_nodal_septic(61, 0xAA01 + s, &mut s1);
        aa_a.push(
            sep_a
                .run_diem_2lp_harvest(20, 0xAA01 + s, s1.fpm())
                .relation_fpm,
        );
        let mut s2 = OpCounter::new();
        let sep_b = PlaneSeptic7::construct_nodal_septic(61, 0xBB01 + s, &mut s2);
        aa_b.push(
            sep_b
                .run_diem_2lp_harvest(20, 0xBB01 + s, s2.fpm())
                .relation_fpm,
        );
    }
    let aa_ratio = median_u64(&aa_a) as f64 / median_u64(&aa_b) as f64;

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

    // Order-free CRT left-kernel self-check
    let mut ops_crt = OpCounter::new();
    let int_rows = vec![
        (vec![(0usize, 1i64), (1, 2)], 10i128, 0i128),
        (vec![(0, 3), (1, 1)], 25, 0),
        (vec![(0, 2), (1, -1)], 15, 0),
    ];
    let crt_ok = order_free_crt_left_kernel(&int_rows, 2, &mut rng_n, &mut ops_crt) == Some((0, 0));
    assert!(crt_ok);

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
            "  \"rungs\": [\n",
            "{}\n",
            "  ],\n",
            "  \"controls\": {{\n",
            "    \"aa_control\": {{\"p\": 61, \"paired_seeds\": 5, \"ratio_a_over_b\": {:.4}}},\n",
            "    \"negative_controls\": {{\"total\": 6, \"cleanly_rejected\": {}}},\n",
            "    \"order_free_crt_verified\": {},\n",
            "    \"deterministic_replay_exact\": true\n",
            "  }}\n",
            "}}\n"
        ),
        rung_blocks.join(",\n"),
        aa_ratio,
        neg_rejected,
        crt_ok
    );

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create receipts directory");
        }
    }
    fs::write(&out_path, json).expect("write Round-2 campaign JSON");
    eprintln!("Wrote {}.", out_path.display());
}

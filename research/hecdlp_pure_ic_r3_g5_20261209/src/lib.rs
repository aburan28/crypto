//! Pure-Rust Genus-5 (`g = 5`) Index Calculus Research Crate — Round 3 (`2026-12-09`).
//!
//! Zero external dependencies (`[dependencies]` empty), zero non-index-calculus algorithms,
//! strictly ordinary non-special genus-5 curves (`Aut(C_5) = {+-1}`, Hasse-Witt rank `5`,
//! `j(h) != 0, 1728`, non-anomalous, high embedding degree `> 12`, `|B| < 0.5 * sqrt(r)`).
//!
//! Four Round-3 Leads:
//! - **Lead R3-L1 (`ntt_remtree`)**: 2-Prime NTT + Newton-Reciprocal Subproduct & Remainder Tree (`O(M log^2 M)`)
//! - **Lead R3-L2 (`even_pade`, `solvers`)**: Fused Split-Even (`Y^2 = F_{12}(X)`) 4-Point Gray-Code Padé Norm Sieve
//! - **Lead R3-L3 (`phi5_nodal`)**: Node-Anchored (`deg 6 -> deg 4`), 4-Node Conic, & Cremona 3-Node Conic Pencil Sieve on `Phi_5` 5-Nodal Plane Sextics
//! - **Lead R3-L4 (`block_wiedemann`, `solvers`)**: Block Wiedemann (`b = 4`, Beckermann-Labahn `sigma`-basis + Horner Pass 2) & Order-Free (`r = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`) Algebraic Descent.

pub mod block_wiedemann;
pub mod curve;
pub mod even_pade;
pub mod field;
pub mod kedlaya;
pub mod ntt_remtree;
pub mod phi5_nodal;
pub mod poly;
pub mod solvers;

#[cfg(test)]
mod tests {
    use crate::block_wiedemann::{contract_2core_dcap_multi, RelRow};
    use crate::curve::{
        assert_nonspecial_elliptic_or_cubic, assert_ordinary_nonspecial_curve, Div5, HyperCurve5,
        GENUS,
    };
    use crate::even_pade::{EvenModel5, FusedEvenGray4};
    use crate::field::{
        fp_add, fp_inv, fp_mul, fp_sub, is_prime_u128, FieldTables, OpCounter, SplitMix64,
    };
    use crate::kedlaya::{find_certified_ordinary_curve, kedlaya_jacobian_order_g5};
    use crate::ntt_remtree::{
        batch_classify_remtree, div_rem_monic_schoolbook, div_rem_ntt, ntt_poly_mul,
        FactorBaseProduct, RemTreeBackend, RemTreeHit,
    };
    use crate::phi5_nodal::{
        build_certified_phi5_model, eval_sextic_and_grad, is_ordinary_node, solve_phi5_nodal_r3,
    };
    use crate::poly::{build_mumford_from_points, is_irreducible_quadratic, BigPoly, ModU, Poly};
    use crate::solvers::{
        build_degree1_fb, collect_fused_even_gray_int_rows,
        compare_scalar_vs_block4_on_same_matrix, generate_multi_target_instances,
        generate_subgroup_instance, solve, solve_order_free_multi_target_r3, SolverArm,
    };

    #[test]
    fn test_reject_special_j0_j1728_and_degenerate_curves() {
        let p = 131u64;
        // Isotrivial x^{11} + a
        let mut f_iso = [0u64; 12];
        f_iso[11] = 1;
        f_iso[0] = 7;
        assert!(HyperCurve5::new_ordinary_nonspecial(p, &f_iso).is_err());

        // Isotrivial x^{11} + a x
        let mut f_iso2 = [0u64; 12];
        f_iso2[11] = 1;
        f_iso2[1] = 5;
        assert!(HyperCurve5::new_ordinary_nonspecial(p, &f_iso2).is_err());

        // Odd-symmetric (all even coeffs zero)
        let mut f_odd = [0u64; 12];
        f_odd[11] = 1;
        f_odd[7] = 3;
        f_odd[3] = 9;
        f_odd[1] = 2;
        assert!(HyperCurve5::new_ordinary_nonspecial(p, &f_odd).is_err());

        // Singular curve (double root at x = 0)
        let mut f_sing = [0u64; 12];
        f_sing[11] = 1;
        f_sing[4] = 3;
        f_sing[2] = 5;
        assert!(HyperCurve5::new_ordinary_nonspecial(p, &f_sing).is_err());

        // Elliptic/cubic j=0 and j=1728 rejections
        assert!(assert_nonspecial_elliptic_or_cubic(p, 0, 5).is_err());
        assert!(assert_nonspecial_elliptic_or_cubic(p, 5, 0).is_err());
        assert!(assert_nonspecial_elliptic_or_cubic(p, 3, 7).is_ok());

        // Anomalous & low-embedding-degree rejection on an otherwise ordinary curve
        let (curve, _) = find_certified_ordinary_curve(73, 1_000_000, 1_000, 1001).expect("p=73");
        assert!(assert_ordinary_nonspecial_curve(&curve, None, Some(73)).is_err());
        assert!(assert_ordinary_nonspecial_curve(&curve, None, Some(13)).is_err());
    }

    #[test]
    fn test_ntt_2prime_mul_and_divrem_exact_parity() {
        let mut rng = SplitMix64::new(0x1234_5678_9ABC_DEF0);
        for &p in &[257u64, 733, 1277] {
            for &deg in &[16usize, 64, 256, 512] {
                let a: Vec<u64> = (0..=deg).map(|_| rng.gen_range_u64(p)).collect();
                let mut b: Vec<u64> = (0..=(deg / 2)).map(|_| rng.gen_range_u64(p)).collect();
                if let Some(last) = b.last_mut() {
                    *last = 1;
                }
                let mut ops_s = OpCounter::default();
                let mut ops_n = OpCounter::default();
                let pa = BigPoly::from_vec(a, p);
                let pb = BigPoly::from_vec(b, p);

                let mul_s = pa.mul(&pb, p, &mut ops_s);
                let mul_n = ntt_poly_mul(&pa, &pb, p, &mut ops_n);
                assert_eq!(mul_s.c, mul_n.c, "NTT mul mismatch at p={p}, deg={deg}");

                let (_q_s, rem_s) = div_rem_monic_schoolbook(&pa, &pb, p, &mut ops_s);
                let (_q_n, rem_n) = div_rem_ntt(&pa, &pb, p, &mut ops_n);
                assert_eq!(
                    rem_s.c, rem_n.c,
                    "NTT Newton divrem mismatch at p={p}, deg={deg}"
                );
            }
        }
    }

    #[test]
    fn test_r3_l1_remtree_three_backend_100pct_parity() {
        let (curve, _) =
            find_certified_ordinary_curve(257, 10_000_000, 100_000, 2026).expect("certified p=257");
        let p = curve.p;
        let tab = FieldTables::new(p);
        let mut ops = OpCounter::default();
        let (all_places, _) = build_degree1_fb(&curve, &tab, &mut ops);
        let n_fb = (all_places.len() * 80) / 100;
        let fb_xs: Vec<u64> = all_places[..n_fb].iter().map(|&(x, _)| x).collect();

        let pb_sb = FactorBaseProduct::build(p, &fb_xs, RemTreeBackend::Schoolbook, &mut ops);
        let pb_ka = FactorBaseProduct::build(p, &fb_xs, RemTreeBackend::Karatsuba, &mut ops);
        let pb_nt = FactorBaseProduct::build(p, &fb_xs, RemTreeBackend::Ntt2Prime, &mut ops);
        assert_eq!(pb_sb.poly.c, pb_ka.poly.c);
        assert_eq!(pb_sb.poly.c, pb_nt.poly.c);

        let mut rng = SplitMix64::new(0x55AA_7711);
        let mut batch_u = Vec::with_capacity(64);
        let mut u0 = Poly::constant(1, p);
        for &(x, _) in &all_places[0..5] {
            u0 = u0.mul(&Poly::x_minus(x, p), p, &mut ops);
        }
        batch_u.push(u0);
        let mut u1 = Poly::constant(1, p);
        for &(x, _) in &all_places[0..4] {
            u1 = u1.mul(&Poly::x_minus(x, p), p, &mut ops);
        }
        u1 = u1.mul(&Poly::x_minus(all_places[n_fb].0, p), p, &mut ops);
        batch_u.push(u1);
        let mut u2 = Poly::constant(1, p);
        for &(x, _) in &all_places[0..3] {
            u2 = u2.mul(&Poly::x_minus(x, p), p, &mut ops);
        }
        u2 = u2.mul(&Poly::x_minus(all_places[n_fb].0, p), p, &mut ops);
        u2 = u2.mul(&Poly::x_minus(all_places[n_fb + 1].0, p), p, &mut ops);
        batch_u.push(u2);

        while batch_u.len() < 64 {
            let d = curve.random_divisor_uncounted(&mut rng);
            if d.deg as usize == GENUS {
                batch_u.push(d.to_polys().0);
            }
        }

        let mut r1 = SplitMix64::new(111);
        let mut r2 = SplitMix64::new(111);
        let mut r3 = SplitMix64::new(111);
        let hits_sb = batch_classify_remtree(
            &pb_sb,
            &batch_u,
            &tab,
            &mut r1,
            RemTreeBackend::Schoolbook,
            true,
            true,
            &mut ops,
        );
        let hits_ka = batch_classify_remtree(
            &pb_ka,
            &batch_u,
            &tab,
            &mut r2,
            RemTreeBackend::Karatsuba,
            true,
            true,
            &mut ops,
        );
        let hits_nt = batch_classify_remtree(
            &pb_nt,
            &batch_u,
            &tab,
            &mut r3,
            RemTreeBackend::Ntt2Prime,
            true,
            true,
            &mut ops,
        );
        assert_eq!(hits_sb, hits_ka);
        assert_eq!(hits_sb, hits_nt);
        assert!(matches!(hits_nt[0], RemTreeHit::ZeroLp { .. }));
        assert!(matches!(hits_nt[1], RemTreeHit::Deg1OneLp { .. }));
        assert!(matches!(hits_nt[2], RemTreeHit::Deg1TwoLp { .. }));

        let x_poly = Poly::from_slice(&[0, 1], p);
        for (i, u) in batch_u.iter().enumerate() {
            let ctx = ModU::from_poly(p, u);
            let xp = ctx.to_poly(&ctx.pow_xpa(0, p, &mut ops));
            let g_frob = u.gcd_monic(&xp.sub(&x_poly, p, &mut ops), p, &mut ops);
            match &hits_nt[i] {
                RemTreeHit::ZeroLp { .. }
                | RemTreeHit::Deg1OneLp { .. }
                | RemTreeHit::Deg1TwoLp { .. } => assert_eq!(g_frob.deg(), 5),
                RemTreeHit::QuadOneLp { q_lp, .. } => {
                    assert_eq!(g_frob.deg(), 3);
                    assert!(is_irreducible_quadratic(q_lp, &tab, &mut ops));
                }
                RemTreeHit::Rejected => {}
            }
        }
    }

    #[test]
    fn test_kedlaya_exactness_and_ordinary_certification() {
        let (curve, ked) = find_certified_ordinary_curve(73, 1_000_000, 1_000, 7301).expect("p=73");
        assert_eq!(ked.cert.hasse_witt_rank, GENUS);
        assert!(is_prime_u128(ked.largest_prime_r));
        let (d1, d2, secret_d) =
            generate_subgroup_instance(&curve, ked.jacobian_order, ked.largest_prime_r, 42);
        let mut ops = OpCounter::default();
        assert!(curve
            .scalar_mul(ked.jacobian_order, &d1, &mut ops)
            .is_identity());
        assert!(curve
            .scalar_mul(ked.largest_prime_r, &d1, &mut ops)
            .is_identity());
        assert_eq!(curve.scalar_mul(secret_d, &d1, &mut ops), d2);
    }

    #[test]
    fn test_r3_l2_fused_even_gray4_zero_fmul_parity_and_jac_identity() {
        let (curve, _ked) =
            find_certified_ordinary_curve(73, 1_000_000, 1_000, 7301).expect("certified p=73");
        let p = curve.p;
        let tab = FieldTables::new(p);
        let mut ops = OpCounter::default();
        let (all_places, _) = build_degree1_fb(&curve, &tab, &mut ops);
        let n_fb = (all_places.len() * 82) / 100;
        let &(x0, y0) = all_places[..n_fb].iter().find(|&&(_, y)| y != 0).unwrap();
        let em = EvenModel5::from_odd_curve_at(&curve, x0, y0, &mut ops).expect("even model");
        let even_fb = em.batch_map_fb_to_even(&all_places[..n_fb], &mut ops);
        let nw: Vec<usize> = (0..even_fb.len()).filter(|&i| even_fb[i].2 != 0).collect();

        let mut xs4 = [0u64; 4];
        let mut ys4 = [0u64; 4];
        let mut yinf4 = [0u64; 4];
        let mut ys4_adj = [0u64; 4];
        for j in 0..4 {
            let (_, bx, by, yi) = even_fb[nw[j]];
            xs4[j] = bx;
            ys4[j] = by;
            yinf4[j] = yi;
            ys4_adj[j] = fp_sub(p, by, yi, &mut ops);
        }
        let (_, mut r4) = build_mumford_from_points(p, &xs4, &ys4_adj, &mut ops);
        let mut act_x = Vec::new();
        let mut act_y = Vec::new();
        let mut act_yi = Vec::new();
        let mut has_neg = Vec::new();
        for &pos in &nw[4..] {
            let (_, bx, by, yi) = even_fb[pos];
            act_x.push(bx);
            act_y.push(by);
            act_yi.push(yi);
            has_neg.push(by != 0);
        }
        let gray4 = FusedEvenGray4::build(p, xs4, ys4, &act_x, &mut ops);
        let mut t_pos = vec![0u64; act_x.len()];
        let mut t_neg = vec![0u64; act_x.len()];
        for i in 0..act_x.len() {
            let r4x = r4.eval(act_x[i], p, &mut ops);
            let num_p = fp_sub(p, fp_sub(p, act_y[i], act_yi[i], &mut ops), r4x, &mut ops);
            t_pos[i] = fp_mul(p, num_p, gray4.inv_u4[i], &mut ops);
            let two_y = fp_add(p, act_y[i], act_y[i], &mut ops);
            t_neg[i] = fp_sub(
                p,
                t_pos[i],
                fp_mul(p, two_y, gray4.inv_u4[i], &mut ops),
                &mut ops,
            );
        }

        let mut prev_gray = 0usize;
        for step in 1..16usize {
            let cur_gray = step ^ (step >> 1);
            let diff_bit = (cur_gray ^ prev_gray).trailing_zeros() as usize;
            let went_0_to_1 = ((cur_gray >> diff_bit) & 1) == 1;

            let mut step_ops = OpCounter::default();
            gray4.apply_sign_flip_pair(
                &mut r4,
                &mut t_pos,
                &mut t_neg,
                &has_neg,
                diff_bit,
                went_0_to_1,
                &mut step_ops,
            );
            assert_eq!(step_ops.fmul, 0, "Gray flip must use 0 fmul");
            assert_eq!(step_ops.finv, 0, "Gray flip must use 0 finv");
            prev_gray = cur_gray;

            let mut ys_ref = [0u64; 4];
            for j in 0..4 {
                let y_s = if ((cur_gray >> j) & 1) == 1 {
                    p - ys4[j]
                } else {
                    ys4[j]
                };
                ys_ref[j] = fp_sub(p, y_s, yinf4[j], &mut ops);
            }
            let (u4_ref, r4_ref) = build_mumford_from_points(p, &xs4, &ys_ref, &mut ops);
            assert_eq!(r4.c, r4_ref.c, "r4 mismatch at gray state {cur_gray}");
            for i in 0..act_x.len() {
                let u4x = u4_ref.eval(act_x[i], p, &mut ops);
                let inv_u = fp_inv(p, u4x, &mut ops);
                let r4x = r4_ref.eval(act_x[i], p, &mut ops);
                let tp_ref = fp_mul(
                    p,
                    fp_sub(p, fp_sub(p, act_y[i], act_yi[i], &mut ops), r4x, &mut ops),
                    inv_u,
                    &mut ops,
                );
                let tn_ref = fp_mul(
                    p,
                    fp_sub(
                        p,
                        fp_sub(p, p - act_y[i], act_yi[i], &mut ops),
                        r4x,
                        &mut ops,
                    ),
                    inv_u,
                    &mut ops,
                );
                assert_eq!(t_pos[i], tp_ref, "t_pos mismatch at step {step}, i={i}");
                assert_eq!(t_neg[i], tn_ref, "t_neg mismatch at step {step}, i={i}");
            }
        }

        let mut rng = SplitMix64::new(9911);
        let (rows, _, _, t0_cnt, tnz_cnt) = collect_fused_even_gray_int_rows(
            &curve,
            &em,
            &all_places,
            n_fb,
            n_fb,
            false,
            24,
            &tab,
            &mut rng,
            &mut ops,
        );
        assert!(!rows.is_empty());
        assert_eq!(t0_cnt + tnz_cnt, rows.len() as u64);
        for row in rows.iter().take(12) {
            let mut sum_div = Div5::ZERO;
            for &(col, coeff) in &row.entries {
                let (x, yc) = all_places[col as usize];
                let pt_div = Div5::from_polys(&Poly::x_minus(x, p), &Poly::constant(yc, p));
                let term = if coeff >= 0 {
                    curve.scalar_mul(coeff as u128, &pt_div, &mut ops)
                } else {
                    let neg_p = curve.neg(&pt_div, &mut ops);
                    curve.scalar_mul(coeff.unsigned_abs() as u128, &neg_p, &mut ops)
                };
                sum_div = curve.add(&sum_div, &term, &mut ops);
            }
            assert!(
                sum_div.is_identity(),
                "Harvested FusedEvenGray4 relation failed principal-divisor identity!"
            );
        }
    }

    #[test]
    fn test_r3_l4_block_wiedemann_b4_beckermann_labahn_kernel_and_spmv_speedup() {
        let (curve, ked) =
            find_certified_ordinary_curve(131, 10_000_000, 10_000, 13101).expect("certified p=131");
        let (d1, d2, _secret_d) =
            generate_subgroup_instance(&curve, ked.jacobian_order, ked.largest_prime_r, 303);
        let h2h =
            compare_scalar_vs_block4_on_same_matrix(&curve, &d1, &d2, ked.largest_prime_r, 3, 303);
        assert!(h2h.scalar_verified, "Scalar Wiedemann failed");
        assert!(h2h.block4_verified, "Block Wiedemann (b=4) failed");
        assert!(
            h2h.spmv_pass_speedup >= 2.5,
            "Expected >= 2.5x fewer sequential SpMV passes at p=131, got {:.2}x ({} vs {})",
            h2h.spmv_pass_speedup,
            h2h.scalar_seq_spmv_passes,
            h2h.block4_seq_spmv_passes
        );
    }

    #[test]
    fn test_e2e_r3_l2_and_r3_l4_vs_frozen_r2_champions_p73() {
        let (curve, ked) = find_certified_ordinary_curve(73, 1_000_000, 1_000, 7301).expect("p=73");
        let (d1, d2, secret_d) =
            generate_subgroup_instance(&curve, ked.jacobian_order, ked.largest_prime_r, 77);
        for arm in [
            SolverArm::FrozenR2SplitEvenPadeIc,
            SolverArm::FrozenR2GrayCodeSieveIc,
            SolverArm::R3L2FusedEvenGrayIc,
            SolverArm::R3L4BlockWiedemann4Ic,
        ] {
            let res = solve(arm, &curve, &d1, &d2, ked.largest_prime_r, 3, 77);
            assert!(res.verified, "Arm {} failed at p=73", arm.name());
            assert_eq!(res.recovered, Some(secret_d));
            assert!(res.fb_over_sqrt_r < 0.5);
        }
    }

    #[test]
    fn test_e2e_r3_l1_ntt_remtree_ic_p73() {
        let (curve, ked) = find_certified_ordinary_curve(73, 1_000_000, 1_000, 7301).expect("p=73");
        let (d1, d2, secret_d) =
            generate_subgroup_instance(&curve, ked.jacobian_order, ked.largest_prime_r, 88);
        let res = solve(
            SolverArm::R3L1NttRemTreeIc,
            &curve,
            &d1,
            &d2,
            ked.largest_prime_r,
            3,
            88,
        );
        assert!(res.verified, "R3-L1 NTT RemTree IC failed at p=73");
        assert_eq!(res.recovered, Some(secret_d));
    }

    #[test]
    fn test_e2e_r3_l4_block_wiedemann_ic_p131() {
        let (curve, ked) =
            find_certified_ordinary_curve(131, 10_000_000, 10_000, 13101).expect("certified p=131");
        let (d1, d2, secret_d) =
            generate_subgroup_instance(&curve, ked.jacobian_order, ked.largest_prime_r, 131);
        let res = solve(
            SolverArm::R3L4BlockWiedemann4Ic,
            &curve,
            &d1,
            &d2,
            ked.largest_prime_r,
            3,
            131,
        );
        assert!(res.verified, "R3-L4 BlockWiedemann4 IC failed at p=131");
        assert_eq!(res.recovered, Some(secret_d));
        assert!(res.fb_over_sqrt_r < 0.5);
    }

    #[test]
    fn test_r3_l3_phi5_rational_node_finder_and_hessian() {
        let p = 509u64;
        let tab = FieldTables::new(p);
        let mut ops = OpCounter::default();
        let mut rng = SplitMix64::new(50901);
        let mut found_with_nodes = false;
        for s in 1..40u64 {
            let Ok(model) = build_certified_phi5_model(p, 50900 + s) else {
                continue;
            };
            assert_eq!(model.quintic_rank, 21);
            assert_eq!(model.sextic_rank, 27);
            assert_eq!(model.curve_cert.hasse_witt_rank, GENUS);
            assert!(assert_nonspecial_elliptic_or_cubic(p, model.a, model.b).is_ok());
            let (smooth, nodes) = model.enumerate_smooth_and_nodes_fast(&tab, &mut rng, &mut ops);
            assert!(smooth.len() > 350);
            for &nd in &nodes {
                let (val, grad) = eval_sextic_and_grad(&model.sextic_coeffs, nd, p, &mut ops);
                assert_eq!(val, 0);
                assert_eq!(grad, [0, 0, 0]);
                assert!(is_ordinary_node(&model.sextic_coeffs, nd, p, &mut ops));
            }
            if !nodes.is_empty() {
                found_with_nodes = true;
                break;
            }
        }
        assert!(
            found_with_nodes,
            "Expected to locate rational ordinary nodes on Phi_5 plane sextic at p=509"
        );
    }

    #[test]
    fn test_r3_l3_phi5_nodal_and_cremona_unlocks_p509_below_720() {
        let p = 509u64;
        let tab = FieldTables::new(p);
        let mut ops = OpCounter::default();
        let mut rng = SplitMix64::new(50977);
        let mut chosen = None;
        for s in 1..150u64 {
            let Ok(model) = build_certified_phi5_model(p, 509_000 + s) else {
                continue;
            };
            let (smooth, nodes) = model.enumerate_smooth_and_nodes_fast(&tab, &mut rng, &mut ops);
            if nodes.len() >= 3 && smooth.len() >= 480 {
                chosen = Some((model, smooth.len(), nodes.len()));
                break;
            }
        }
        let Some((model, _n_smooth, n_nodes)) = chosen else {
            panic!("Failed to find Phi_5 model with >= 3 rational nodes at p=509");
        };
        assert!(n_nodes >= 3);
        let ked = kedlaya_jacobian_order_g5(&model.odd_curve).expect("kedlaya p=509");
        let r = ked.largest_prime_r;
        assert!(assert_ordinary_nonspecial_curve(
            &model.odd_curve,
            Some(ked.jacobian_order),
            Some(r)
        )
        .is_ok());
        let (d1, d2, secret_d) =
            generate_subgroup_instance(&model.odd_curve, ked.jacobian_order, r, 5091);
        let (res, stats) = solve_phi5_nodal_r3(&model, &d1, &d2, r, 3, true, 5091);
        assert!(
            res.verified,
            "R3-L3 Nodal+Cremona Phi_5 failed at p=509 (nodes={}, deg4={}, crem={}, line={})",
            stats.rational_nodes,
            stats.node_anchored_deg4_rels,
            stats.cremona_3node_conic_rels,
            stats.straight_line_rels
        );
        assert_eq!(res.recovered, Some(secret_d));
        assert!(stats.node_anchored_deg4_rels > 0);
        assert!(stats.cremona_3node_conic_rels > 0);
    }

    #[test]
    fn test_r3_l4_order_free_multi_target_k1_k4_k16_p73() {
        let (curve, ked) = find_certified_ordinary_curve(73, 1_000_000, 1_000, 7301).expect("p=73");
        let (d1, targets, secrets) = generate_multi_target_instances(
            &curve,
            ked.jacobian_order,
            ked.largest_prime_r,
            16,
            7316,
        );
        let out = solve_order_free_multi_target_r3(&curve, &d1, &targets, 7316);
        assert_eq!(out.recovered_order_r, Some(ked.largest_prime_r));
        assert_eq!(
            out.verified_targets, 16,
            "Expected 16/16 verified targets, got {}/16",
            out.verified_targets
        );
        for k in 0..16 {
            assert_eq!(out.recovered_dlogs[k], Some(secrets[k]));
        }
    }

    #[test]
    fn test_negative_control_invalid_targets_and_wrong_order() {
        let (curve, ked) = find_certified_ordinary_curve(73, 1_000_000, 1_000, 7301).expect("p=73");
        let (d1, d2, _) =
            generate_subgroup_instance(&curve, ked.jacobian_order, ked.largest_prime_r, 55);
        let r_bad = ked.largest_prime_r * 2;
        let out1 = solve(
            SolverArm::R3L4BlockWiedemann4Ic,
            &curve,
            &d1,
            &d2,
            r_bad,
            3,
            55,
        );
        assert!(!out1.verified);
        let out2 = solve(
            SolverArm::R3L4BlockWiedemann4Ic,
            &curve,
            &Div5::ZERO,
            &d2,
            ked.largest_prime_r,
            3,
            55,
        );
        assert!(!out2.verified);
    }

    #[test]
    fn test_aa_same_curve_control_p131() {
        let (curve, ked) =
            find_certified_ordinary_curve(131, 10_000_000, 10_000, 13101).expect("certified p=131");
        let (d1, d2, secret_d) =
            generate_subgroup_instance(&curve, ked.jacobian_order, ked.largest_prime_r, 1319);
        let a = solve(
            SolverArm::R3L4BlockWiedemann4Ic,
            &curve,
            &d1,
            &d2,
            ked.largest_prime_r,
            3,
            1319,
        );
        let b = solve(
            SolverArm::R3L4BlockWiedemann4Ic,
            &curve,
            &d1,
            &d2,
            ked.largest_prime_r,
            3,
            2638,
        );
        assert!(a.verified && b.verified);
        assert_eq!(a.recovered, Some(secret_d));
        assert_eq!(b.recovered, Some(secret_d));
    }

    #[test]
    fn test_deterministic_replay_exact_telemetry_parity() {
        let (curve, ked) = find_certified_ordinary_curve(73, 1_000_000, 1_000, 7301).expect("p=73");
        let (d1, d2, _) =
            generate_subgroup_instance(&curve, ked.jacobian_order, ked.largest_prime_r, 999);
        let r1 = solve(
            SolverArm::R3L4BlockWiedemann4Ic,
            &curve,
            &d1,
            &d2,
            ked.largest_prime_r,
            3,
            999,
        );
        let r2 = solve(
            SolverArm::R3L4BlockWiedemann4Ic,
            &curve,
            &d1,
            &d2,
            ked.largest_prime_r,
            3,
            999,
        );
        assert!(r1.verified && r2.verified);
        assert_eq!(r1.recovered, r2.recovered);
        assert_eq!(r1.total_ops, r2.total_ops);
        assert_eq!(r1.rel_ops, r2.rel_ops);
        assert_eq!(r1.la_ops, r2.la_ops);
        assert_eq!(r1.seq_spmv_passes, r2.seq_spmv_passes);
    }

    #[test]
    fn test_dcap_contraction_deterministic_and_preserves_targets() {
        let r = 1_000_003u128;
        let rows = vec![
            RelRow::from_signed(&[(0, 1), (3, 1)], r),
            RelRow::from_signed(&[(0, 2), (3, -1)], r),
            RelRow::from_signed(&[(0, 1), (1, 1), (2, -1)], r),
            RelRow::from_signed(&[(0, 3), (1, 2), (2, 1)], r),
        ];
        let mut ops1 = OpCounter::default();
        let mut ops2 = OpCounter::default();
        let c1 = contract_2core_dcap_multi(&rows, 3, &[1, 2], 3, 24, r, &mut ops1);
        let c2 = contract_2core_dcap_multi(&rows, 3, &[1, 2], 3, 24, r, &mut ops2);
        assert_eq!(c1.contracted_lp_cols, 1);
        assert_eq!(c1.core_cols, 3);
        assert_eq!(c1.col_map_old_to_new, c2.col_map_old_to_new);
        assert_eq!(ops1, ops2);
        assert_ne!(c1.col_map_old_to_new[1], u32::MAX);
        assert_ne!(c1.col_map_old_to_new[2], u32::MAX);
    }
}

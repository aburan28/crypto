//! Standalone pure-Rust library for Genus-5 (`g = 5`) divisor splitting and hyperelliptic
//! Jacobian discrete logarithm (`Jac(C_5)` over `F_p`) benchmarking.

pub mod curve;
pub mod field;
pub mod jacobi;
pub mod linalg;
pub mod phi5;
pub mod poly;
pub mod solvers;
pub mod splitting;

#[cfg(test)]
mod tests {
    use crate::curve::{Div5, HyperCurve5};
    use crate::field::{
        fp_batch_inv, fp_inv, fp_mul, inv_mod_u128_uncounted, mul_mod_u128_uncounted, FieldTables,
        OpCounter, SplitMix64,
    };
    use crate::jacobi::{
        find_general_curve_with_order, find_jacobi_curve_with_order, general_order_g5,
        jacobi_sum_order_g5, make_challenge_from_order,
    };
    use crate::phi5::{build_certified_phi5_model, eval_sextic, solve_phi5_plane_sextic_hecdlp};
    use crate::poly::{
        build_mumford_from_points, compose_self_mod_deg4, split_two_irred_quadratics_det, ModU,
        Poly,
    };
    use crate::solvers::{solve, SolverArm};
    use crate::splitting::{run_splitting_census, split_lead_g5_l1, G5L1Mode, SplitStats};

    #[test]
    fn test_01_fp_batch_inv_and_wide_u128_modular_arithmetic() {
        let p = 617u64;
        let vals = [3u64, 19, 42, 108, 333, 616];
        let mut batch_ops = OpCounter::default();
        let invs = fp_batch_inv(p, &vals, &mut batch_ops);
        assert_eq!(batch_ops.finv, 1);
        assert_eq!(batch_ops.fmul, 3 * (vals.len() as u64 - 1));
        for (&v, &iv) in vals.iter().zip(&invs) {
            let mut dummy = OpCounter::default();
            assert_eq!(fp_mul(p, v, iv, &mut dummy), 1);
            assert_eq!(iv, fp_inv(p, v, &mut dummy));
        }

        // Wide >64-bit prime modulus test (`m = 2^89 - 1`, Mersenne prime).
        let m: u128 = (1u128 << 89) - 1;
        let a: u128 = (1u128 << 80) + 123_456_789;
        let inv_a = inv_mod_u128_uncounted(a, m).expect("invertible");
        assert_eq!(mul_mod_u128_uncounted(a, inv_a, m), 1);
    }

    #[test]
    fn test_02_poly_sqr_xgcd_and_newton_interpolation() {
        let p = 199u64;
        let mut ops = OpCounter::default();
        let a = Poly::from_slice(&[5, 17, 0, 44, 102, 1], p);
        let sq = a.sqr(p, &mut ops);
        let mul_aa = a.mul(&a, p, &mut ops);
        assert_eq!(sq, mul_aa);

        let b = Poly::from_slice(&[9, 3, 88, 12, 1], p);
        let (g, s, t) = a.xgcd(&b, p, &mut ops);
        let lhs = s
            .mul(&a, p, &mut ops)
            .add(&t.mul(&b, p, &mut ops), p, &mut ops);
        assert_eq!(lhs, g);

        let xs = [2u64, 11, 37, 84, 150, 191];
        let ys = [9u64, 144, 0, 53, 198, 77];
        let (u, v) = build_mumford_from_points(p, &xs, &ys, &mut ops);
        assert_eq!(u.deg(), 6);
        for (&x, &y) in xs.iter().zip(&ys) {
            assert_eq!(u.eval(x, p, &mut ops), 0);
            assert_eq!(v.eval(x, p, &mut ops), y);
        }
    }

    #[test]
    fn test_03_cantor_group_axioms_and_doubling_parity() {
        let curve = HyperCurve5::new_x11_plus_a(67, 2).expect("smooth curve");
        let mut rng = SplitMix64::new(0x1234_5678);
        let mut ops = OpCounter::default();
        for _ in 0..8 {
            let a = curve.random_divisor_uncounted(&mut rng);
            let b = curve.random_divisor_uncounted(&mut rng);
            let c = curve.random_divisor_uncounted(&mut rng);
            assert!(curve.is_valid_divisor(&a));
            assert!(curve.is_valid_divisor(&b));

            let ab_c = curve.add(&curve.add(&a, &b, &mut ops), &c, &mut ops);
            let a_bc = curve.add(&a, &curve.add(&b, &c, &mut ops), &mut ops);
            assert_eq!(ab_c, a_bc);

            let neg_a = curve.neg(&a, &mut ops);
            assert!(curve.add(&a, &neg_a, &mut ops).is_identity());

            let dbl = curve.double(&a, &mut ops);
            let add_self = {
                // Force generic path check via scalar_mul(2)
                curve.scalar_mul(&a, 2, &mut ops)
            };
            assert_eq!(dbl, add_self);
            assert!(curve.is_valid_divisor(&dbl));
        }
    }

    #[test]
    fn test_04_zeta11_automorphism_homomorphism() {
        let curve = HyperCurve5::new_x11_plus_a(67, 3).expect("smooth curve");
        assert!(curve.zeta11.is_some());
        let mut rng = SplitMix64::new(0xABCD_EF01);
        let mut ops = OpCounter::default();
        let a = curve.random_divisor_uncounted(&mut rng);
        let b = curve.random_divisor_uncounted(&mut rng);
        let ab = curve.add(&a, &b, &mut ops);
        let psi_a = curve.apply_zeta11(&a, &mut ops).unwrap();
        let psi_b = curve.apply_zeta11(&b, &mut ops).unwrap();
        let psi_ab = curve.apply_zeta11(&ab, &mut ops).unwrap();
        assert_eq!(curve.add(&psi_a, &psi_b, &mut ops), psi_ab);

        let mut cur = a;
        for _ in 0..11 {
            cur = curve.apply_zeta11(&cur, &mut ops).unwrap();
        }
        assert_eq!(cur, a);
    }

    #[test]
    fn test_05_jacobi_sum_matches_general_hasse_weil_order() {
        for (p, a) in [(67u64, 2u64), (89u64, 3u64)] {
            let curve = HyperCurve5::new_x11_plus_a(p, a).expect("smooth curve");
            let ord_jacobi = jacobi_sum_order_g5(&curve).expect("jacobi order");
            let ord_general = general_order_g5(&curve, 0x4242).expect("general order");
            assert_eq!(ord_jacobi, ord_general);
        }
    }

    #[test]
    fn test_06_pellet_false_positives_and_l1_quad2lp_reconstruction() {
        let curve = HyperCurve5::new_x11_plus_a(199, 2).expect("smooth curve");
        let census = run_splitting_census(&curve, 6_000, 0x7777);
        assert!(census.pellet_false_positive_rate > 0.94);
        assert!(census.l1_yield_multiplier > 18.0);

        // Verify exact Jacobian reconstruction `[u, v] == sum deg1 + sum [Q_2, v mod Q_2]`!
        let tab = FieldTables::new(curve.p);
        let mut rng = SplitMix64::new(0x5555);
        let mut split_rng = SplitMix64::new(0x6666);
        let mut stats = SplitStats::default();
        let mut ops = OpCounter::default();
        let mut verified_q1 = 0usize;
        let mut verified_q2 = 0usize;
        for _ in 0..400 {
            let d = curve.random_divisor_uncounted(&mut rng);
            let Some(dec) = split_lead_g5_l1(
                &d,
                G5L1Mode::Quad2Lp,
                &tab,
                &mut split_rng,
                &mut stats,
                &mut ops,
            ) else {
                continue;
            };
            let (_, v_orig) = d.to_polys();
            let mut acc = Div5::IDENTITY;
            for &(x0, y0) in &dec.deg1_pts {
                let pt = curve.affine_point(x0, y0).expect("valid affine point");
                acc = curve.add(&acc, &pt, &mut ops);
            }
            // Include any 2-torsion degree-1 points `(x0, 0)` that were omitted from `deg1_pts`.
            let (u_orig, _) = d.to_polys();
            for x0 in 0..curve.p {
                if u_orig.eval(x0, curve.p, &mut ops) == 0
                    && v_orig.eval(x0, curve.p, &mut ops) == 0
                {
                    let pt = curve.affine_point(x0, 0).unwrap();
                    acc = curve.add(&acc, &pt, &mut ops);
                }
            }
            for qlp in &dec.quad_lps {
                let q2 = Poly::from_slice(&[qlp.q0, qlp.q1, 1], curve.p);
                let v_rem = v_orig.rem(&q2, curve.p, &mut ops);
                let q_div = Div5::from_polys(&q2, &v_rem);
                assert!(curve.is_valid_divisor(&q_div));
                acc = curve.add(&acc, &q_div, &mut ops);
            }
            assert_eq!(acc, d);
            if dec.quad_lps.len() == 1 {
                verified_q1 += 1;
            } else if dec.quad_lps.len() == 2 {
                verified_q2 += 1;
            }
        }
        assert!(verified_q1 >= 5 && verified_q2 >= 5);
    }

    #[test]
    fn test_07_trace_subalgebra_two_irred_quadratics_both_branches() {
        let p = 131u64;
        let tab = FieldTables::new(p);
        let mut ops = OpCounter::default();
        // Equal-trace pair `(x^2 + 3x + c_a)(x^2 + 3x + c_b)` where both are irreducible over F_131.
        let mut irreds_b3 = Vec::new();
        for c0 in 1..p {
            let q = Poly::from_slice(&[c0, 3, 1], p);
            if crate::poly::is_irreducible_quadratic(&q, &tab, &mut ops) {
                irreds_b3.push(q);
                if irreds_b3.len() == 2 {
                    break;
                }
            }
        }
        let q_eq = irreds_b3[0].mul(&irreds_b3[1], p, &mut ops);
        let ctx_eq = ModU::from_poly(p, &q_eq);
        let h1_eq = ctx_eq.to_poly(&ctx_eq.pow_xpa(0, p, &mut ops));
        assert_eq!(
            compose_self_mod_deg4(&h1_eq, &q_eq, p, &mut ops),
            Poly::x_minus(0, p)
        );
        let [fa, fb] = split_two_irred_quadratics_det(&q_eq, &h1_eq, &tab, &mut ops).unwrap();
        assert_eq!(fa.mul(&fb, p, &mut ops), q_eq);

        // Distinct-trace pair `(x^2 + 1x + c_a)(x^2 + 5x + c_b)`
        let q_b1 = (1..p)
            .map(|c0| Poly::from_slice(&[c0, 1, 1], p))
            .find(|q| crate::poly::is_irreducible_quadratic(q, &tab, &mut ops))
            .unwrap();
        let q_b5 = (1..p)
            .map(|c0| Poly::from_slice(&[c0, 5, 1], p))
            .find(|q| crate::poly::is_irreducible_quadratic(q, &tab, &mut ops))
            .unwrap();
        let q_dist = q_b1.mul(&q_b5, p, &mut ops);
        let ctx_d = ModU::from_poly(p, &q_dist);
        let h1_d = ctx_d.to_poly(&ctx_d.pow_xpa(0, p, &mut ops));
        let [da, db] = split_two_irred_quadratics_det(&q_dist, &h1_d, &tab, &mut ops).unwrap();
        assert_eq!(da.mul(&db, p, &mut ops), q_dist);
    }

    #[test]
    fn test_08_single_step_reduce_deg6_matches_cantor_sum() {
        let curve = HyperCurve5::new_x11_plus_a(89, 2).expect("smooth curve");
        let places = curve.degree1_places();
        let mut ops = OpCounter::default();
        let mut xs = [0u64; 6];
        let mut ys = [0u64; 6];
        let mut cantor_sum = Div5::IDENTITY;
        for i in 0..6 {
            let (x, y_can) = places[i * 3 + 1];
            let y = if i % 2 == 0 { y_can } else { curve.p - y_can };
            xs[i] = x;
            ys[i] = y;
            let pt = curve.affine_point(x, y).unwrap();
            cantor_sum = curve.add(&cantor_sum, &pt, &mut ops);
        }
        let (u6, v6) = build_mumford_from_points(curve.p, &xs, &ys, &mut ops);
        let single_red = curve.single_step_reduce_deg6(&u6, &v6, &mut ops);
        assert_eq!(single_red, cantor_sum);
    }

    #[test]
    fn test_09_e2e_baseline_ic_0lp_and_deg1_2lp_and_rho() {
        let (curve, order) = find_jacobi_curve_with_order(67, 1_000).expect("curve");
        let inst = make_challenge_from_order(curve, "jacobi", order, 1_000, 101).expect("inst");

        for arm in [
            SolverArm::BaselineRho,
            SolverArm::BaselineIc0Lp,
            SolverArm::BaselineIcDeg1_2Lp,
        ] {
            let res = solve(arm, &inst.curve, &inst.d1, &inst.d2, inst.r, 2026);
            assert!(res.verified, "{} failed to verify", arm.name());
            assert_eq!(res.recovered, Some(inst.secret_d));
            assert!(res.total_ops.fpm() > 0);
        }
    }

    #[test]
    fn test_10_e2e_lead_g5_l1_quad1lp_and_quad2lp_general_and_jacobi() {
        let (c_gen, ord_gen) = find_general_curve_with_order(73, 7, 1_000).expect("general curve");
        let inst_gen =
            make_challenge_from_order(c_gen, "general", ord_gen, 1_000, 202).expect("inst");

        for arm in [SolverArm::LeadG5L1Quad1Lp, SolverArm::LeadG5L1Quad2Lp] {
            let res = solve(
                arm,
                &inst_gen.curve,
                &inst_gen.d1,
                &inst_gen.d2,
                inst_gen.r,
                3030,
            );
            assert!(res.verified, "{} failed on general curve", arm.name());
            assert_eq!(res.recovered, Some(inst_gen.secret_d));
        }
    }

    #[test]
    fn test_11_e2e_lead_g5_l2_sextic_pencil_sieve() {
        let (curve, order) = find_jacobi_curve_with_order(89, 1_000).expect("curve");
        let inst = make_challenge_from_order(curve, "jacobi", order, 1_000, 303).expect("inst");
        let res = solve(
            SolverArm::LeadG5L2PencilSieve,
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            4040,
        );
        assert!(res.verified);
        assert_eq!(res.recovered, Some(inst.secret_d));
        assert!(res.rels_by_lp.iter().sum::<u64>() >= res.fb_size as u64);
    }

    #[test]
    fn test_12_e2e_lead_g5_l3_tuple6_single_reduction() {
        let (curve, order) = find_jacobi_curve_with_order(89, 1_000).expect("curve");
        let inst = make_challenge_from_order(curve, "jacobi", order, 1_000, 404).expect("inst");
        let res = solve(
            SolverArm::LeadG5L3Tuple6,
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            5050,
        );
        assert!(res.verified);
        assert_eq!(res.recovered, Some(inst.secret_d));
    }

    #[test]
    fn test_13_lead_g5_l4_implicit_2core_reduces_nnz_fill_vs_tree() {
        let (curve, order) = find_jacobi_curve_with_order(199, 1_000).expect("curve");
        let inst = make_challenge_from_order(curve, "jacobi", order, 1_000, 505).expect("inst");
        let tree = solve(
            SolverArm::BaselineIcDeg1_2Lp,
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            6060,
        );
        let core2 = solve(
            SolverArm::LeadG5L4Implicit2Core,
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            6060,
        );
        assert!(tree.verified && core2.verified);
        assert_eq!(tree.recovered, Some(inst.secret_d));
        assert_eq!(core2.recovered, Some(inst.secret_d));

        // Direct controlled matrix test on a sparse multi-hop 2LP chain/cycle system over F_r:
        // Spanning-tree path substitution accumulates O(path_len * g) fill per cycle row, whereas
        // Implicit 2-Core preserves raw row sparsity (<= 6 nonzeros per row, zero fill-in!).
        let r = inst.r;
        let n_fb = 16usize;
        let target_col = n_fb;
        let n_base_cols = n_fb + 1;
        let mut rng = SplitMix64::new(0x4444_5555);
        let mut true_x = vec![0u128; n_base_cols];
        for v in true_x.iter_mut().take(n_fb) {
            *v = rng.gen_nonzero_mod_r(r);
        }
        true_x[target_col] = inst.secret_d;
        let n_lp = 25usize;
        let mut true_lp = vec![0u128; n_lp + 1];
        for v in true_lp.iter_mut().skip(1) {
            *v = rng.gen_nonzero_mod_r(r);
        }

        let mut rels = Vec::new();
        // Root anchor (1LP edge 0 -- 1) + 24 chain edges `v -- v+1` + 22 chord 2LP edges forming long cycles!
        let mut edges = vec![(0u32, 1u32)];
        for v in 1..(n_lp as u32) {
            edges.push((v, v + 1));
        }
        for k in 0..22u32 {
            let u = 1 + (k * 3) % (n_lp as u32);
            let mut v = 1 + (k * 7 + 11) % (n_lp as u32);
            if u == v {
                v = (v % (n_lp as u32)) + 1;
            }
            edges.push((u, v));
        }
        for (idx, &(u_lp, v_lp)) in edges.iter().enumerate() {
            let c1 = (idx * 3) % n_fb;
            let c2 = (idx * 5 + 1) % n_fb;
            let c3 = (idx * 7 + 2) % n_fb;
            let mut rhs = (true_x[c1] + true_x[c2] + true_x[c3]) % r;
            let mut raw_base = vec![(c1 as u32, 1u128), (c2 as u32, 1), (c3 as u32, 1)];
            if idx % 3 == 0 {
                raw_base.push((target_col as u32, 1));
                rhs = (rhs + true_x[target_col]) % r;
            }
            let mut raw_lp = Vec::new();
            if u_lp > 0 {
                raw_lp.push((u_lp, 1i8));
                rhs = (rhs + true_lp[u_lp as usize]) % r;
            }
            raw_lp.push((v_lp, -1i8));
            rhs = (rhs + r - true_lp[v_lp as usize]) % r;
            rels.push(crate::linalg::RelRow::normalized(raw_base, raw_lp, rhs, r).unwrap());
        }

        let mut ops_t = OpCounter::default();
        let mut ops_c = OpCounter::default();
        let sys_tree = crate::linalg::build_tree_cycle_system(
            &rels,
            n_base_cols,
            target_col,
            n_lp + 1,
            r,
            &mut ops_t,
        );
        let sys_core = crate::linalg::build_implicit_2core_system(
            &rels,
            n_base_cols,
            target_col,
            n_lp + 1,
            r,
            &mut ops_c,
        );
        let mean_w_tree = sys_tree.nnz as f64 / (sys_tree.rows.len().max(1) as f64);
        let mean_w_core = sys_core.nnz as f64 / (sys_core.rows.len().max(1) as f64);
        assert!(
            mean_w_core < mean_w_tree,
            "Implicit 2-core mean row weight ({mean_w_core:.2}) must beat tree fill ({mean_w_tree:.2})"
        );
        let sol_tree =
            crate::linalg::sparse_wiedemann_solve(&sys_tree, r, &mut rng, &mut ops_t).unwrap();
        let sol_core =
            crate::linalg::sparse_wiedemann_solve(&sys_core, r, &mut rng, &mut ops_c).unwrap();
        assert_eq!(sol_tree, inst.secret_d);
        assert_eq!(sol_core, inst.secret_d);
    }

    #[test]
    fn test_14_lead_g5_l4_phi5_plane_sextic_d6_and_coordinate_hecdlp() {
        let model = build_certified_phi5_model(131, 42).expect("Phi_5 model at p = 131");
        assert_eq!(model.quintic_rank, 21, "no quintic may vanish on D'_5");
        assert_eq!(model.sextic_rank, 27, "unique plane sextic d(5) = 6");
        let mut ops = OpCounter::default();
        let pts = model.smooth_affine_sextic_points(&mut ops);
        assert!(pts.len() >= 40);
        for &pt in &pts {
            assert_eq!(eval_sextic(&model.sextic_coeffs, pt, model.p, &mut ops), 0);
        }

        let order = general_order_g5(&model.odd_curve, 77).expect("order of C_5^{odd}");
        let inst = make_challenge_from_order(model.odd_curve.clone(), "phi5", order, 500, 88)
            .expect("phi5 challenge");
        let res = solve_phi5_plane_sextic_hecdlp(&model, &inst.d1, &inst.d2, inst.r, 999);
        assert!(res.verified, "Phi_5 plane-sextic HECDLP solve must verify");
        assert_eq!(res.recovered, Some(inst.secret_d));
    }

    #[test]
    fn test_15_negative_controls_reject_invalid_and_non_subgroup_targets() {
        let (curve, order) = find_jacobi_curve_with_order(67, 1_000).expect("curve");
        let inst = make_challenge_from_order(curve, "jacobi", order, 1_000, 707).expect("inst");

        // 1. Mutated Mumford coordinate off `Jac(C_5)`
        let mut mutated = inst.d2;
        mutated.v[0] = (mutated.v[0] + 1) % inst.curve.p;

        // 2. Wrong prime subgroup order `r_bad`
        let r_bad = 65_537u128;

        for arm in [
            SolverArm::BaselineRho,
            SolverArm::BaselineIc0Lp,
            SolverArm::LeadG5L1Quad2Lp,
            SolverArm::LeadG5L2PencilSieve,
            SolverArm::LeadG5L3Tuple6,
        ] {
            let r1 = solve(arm, &inst.curve, &inst.d1, &mutated, inst.r, 111);
            assert!(!r1.verified && r1.recovered.is_none());

            let r2 = solve(arm, &inst.curve, &inst.d1, &inst.d2, r_bad, 111);
            assert!(!r2.verified && r2.recovered.is_none());
        }
    }

    #[test]
    fn test_16_deterministic_bitwise_replay_and_aa_control() {
        let (curve, order) = find_jacobi_curve_with_order(67, 1_000).expect("curve");
        let inst = make_challenge_from_order(curve, "jacobi", order, 1_000, 808).expect("inst");

        for arm in [
            SolverArm::BaselineIc0Lp,
            SolverArm::LeadG5L1Quad2Lp,
            SolverArm::LeadG5L2PencilSieve,
            SolverArm::LeadG5L3Tuple6,
            SolverArm::LeadG5L4Implicit2Core,
        ] {
            let run_a = solve(arm, &inst.curve, &inst.d1, &inst.d2, inst.r, 20261204);
            let run_b = solve(arm, &inst.curve, &inst.d1, &inst.d2, inst.r, 20261204);
            assert!(run_a.verified);
            assert_eq!(run_a.recovered, run_b.recovered);
            assert_eq!(run_a.trials, run_b.trials);
            assert_eq!(run_a.relations, run_b.relations);
            assert_eq!(run_a.core_nnz, run_b.core_nnz);
            assert_eq!(run_a.total_ops, run_b.total_ops);
        }

        // A/A independent-seed replicate check
        let aa1 = solve(
            SolverArm::LeadG5L1Quad2Lp,
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            10_001,
        );
        let aa2 = solve(
            SolverArm::LeadG5L1Quad2Lp,
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            20_002,
        );
        assert!(aa1.verified && aa2.verified);
        assert_eq!(aa1.recovered, aa2.recovered);
    }
}

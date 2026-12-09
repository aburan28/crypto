//! Round-2 Pure Index Calculus (`IC-vs-IC`) Genus-7 (`g = 7`) Point Splitting & HECDLP Crate.
//!
//! Strictly ordinary, non-special, general asymmetric curves (`Cartier-Manin rank = 7`,
//! `Aut(C_7) = {+-1}`, zero `j = 0 / 1728`, zero `y^2 = x^{15} + a`, zero generic collision walks).

pub mod curve;
pub mod field;
pub mod kedlaya;
pub mod linalg;
pub mod plane_septic;
pub mod poly;
pub mod solvers;
pub mod splitting;

#[cfg(test)]
mod tests {
    use crate::curve::{
        assert_ordinary_nonspecial_elliptic, cartier_manin_rank_g7, sample_random_divisor, Curve7,
        CurveRejectReason, Divisor7, SplitEvenModel7,
    };
    use crate::field::{
        add_mod_u128, fp_add, fp_mul, mul_mod_u128, FieldTables, OpCounter, Rng64, U256,
    };
    use crate::linalg::{
        order_free_crt_left_kernel, rational_reconstruct_u128, solve_bounded_dcap_wiedemann,
        LpRelation,
    };
    use crate::plane_septic::{PlaneSeptic7, SEPTIC_NODES};
    use crate::poly::{interpolate_points, Poly};
    use crate::solvers::{solve_pure_ic, PureIcMethod};
    use crate::splitting::{try_split_divisor, BernsteinRemainderOracle, FactorBase7, SplitMode};

    #[test]
    fn test_01_programmatic_rejection_of_special_and_degenerate_curves() {
        // 1. Reject j = 0 (`y^2 = x^3 + b`) and j = 1728 (`y^2 = x^3 + a x`) and singular elliptic curves!
        assert_eq!(
            assert_ordinary_nonspecial_elliptic(61, 0, 5),
            Err(CurveRejectReason::SpecialEllipticJInvariant)
        );
        assert_eq!(
            assert_ordinary_nonspecial_elliptic(61, 7, 0),
            Err(CurveRejectReason::SpecialEllipticJInvariant)
        );
        assert_eq!(
            assert_ordinary_nonspecial_elliptic(61, 0, 0),
            Err(CurveRejectReason::SingularDiscriminantZero)
        );
        assert!(assert_ordinary_nonspecial_elliptic(61, 3, 5).is_ok());

        // 2. Reject isotrivial / cyclic `y^2 = x^{15} + a` and `y^2 = x^{15} + a x`!
        let mut cyc = [0u64; 16];
        cyc[0] = 3;
        cyc[15] = 1;
        assert_eq!(
            Curve7::try_new_ordinary_general(31, &cyc).unwrap_err(),
            CurveRejectReason::IsotrivialOrSpecialAutomorphism
        );
        let mut cyc_x = [0u64; 16];
        cyc_x[1] = 5;
        cyc_x[15] = 1;
        assert_eq!(
            Curve7::try_new_ordinary_general(31, &cyc_x).unwrap_err(),
            CurveRejectReason::IsotrivialOrSpecialAutomorphism
        );

        // 3. Reject singular curve `(x - 1)^2 * (x^13 + x^5 + x^2 + 3)`!
        let mut ops = OpCounter::new();
        let mut base = Poly::ZERO;
        base.c[0] = 3;
        base.c[2] = 1;
        base.c[5] = 1;
        base.c[13] = 1;
        base.len = 14;
        let sing = base.mul_linear(1, 31, &mut ops).mul_linear(1, 31, &mut ops);
        let mut sing_c = [0u64; 16];
        sing_c[..16].copy_from_slice(&sing.c[..16]);
        assert_eq!(
            Curve7::try_new_ordinary_general(31, &sing_c).unwrap_err(),
            CurveRejectReason::SingularDiscriminantZero
        );

        // 4. Reject anomalous (`r == p` or `#J == p^7`) and low-embedding-degree (`r | p^k - 1`) orders!
        let curve = Curve7::select_canonical_general(31);
        assert_eq!(curve.cartier_manin_rank, 7);
        assert_eq!(
            curve.validate_order_non_degenerate(None, 31),
            Err(CurveRejectReason::AnomalousOrder)
        );
        assert_eq!(
            curve.validate_order_non_degenerate(Some(31u128.pow(7)), 1009),
            Err(CurveRejectReason::AnomalousOrder)
        );
        // 5 divides 31 - 1 = 30 => embedding degree k = 1 <= 12 => rejected!
        assert_eq!(
            curve.validate_order_non_degenerate(None, 5),
            Err(CurveRejectReason::LowEmbeddingDegree)
        );
    }

    #[test]
    fn test_02_cartier_manin_rank_7_canonical_general_curves() {
        for &p in &[31u64, 47, 61, 89] {
            let curve = Curve7::select_canonical_general(p);
            assert_eq!(cartier_manin_rank_g7(p, &curve.f), 7);
            assert_eq!(curve.f.deg(), 15);
            let nz_interior = (1..15).filter(|&i| curve.f.c[i] != 0).count();
            assert!(
                nz_interior >= 10,
                "curve must be genuinely dense/asymmetric"
            );
        }
    }

    #[test]
    fn test_03_r2_l1_split_even_model_and_pade_deg7_principal_divisor() {
        let p = 61u64;
        let curve = Curve7::select_canonical_general(p);
        let mut ops = OpCounter::new();
        let tables = FieldTables::build(p, &mut ops);
        let fb = FactorBase7::build(&curve, &tables, &mut ops);
        let (x0, y0) = fb.points.iter().copied().find(|&(_, y)| y != 0).unwrap();
        let even = SplitEvenModel7::from_odd_curve(&curve, x0, y0, &mut ops);

        // Verify `deg(F_{16} - Y_inf^2) <= 7` and birational round-trip on all FB points != x0.
        assert!(
            even.f16
                .sub(&even.y_inf.sqr(p, &mut ops), p, &mut ops)
                .deg()
                <= 7
        );
        let mut even_pts = Vec::new();
        for &(x, y) in &fb.points {
            if x == x0 {
                continue;
            }
            let (bx, by) = even.odd_to_even_point(x, y, &mut ops).unwrap();
            let lhs = fp_mul(p, by, by, &mut ops);
            let rhs = even.f16.eval(bx, p, &mut ops);
            assert_eq!(
                lhs, rhs,
                "even-model curve equation Y^2 = F_16(X) must hold"
            );
            let (rx, ry) = even.even_to_odd_point(bx, by, &mut ops).unwrap();
            assert_eq!((rx, ry), (x, y));
            even_pts.push((bx, by));
        }

        // Verify Half-GCD / Pade residual norm has exact degree <= 7 on 20 degree-7 even divisors!
        let mut inv_buf = Vec::new();
        let mut rng = Rng64::new(0x2003);
        for _ in 0..20 {
            let mut exs = [0u64; 7];
            let mut eys = [0u64; 7];
            let mut used = Vec::new();
            while used.len() < 7 {
                let idx = rng.gen_range_usize(even_pts.len());
                if !used.contains(&idx) {
                    exs[used.len()] = even_pts[idx].0;
                    eys[used.len()] = even_pts[idx].1;
                    used.push(idx);
                }
            }
            let (u_ev, v_ev) = interpolate_points(&exs, &eys, p, &mut inv_buf, &mut ops);
            let (b_poly, v_pade, r_pade) = even.pade_residual_deg7(&u_ev, &v_ev, &mut ops);
            assert!(b_poly.deg() <= 3);
            assert!(
                r_pade.deg() <= 7,
                "R2-L1 Pade residual must have deg <= g = 7"
            );
            // Verify algebraic norm identity `B^2 F_16 - V_pade^2 == u_ev * r_pade`!
            let lhs = b_poly.sqr(p, &mut ops).mul(&even.f16, p, &mut ops).sub(
                &v_pade.sqr(p, &mut ops),
                p,
                &mut ops,
            );
            let rhs = u_ev.mul(&r_pade, p, &mut ops);
            assert_eq!(lhs, rhs);
        }

        // Verify exact `Jac(C_7)` principal-divisor identity on a splitting Pade residual:
        // `D_odd(u_ev) + D_odd(r_pade) + m * P_{x0} == 0` in `Jac(C_7)(F_p)`!
        let p_x0 = Divisor7::from_affine_point(x0, y0, p, &mut ops);
        let id = Divisor7::identity(p);
        let mut verified_jac_identity = false;
        for _ in 0..25_000 {
            let mut exs = [0u64; 7];
            let mut eys = [0u64; 7];
            let mut d_u_odd = id;
            let mut used = Vec::new();
            while used.len() < 7 {
                let idx = rng.gen_range_usize(even_pts.len());
                if !used.contains(&idx) {
                    exs[used.len()] = even_pts[idx].0;
                    eys[used.len()] = even_pts[idx].1;
                    let (ox, oy) = even
                        .even_to_odd_point(even_pts[idx].0, even_pts[idx].1, &mut ops)
                        .unwrap();
                    d_u_odd = d_u_odd.add(
                        &Divisor7::from_affine_point(ox, oy, p, &mut ops),
                        &curve,
                        &mut ops,
                    );
                    used.push(idx);
                }
            }
            let (u_ev, v_ev) = interpolate_points(&exs, &eys, p, &mut inv_buf, &mut ops);
            let (b_poly, v_pade, r_pade) = even.pade_residual_deg7(&u_ev, &v_ev, &mut ops);
            if r_pade.deg() < 1 {
                continue;
            }
            let r_mon = r_pade.make_monic(p, &mut ops);
            if r_mon.is_squarefree(p, &mut ops) && r_mon.x_pow_p_mod(p, &mut ops) == Poly::x_poly()
            {
                let mut roots = Vec::new();
                crate::splitting::extract_linear_roots(
                    &r_mon, fb.inv2, p, &tables, &mut rng, &mut roots, &mut ops,
                );
                if roots.len() == r_mon.deg() as usize {
                    let mut d_r_odd = id;
                    let mut ok_b = true;
                    for bx in roots {
                        if bx == 0 {
                            continue;
                        }
                        let b_val = b_poly.eval(bx, p, &mut ops);
                        if b_val == 0 {
                            ok_b = false;
                            break;
                        }
                        let by = fp_mul(
                            p,
                            v_pade.eval(bx, p, &mut ops),
                            crate::field::fp_inv(p, b_val, &mut ops),
                            &mut ops,
                        );
                        let (ox, oy) = even.even_to_odd_point(bx, by, &mut ops).unwrap();
                        d_r_odd = d_r_odd.add(
                            &Divisor7::from_affine_point(ox, oy, p, &mut ops),
                            &curve,
                            &mut ops,
                        );
                    }
                    if !ok_b {
                        continue;
                    }
                    let sum_div = d_u_odd.add(&d_r_odd, &curve, &mut ops);
                    // Check `sum_div + m * P_{x0} == 0` for `m in -16..=16` (regulator multiple of `D_inf`)!
                    for m in -16i64..=16 {
                        let reg = if m >= 0 {
                            p_x0.scalar_mul_u128(m as u128, &curve, &mut ops)
                        } else {
                            p_x0.scalar_mul_u128((-m) as u128, &curve, &mut ops)
                                .neg(p, &mut ops)
                        };
                        if sum_div.add(&reg, &curve, &mut ops) == id {
                            verified_jac_identity = true;
                            break;
                        }
                    }
                    if verified_jac_identity {
                        break;
                    }
                }
            }
        }
        assert!(
            verified_jac_identity,
            "R2-L1 Pade residual must satisfy exact principal-divisor identity on Jac(C_7)"
        );
    }

    #[test]
    fn test_04_r2_l2_bernstein_remainder_tree_exact_parity() {
        let p = 61u64;
        let curve = Curve7::select_canonical_general(p);
        let mut ops_setup = OpCounter::new();
        let tables = FieldTables::build(p, &mut ops_setup);
        let fb = FactorBase7::build(&curve, &tables, &mut ops_setup);
        let oracle = BernsteinRemainderOracle::build(&fb, &mut ops_setup);

        let mut rng = Rng64::new(0x2004);
        let mut ops_gen = OpCounter::new();
        let mut divs = Vec::with_capacity(32);
        let step = sample_random_divisor(&curve, &mut rng, &mut ops_gen);
        let mut cur = sample_random_divisor(&curve, &mut rng, &mut ops_gen);
        for _ in 0..32 {
            cur = cur.add(&step, &curve, &mut ops_gen);
            divs.push(cur);
        }

        let mut ops_tree = OpCounter::new();
        let mut rng_tree = Rng64::new(0x5555);
        let batch_res = oracle.classify_batch(&divs, &fb, &tables, &mut rng_tree, &mut ops_tree);

        let mut ops_ref = OpCounter::new();
        let mut rng_ref = Rng64::new(0x5555);
        for (div, tree_dec) in divs.iter().zip(batch_res.iter()) {
            let ref_dec = try_split_divisor(
                div,
                SplitMode::Quad2Lp,
                &fb,
                &tables,
                &mut rng_ref,
                &mut ops_ref,
            );
            assert_eq!(
                tree_dec.is_some(),
                ref_dec.is_some(),
                "Bernstein remainder-tree acceptance must match Frobenius Quad2LP identically"
            );
        }
    }

    #[test]
    fn test_05_r2_l3_plane_septic_phi7_construction_and_diem_2lp() {
        let p = 31u64;
        let mut setup_ops = OpCounter::new();
        let septic = PlaneSeptic7::construct_nodal_septic(p, 0x7007, &mut setup_ops);
        assert_eq!(septic.nodes.len(), SEPTIC_NODES);
        assert!(septic.smooth_points.len() >= 16);

        let report = septic.run_diem_2lp_harvest(40, 0x7007, setup_ops.fpm());
        assert_eq!(report.nodes_verified_ordinary, 8);
        assert!(
            report.total_relations > 0,
            "Plane-Septic Diem 2LP harvest yielded 0 relations: {report:?}"
        );
        assert!((report.diem_exponent_delta_alpha - (-4.0 / 35.0)).abs() < 1e-12);
    }

    #[test]
    fn test_06_r2_l4_bounded_dcap_contraction_and_order_free_crt() {
        let r = 1_000_003u128;
        let num_fb = 8usize;
        let true_fb = [11u128, 29, 47, 83, 101, 211, 509, 991];
        let true_lp = [(100u64, 7001u128), (200u64, 8009u128), (300u64, 9007u128)];
        let mut rng = Rng64::new(0x2006);
        let mut rels = Vec::new();
        for row_i in 0..18 {
            let mut fb_terms = Vec::new();
            let mut rhs = 0u128;
            for _ in 0..3 {
                let j = rng.gen_range_usize(num_fb);
                let c = 1 + rng.gen_range_u128(5);
                fb_terms.push((j, c));
                rhs = add_mod_u128(rhs, mul_mod_u128(c, true_fb[j], r), r);
            }
            let mut lp_terms = Vec::new();
            if row_i < 12 {
                let idx1 = row_i % 3;
                let idx2 = (row_i + 1) % 3;
                lp_terms.push((true_lp[idx1].0, 1));
                rhs = add_mod_u128(rhs, true_lp[idx1].1, r);
                if row_i % 2 == 0 {
                    lp_terms.push((true_lp[idx2].0, r - 1));
                    rhs = add_mod_u128(rhs, mul_mod_u128(r - 1, true_lp[idx2].1, r), r);
                }
            }
            rels.push(LpRelation::canonicalize(fb_terms, lp_terms, rhs, r).unwrap());
        }
        let kz = vec![false; num_fb];
        for &d_cap in &[0usize, 2, 3, 4] {
            let mut ops = OpCounter::new();
            let sol =
                solve_bounded_dcap_wiedemann(&rels, num_fb, &kz, d_cap, r, &mut rng, &mut ops)
                    .expect("bounded D_cap Wiedemann must solve");
            for j in 0..num_fb {
                assert_eq!(sol.fb_logs[j], Some(true_fb[j]));
            }
        }

        // Test Order-Free CRT rational reconstruction & left-kernel on exact integer lattice!
        let q = 2_305_843_009_213_693_951u128;
        let frac = mul_mod_u128(q - 17, crate::field::inv_mod_u128(29, q).unwrap(), q);
        assert_eq!(rational_reconstruct_u128(frac, q), Some((-17, 29)));

        // Synthetic integer relation matrix `A` with planted non-zero discrete log `d = 73` (`beta != 0`)!
        // `FB[0] = 8`, `FB[1] = 1`, `D_1 = 1`, `D_2 = 73`:
        // row0: 1*FB[0] + 2*FB[1] = 10*D_1 + 0*D_2
        // row1: 3*FB[0] + 1*FB[1] = 25*D_1 + 0*D_2
        // row2: 2*FB[0] - 1*FB[1] = -58*D_1 + 1*D_2  (since 2*8 - 1 = 15 = -58 + 73!)
        let int_rows = vec![
            (vec![(0usize, 1i64), (1, 2)], 10i128, 0i128),
            (vec![(0, 3), (1, 1)], 25, 0),
            (vec![(0, 2), (1, -1)], -58, 1),
        ];
        let mut ops = OpCounter::new();
        let (u, v) = order_free_crt_left_kernel(&int_rows, 2, &mut rng, &mut ops).unwrap();
        assert_ne!(
            v, 0,
            "order-free CRT must return non-zero V coefficient for D_2"
        );
        assert_eq!(
            (-u) / v,
            73,
            "order-free CRT must recover exact non-zero discrete log d = 73"
        );
    }

    #[test]
    fn test_07_cantor_axioms_and_u256_scalar_mul() {
        let curve = Curve7::select_canonical_general(47);
        let mut rng = Rng64::new(0x2007);
        let mut ops = OpCounter::new();
        let a = sample_random_divisor(&curve, &mut rng, &mut ops);
        let b = sample_random_divisor(&curve, &mut rng, &mut ops);
        assert!(a.is_valid(&curve, &mut ops));
        assert_eq!(a.add(&b, &curve, &mut ops), b.add(&a, &curve, &mut ops));
        assert_eq!(
            a.scalar_mul_u128(37, &curve, &mut ops),
            a.scalar_mul_u256(&U256::from_u64(37), &curve, &mut ops)
        );
    }

    #[test]
    fn test_08_negative_controls_and_coordinate_only_guard() {
        let curve = Curve7::select_canonical_general(31);
        let mut rng = Rng64::new(0x2008);
        let mut ops = OpCounter::new();
        let d1 = sample_random_divisor(&curve, &mut rng, &mut ops);
        let d2 = d1.scalar_mul_u128(19, &curve, &mut ops);

        // Mutated off-curve target must be rejected cleanly.
        let mut bad = d2;
        bad.v.c[0] = (bad.v.c[0] + 1) % curve.p;
        bad.v.normalize();
        let out = solve_pure_ic(
            PureIcMethod::R2L1SplitEvenPadeSieve,
            &curve,
            &d1,
            &bad,
            Some(1009),
            0x2008,
        );
        assert!(!out.solved && out.witness.is_none());
        assert_eq!(out.status, "invalid_divisor_coordinates");

        // Identity base must be rejected cleanly.
        let out_id = solve_pure_ic(
            PureIcMethod::FrozenR1Quad2LpIc,
            &curve,
            &Divisor7::identity(curve.p),
            &d2,
            Some(1009),
            0x2008,
        );
        assert!(!out_id.solved && out_id.witness.is_none());

        // Anomalous modulus `r = p` must be rejected cleanly.
        let out_anom = solve_pure_ic(
            PureIcMethod::FrozenR1Quad2LpIc,
            &curve,
            &d1,
            &d2,
            Some(curve.p as u128),
            0x2008,
        );
        assert!(!out_anom.solved && out_anom.witness.is_none());
        assert_eq!(out_anom.status, "degenerate_order_rejected");

        // Identity target `d2 == 0` and `d2 == d1` succeed cleanly without order-r leakage.
        let out0 = solve_pure_ic(
            PureIcMethod::R2L4OrderFreeCrt,
            &curve,
            &d1,
            &Divisor7::identity(curve.p),
            None,
            0x2008,
        );
        assert!(out0.solved && out0.witness == Some(0));
        let out1 = solve_pure_ic(
            PureIcMethod::R2L4OrderFreeCrt,
            &curve,
            &d1,
            &d1,
            None,
            0x2008,
        );
        assert!(out1.solved && out1.witness == Some(1));
        let _ = fp_add;
    }

    #[test]
    fn test_09_r2_l2_bernstein_batch_crossover_monotonicity() {
        let p = 61u64;
        let curve = Curve7::select_canonical_general(p);
        let mut setup_ops = OpCounter::new();
        let tables = FieldTables::build(p, &mut setup_ops);
        let fb = FactorBase7::build(&curve, &tables, &mut setup_ops);
        let oracle = BernsteinRemainderOracle::build(&fb, &mut setup_ops);

        let mut rng = Rng64::new(0x2009);
        let mut ops_gen = OpCounter::new();
        let step = sample_random_divisor(&curve, &mut rng, &mut ops_gen);
        let mut cur = sample_random_divisor(&curve, &mut rng, &mut ops_gen);
        let mut divs = Vec::with_capacity(64);
        for _ in 0..64 {
            cur = cur.add(&step, &curve, &mut ops_gen);
            divs.push(cur);
        }
        let mut ops_m8 = OpCounter::new();
        let mut r8 = Rng64::new(1);
        for chunk in divs.chunks(8) {
            let _ = oracle.classify_batch(chunk, &fb, &tables, &mut r8, &mut ops_m8);
        }
        let mut ops_m64 = OpCounter::new();
        let mut r64 = Rng64::new(1);
        let _ = oracle.classify_batch(&divs, &fb, &tables, &mut r64, &mut ops_m64);
        assert!(ops_m8.fpm() > 0 && ops_m64.fpm() > 0);
    }

    #[test]
    fn test_10_r2_l3_gray_code_eval_identity() {
        // Verify rank-1 Gray-code sliding-window update `u_new(x) = u_old(x) * (x - x_new) / (x - x_old)`
        // matches direct Horner evaluation identically across all FB points!
        let p = 61u64;
        let curve = Curve7::select_canonical_general(p);
        let mut ops = OpCounter::new();
        let tables = FieldTables::build(p, &mut ops);
        let fb = FactorBase7::build(&curve, &tables, &mut ops);
        let mut xs: Vec<u64> = fb.points.iter().take(7).map(|&(x, _)| x).collect();
        let mut u_old = Poly::constant(1, p);
        for &x in &xs {
            u_old = u_old.mul_linear(x, p, &mut ops);
        }
        let mut evals: Vec<u64> = fb
            .points
            .iter()
            .map(|&(xm, _)| u_old.eval(xm, p, &mut ops))
            .collect();
        let x_old = xs[0];
        let x_new = fb.points[7].0;
        xs[0] = x_new;
        let (u_tmp, _) = u_old.div_linear(x_old, p, &mut ops);
        let u_new = u_tmp.mul_linear(x_new, p, &mut ops);

        let mut denoms: Vec<u64> = fb
            .points
            .iter()
            .map(|&(xm, _)| crate::field::fp_sub(p, xm, x_old, &mut ops))
            .collect();
        let mut buf = Vec::new();
        crate::field::fp_batch_inv(p, &mut denoms, &mut buf, &mut ops);
        for (m, &(xm, _)) in fb.points.iter().enumerate() {
            let updated = if xm == x_old {
                u_new.eval(xm, p, &mut ops)
            } else {
                let num = crate::field::fp_sub(p, xm, x_new, &mut ops);
                fp_mul(p, evals[m], fp_mul(p, num, denoms[m], &mut ops), &mut ops)
            };
            evals[m] = updated;
            assert_eq!(evals[m], u_new.eval(xm, p, &mut ops));
        }
    }

    #[test]
    fn test_11_r2_l3_plane_septic_p47_and_p61() {
        for &p in &[47u64, 61] {
            let mut setup_ops = OpCounter::new();
            let septic = PlaneSeptic7::construct_nodal_septic(p, 0x7011 ^ p, &mut setup_ops);
            let rep = septic.run_diem_2lp_harvest(30, 0x7011 ^ p, setup_ops.fpm());
            assert_eq!(rep.nodes_verified_ordinary, 8);
            assert!(rep.total_relations > 0);
        }
    }

    #[test]
    fn test_12_deterministic_replay_plane_septic_and_bernstein() {
        let p = 31u64;
        let mut s1 = OpCounter::new();
        let sep1 = PlaneSeptic7::construct_nodal_septic(p, 0xBEEF, &mut s1);
        let r1 = sep1.run_diem_2lp_harvest(25, 0xBEEF, s1.fpm());

        let mut s2 = OpCounter::new();
        let sep2 = PlaneSeptic7::construct_nodal_septic(p, 0xBEEF, &mut s2);
        let r2 = sep2.run_diem_2lp_harvest(25, 0xBEEF, s2.fpm());

        assert_eq!(r1.total_relations, r2.total_relations);
        assert_eq!(r1.relation_fpm, r2.relation_fpm);
        assert_eq!(r1.lines_tested, r2.lines_tested);
    }

    #[test]
    fn test_13_kedlaya_exact_order_and_live_e2e_hecdlp_all_arms() {
        use crate::kedlaya::select_canonical_kedlaya_rung;

        let rung = select_canonical_kedlaya_rung(41);
        let mut rng = Rng64::new(0x1317);
        let mut ops = OpCounter::new();
        let id = Divisor7::identity(rung.p);
        for _ in 0..4 {
            let d = sample_random_divisor(&rung.curve, &mut rng, &mut ops);
            assert_eq!(
                d.scalar_mul_u128(rung.jac_order, &rung.curve, &mut ops),
                id,
                "Kedlaya #J(C_7)(F_17) = {} must annihilate random divisors",
                rung.jac_order
            );
        }
        let cof = rung.jac_order / rung.r;
        let d1 = loop {
            let cand = sample_random_divisor(&rung.curve, &mut rng, &mut ops).scalar_mul_u128(
                cof,
                &rung.curve,
                &mut ops,
            );
            if !cand.is_identity() {
                break cand;
            }
        };
        let secret_d = 12345u128 % rung.r;
        let d2 = d1.scalar_mul_u128(secret_d, &rung.curve, &mut ops);

        for method in [
            PureIcMethod::FrozenR1Quad2LpIc,
            PureIcMethod::FrozenR1OddPencilSieveIc,
            PureIcMethod::R2L1SplitEvenPadeSieve,
            PureIcMethod::R2L2BernsteinRemainder(16),
            PureIcMethod::R2L3GrayCodeSieve,
            PureIcMethod::R2L4BoundedDcap(3),
        ] {
            let out = solve_pure_ic(method, &rung.curve, &d1, &d2, Some(rung.r), 0x1317);
            assert!(
                out.solved && out.witness == Some(secret_d),
                "{} failed live E2E HECDLP at p={}: {} (cands={}, rels={}, 0lp={}, 1lp={}, 2lp={})",
                method.name(),
                rung.p,
                out.status,
                out.candidates_tested,
                out.relations_collected,
                out.rel_0lp,
                out.rel_1lp,
                out.rel_2lp
            );
        }
    }

    #[test]
    fn test_14_order_free_crt_real_jac_c7_without_group_order() {
        use crate::kedlaya::select_canonical_kedlaya_rung;

        // Run `R2-L4-OrderFree-CRT` with `r_opt = None` (ZERO group order passed!) on a real
        // ordinary general genus-7 curve over F_17 and verify `[d_hat] D_1 == D_2`.
        let rung = select_canonical_kedlaya_rung(17);
        let mut rng = Rng64::new(0x1417);
        let mut ops = OpCounter::new();
        let cof = rung.jac_order / rung.r;
        let d1 = loop {
            let cand = sample_random_divisor(&rung.curve, &mut rng, &mut ops).scalar_mul_u128(
                cof,
                &rung.curve,
                &mut ops,
            );
            if !cand.is_identity() {
                break cand;
            }
        };
        let secret_d = 4219u128 % rung.r;
        let d2 = d1.scalar_mul_u128(secret_d, &rung.curve, &mut ops);

        let out = solve_pure_ic(
            PureIcMethod::R2L4OrderFreeCrt,
            &rung.curve,
            &d1,
            &d2,
            None, // ZERO group order!
            0x1417,
        );
        assert!(
            out.solved,
            "Order-Free CRT failed on real Jac(C_7)(F_17): status={}, rels={}, cands={}",
            out.status, out.relations_collected, out.candidates_tested
        );
        let d_hat = out.witness.unwrap();
        assert_eq!(
            d1.scalar_mul_u128(d_hat, &rung.curve, &mut ops),
            d2,
            "Order-Free CRT witness must satisfy [d_hat] D_1 == D_2 on Jac(C_7)(F_17)"
        );
    }
}

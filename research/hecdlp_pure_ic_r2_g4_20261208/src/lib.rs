//! Round-2 Pure Index Calculus Genus-4 (`g = 4`) Point-Splitting & HECDLP Research Crate
//! (`research/hecdlp_pure_ic_r2_g4_20261208/`).
//!
//! Strictly general, asymmetric, non-isotrivial, ordinary (`det(M_p) != 0`), non-special Genus-4
//! hyperelliptic curves `C_4 : y^2 = f_9(x)` over `F_p` (`Aut(C_4) = {+-1}`), enforcing
//! `j != 0, 1728` on all cubic/elliptic covers and 100% Pure Index Calculus throughout.

pub mod curve;
pub mod field;
pub mod gray_sieve;
pub mod linalg;
pub mod order;
pub mod pade_even;
pub mod phi4_quintic;
pub mod poly;
pub mod rem_tree;
pub mod solvers;

#[cfg(test)]
mod tests {
    use crate::curve::{
        validate_nonspecial_depressed_cubic, validate_subgroup_order_nonspecial, Curve4,
        CurveAdmissionError, Div4,
    };
    use crate::field::{BigUint, FieldTables, Fp, OpCounter, Rng64};
    use crate::linalg::auxiliary_crt_primes_30bit;
    use crate::order::{
        exact_jacobian_order_newton_girard_small_p, exact_jacobian_order_pure_ic,
        prime_factors_u128, select_general_ordinary_rung,
    };
    use crate::pade_even::SplitEvenModel;
    use crate::phi4_quintic::{
        build_certified_phi4_quintic_model, solve_r2_l3b_phi4_quintic_diem_ic, QUARTIC_MONOMIALS,
        QUINTIC_MONOMIALS,
    };
    use crate::poly::{
        split_ferrari_and_quad1lp, split_ferrari_zero_cz, split_r1_pellet_cz, Poly, SplitOutcome,
    };
    use crate::rem_tree::sweep_rem_tree_crossover;
    use crate::solvers::{profile_d_cap_sweep_on_real_matrix, solve_pure_ic, PureIcSolverArm};

    #[test]
    fn test_01_programmatic_special_curve_and_j_invariant_rejection() {
        let p = 83u64;
        // 1. Depressed cubic j = 0 (a = 0), j = 1728 (b = 0), and singular 4a^3 + 27b^2 == 0:
        assert_eq!(
            validate_nonspecial_depressed_cubic(p, 0, 7),
            Err(CurveAdmissionError::SpecialCubicJInvariant0)
        );
        assert_eq!(
            validate_nonspecial_depressed_cubic(p, 5, 0),
            Err(CurveAdmissionError::SpecialCubicJInvariant1728)
        );
        // Find a singular depressed cubic 4*a^3 + 27*b^2 == 0 mod 83:
        // Take t = 2: a = -3*t^2 = -12 = 71, b = 2*t^3 = 16 => 4*(-12)^3 + 27*(16)^2 = -6912 + 6912 = 0!
        assert_eq!(
            validate_nonspecial_depressed_cubic(p, 71, 16),
            Err(CurveAdmissionError::SingularDepressedCubic)
        );
        let j_ok = validate_nonspecial_depressed_cubic(p, 3, 5).expect("valid non-special cubic");
        assert_ne!(j_ok, 0);
        assert_ne!(j_ok, 1728 % p);

        // 2. Isotrivial y^2 = x^9 + a, semi-isotrivial y^2 = x^9 + a x + b, shifted isotrivial, odd-only:
        assert!(matches!(
            Curve4::new_general_ordinary(p, &[7, 0, 0, 0, 0, 0, 0, 0, 0, 1]),
            Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(_))
        ));
        assert!(matches!(
            Curve4::new_general_ordinary(p, &[7, 5, 0, 0, 0, 0, 0, 0, 0, 1]),
            Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(_))
        ));
        // Shifted isotrivial (x + 2)^9 + 3(x + 2) + 5:
        let fp = Fp::new(p);
        let mut ops = OpCounter::default();
        let base_iso = Poly::from_slice(&[5, 3, 0, 0, 0, 0, 0, 0, 0, 1]);
        let shifted = base_iso.compose(&Poly::from_slice(&[2, 1]), &fp, &mut ops);
        let mut sh_c = [0u64; 10];
        sh_c.copy_from_slice(&shifted.c[..10]);
        assert!(matches!(
            Curve4::new_general_ordinary(p, &sh_c),
            Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(_))
        ));
        // Odd-only x -> -x symmetric nonic (c0=c2=c4=c6=c8=0):
        assert!(matches!(
            Curve4::new_general_ordinary(p, &[0, 3, 0, 5, 0, 7, 0, 11, 0, 1]),
            Err(CurveAdmissionError::IsotrivialOrSpecialSymmetry(_))
        ));
        // Singular nonic with double root at x = 0 (c0 = c1 = 0):
        assert_eq!(
            Curve4::new_general_ordinary(p, &[0, 0, 3, 5, 7, 11, 13, 17, 19, 1]).unwrap_err(),
            CurveAdmissionError::SingularNonSquarefree
        );

        // 3. Anomalous and low-embedding-degree subgroup rejection:
        assert_eq!(
            validate_subgroup_order_nonspecial(p, (p as u128).pow(4), 1009),
            Err(CurveAdmissionError::AnomalousOrder)
        );
        assert_eq!(
            validate_subgroup_order_nonspecial(p, 5_000_000, p as u128),
            Err(CurveAdmissionError::AnomalousOrder)
        );
        // Prime r = 41 divides 83 - 1 = 82 => embedding degree k = 1!
        assert_eq!(
            validate_subgroup_order_nonspecial(p, 4_100_000, 41),
            Err(CurveAdmissionError::LowEmbeddingDegree(1))
        );
    }

    #[test]
    fn test_02_cantor_group_law_and_w32_batched_lanes_parity() {
        let rung = select_general_ordinary_rung(53, 0x1002, 200_000);
        let curve = &rung.curve;
        let mut ops = OpCounter::default();
        let tables = FieldTables::build(53, &mut ops);
        let mut rng = Rng64::new(0xABCD_EF01);

        let a = curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
        let b = curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
        let c = curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
        let lhs = curve.add(&curve.add(&a, &b, &mut ops), &c, &mut ops);
        let rhs = curve.add(&a, &curve.add(&b, &c, &mut ops), &mut ops);
        assert_eq!(lhs, rhs);
        assert_eq!(
            curve.scalar_mul(&a, 12_345, &mut ops),
            curve.scalar_mul_rtl(&a, 12_345, &mut ops)
        );

        // W = 32 batched addition parity across 8 rounds (256 additions):
        let mut lanes: Vec<Div4> = (0..32)
            .map(|_| curve.random_divisor(&tables.sqrt, &mut rng, &mut ops))
            .collect();
        let steps: Vec<Div4> = (0..32)
            .map(|_| curve.random_divisor(&tables.sqrt, &mut rng, &mut ops))
            .collect();
        let mut out_batch = vec![Div4::IDENTITY; 32];
        for _ in 0..8 {
            curve.add_batch_lanes(&lanes, &steps, &mut out_batch, &mut ops);
            for i in 0..32 {
                let seq = curve.add(&lanes[i], &steps[i], &mut ops);
                assert_eq!(out_batch[i], seq);
            }
            lanes.copy_from_slice(&out_batch);
        }
    }

    #[test]
    fn test_03_ferrari_zero_cz_and_quad1lp_oracle_across_mod3_classes() {
        for p in [53u64, 61u64] {
            let mut ops = OpCounter::default();
            let tables = FieldTables::build(p, &mut ops);
            let fp = &tables.fp;
            let mut rng = Rng64::new(0x3333_4444 ^ p);
            let mut cz_rng = Rng64::new(0x7777_8888 ^ p);

            let mut split_hits = 0usize;
            let mut quad1lp_hits = 0usize;
            for _ in 0..500 {
                let u = Poly::from_slice(&[
                    rng.gen_range_u64(p),
                    rng.gen_range_u64(p),
                    rng.gen_range_u64(p),
                    rng.gen_range_u64(p),
                    1,
                ]);
                let v = Poly::from_slice(&[
                    rng.gen_range_u64(p),
                    rng.gen_range_u64(p),
                    rng.gen_range_u64(p),
                    rng.gen_range_u64(p),
                ]);
                let r1 = split_r1_pellet_cz(&tables, &u, &mut cz_rng, &mut ops);
                let fer = split_ferrari_zero_cz(&tables, &u, &mut ops);
                match (&r1, &fer) {
                    (SplitOutcome::LinearRoots(a), SplitOutcome::LinearRoots(b)) => {
                        // Compare on squarefree quartics:
                        if a.windows(2).all(|w| w[0] != w[1]) {
                            assert_eq!(a, b);
                            split_hits += 1;
                        }
                    }
                    (SplitOutcome::Rejected { .. }, SplitOutcome::Rejected { .. }) => {}
                    _ => {}
                }

                if let SplitOutcome::Quad1Lp {
                    linear_roots,
                    quad_u,
                    quad_v_can,
                    quad_sign,
                } = split_ferrari_and_quad1lp(&tables, &u, &v, &mut ops)
                {
                    quad1lp_hits += 1;
                    let l0 = Poly::x_minus(linear_roots[0], fp, &mut ops);
                    let l1 = Poly::x_minus(linear_roots[1], fp, &mut ops);
                    let q = Poly::from_slice(&[quad_u[0], quad_u[1], 1]);
                    assert_eq!(l0.mul(&l1, fp, &mut ops).mul(&q, fp, &mut ops), u);

                    // Negating v flips quad_sign while preserving canonical quad_v_can!
                    let neg_v = v.neg(fp, &mut ops);
                    if let SplitOutcome::Quad1Lp {
                        quad_v_can: qv2,
                        quad_sign: qs2,
                        ..
                    } = split_ferrari_and_quad1lp(&tables, &u, &neg_v, &mut ops)
                    {
                        assert_eq!(quad_v_can, qv2);
                        assert_eq!(quad_sign, -qs2);
                    } else {
                        panic!("negated v must still classify as Quad1Lp");
                    }
                }
            }
            assert!(split_hits >= 8);
            assert!(quad1lp_hits >= 50);
        }
    }

    #[test]
    fn test_04_biguint_garner_crt_and_stein_gcd() {
        let mut ops = OpCounter::default();
        let primes = auxiliary_crt_primes_30bit(7);
        // True magnitude X = 1234567890123456789012345678901234567 (~120 bits), test both +X and -X:
        let x_true = BigUint::from_u128(987_654_321_987_654_321_123_456_789_987_654_321u128)
            .mul_u64(1_000_003);
        let pos_res: Vec<u64> = primes.iter().map(|&q| x_true.rem_u64(q)).collect();
        let neg_res: Vec<u64> = primes
            .iter()
            .map(|&q| {
                let r = x_true.rem_u64(q);
                if r == 0 {
                    0
                } else {
                    q - r
                }
            })
            .collect();
        assert_eq!(
            BigUint::garner_abs_from_residues(&primes, &pos_res, &mut ops),
            x_true
        );
        assert_eq!(
            BigUint::garner_abs_from_residues(&primes, &neg_res, &mut ops),
            x_true
        );

        let a = x_true.mul_u64(14);
        let b = x_true.mul_u64(35);
        assert_eq!(BigUint::gcd(a, b), x_true.mul_u64(7));
    }

    #[test]
    fn test_05_pure_ic_jacobian_order_matches_newton_girard_fp4_ground_truth() {
        for p in [23u64, 29u64] {
            let mut ops = OpCounter::default();
            let tables = FieldTables::build(p, &mut ops);
            let mut rng = Rng64::new(0x5555_0000 ^ p);
            let mut checked = 0usize;
            for attempt in 0..128u64 {
                let mut coeffs = [0u64; 10];
                coeffs[9] = 1;
                for slot in coeffs.iter_mut().take(9) {
                    *slot = rng.gen_range_u64(p);
                }
                let Ok(curve) = Curve4::new_general_ordinary(p, &coeffs) else {
                    continue;
                };
                if crate::order::count_points_fp(&curve, &tables, &mut ops) < 28 {
                    continue;
                }
                let (gt_order, gt_c) = exact_jacobian_order_newton_girard_small_p(&curve, &tables);
                // Verify Hasse-Witt det(I_4 - T M_p) == 1 + c1 T + c2 T^2 + c3 T^3 + c4 T^4 (mod p):
                for k in 0..4 {
                    assert_eq!(
                        gt_c[k].rem_euclid(p as i128) as u64,
                        curve.lpoly_mod_p[k + 1]
                    );
                }
                let Some((ic_order, crt_gcd)) =
                    exact_jacobian_order_pure_ic(&curve, &tables, 0x9000 + attempt, &mut ops)
                else {
                    continue;
                };
                assert_eq!(ic_order, gt_order);
                assert!(!crt_gcd.is_zero());
                checked += 1;
                if checked >= 2 {
                    break;
                }
            }
            assert!(checked >= 2);
        }
    }

    #[test]
    fn test_06_r2_l1_split_even_pade_degree_and_jac_principal_divisor_identity() {
        for p in [53u64, 83u64] {
            let rung = select_general_ordinary_rung(p, 0x6006 ^ p, 200_000);
            let curve = &rung.curve;
            let mut ops = OpCounter::default();
            let tables = FieldTables::build(p, &mut ops);
            let even =
                SplitEvenModel::from_odd_curve(curve, &tables, &mut ops).expect("even model");
            assert!(even.e4.is_zero() || even.e4.deg() <= 4);

            let mut rng = Rng64::new(0x6161_6262 ^ p);
            let mut verified_cands = 0usize;
            for _ in 0..100 {
                let d_odd = curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
                let Some((u_ev, v_ev)) = even.odd_divisor_to_even_uv(curve, &d_odd, &mut ops)
                else {
                    continue;
                };
                // Pullback of (u_ev, v_ev) must equal d_odd identically on Jac(C_4):
                let pb = even
                    .pullback_even_mumford_to_jac(curve, &u_ev, &v_ev, &mut ops)
                    .expect("pullback exists");
                assert_eq!(pb, d_odd);

                let cands = even.pade_residuals_deg4(&u_ev, &v_ev, &mut ops);
                for cand in &cands {
                    assert!(cand.d_r <= 4);
                    // Polynomial norm identity: B_k^2 * F_10 - V_Pade^2 == u_ev * R_raw
                    let b2_f10 = cand
                        .b_poly
                        .sqr(&even.fp, &mut ops)
                        .mul(&even.f10, &even.fp, &mut ops);
                    let vp2 = cand.v_pade.sqr(&even.fp, &mut ops);
                    let lhs = b2_f10.sub(&vp2, &even.fp, &mut ops);
                    let (_, rem) = lhs.divrem(&u_ev, &even.fp, &mut ops);
                    assert!(rem.is_zero());

                    // Exact group-law principal-divisor identity on Jac(C_4)(F_p):
                    assert!(even.verify_principal_divisor_identity(curve, &d_odd, cand, &mut ops));
                    verified_cands += 1;
                }
            }
            assert!(verified_cands >= 180);
        }
    }

    #[test]
    fn test_07_r2_l1_split_even_pade_live_e2e_hecdlp() {
        for (p, secret) in [(53u64, 173_421u128), (83u64, 912_345u128)] {
            let rung = select_general_ordinary_rung(p, 0x7007 ^ p, 250_000);
            let mut ops = OpCounter::default();
            let d_true = 2 + (secret % (rung.r - 3));
            let d2 = rung.curve.scalar_mul(&rung.generator, d_true, &mut ops);
            let rep = solve_pure_ic(
                PureIcSolverArm::R2L1SplitEvenPade,
                &rung.curve,
                &rung.generator,
                &d2,
                Some(rung.r),
                0x7777 ^ p,
            )
            .expect("R2-L1 SplitEvenPade E2E solve succeeded");
            assert!(rep.verified);
            assert_eq!(rep.d_hat, d_true);
            assert!(rep.fb_over_sqrt_r < 0.5);
        }
    }

    #[test]
    fn test_08_r2_l2_bernstein_remainder_tree_exact_decision_parity_and_sweep() {
        for p in [83u64, 131u64] {
            let rung = select_general_ordinary_rung(p, 0x8008 ^ p, 500_000);
            let profiles = sweep_rem_tree_crossover(
                &rung.curve,
                &rung.generator,
                rung.r,
                0x8888 ^ p,
                256,
                &[1, 4, 8, 16, 32, 64],
            );
            assert_eq!(profiles.len(), 6);
            for prof in &profiles {
                assert!(
                    prof.exact_parity_with_ferrari,
                    "Remainder-tree parity mismatch at p={p}, M={}",
                    prof.batch_size_m
                );
            }
        }
    }

    #[test]
    fn test_09_r2_l2_bernstein_remainder_tree_live_e2e_hecdlp() {
        for (p, secret) in [(53u64, 314_159u128), (83u64, 2_718_281u128)] {
            let rung = select_general_ordinary_rung(p, 0x9009 ^ p, 250_000);
            let mut ops = OpCounter::default();
            let d_true = 2 + (secret % (rung.r - 3));
            let d2 = rung.curve.scalar_mul(&rung.generator, d_true, &mut ops);
            let rep = solve_pure_ic(
                PureIcSolverArm::R2L2BernsteinRemTree,
                &rung.curve,
                &rung.generator,
                &d2,
                Some(rung.r),
                0x9999 ^ p,
            )
            .expect("R2-L2 BernsteinRemTree E2E solve succeeded");
            assert!(rep.verified);
            assert_eq!(rep.d_hat, d_true);
            assert!(rep.fb_over_sqrt_r < 0.5);
        }
    }

    #[test]
    fn test_10_r2_l3a_gray_code_sieve_beats_frozen_r1_horner_live_e2e() {
        for p in [83u64, 131u64] {
            let rung = select_general_ordinary_rung(p, 0xA010 ^ p, 500_000);
            let mut ops = OpCounter::default();
            let d_true = 2 + ((0x1234_5678u128 ^ u128::from(p)) % (rung.r - 3));
            let d2 = rung.curve.scalar_mul(&rung.generator, d_true, &mut ops);

            let frozen = solve_pure_ic(
                PureIcSolverArm::FrozenR1OddPencilSieveTree,
                &rung.curve,
                &rung.generator,
                &d2,
                Some(rung.r),
                0xAAAA ^ p,
            )
            .expect("Frozen-R1 sieve E2E solve");
            let gray = solve_pure_ic(
                PureIcSolverArm::R2L3aGrayCodeSieveDcap3,
                &rung.curve,
                &rung.generator,
                &d2,
                Some(rung.r),
                0xAAAA ^ p,
            )
            .expect("R2-L3a Gray-code sieve E2E solve");

            assert_eq!(frozen.d_hat, d_true);
            assert_eq!(gray.d_hat, d_true);
            assert!(gray.fb_over_sqrt_r < 0.5);
            assert!(
                gray.relation_ops.fpm() < frozen.relation_ops.fpm(),
                "Gray-code sieve rel FPM ({}) should beat fresh Horner ({})",
                gray.relation_ops.fpm(),
                frozen.relation_ops.fpm()
            );
        }
    }

    #[test]
    fn test_11_r2_l3b_phi4_plane_quintic_brill_noether_and_live_e2e_diem_2lp() {
        // 1. Certify Brill-Noether ranks (quartic_rank == 15, quintic_rank == 20, d(4) = 5) and
        //    non-special cubic j != 0, 1728 across p in {53, 83, 131, 181}:
        for p in [53u64, 83, 131, 181] {
            let mut ops = OpCounter::default();
            let model = build_certified_phi4_quintic_model(p, 0xB011 ^ p, &mut ops)
                .expect("certified Phi_4 plane-quintic model");
            assert_ne!(model.cubic_j_invariant, 0);
            assert_ne!(model.cubic_j_invariant, 1728 % p);
            assert_eq!(model.quartic_rank, QUARTIC_MONOMIALS);
            assert_eq!(model.quintic_rank, QUINTIC_MONOMIALS - 1);
        }

        // 2. Live coordinate-only E2E Diem 2LP line-section HECDLP solves above the Chebotarev
        //    plane-quintic split-line threshold p > 5! = 120 (p in {131, 181}):
        for p in [131u64, 181u64] {
            let mut ops = OpCounter::default();
            let tables = FieldTables::build(p, &mut ops);
            let mut solved = false;
            for seed_try in 0..32u64 {
                let Ok(model) = build_certified_phi4_quintic_model(p, 0xB011 + seed_try, &mut ops)
                else {
                    continue;
                };
                let Some((jac_order, _)) = exact_jacobian_order_pure_ic(
                    &model.odd_curve,
                    &tables,
                    0xC011 + seed_try,
                    &mut ops,
                ) else {
                    continue;
                };
                let facs = prime_factors_u128(jac_order);
                let Some(&(r, _)) = facs.last() else {
                    continue;
                };
                if r < 1_000_000 || validate_subgroup_order_nonspecial(p, jac_order, r).is_err() {
                    continue;
                }
                let cof = jac_order / r;
                let mut rng = Rng64::new(0xD011 + seed_try);
                let raw = model
                    .odd_curve
                    .random_divisor(&tables.sqrt, &mut rng, &mut ops);
                let d1 = model.odd_curve.scalar_mul(&raw, cof, &mut ops);
                if d1.is_identity() {
                    continue;
                }
                let d_true = 2 + (rng.gen_range_u128(r - 3));
                let d2 = model.odd_curve.scalar_mul(&d1, d_true, &mut ops);

                if let Some(res) =
                    solve_r2_l3b_phi4_quintic_diem_ic(&model, &d1, &d2, r, 0xE011 + seed_try, 3)
                {
                    assert!(res.verified);
                    assert_eq!(res.d_hat, d_true);
                    assert!(res.fb_over_sqrt_r < 0.5);
                    solved = true;
                    break;
                }
            }
            assert!(
                solved,
                "Phi_4 plane-quintic E2E solve must succeed at p={p}"
            );
        }
    }

    #[test]
    fn test_12_r2_l4a_bounded_dcap_2core_contraction_on_real_jac_matrix() {
        let rung = select_general_ordinary_rung(131, 0xC012, 1_000_000);
        let mut ops = OpCounter::default();
        let d_true = 2 + (9_876_543u128 % (rung.r - 3));
        let d2 = rung.curve.scalar_mul(&rung.generator, d_true, &mut ops);

        let sweep =
            profile_d_cap_sweep_on_real_matrix(&rung.curve, &rung.generator, &d2, rung.r, 0xC120)
                .expect("real Jac(C_4) D_cap sweep succeeded");
        assert_eq!(sweep.len(), 5);
        for pt in &sweep {
            assert!(pt.verified, "failed mode {}", pt.mode_label);
            assert_eq!(pt.d_hat, d_true);
        }
        let raw_2core = &sweep[1]; // D_cap = 0
        let dcap3 = &sweep[3]; // D_cap = 3
        assert!(dcap3.active_cols < raw_2core.active_cols);
        assert!(dcap3.total_la_fpm < raw_2core.total_la_fpm);
    }

    #[test]
    fn test_13_r2_l4b_order_free_crt_live_e2e_without_r_or_jac_order() {
        for (p, secret) in [(53u64, 424_242u128), (83u64, 1_618_033u128)] {
            let rung = select_general_ordinary_rung(p, 0xD013 ^ p, 250_000);
            let mut ops = OpCounter::default();
            let d_true = 2 + (secret % (rung.r - 3));
            let d2 = rung.curve.scalar_mul(&rung.generator, d_true, &mut ops);

            // Pass `r_opt = None` — solver discovers `r` purely from Multi-Prime CRT Z-relation lattice!
            let rep = solve_pure_ic(
                PureIcSolverArm::R2L4bOrderFreeCrt,
                &rung.curve,
                &rung.generator,
                &d2,
                None,
                0xD130 ^ p,
            )
            .expect("R2-L4b Order-Free CRT E2E solve succeeded");
            assert!(rep.verified);
            assert_eq!(rep.order_discovered_via_crt, Some(rung.r));
            assert_eq!(rep.d_hat, d_true);
            assert!(rep.fb_over_sqrt_r < 0.5);
        }
    }

    #[test]
    fn test_14_all_seven_native_arms_agree_on_same_challenge() {
        let rung = select_general_ordinary_rung(53, 0xE014, 250_000);
        let mut ops = OpCounter::default();
        let d_true = 2 + (77_777u128 % (rung.r - 3));
        let d2 = rung.curve.scalar_mul(&rung.generator, d_true, &mut ops);

        for arm in [
            PureIcSolverArm::FrozenR1CantorPelletCzTree,
            PureIcSolverArm::FrozenR1FerrariQuad1Lp2Core,
            PureIcSolverArm::FrozenR1OddPencilSieveTree,
            PureIcSolverArm::R2L1SplitEvenPade,
            PureIcSolverArm::R2L2BernsteinRemTree,
            PureIcSolverArm::R2L3aGrayCodeSieveDcap3,
            PureIcSolverArm::R2L4bOrderFreeCrt,
        ] {
            let r_arg = if arm == PureIcSolverArm::R2L4bOrderFreeCrt {
                None
            } else {
                Some(rung.r)
            };
            let rep = solve_pure_ic(arm, &rung.curve, &rung.generator, &d2, r_arg, 0xE140)
                .unwrap_or_else(|| panic!("arm {} failed", arm.label()));
            assert!(rep.verified);
            assert_eq!(
                rep.d_hat,
                d_true,
                "arm {} returned wrong d_hat",
                arm.label()
            );
        }
    }

    #[test]
    fn test_15_negative_controls_corrupted_divisors_and_wrong_subgroup() {
        let rung = select_general_ordinary_rung(53, 0xF015, 250_000);
        let mut ops = OpCounter::default();
        let d2 = rung.curve.scalar_mul(&rung.generator, 19, &mut ops);

        // 1. Identity generator D_1 = 0 must return None:
        assert!(solve_pure_ic(
            PureIcSolverArm::R2L3aGrayCodeSieveDcap3,
            &rung.curve,
            &Div4::IDENTITY,
            &d2,
            Some(rung.r),
            0x1111,
        )
        .is_none());

        // 2. Corrupted off-curve divisor D_2:
        let mut bad_d2 = d2;
        bad_d2.v[0] = (bad_d2.v[0] + 1) % 53;
        assert!(solve_pure_ic(
            PureIcSolverArm::R2L3aGrayCodeSieveDcap3,
            &rung.curve,
            &rung.generator,
            &bad_d2,
            Some(rung.r),
            0x1111,
        )
        .is_none());

        // 3. Wrong subgroup order r_bad:
        assert!(solve_pure_ic(
            PureIcSolverArm::R2L1SplitEvenPade,
            &rung.curve,
            &rung.generator,
            &d2,
            Some(rung.r + 2),
            0x1111,
        )
        .is_none());

        // 4. Out-of-subgroup target D_2 (when cofactor > 1):
        if rung.cofactor > 1 {
            let tables = FieldTables::build(53, &mut ops);
            let mut rng = Rng64::new(0x2222);
            for _ in 0..32 {
                let raw = rung.curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
                if !rung.curve.scalar_mul(&raw, rung.r, &mut ops).is_identity() {
                    assert!(solve_pure_ic(
                        PureIcSolverArm::R2L4bOrderFreeCrt,
                        &rung.curve,
                        &rung.generator,
                        &raw,
                        None,
                        0x3333,
                    )
                    .is_none());
                    break;
                }
            }
        }
    }

    #[test]
    fn test_16_deterministic_bitwise_replay_and_paired_aa_control() {
        let rung = select_general_ordinary_rung(83, 0xAA16, 400_000);
        let mut ops = OpCounter::default();
        let d_true = 123_456u128 % (rung.r - 3) + 2;
        let d2 = rung.curve.scalar_mul(&rung.generator, d_true, &mut ops);

        let run_a1 = solve_pure_ic(
            PureIcSolverArm::R2L3aGrayCodeSieveDcap3,
            &rung.curve,
            &rung.generator,
            &d2,
            Some(rung.r),
            0x5EED_0001,
        )
        .unwrap();
        let run_a2 = solve_pure_ic(
            PureIcSolverArm::R2L3aGrayCodeSieveDcap3,
            &rung.curve,
            &rung.generator,
            &d2,
            Some(rung.r),
            0x5EED_0001,
        )
        .unwrap();
        // Exact bitwise deterministic replay:
        assert_eq!(run_a1.d_hat, run_a2.d_hat);
        assert_eq!(run_a1.total_ops, run_a2.total_ops);
        assert_eq!(run_a1.relations_collected, run_a2.relations_collected);

        // Paired A/A control on the SAME curve and SAME target with independent seed:
        let run_b = solve_pure_ic(
            PureIcSolverArm::R2L3aGrayCodeSieveDcap3,
            &rung.curve,
            &rung.generator,
            &d2,
            Some(rung.r),
            0x5EED_0002,
        )
        .unwrap();
        assert_eq!(run_b.d_hat, d_true);
    }
}

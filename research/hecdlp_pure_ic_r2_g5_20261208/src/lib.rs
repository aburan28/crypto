//! Round-2 Pure Index Calculus & Next-Gen Point Splitting for Genus 5 (`g = 5`) on Strictly
//! Ordinary Non-Special Curves (`Aut(C_5) = {+-1}`, `rank(M_HW) = 5`, `Delta != 0`, non-anomalous,
//! high embedding degree, `j(h) != 0, 1728`, ZERO generic collision / non-IC code anywhere).

pub mod curve;
pub mod even_pade;
pub mod field;
pub mod kedlaya;
pub mod linalg;
pub mod phi5;
pub mod poly;
pub mod remtree;
pub mod solvers;

#[cfg(test)]
mod tests {
    use crate::curve::{
        assert_nonspecial_elliptic_or_cubic, assert_ordinary_nonspecial_curve, Div5, HyperCurve5,
        GENUS,
    };
    use crate::even_pade::{EvenModel5, GrayCodeStepTable};
    use crate::field::{
        fp_batch_inv, fp_mul, fp_sub, is_prime_u128, mod_r_inv, mod_r_mul, rational_reconstruct,
        BigInt, BigUint, FieldTables, OpCounter, SplitMix64,
    };
    use crate::kedlaya::{find_certified_ordinary_curve, kedlaya_jacobian_order_g5};
    use crate::phi5::{build_certified_phi5_model, solve_phi5_plane_sextic_r2};
    use crate::poly::{BigPoly, Poly};
    use crate::remtree::{batch_classify_remtree, batch_remainders_pb_mod_u, FactorBaseProduct};
    use crate::solvers::{
        generate_subgroup_instance, run_dcap_contraction_sweep, solve, SolverArm,
    };

    #[test]
    fn test_01_rejects_special_j0_j1728_isotrivial_singular_and_anomalous_curves() {
        let p = 131u64;
        // Reject j = 0 (a == 0) and j = 1728 (b == 0) and singular depressed cubics!
        assert!(assert_nonspecial_elliptic_or_cubic(p, 0, 7).is_err());
        assert!(assert_nonspecial_elliptic_or_cubic(p, 5, 0).is_err());
        // Singular: 4 a^3 + 27 b^2 == 0 mod 131: pick a = -3 = 128, b = 2 => 4*(-27) + 27*4 = 0!
        assert!(assert_nonspecial_elliptic_or_cubic(p, p - 3, 2).is_err());
        // Smooth non-special cubic passes:
        assert!(assert_nonspecial_elliptic_or_cubic(p, 5, 7).is_ok());

        // Reject isotrivial y^2 = x^11 + a!
        let mut c_iso_a = [0u64; 12];
        c_iso_a[11] = 1;
        c_iso_a[0] = 3;
        let curve_iso_a = HyperCurve5::new(p, &c_iso_a).unwrap();
        assert!(assert_ordinary_nonspecial_curve(&curve_iso_a, None, None).is_err());

        // Reject isotrivial y^2 = x^11 + a x!
        let mut c_iso_ax = [0u64; 12];
        c_iso_ax[11] = 1;
        c_iso_ax[1] = 5;
        let curve_iso_ax = HyperCurve5::new(p, &c_iso_ax).unwrap();
        assert!(assert_ordinary_nonspecial_curve(&curve_iso_ax, None, None).is_err());

        // Reject odd-only symmetric curve f(-x) = -f(x)!
        let mut c_odd = [0u64; 12];
        c_odd[11] = 1;
        c_odd[9] = 2;
        c_odd[7] = 3;
        c_odd[5] = 4;
        c_odd[3] = 5;
        c_odd[1] = 6;
        if let Ok(curve_odd) = HyperCurve5::new(p, &c_odd) {
            assert!(assert_ordinary_nonspecial_curve(&curve_odd, None, None).is_err());
        }

        // Reject singular curve (double root at x = 1):
        let mut ops = OpCounter::default();
        let x_m1 = Poly::x_minus(1, p);
        let x_m1_sq = x_m1.sqr(p, &mut ops);
        let other = Poly::from_slice(&[2, 3, 5, 7, 11, 13, 17, 19, 23, 1], p);
        let sing_f = x_m1_sq.mul(&other, p, &mut ops);
        assert!(HyperCurve5::new(p, &sing_f.c[..sing_f.n]).is_err());

        // Reject anomalous order #J == p^5 and anomalous subgroup r == p!
        let (good_curve, _) = crate::curve::sample_ordinary_nonspecial_curve(p, 42).unwrap();
        let p5 = (p as u128).pow(5);
        assert!(assert_ordinary_nonspecial_curve(&good_curve, Some(p5), None).is_err());
        assert!(assert_ordinary_nonspecial_curve(&good_curve, None, Some(p as u128)).is_err());
        // Reject low embedding degree: r | (p^2 - 1), e.g., at p = 131, p - 1 = 130 = 2 * 5 * 13 => r = 13!
        assert!(assert_ordinary_nonspecial_curve(&good_curve, None, Some(13)).is_err());
    }

    #[test]
    fn test_02_fp_batch_inv_bigpoly_karatsuba_newton_and_rational_recon() {
        let p = 509u64;
        let mut ops = OpCounter::default();
        let vals: Vec<u64> = (1..=40).collect();
        let invs = fp_batch_inv(p, &vals, &mut ops);
        assert_eq!(ops.finv, 1);
        for (&v, &iv) in vals.iter().zip(invs.iter()) {
            assert_eq!((v * iv) % p, 1);
        }

        // Verify Karatsuba mul and Newton reciprocal rem_monic against schoolbook on deg 80 % deg 35!
        let mut rng = SplitMix64::new(0x12345);
        let a_c: Vec<u64> = (0..81).map(|_| rng.gen_range_u64(p)).collect();
        let mut b_c: Vec<u64> = (0..36).map(|_| rng.gen_range_u64(p)).collect();
        b_c[35] = 1;
        let a = BigPoly::from_vec(a_c, p);
        let b = BigPoly::from_vec(b_c, p);
        let r_newton = a.rem_monic(&b, p, &mut ops);
        let r_school = a.rem_monic_schoolbook(&b, p, &mut ops);
        assert_eq!(r_newton, r_school);

        // Verify Wang rational reconstruction for coprime -123456791 / 987654323 mod M!
        let m = BigUint::from_u128(1_000_000_000_000_000_000_000_000_000_003);
        let den = 987_654_323u128;
        let num_mag = 123_456_791u128;
        let m_u128 = m.to_u128().unwrap();
        let inv_den = mod_r_inv(m_u128, den).unwrap();
        let a_mod = mod_r_mul(m_u128, m_u128 - num_mag, inv_den);
        let (rec_num, rec_den) = rational_reconstruct(&BigUint::from_u128(a_mod), &m).unwrap();
        assert_eq!(
            rec_num,
            BigInt {
                neg: true,
                mag: BigUint::from_u128(num_mag)
            }
        );
        assert_eq!(rec_den, BigUint::from_u128(den));
    }

    #[test]
    fn test_03_kedlaya_exact_order_hasse_witt_and_annihilation() {
        for p in [73u64, 131u64] {
            let (curve, res) = find_certified_ordinary_curve(p, 10_000, 100_000, 7).unwrap();
            assert_eq!(res.cert.hasse_witt_rank, GENUS);
            assert!(res.hw_trace_matches);
            assert!(res.annihilates_random_divisors);
            assert!(is_prime_u128(res.largest_prime_r));
            // Verify functional equation a_{10 - k} == p^{5 - k} * a_k
            assert_eq!(res.l_coeffs[0], 1);
            assert_eq!(res.l_coeffs[10], (p as i128).pow(5));
            assert_eq!(res.l_coeffs[9], res.l_coeffs[1] * (p as i128).pow(4));
            assert_eq!(res.l_coeffs[8], res.l_coeffs[2] * (p as i128).pow(3));
            // Verify exact order annihilates 8 fresh random divisors.
            assert!(curve.certify_order_on_random_divisors(res.jacobian_order, 8, 999));
        }
    }

    #[test]
    fn test_04_r2_l1_even_pade_principal_divisor_identity_k0_k1_k2() {
        let p = 131u64;
        let (curve, _) = crate::curve::sample_ordinary_nonspecial_curve(p, 19).unwrap();
        let mut ops = OpCounter::default();
        let em = EvenModel5::from_odd_curve(&curve, &mut ops).unwrap();
        assert_eq!(em.f12.deg(), 12);
        assert_eq!(em.f12.lead(), 1);
        assert!(em.delta_inf.deg() <= GENUS as isize);

        let p0_div = Div5::from_point(p, em.x0, em.y0);
        let tab = FieldTables::new(p);
        let mut rng = SplitMix64::new(0xABCD_1234);
        let mut verified_by_k = [0usize; 3];

        for _ in 0..800 {
            if verified_by_k.iter().all(|&c| c >= 2) {
                break;
            }
            let d = curve.random_divisor_uncounted(&mut rng);
            let Some((ue, ve)) = em.map_odd_divisor_to_even(&d, &mut ops) else {
                continue;
            };
            // Verify u_even | (F_{12} - v_even^2).
            let check = em
                .f12
                .sub(&ve.sqr(p, &mut ops), p, &mut ops)
                .rem(&ue, p, &mut ops);
            assert!(
                check.is_zero(),
                "Even model Mumford mapping must satisfy u | (F12 - v^2)"
            );

            let pades = em.pade_degree5_residuals(&ue, &ve, &mut ops);
            for pr in &pades {
                assert!(pr.d_res <= GENUS);
                let ctx = crate::poly::ModU::from_poly(p, &pr.residual);
                if ctx.pow_xpa(0, p, &mut ops)[..pr.d_res] != ctx.base_xpa(0)[..pr.d_res] {
                    continue;
                }
                let Some(e_roots) =
                    crate::poly::cz_roots(&pr.residual, &tab, &mut rng, true, &mut ops)
                else {
                    continue;
                };
                if e_roots.len() != pr.d_res {
                    continue;
                }
                // Check EXACT Jacobian identity: D + sum [phi^{-1}(X_m, A/B)] + p0_mult * P_0 == 0!
                let mut acc = d;
                let mut ok_pts = true;
                for &bx in &e_roots {
                    if bx == 0 {
                        continue;
                    }
                    let Some((ex, ey)) = em.eval_pade_root_point(pr, bx, &mut ops) else {
                        ok_pts = false;
                        break;
                    };
                    if let Some((ox, oy)) = em.map_even_point_to_odd(ex, ey, &mut ops) {
                        assert_eq!((oy * oy) % p, curve.f.eval(ox, p, &mut ops));
                        acc = curve.add(&acc, &Div5::from_point(p, ox, oy), &mut ops);
                    }
                }
                if !ok_pts {
                    continue;
                }
                let p0_term = if pr.p0_mult >= 0 {
                    curve.scalar_mul(pr.p0_mult as u128, &p0_div, &mut ops)
                } else {
                    let pos =
                        curve.scalar_mul(pr.p0_mult.unsigned_abs() as u128, &p0_div, &mut ops);
                    curve.neg(&pos, &mut ops)
                };
                acc = curve.add(&acc, &p0_term, &mut ops);
                assert!(
                    acc.is_identity(),
                    "Padé k={} (d_res={}, p0_mult={}) failed exact principal-divisor identity!",
                    pr.k,
                    pr.d_res,
                    pr.p0_mult
                );
                verified_by_k[pr.k] += 1;
            }
        }
        assert!(verified_by_k[0] >= 2 && verified_by_k[1] >= 2 && verified_by_k[2] >= 2);
    }

    #[test]
    fn test_05_r2_l2_bernstein_remtree_matches_direct_mod_and_classifies() {
        let p = 131u64;
        let (curve, _) = crate::curve::sample_ordinary_nonspecial_curve(p, 77).unwrap();
        let tab = FieldTables::new(p);
        let places = curve.degree1_places();
        let n_fb = (places.len() * 80) / 100;
        let fb_xs: Vec<u64> = places[..n_fb].iter().map(|&(x, _)| x).collect();
        let mut ops = OpCounter::default();
        let pb = FactorBaseProduct::build(p, &fb_xs, &mut ops);
        assert_eq!(pb.poly.deg() as usize, n_fb);

        let mut rng = SplitMix64::new(0x5555);
        let mut us = Vec::with_capacity(32);
        for _ in 0..32 {
            let d = curve.random_divisor_uncounted(&mut rng);
            if d.deg as usize == GENUS {
                us.push(d.to_polys().0);
            }
        }
        let rems = batch_remainders_pb_mod_u(&pb, &us, &mut ops);
        for (u, rem) in us.iter().zip(rems.iter()) {
            let direct = pb
                .poly
                .rem_monic(&BigPoly::from_poly(u), p, &mut ops)
                .to_poly(p);
            assert_eq!(*rem, direct);
        }
        // Also check classification on a crafted 0LP polynomial of 5 FB roots.
        let crafted_u = (0..5).fold(Poly::constant(1, p), |acc, i| {
            acc.mul(&Poly::x_minus(fb_xs[i], p), p, &mut ops)
        });
        let hits = batch_classify_remtree(&pb, &[crafted_u], &tab, &mut rng, true, true, &mut ops);
        assert!(matches!(hits[0], crate::remtree::RemTreeHit::ZeroLp { .. }));
    }

    #[test]
    fn test_06_r2_l3_gray_code_step_exact_parity() {
        let p = 257u64;
        let xs: Vec<u64> = (1..=30).map(|i| (i * 7) % p).collect();
        let ss: Vec<u64> = (1..=30).map(|i| (i * 19 + 5) % p).collect();
        let mut ops = OpCounter::default();
        let tab = GrayCodeStepTable::build(p, &xs, 7, &mut ops);
        let mut b_cur = ss.clone();
        let mut prev_a = 0usize;
        for step in 1..64usize {
            let cur_a = step ^ (step >> 1);
            let bit = (cur_a ^ prev_a).trailing_zeros() as usize;
            let went_0_to_1 = ((cur_a >> bit) & 1) == 1;
            let fmul_before = ops.fmul;
            let finv_before = ops.finv;
            tab.apply_step(&mut b_cur, bit, went_0_to_1, &mut ops);
            assert_eq!(ops.fmul, fmul_before, "Gray-code step must use ZERO fmul!");
            assert_eq!(ops.finv, finv_before, "Gray-code step must use ZERO finv!");
            prev_a = cur_a;
            let a_fp = (cur_a as u64) % p;
            for i in 0..xs.len() {
                let mut tmp = OpCounter::default();
                let expected = fp_sub(p, ss[i], fp_mul(p, a_fp, xs[i], &mut tmp), &mut tmp);
                assert_eq!(b_cur[i], expected);
            }
        }
    }

    #[test]
    fn test_07_e2e_frozen_r1_ic_baselines_on_ordinary_curve() {
        let p = 73u64;
        let (curve, kres) = find_certified_ordinary_curve(p, 100_000, 100_000, 11).unwrap();
        let r = kres.largest_prime_r;
        let (d1, d2, d_secret) = generate_subgroup_instance(&curve, kres.jacobian_order, r, 101);
        for arm in [
            SolverArm::FrozenR1CantorIc,
            SolverArm::FrozenR1Quad2LpIc,
            SolverArm::FrozenR1OddPencilSieveIc,
        ] {
            let out = solve(arm, &curve, &d1, &d2, Some(r), 202);
            assert!(out.verified, "{} failed E2E verification", arm.name());
            assert_eq!(out.recovered, Some(d_secret));
        }
    }

    #[test]
    fn test_08_e2e_r2_l1_even_pade_split_and_sieve() {
        let p = 73u64;
        let (curve, kres) = find_certified_ordinary_curve(p, 100_000, 100_000, 11).unwrap();
        let r = kres.largest_prime_r;
        let (d1, d2, d_secret) = generate_subgroup_instance(&curve, kres.jacobian_order, r, 303);
        for arm in [SolverArm::R2L1EvenPadeSplit, SolverArm::R2L1EvenPadeSieve] {
            let out = solve(arm, &curve, &d1, &d2, Some(r), 404);
            assert!(out.verified, "{} failed E2E verification", arm.name());
            assert_eq!(out.recovered, Some(d_secret));
        }
    }

    #[test]
    fn test_09_e2e_r2_l2_remtree_and_r2_l3_gray_code_sieve() {
        let p = 73u64;
        let (curve, kres) = find_certified_ordinary_curve(p, 100_000, 100_000, 11).unwrap();
        let r = kres.largest_prime_r;
        let (d1, d2, d_secret) = generate_subgroup_instance(&curve, kres.jacobian_order, r, 505);
        for arm in [SolverArm::R2L2RemTreeIc, SolverArm::R2L3GrayCodeSieve] {
            let out = solve(arm, &curve, &d1, &d2, Some(r), 606);
            assert!(out.verified, "{} failed E2E verification", arm.name());
            assert_eq!(out.recovered, Some(d_secret));
        }
    }

    #[test]
    fn test_10_r2_l4_dcap_2core_contraction_sweep() {
        let p = 131u64;
        let (curve, kres) = find_certified_ordinary_curve(p, 1_000_000, 100_000, 23).unwrap();
        let r = kres.largest_prime_r;
        let (d1, d2, _) = generate_subgroup_instance(&curve, kres.jacobian_order, r, 707);
        let sweep = run_dcap_contraction_sweep(&curve, &d1, &d2, r, 808);
        assert_eq!(sweep.len(), 4);
        for row in &sweep {
            assert!(row.verified, "D_cap={} failed verification", row.d_cap);
        }
        // Contraction with D_cap >= 2 must strictly compress active columns <= D_cap = 0!
        assert!(sweep[1].core_cols <= sweep[0].core_cols);
        assert!(sweep[2].core_cols <= sweep[1].core_cols);
    }

    #[test]
    fn test_11_r2_l4_order_free_crt_wiedemann_recovers_r_and_dlog_without_r() {
        for &(p, min_r, c_seed, seed) in &[
            (73u64, 100_000u128, 11u64, 6074u64),
            (131u64, 1_000_000u128, 23u64, 6132u64),
        ] {
            let (curve, kres) = find_certified_ordinary_curve(p, min_r, 100_000, c_seed).unwrap();
            let r_true = kres.largest_prime_r;
            let (d1, d2, d_secret) =
                generate_subgroup_instance(&curve, kres.jacobian_order, r_true, seed);
            // Pass r_opt = None! Solver must recover BOTH r_true and d_secret purely from integer relations!
            let out = solve(
                SolverArm::R2L4OrderFreeCrt,
                &curve,
                &d1,
                &d2,
                None,
                seed + 5,
            );
            assert!(
                out.verified,
                "Order-Free CRT failed at p={p} seed={seed}: rels={} of={:?}",
                out.relations, out.order_free_info
            );
            assert_eq!(
                out.r, r_true,
                "Order-Free CRT must recover exact prime order r"
            );
            assert_eq!(out.recovered, Some(d_secret));
        }
    }

    #[test]
    fn test_12_r2_l3_phi5_above_threshold_p733_plane_sextic_d6_hecdlp() {
        let p = 733u64;
        // Certified ordinary non-special Phi_5 model at p = 733 > 720 (`d(5) = 6`, `j(h) != 0, 1728`,
        // `rank(M_HW) == 5`, 48-bit Kedlaya Jacobian order!).
        let model = build_certified_phi5_model(p, 7332).unwrap();
        assert_eq!(model.quintic_rank, 21);
        assert_eq!(model.sextic_rank, 27);
        assert!(assert_nonspecial_elliptic_or_cubic(p, model.a, model.b).is_ok());
        assert_eq!(model.curve_cert.hasse_witt_rank, GENUS);
        let kres = kedlaya_jacobian_order_g5(&model.odd_curve).unwrap();
        let r = kres.largest_prime_r;
        let (d1, d2, d_secret) =
            generate_subgroup_instance(&model.odd_curve, kres.jacobian_order, r, 1212);
        let out = solve_phi5_plane_sextic_r2(&model, &d1, &d2, r, 2, 1313);
        assert!(
            out.verified,
            "Above-threshold p=733 Phi_5 plane-sextic HECDLP must verify!"
        );
        assert_eq!(out.recovered, Some(d_secret));
        assert!(out.fb_over_sqrt_r < 0.5);
    }

    #[test]
    fn test_13_negative_controls_reject_invalid_target_and_wrong_order() {
        let p = 73u64;
        let (curve, kres) = find_certified_ordinary_curve(p, 100_000, 100_000, 11).unwrap();
        let r = kres.largest_prime_r;
        let (d1, d2, _) = generate_subgroup_instance(&curve, kres.jacobian_order, r, 1414);

        // Wrong composite / perturbed order rejected:
        let bad_ord = solve(
            SolverArm::R2L1EvenPadeSieve,
            &curve,
            &d1,
            &d2,
            Some(r + 2),
            1,
        );
        assert!(!bad_ord.verified && bad_ord.recovered.is_none());

        // Corrupted invalid Mumford divisor rejected:
        let mut bad_d2 = d2;
        bad_d2.v[0] = (bad_d2.v[0] + 1) % p;
        let bad_div = solve(
            SolverArm::R2L1EvenPadeSieve,
            &curve,
            &d1,
            &bad_d2,
            Some(r),
            1,
        );
        assert!(!bad_div.verified && bad_div.recovered.is_none());

        // Non-subgroup divisor rejected:
        if kres.jacobian_order > r {
            let mut rng = SplitMix64::new(0xDEAD_BEEF);
            let mut ops = OpCounter::default();
            for _ in 0..32 {
                let raw = curve.random_divisor_uncounted(&mut rng);
                if !curve.scalar_mul(r, &raw, &mut ops).is_identity() {
                    let non_sub =
                        solve(SolverArm::R2L1EvenPadeSieve, &curve, &d1, &raw, Some(r), 1);
                    assert!(!non_sub.verified && non_sub.recovered.is_none());
                    break;
                }
            }
        }
    }

    #[test]
    fn test_14_deterministic_bitwise_replay_and_aa_control() {
        let p = 131u64;
        let (curve, kres) = find_certified_ordinary_curve(p, 1_000_000, 100_000, 23).unwrap();
        let r = kres.largest_prime_r;
        let (d1, d2, _) = generate_subgroup_instance(&curve, kres.jacobian_order, r, 1515);

        let a1 = solve(SolverArm::R2L1EvenPadeSieve, &curve, &d1, &d2, Some(r), 777);
        let a2 = solve(SolverArm::R2L1EvenPadeSieve, &curve, &d1, &d2, Some(r), 777);
        assert!(a1.verified);
        assert_eq!(a1.recovered, a2.recovered);
        assert_eq!(a1.total_ops, a2.total_ops);
        assert_eq!(a1.relations, a2.relations);
        assert_eq!(a1.core_nnz, a2.core_nnz);

        // Paired A/A seed check: same arm on two independent seeds stays well-centered.
        let b1 = solve(SolverArm::R2L1EvenPadeSieve, &curve, &d1, &d2, Some(r), 888);
        assert!(b1.verified);
        let ratio = (a1.total_ops.fpm() as f64) / (b1.total_ops.fpm() as f64);
        assert!(ratio > 0.3 && ratio < 3.0, "Unexpected A/A ratio {ratio}");
    }
}

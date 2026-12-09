//! Round-2 Pure Index Calculus & Next-Gen Point Splitting at Genus 3 (`g = 3`)
//! on strictly general ordinary non-special curves (`Aut(C) = {+-1}`, `p`-rank 3,
//! zero special CM/isotrivial/bielliptic/supersingular/anomalous/low-embedding-degree curves).
//!
//! Zero non-IC group-collision methods anywhere in this crate.

pub mod curve;
pub mod field;
pub mod linalg;
pub mod plane_quartic;
pub mod solvers;
pub mod splitting;

/// Ordinary least-squares slope `beta` of `log2(y) = alpha + beta * log2(x)` plus `R^2`.
pub fn ols_log2_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0);
    }
    let lx: Vec<f64> = xs.iter().map(|&v| v.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|&v| v.log2()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..xs.len() {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    if sxx == 0.0 {
        return (0.0, 0.0);
    }
    let beta = sxy / sxx;
    let r2 = if syy == 0.0 {
        1.0
    } else {
        (sxy * sxy) / (sxx * syy)
    };
    (beta, r2)
}

#[cfg(test)]
mod tests {
    use crate::curve::{
        validate_elliptic_non_special, ChallengeInstance, Genus3Curve, MumfordDiv3, SplitEvenModel,
    };
    use crate::field::{Fp, OpCount, QuadTable, Rng64};
    use crate::linalg::LaVariant;
    use crate::plane_quartic::{run_diem_plane_quartic_2lp, PlaneQuartic};
    use crate::solvers::{solve, SolverMethod};
    use crate::splitting::{
        split_divisor_zero_cz, BatchSmoothClass, RemainderTreeOracle, SplitOutcome, ZeroCzCubicCtx,
    };

    #[test]
    fn test_01_programmatic_curve_rejection_guards() {
        // Elliptic guards: j=0 (a=0), j=1728 (b=0), singular (Delta=0), anomalous, supersingular, low k
        assert!(validate_elliptic_non_special(127, 0, 7, None).is_err());
        assert!(validate_elliptic_non_special(127, 5, 0, None).is_err());
        // Singular: 4 a^3 + 27 b^2 = 0 mod 127 => a = -3 = 124, b = 2 => 4*(-27) + 27*4 = 0
        assert!(validate_elliptic_non_special(127, 124, 2, None).is_err());
        // Anomalous: #E = p = 127
        assert!(validate_elliptic_non_special(127, 3, 5, Some(127)).is_err());
        // Supersingular: #E = p + 1 = 128
        assert!(validate_elliptic_non_special(127, 3, 5, Some(128)).is_err());
        // Low embedding degree: p=103, n=17 divides 103^2 - 1 (103 = 1 mod 17)
        assert!(validate_elliptic_non_special(103, 3, 5, Some(17)).is_err());
        // Valid ordinary non-special elliptic curve passes:
        assert!(validate_elliptic_non_special(127, 3, 5, Some(131)).is_ok());

        // Genus-3 guards:
        // 1) Isotrivial cyclic y^2 = x^7 + a
        assert!(Genus3Curve::new_general_ordinary(127, [5, 0, 0, 0, 0, 0, 0, 1]).is_err());
        // 2) Isotrivial y^2 = x^7 + a*x
        assert!(Genus3Curve::new_general_ordinary(127, [0, 5, 0, 0, 0, 0, 0, 1]).is_err());
        // 3) Extra involution (odd-only terms: x -> -x sends f(x) -> -f(x))
        assert!(Genus3Curve::new_general_ordinary(127, [0, 3, 0, 5, 0, 7, 0, 1]).is_err());
        // 4) Singular septic (x=0 double root: f(0)=f'(0)=0)
        assert!(Genus3Curve::new_general_ordinary(127, [0, 0, 3, 5, 7, 11, 2, 1]).is_err());
        // 5) Subgroup validation rejects anomalous #J = p^3, r = p, and low embedding degree
        let inst = ChallengeInstance::generate_general_ordinary(127, 11, 64).expect("instance");
        assert!(inst
            .curve
            .validate_subgroup_order(127u128.pow(3), 127)
            .is_err());
        assert!(inst.curve.validate_subgroup_order(inst.order, 127).is_err());
        // r = 7 divides 127 - 1 = 126 => embedding degree k = 1
        assert!(inst.curve.validate_subgroup_order(inst.order, 7).is_err());
        assert!(inst
            .curve
            .validate_subgroup_order(inst.order, inst.r)
            .is_ok());
    }

    #[test]
    fn test_02_cartier_manin_ordinary_order_and_group_laws() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 7, 64).expect("inst");
        assert_ne!(
            inst.curve.hw_det_mod_p, 0,
            "must be ordinary p-rank 3 (det(W) != 0 mod p)"
        );
        let mut ops = OpCount::ZERO;
        assert!(inst.curve.is_valid_divisor(&inst.d1, &mut ops));
        assert!(inst.curve.is_valid_divisor(&inst.d2, &mut ops));
        assert!(inst
            .curve
            .scalar_mul(&inst.d1, inst.r, &mut ops)
            .is_identity());
        assert_eq!(
            inst.curve
                .scalar_mul(&inst.d1, inst.planted_scalar_for_assert_only, &mut ops),
            inst.d2
        );
        // Verify unrolled 8-lane batched addition matches exact Cantor addition:
        let mut rng = Rng64::new(0xBEEF_0002);
        let mut a_arr = [MumfordDiv3::IDENTITY; 8];
        let mut b_arr = [MumfordDiv3::IDENTITY; 8];
        for i in 0..8 {
            a_arr[i] = inst.curve.random_divisor(&mut rng, &mut ops);
            b_arr[i] = inst.curve.random_divisor(&mut rng, &mut ops);
        }
        let mut batch_out = [MumfordDiv3::IDENTITY; 8];
        inst.curve
            .fast_add_batch(&a_arr, &b_arr, &mut batch_out, &mut ops);
        for i in 0..8 {
            let exact = inst.curve.cantor_add(&a_arr[i], &b_arr[i], &mut ops);
            assert_eq!(batch_out[i], exact, "batch add mismatch at lane {i}");
        }
    }

    #[test]
    fn test_03_split_even_model_and_pade_deg3_jacobian_identity() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 19, 64).expect("inst");
        let mut ops = OpCount::ZERO;
        let em = SplitEvenModel::from_odd_curve(&inst.curve, &mut ops).expect("split even");
        let fp = Fp::new(inst.curve.p);
        let qt = QuadTable::new_counted(inst.curve.p, &mut ops);
        let zctx = ZeroCzCubicCtx::new_counted(inst.curve.p, &qt, &mut ops);
        let p0_div = inst.curve.point_divisor(em.x0, em.y0).expect("p0");

        // Check birational point map round-trip:
        let mut checked_pts = 0usize;
        for x in 0..inst.curve.p {
            if x == em.x0 {
                continue;
            }
            let fx = inst.curve.eval_f(x, &mut ops);
            if let Some(y) = qt.sqrt_opt(fx, &mut ops) {
                let (bx, by) = em.odd_to_even_point(x, y, &mut ops).expect("to even");
                let lhs = fp.sqr(by, &mut ops);
                let mut rhs = 0u64;
                for i in (0..9).rev() {
                    rhs = fp.add(fp.mul(rhs, bx, &mut ops), em.f8[i], &mut ops);
                }
                assert_eq!(lhs, rhs, "point must lie on Y^2 = F_8(X)");
                let (x2, y2) = em.even_to_odd_point(bx, by, &mut ops).expect("back to odd");
                assert_eq!((x, y), (x2, y2), "round-trip birational map failed");
                checked_pts += 1;
                if checked_pts >= 20 {
                    break;
                }
            }
        }
        assert!(checked_pts >= 15);

        // Verify exact principal-divisor identity on Jac(C_3)(F_p) for Pade degree-3 residual:
        // D_odd + sum_{j} [P_{Q_j} - infty_odd] + p0_mult * [P_0 - infty_odd] == 0!
        let mut rng = Rng64::new(0xC0DE_0003);
        let mut verified_pades = 0usize;
        for _ in 0..120 {
            let d = inst.curve.random_divisor(&mut rng, &mut ops);
            if d.deg != 3 {
                continue;
            }
            let Some((bu, bv)) = em.map_odd_div_to_even(&d, &mut ops) else {
                continue;
            };
            let Some(pade) = em.pade_deg3_residual(&bu, &bv, &mut ops) else {
                continue;
            };
            let out = split_divisor_zero_cz(
                inst.curve.p,
                pade.res_deg,
                &pade.res_u,
                &qt,
                &zctx,
                &mut ops,
            );
            let SplitOutcome::LinearRoots { count, roots } = out else {
                continue;
            };
            let mut acc = d;
            let mut ok = true;
            for &rx in roots.iter().take(count) {
                match em.pade_root_to_odd_point(&pade, rx, &mut ops) {
                    Ok(Some((ox, oy))) => {
                        let pt_div = inst.curve.point_divisor(ox, oy).expect("pt");
                        acc = inst.curve.cantor_add(&acc, &pt_div, &mut ops);
                    }
                    Ok(None) => {} // X=0 maps to infty_odd (identity)
                    Err(()) => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            let p0_term = if pade.p0_mult >= 0 {
                inst.curve
                    .scalar_mul(&p0_div, pade.p0_mult as u128, &mut ops)
            } else {
                inst.curve
                    .scalar_mul(&p0_div, (-pade.p0_mult) as u128, &mut ops)
                    .negate(inst.curve.p)
            };
            acc = inst.curve.cantor_add(&acc, &p0_term, &mut ops);
            assert!(
                acc.is_identity(),
                "Pade deg-3 pullback divisor sum must equal IDENTITY in Jac(C_3)"
            );
            verified_pades += 1;
            if verified_pades >= 8 {
                break;
            }
        }
        assert!(
            verified_pades >= 4,
            "expected >=4 split Pade residuals, got {verified_pades}"
        );
    }

    #[test]
    fn test_04_split_even_linear_sieve_principal_divisor_identity() {
        // Verify exact principal divisor for the Split-Even sieve family
        // H_t(X) = Y_inf(X) + d_1 + t*(X - X_1) (t != 0):
        // At infty_+: pole of order 1 (P_0); at infty_-: pole of order 4 (-P_0).
        // Therefore [P_1] + sum_{j=1}^4 [Q_j] + 3*[P_0] == IDENTITY in Jac(C_3)(F_p)!
        let inst = ChallengeInstance::generate_general_ordinary(127, 23, 64).expect("inst");
        let mut ops = OpCount::ZERO;
        let em = SplitEvenModel::from_odd_curve(&inst.curve, &mut ops).expect("even");
        let fp = Fp::new(inst.curve.p);
        let qt = QuadTable::new_counted(inst.curve.p, &mut ops);
        let p0_div = inst.curve.point_divisor(em.x0, em.y0).expect("p0");

        let mut pts = Vec::new();
        for x in 0..inst.curve.p {
            if x == em.x0 {
                continue;
            }
            let fx = inst.curve.eval_f(x, &mut ops);
            if let Some(y) = qt.sqrt_opt(fx, &mut ops) {
                if let Some((bx, by)) = em.odd_to_even_point(x, y, &mut ops) {
                    pts.push((x, y, bx, by));
                }
            }
        }
        assert!(pts.len() >= 20);
        let (x1_odd, y1_odd, x1, y1) = pts[0];
        let d1 = fp.sub(y1, em.eval_y_inf(x1, &mut ops), &mut ops);
        let mut tested = 0usize;
        for t in 1..inst.curve.p {
            // Find all even points (bx, by) on Y = Y_inf(X) + d1 + t*(X - x1):
            let mut roots = Vec::new();
            for &(ox, oy, bx, by) in &pts[1..] {
                let h = fp.add(
                    fp.add(em.eval_y_inf(bx, &mut ops), d1, &mut ops),
                    fp.mul(t, fp.sub(bx, x1, &mut ops), &mut ops),
                    &mut ops,
                );
                if h == by {
                    roots.push((ox, oy));
                } else if h == fp.neg(by, &mut ops) {
                    roots.push((ox, fp.neg(oy, &mut ops)));
                }
            }
            if roots.len() == 4 {
                let mut acc = inst.curve.point_divisor(x1_odd, y1_odd).expect("p1");
                for &(ox, oy) in &roots {
                    let qd = inst.curve.point_divisor(ox, oy).expect("q");
                    acc = inst.curve.cantor_add(&acc, &qd, &mut ops);
                }
                let three_p0 = inst.curve.scalar_mul(&p0_div, 3, &mut ops);
                acc = inst.curve.cantor_add(&acc, &three_p0, &mut ops);
                assert!(
                    acc.is_identity(),
                    "Split-even linear sieve relation must satisfy [P_1]+sum[Q_j]+3*[P_0]==0"
                );
                tested += 1;
                if tested >= 4 {
                    break;
                }
            }
        }
        assert!(tested >= 1, "expected >=1 split quartic residual in sweep");
    }

    #[test]
    fn test_05_remainder_tree_oracle_exactness() {
        let p = 257u64;
        let mut setup_ops = OpCount::ZERO;
        let qt = QuadTable::new_counted(p, &mut setup_ops);
        let zctx = ZeroCzCubicCtx::new_counted(p, &qt, &mut setup_ops);
        let fp = Fp::new(p);
        let fb_xs: Vec<u32> = (1..=35).collect();
        let oracle = RemainderTreeOracle::build_counted(p, &fb_xs, &mut setup_ops);
        assert!(setup_ops.fpm() > 0);

        let mut rng = Rng64::new(0x5555_0005);
        let mut cands = Vec::new();
        let mut expected = Vec::new();
        for i in 0..32usize {
            let (u, exp_kind) = match i % 5 {
                0 => {
                    let r1 = fb_xs[i % 10] as u64;
                    let r2 = fb_xs[10 + (i % 10)] as u64;
                    let r3 = fb_xs[20 + (i % 10)] as u64;
                    let mut op = OpCount::ZERO;
                    let u2 = fp.neg(fp.add(fp.add(r1, r2, &mut op), r3, &mut op), &mut op);
                    let u1 = fp.add(
                        fp.add(fp.mul(r1, r2, &mut op), fp.mul(r1, r3, &mut op), &mut op),
                        fp.mul(r2, r3, &mut op),
                        &mut op,
                    );
                    let u0 = fp.neg(fp.mul(fp.mul(r1, r2, &mut op), r3, &mut op), &mut op);
                    ([u0, u1, u2], 0u8)
                }
                1 => {
                    let r1 = fb_xs[i % 15] as u64;
                    let r2 = fb_xs[15 + (i % 15)] as u64;
                    let lp = 100 + (i as u64);
                    let mut op = OpCount::ZERO;
                    let u2 = fp.neg(fp.add(fp.add(r1, r2, &mut op), lp, &mut op), &mut op);
                    let u1 = fp.add(
                        fp.add(fp.mul(r1, r2, &mut op), fp.mul(r1, lp, &mut op), &mut op),
                        fp.mul(r2, lp, &mut op),
                        &mut op,
                    );
                    let u0 = fp.neg(fp.mul(fp.mul(r1, r2, &mut op), lp, &mut op), &mut op);
                    ([u0, u1, u2], 1u8)
                }
                2 => {
                    let r1 = fb_xs[i % 30] as u64;
                    let lp1 = 80 + (i as u64);
                    let lp2 = 160 + (i as u64);
                    let mut op = OpCount::ZERO;
                    let u2 = fp.neg(fp.add(fp.add(r1, lp1, &mut op), lp2, &mut op), &mut op);
                    let u1 = fp.add(
                        fp.add(fp.mul(r1, lp1, &mut op), fp.mul(r1, lp2, &mut op), &mut op),
                        fp.mul(lp1, lp2, &mut op),
                        &mut op,
                    );
                    let u0 = fp.neg(fp.mul(fp.mul(r1, lp1, &mut op), lp2, &mut op), &mut op);
                    ([u0, u1, u2], 2u8)
                }
                3 => {
                    let r1 = fb_xs[i % 30] as u64;
                    let mut q0 = 3u64;
                    let mut op = OpCount::ZERO;
                    while qt.legendre(
                        fp.neg(fp.dbl(fp.dbl(q0, &mut op), &mut op), &mut op),
                        &mut op,
                    ) != -1
                    {
                        q0 += 1;
                    }
                    let u2 = fp.neg(r1, &mut op);
                    let u1 = q0;
                    let u0 = fp.neg(fp.mul(r1, q0, &mut op), &mut op);
                    ([u0, u1, u2], 3u8)
                }
                _ => {
                    let a = 90 + rng.gen_range_u64(30);
                    let b = 130 + rng.gen_range_u64(30);
                    let c = 170 + rng.gen_range_u64(30);
                    let mut op = OpCount::ZERO;
                    let u2 = fp.neg(fp.add(fp.add(a, b, &mut op), c, &mut op), &mut op);
                    let u1 = fp.add(
                        fp.add(fp.mul(a, b, &mut op), fp.mul(a, c, &mut op), &mut op),
                        fp.mul(b, c, &mut op),
                        &mut op,
                    );
                    let u0 = fp.neg(fp.mul(fp.mul(a, b, &mut op), c, &mut op), &mut op);
                    ([u0, u1, u2], 4u8)
                }
            };
            cands.push((3u8, u));
            expected.push(exp_kind);
        }

        let mut split_ops = OpCount::ZERO;
        let classes = oracle.classify_batch(&cands, &qt, &zctx, true, &mut split_ops);
        assert_eq!(classes.len(), cands.len());
        for (i, (cls, &ek)) in classes.iter().zip(expected.iter()).enumerate() {
            match (ek, cls) {
                (0, BatchSmoothClass::Smooth0Lp { fb_roots }) => assert_eq!(fb_roots.len(), 3),
                (1, BatchSmoothClass::Deg1OneLp { fb_roots, .. }) => assert_eq!(fb_roots.len(), 2),
                (2, BatchSmoothClass::Deg1TwoLp { .. }) => {}
                (3, BatchSmoothClass::QuadOneLp { .. }) => {}
                (4, BatchSmoothClass::Reject) => {}
                _ => panic!("mismatch at idx {i}: expected kind {ek}, got {cls:?}"),
            }
        }
    }

    #[test]
    fn test_06_frozen_r1_baselines_e2e() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 41, 64).expect("inst");
        for method in [
            SolverMethod::FrozenR1Cantor2Lp { c_base: 1.0 },
            SolverMethod::FrozenR1ZeroCzBatchWalk { c_base: 1.0 },
            SolverMethod::FrozenR1OddPencilSieve { c_base: 1.0 },
        ] {
            let rec = solve(&inst.curve, &inst.d1, &inst.d2, Some(inst.r), 77, method);
            assert!(
                rec.verified,
                "{} failed: {:?}",
                rec.method, rec.rejected_reason
            );
            assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
            assert!(rec.fb_over_sqrt_r < 1.0);
        }
    }

    #[test]
    fn test_07_r2_l1_split_even_pade_sieve_and_norm_e2e() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 43, 64).expect("inst");
        for method in [
            SolverMethod::R2L1SplitEvenPadeSieve {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
            SolverMethod::R2L1PadeDeg3Norm {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        ] {
            let rec = solve(&inst.curve, &inst.d1, &inst.d2, Some(inst.r), 88, method);
            assert!(
                rec.verified,
                "{} failed: {:?}",
                rec.method, rec.rejected_reason
            );
            assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
        }
    }

    #[test]
    fn test_08_r2_l2_remainder_tree_batch_e2e() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 47, 64).expect("inst");
        let rec = solve(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            Some(inst.r),
            91,
            SolverMethod::R2L2RemainderTreeBatch {
                c_base: 1.0,
                batch_m: 32,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        );
        assert!(rec.verified, "R2-L2 failed: {:?}", rec.rejected_reason);
        assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
    }

    #[test]
    fn test_09_r2_l3a_gray_code_sliding_window_sieve_e2e() {
        let inst = ChallengeInstance::generate_general_ordinary(257, 53, 64).expect("inst");
        let rec = solve(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            Some(inst.r),
            101,
            SolverMethod::R2L3GrayCodeSieve {
                c_base: 1.0,
                la: LaVariant::Bounded2Core { d_cap: 3 },
            },
        );
        assert!(rec.verified, "R2-L3a failed: {:?}", rec.rejected_reason);
        assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
    }

    #[test]
    fn test_10_r2_l3b_plane_quartic_diem_2lp_collinearity_and_la() {
        let mut fermat = [0u64; 15];
        fermat[0] = 1;
        fermat[10] = 1;
        fermat[14] = 1;
        assert!(PlaneQuartic::new_general_smooth(127, fermat).is_err());

        let q = PlaneQuartic::generate_general(127, 77).expect("smooth plane quartic");
        let rec = run_diem_plane_quartic_2lp(
            &q,
            2.6,
            LaVariant::Bounded2Core { d_cap: 3 },
            1_000_003,
            77,
        );
        assert!(rec.la_solved, "plane quartic Diem 2LP LA must solve");
        assert!(rec.relations_collected >= rec.fb_size);
        assert!(rec.all_sections_verified_collinear);
    }

    #[test]
    fn test_11_r2_l4a_bounded_2core_contraction_dcap_sweep() {
        let inst = ChallengeInstance::generate_general_ordinary(257, 59, 64).expect("inst");
        let rec_imp = solve(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            Some(inst.r),
            121,
            SolverMethod::R2L3GrayCodeSieve {
                c_base: 1.0,
                la: LaVariant::Implicit2Core,
            },
        );
        assert!(rec_imp.verified);
        for d_cap in [2usize, 3, 4] {
            let rec = solve(
                &inst.curve,
                &inst.d1,
                &inst.d2,
                Some(inst.r),
                121,
                SolverMethod::R2L3GrayCodeSieve {
                    c_base: 1.0,
                    la: LaVariant::Bounded2Core { d_cap },
                },
            );
            assert!(rec.verified, "Bounded2Core d_cap={d_cap} failed");
            assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
            assert!(rec.la_stats.active_cols <= rec_imp.la_stats.active_cols + 4);
        }
    }

    #[test]
    fn test_12_r2_l4b_order_free_crt_e2e() {
        // Supply r_or_none = None! Solver must recover exact subgroup order r = ord(D_1)
        // from integer relation lattices via multi-prime CRT Wiedemann, then solve mod r.
        let inst = ChallengeInstance::generate_general_ordinary(127, 67, 64).expect("inst");
        let rec = solve(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            None,
            131,
            SolverMethod::R2L4OrderFreeCrt { c_base: 0.8 },
        );
        assert!(
            rec.verified,
            "Order-Free CRT HECDLP failed: {:?}",
            rec.rejected_reason
        );
        assert_eq!(rec.r_supplied, None);
        assert_eq!(rec.r_recovered_order_free, Some(inst.r));
        assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
        assert!(rec.la_stats.crt_primes_used >= 2);
    }

    #[test]
    fn test_13_negative_controls_and_input_validation() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 71, 64).expect("inst");
        let method = SolverMethod::R2L3GrayCodeSieve {
            c_base: 1.0,
            la: LaVariant::Bounded2Core { d_cap: 3 },
        };
        let mut bad_d2 = inst.d2;
        bad_d2.v[0] = (bad_d2.v[0] + 1) % inst.curve.p;
        let r1 = solve(&inst.curve, &inst.d1, &bad_d2, Some(inst.r), 5, method);
        assert!(!r1.verified);
        assert_eq!(r1.rejected_reason, Some("invalid_mumford_divisor"));

        let r2 = solve(
            &inst.curve,
            &MumfordDiv3::IDENTITY,
            &inst.d2,
            Some(inst.r),
            5,
            method,
        );
        assert!(!r2.verified);
        assert_eq!(r2.rejected_reason, Some("identity_generator"));

        let r3 = solve(&inst.curve, &inst.d1, &inst.d2, None, 5, method);
        assert!(!r3.verified);
        assert_eq!(
            r3.rejected_reason,
            Some("order_required_for_non_order_free_arm")
        );

        let r4 = solve(&inst.curve, &inst.d1, &inst.d2, Some(inst.r + 2), 5, method);
        assert!(!r4.verified);
        assert_eq!(r4.rejected_reason, Some("generator_not_in_r_subgroup"));
    }

    #[test]
    fn test_14_deterministic_bitwise_replay() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 83, 64).expect("inst");
        let m = SolverMethod::R2L1SplitEvenPadeSieve {
            c_base: 1.0,
            la: LaVariant::Bounded2Core { d_cap: 3 },
        };
        let a = solve(&inst.curve, &inst.d1, &inst.d2, Some(inst.r), 999, m);
        let b = solve(&inst.curve, &inst.d1, &inst.d2, Some(inst.r), 999, m);
        assert!(a.verified && b.verified);
        assert_eq!(a.recovered_d, b.recovered_d);
        assert_eq!(a.total_ops, b.total_ops);
        assert_eq!(a.setup_ops, b.setup_ops);
        assert_eq!(a.split_ops, b.split_ops);
        assert_eq!(a.la_ops, b.la_ops);
        assert_eq!(a.relations_collected, b.relations_collected);
    }

    #[test]
    fn test_15_aa_control_paired_seeds() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 89, 64).expect("inst");
        let m = SolverMethod::R2L3GrayCodeSieve {
            c_base: 1.0,
            la: LaVariant::Bounded2Core { d_cap: 3 },
        };
        let mut s1 = 0u64;
        let mut s2 = 0u64;
        for seed in 1..=4u64 {
            let a = solve(&inst.curve, &inst.d1, &inst.d2, Some(inst.r), seed, m);
            let b = solve(&inst.curve, &inst.d1, &inst.d2, Some(inst.r), seed, m);
            assert!(a.verified && b.verified);
            s1 += a.total_fpm();
            s2 += b.total_fpm();
        }
        assert_eq!(s1, s2, "identical A/A arms must match identically");
    }
}

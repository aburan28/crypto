//! Round-4 Pure Index Calculus Frontier at Genus 3 (`g = 3`) on strictly general ordinary
//! non-special curves (`j != 0, 1728`, `Aut(C_3) = {+-1}` / `Aut(Q_4) = {id}`, Cartier-Manin /
//! Hasse-Witt rank `= 3`, non-anomalous, high embedding degree `k > 12`).
//!
//! 100% pure zero-dependency Rust (`edition = "2021"`). Strictly Pure Index Calculus (IC-vs-IC)
//! against Frozen Round-3 PR `#7587` champions.

pub mod block_wiedemann;
pub mod block_wiedemann_b8;
pub mod curve;
pub mod field;
pub mod linalg;
pub mod ntt;
pub mod plane_quartic;
pub mod plane_quartic_pencil;
pub mod quartic_ic;
pub mod quartic_jac;
pub mod r4_bigray_sieve;
pub mod r4_pellet_ntt;
pub mod sge;
pub mod solvers;
pub mod split_even_gray;
pub mod splitting;

/// Ordinary least-squares log2-log2 scaling slope `(beta, R^2)` of `y` vs `x`.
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
    for (&x, &y) in lx.iter().zip(ly.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    if sxx <= 0.0 {
        return (0.0, 0.0);
    }
    let beta = sxy / sxx;
    let r2 = if syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        1.0
    };
    (beta, r2)
}

#[cfg(test)]
mod tests {
    use crate::block_wiedemann_b8::solve_sge_block_wiedemann_full;
    use crate::curve::{
        validate_elliptic_non_special, ChallengeInstance, Genus3Curve, MumfordDiv3,
    };
    use crate::field::{
        add_mod_u128, jacobi_symbol_u64, mul_mod_u128, Fp, OpCount, QuadTable, Rng64,
    };
    use crate::linalg::{LaVariant, SparseRow};
    use crate::plane_quartic::PlaneQuartic;
    use crate::quartic_ic::{solve_quartic_dlp, QuarticChallengeInstance, QuarticSolverMethod};
    use crate::quartic_jac::QuarticJacobian3;
    use crate::r4_bigray_sieve::{
        collect_bigray_split_even_relations, solve_r4_hyperelliptic_stack,
        solve_r4_order_free_multi_target, BiGrayEvenFb,
    };
    use crate::r4_pellet_ntt::{
        benchmark_pellet_prefilter, benchmark_scaled_ntt_crossover, check_ntt_divrem_exact,
        quad_pellet_jacobi,
    };
    use crate::sge::{
        sge_backsubstitute_mod_r, sge_compress_mod_r, sge_compress_over_z, z_core_to_mod_r,
    };
    use crate::solvers::{solve, SolverMethod};

    #[test]
    fn test_01_programmatic_curve_rejection_guards() {
        // Elliptic exclusions (j=0, j=1728, singular, supersingular, anomalous, low-k):
        assert!(validate_elliptic_non_special(1031, 0, 7, Some(1021)).is_err());
        assert!(validate_elliptic_non_special(1031, 5, 0, Some(1021)).is_err());
        assert!(validate_elliptic_non_special(1031, 1028, 2, Some(1021)).is_err());
        assert!(validate_elliptic_non_special(1031, 1, 2, Some(1032)).is_err());
        assert!(validate_elliptic_non_special(1031, 1, 2, Some(1031)).is_err());
        assert!(validate_elliptic_non_special(1031, 1, 2, Some(103)).is_err());

        // Genus-3 hyperelliptic exclusions (isotrivial x^7+a, x^7+ax, extra involution, singular):
        assert!(Genus3Curve::new_general_ordinary(127, [5, 0, 0, 0, 0, 0, 0, 1]).is_err());
        assert!(Genus3Curve::new_general_ordinary(127, [0, 5, 0, 0, 0, 0, 0, 1]).is_err());
        assert!(Genus3Curve::new_general_ordinary(127, [0, 3, 0, 7, 0, 11, 0, 1]).is_err());
        assert!(Genus3Curve::new_general_ordinary(127, [0, 0, 3, 5, 7, 11, 13, 1]).is_err());

        // Plane quartic exclusions (Fermat X^4+Y^4+Z^4):
        let mut fermat = [0u64; 15];
        fermat[0] = 1;
        fermat[10] = 1;
        fermat[14] = 1;
        assert!(PlaneQuartic::new_general_smooth(127, fermat).is_err());
    }

    #[test]
    fn test_02_r4_l1a_pellet_stickelberger_parity_and_prefilter() {
        // Verify zero-fmul Jacobi symbol on deg 2:
        let fp = Fp::new(1031);
        let mut ops = OpCount::ZERO;
        let qt = QuadTable::new_counted(1031, &mut ops);
        for b in 0..30u64 {
            for c in 1..15u64 {
                let mut o = OpCount::ZERO;
                let mut dummy = OpCount::ZERO;
                let j = quad_pellet_jacobi(fp, b, c, &mut o);
                let disc = (b * b + 1031 * 4 - 4 * c) % 1031;
                assert_eq!(j, qt.legendre(disc, &mut dummy));
                assert_eq!(o.fmul, 0, "deg 2 Pellet must use 0 fmul (only 1 fsqr!)");
                assert_eq!(o.finv, 0);
            }
        }
        assert_eq!(jacobi_symbol_u64(0, 1031), 0);

        // Verify 100% parity and ~50% kill rate on degree-3 cubics:
        let pt = benchmark_pellet_prefilter(16381, 600, 42);
        assert_eq!(pt.parity_matches, pt.candidates);
        assert!(
            pt.pellet_kill_rate > 0.42 && pt.pellet_kill_rate < 0.58,
            "Pellet kill rate should be ~50%, got {:.3}",
            pt.pellet_kill_rate
        );
        assert!(
            pt.speedup_pellet_over_r3_zerocz > 1.0,
            "Pellet-Jacobi should beat Euler-criterion R3 Zero-CZ at p=16381 (got {:.3}x)",
            pt.speedup_pellet_over_r3_zerocz
        );
    }

    #[test]
    fn test_03_r4_l1b_scaled_ntt_crossover_and_exactness() {
        let (ntt_fpm, kar_fpm) = check_ntt_divrem_exact(16381, 2048, 1024, 99);
        assert!(
            ntt_fpm < kar_fpm,
            "NTT divrem ({ntt_fpm}) should beat Karatsuba ({kar_fpm}) at deg 2048/1024"
        );
        let pt = benchmark_scaled_ntt_crossover(16381, 1024, 256, 77);
        assert_eq!(pt.parity_matches, pt.parity_total);
    }

    #[test]
    fn test_04_r4_l2_quartic_hasse_witt_and_khuri_makdisi_group_axioms() {
        let q = PlaneQuartic::generate_general(73, 7001).expect("smooth quartic p=73");
        let jac = QuarticJacobian3::new(&q).expect("ordinary QuarticJacobian3");
        assert_ne!(jac.hw_det_mod_p, 0, "must be ordinary p-rank 3");

        let mut ops = OpCount::ZERO;
        let pts = q.find_factor_base_points(20, &mut ops);
        let a = jac.point_div(pts[0], &mut ops);
        let b = jac.point_div(pts[1], &mut ops);
        let c = jac.point_div(pts[2], &mut ops);

        assert!(jac.is_zero(&jac.zero_div, &mut ops));
        assert!(!jac.is_zero(&a, &mut ops));

        // Identity & inverse:
        let a0 = jac.add(&a, &jac.zero_div, &mut ops);
        assert!(jac.equal(&a0, &a, &mut ops), "A + 0 != A");
        let neg_a = jac.neg(&a, &mut ops);
        let a_na = jac.add(&a, &neg_a, &mut ops);
        assert!(jac.is_zero(&a_na, &mut ops), "A + (-A) != 0");

        // Commutativity:
        let ab = jac.add(&a, &b, &mut ops);
        let ba = jac.add(&b, &a, &mut ops);
        assert!(jac.equal(&ab, &ba, &mut ops), "A + B != B + A");

        // Associativity:
        let ab_c = jac.add(&ab, &c, &mut ops);
        let bc = jac.add(&b, &c, &mut ops);
        let a_bc = jac.add(&a, &bc, &mut ops);
        assert!(
            jac.equal(&ab_c, &a_bc, &mut ops),
            "(A + B) + C != A + (B + C)"
        );

        // Exact geometric collinearity check: any 4 collinear points sum to `kappa_div`!
        let qt = QuadTable::new_counted(73, &mut ops);
        let mut checked_lines = 0usize;
        for i in 0..8 {
            for j in (i + 1)..12 {
                if let Some((r1, r2)) = q.intersect_line_2pts(pts[i], pts[j], &qt, &mut ops) {
                    if r1 != pts[i] && r1 != pts[j] && r2 != pts[i] && r2 != pts[j] && r1 != r2 {
                        let s12 = jac.add(
                            &jac.point_div(pts[i], &mut ops),
                            &jac.point_div(pts[j], &mut ops),
                            &mut ops,
                        );
                        let s34 = jac.add(
                            &jac.point_div(r1, &mut ops),
                            &jac.point_div(r2, &mut ops),
                            &mut ops,
                        );
                        let sum4 = jac.add(&s12, &s34, &mut ops);
                        assert!(
                            jac.equal(&sum4, &jac.kappa_div, &mut ops),
                            "4 collinear points must sum to kappa in Jac(Q_4)!"
                        );
                        checked_lines += 1;
                        if checked_lines >= 3 {
                            break;
                        }
                    }
                }
            }
            if checked_lines >= 3 {
                break;
            }
        }
        assert!(checked_lines >= 1);
    }

    #[test]
    fn test_05_r4_l2_live_coordinate_only_quartic_dlp_e2e() {
        let inst = QuarticChallengeInstance::generate_ordinary(73, 7100, 30)
            .expect("certified ordinary plane quartic challenge at p=73");
        for method in [
            QuarticSolverMethod::FrozenR3Diem2Lp,
            QuarticSolverMethod::R4L2aPointedLinePencil,
            QuarticSolverMethod::R4L2bConic3AnchorPencil,
        ] {
            let rec = solve_quartic_dlp(&inst.jac, &inst.d1, &inst.d2, inst.r, 42, method);
            assert!(
                rec.verified,
                "{} failed: {:?}",
                rec.method, rec.rejected_reason
            );
            assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
            assert!(rec.all_sections_verified);
        }
    }

    #[test]
    fn test_06_r4_l3a_bigray_split_even_principal_divisor_identity() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 42, 64).expect("inst");
        let mut ops = OpCount::ZERO;
        let qt = QuadTable::new_counted(inst.curve.p, &mut ops);
        let efb = BiGrayEvenFb::build(&inst.curve, 1.0, &qt, &mut ops).expect("efb");
        let harvest = collect_bigray_split_even_relations(&inst.curve, &efb, &qt, 40, &mut ops);
        assert!(!harvest.rels.is_empty());

        // Check every 0LP relation satisfies sum_i c_i * [P_i] == IDENTITY directly in Jac(C_3)!
        let mut checked_0lp = 0usize;
        for rel in &harvest.rels {
            if rel.nlp != 0 {
                continue;
            }
            let mut acc = MumfordDiv3::IDENTITY;
            for &(col, s) in &rel.fb {
                let x = efb.odd_fb.xs[col as usize];
                let y = efb.odd_fb.ys[col as usize];
                let pt = inst.curve.point_divisor(x, y).expect("pt");
                let term = if s >= 0 {
                    inst.curve.scalar_mul(&pt, s as u128, &mut ops)
                } else {
                    inst.curve
                        .scalar_mul(&pt, s.unsigned_abs() as u128, &mut ops)
                        .negate(inst.curve.p)
                };
                acc = inst.curve.cantor_add(&acc, &term, &mut ops);
            }
            assert!(
                acc.is_identity(),
                "2D Bi-Gray Split-Even relation violated Jac(C_3) identity: {rel:?}"
            );
            checked_0lp += 1;
            if checked_0lp >= 12 {
                break;
            }
        }
        assert!(
            checked_0lp >= 1,
            "expected at least one 0LP relation at p=127"
        );
    }

    #[test]
    fn test_07_r4_l3a_bigray_split_even_e2e_dlp() {
        for &p in &[127u64, 257] {
            let inst = ChallengeInstance::generate_general_ordinary(p, 55, 64).expect("inst");
            let (rec, _) = solve_r4_hyperelliptic_stack(
                &inst.curve,
                &inst.d1,
                &inst.d2,
                inst.r,
                19,
                1.0,
                true,
                false,
                false,
            );
            assert!(
                rec.verified,
                "R4-L3a BiGraySplitEven failed at p={p}: {:?}",
                rec.rejected_reason
            );
            assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
        }
    }

    #[test]
    fn test_08_r4_l3b_markowitz_sge_exactness_mod_r_and_over_z() {
        let r = 1_000_000_007u128;
        let ncols = 40usize;
        let mut rng = Rng64::new(0x56E0_1122);
        let truth: Vec<u128> = (0..ncols).map(|_| rng.gen_nonzero_u128(r)).collect();

        // Build sparse system with many weight-2/weight-3 unimodular +-1 rows + dense core:
        let mut rows: Vec<SparseRow> = Vec::new();
        for c in 15..ncols {
            let c_prev = (c - 1) as u32;
            let c_prev2 = (c - 15) as u32;
            let rhs = add_mod_u128(
                add_mod_u128(truth[c], truth[c_prev as usize], r),
                r - truth[c_prev2 as usize],
                r,
            );
            rows.push((vec![(c_prev2, r - 1), (c_prev, 1), (c as u32, 1)], rhs));
        }
        for _ in 0..35 {
            let mut t = Vec::new();
            let mut rhs = 0u128;
            for _ in 0..4 {
                let c = rng.gen_range_u64(15) as u32;
                let v = if (rng.next_u64() & 1) == 0 { 1 } else { r - 1 };
                t.push((c, v));
                rhs = add_mod_u128(rhs, mul_mod_u128(v, truth[c as usize], r), r);
            }
            rows.push((t, rhs));
        }

        let mut ops = OpCount::ZERO;
        let comp = sge_compress_mod_r(&rows, ncols, &[], r, 3, 4, &mut ops);
        assert!(
            comp.n_core < ncols,
            "SGE must compress active columns: {} -> {}",
            ncols,
            comp.n_core
        );
        let x_core: Vec<u128> = comp
            .core_to_orig
            .iter()
            .map(|&c| truth[c as usize])
            .collect();
        let x_full = sge_backsubstitute_mod_r(&comp, &x_core, r, &mut ops);
        assert_eq!(x_full, truth);

        // Also test unimodular Z-SGE compression:
        let z_rows: Vec<Vec<(u32, i64)>> = vec![
            vec![(0, 1), (1, -1)],
            vec![(1, 1), (2, -1)],
            vec![(2, 1), (3, -2)],
            vec![(0, 2), (3, -1)],
        ];
        let zc = sge_compress_over_z(&z_rows, 4, &[0], 3, 4);
        assert!(zc.n_core <= 4);
        let (mr, nr, _) = z_core_to_mod_r(&zc, 0, r);
        assert!(mr.len() >= nr);
    }

    #[test]
    fn test_09_r4_l4_delayed_reduction_bw_b8_and_b4_full_vector() {
        let r = 1_000_000_007u128;
        // Test BOTH b=8 (n=80 >= 64) and b=4 (n=32 < 64):
        for &ncols in &[32usize, 80usize] {
            let mut rng = Rng64::new(0xB800 + ncols as u64);
            let truth: Vec<u128> = (0..ncols).map(|_| rng.gen_nonzero_u128(r)).collect();
            let mut rows: Vec<SparseRow> = Vec::with_capacity(ncols + 12);
            for i in 0..(ncols + 12) {
                let mut t = Vec::new();
                let mut rhs = 0u128;
                let mut used = Vec::new();
                for _ in 0..5 {
                    let c = ((i + rng.gen_range_u64(ncols as u64) as usize) % ncols) as u32;
                    if used.contains(&c) {
                        continue;
                    }
                    used.push(c);
                    let v = if (rng.next_u64() & 1) == 0 { 1 } else { r - 1 };
                    t.push((c, v));
                    rhs = add_mod_u128(rhs, mul_mod_u128(v, truth[c as usize], r), r);
                }
                rows.push((t, rhs));
            }
            let mut ops = OpCount::ZERO;
            let (sol, tel) = solve_sge_block_wiedemann_full(&rows, ncols, r, 123, &mut ops)
                .expect("delayed-reduction BW must solve");
            assert_eq!(sol, truth);
            if ncols >= 64 {
                assert_eq!(tel.block_width, 8, "N_core >= 64 should use b = 8");
            } else {
                assert_eq!(
                    tel.block_width, 4,
                    "N_core < 64 should adaptively use b = 4"
                );
            }
            assert!(tel.mod_reds_delayed < tel.mod_reds_naive_equiv);
        }
    }

    #[test]
    fn test_10_r4_l4_hyperelliptic_stack_e2e_and_sge_compression() {
        let inst = ChallengeInstance::generate_general_ordinary(257, 33, 64).expect("inst");
        for &(bi_even, bw_b8, sge) in &[
            (false, false, true), // R4-L3b OddGray + SGE + Scalar
            (false, true, true),  // R4-L4a OddGray + SGE + BW-b8
            (true, true, true),   // R4-L4b BiGraySplitEven + SGE + BW-b8
        ] {
            let (rec, tel) = solve_r4_hyperelliptic_stack(
                &inst.curve,
                &inst.d1,
                &inst.d2,
                inst.r,
                77,
                1.0,
                bi_even,
                bw_b8,
                sge,
            );
            assert!(
                rec.verified,
                "{} failed: {:?}",
                rec.method, rec.rejected_reason
            );
            assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
            assert!(
                tel.sge_stats.core_cols <= tel.sge_stats.orig_cols,
                "SGE core should not grow"
            );
        }
    }

    #[test]
    fn test_11_r4_l4c_unimodular_sge_order_free_multi_target_k16() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 44, 64).expect("inst");
        let mut rng = Rng64::new(0x1632_0001);
        let mut ops = OpCount::ZERO;
        let k = 16usize;
        let mut secrets = Vec::with_capacity(k);
        let mut targets = Vec::with_capacity(k);
        for _ in 0..k {
            let s = rng.gen_nonzero_u128(inst.r);
            secrets.push(s);
            targets.push(inst.curve.scalar_mul(&inst.d1, s, &mut ops));
        }
        let rec = solve_r4_order_free_multi_target(&inst.curve, &inst.d1, &targets, 88, 0.8);
        assert_eq!(rec.base.r_recovered, Some(inst.r));
        assert_eq!(rec.base.targets_verified, k);
        for (i, &s) in secrets.iter().enumerate() {
            assert_eq!(rec.base.recovered_ds[i], s);
        }
    }

    #[test]
    fn test_12_frozen_r3_baselines_e2e() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 61, 64).expect("inst");
        for method in [
            SolverMethod::R2L3GrayCodeSieve {
                c_base: 1.0,
                la: LaVariant::SpanningTreeGttd,
            },
            SolverMethod::R3L2aSplitEvenGraySieve {
                c_base: 1.0,
                la: LaVariant::SpanningTreeGttd,
            },
            SolverMethod::R3L4BlockWiedemann {
                c_base: 1.0,
                la: LaVariant::SpanningTreeGttd,
            },
        ] {
            let rec = solve(&inst.curve, &inst.d1, &inst.d2, Some(inst.r), 77, method);
            assert!(
                rec.verified,
                "{} failed: {:?}",
                rec.method, rec.rejected_reason
            );
            assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
        }
    }

    #[test]
    fn test_13_negative_controls_independent_aa_and_bitwise_replay() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 71, 64).expect("inst");
        let mut bad_d2 = inst.d2;
        bad_d2.v[0] = (bad_d2.v[0] + 1) % inst.curve.p;
        assert!(
            !solve_r4_hyperelliptic_stack(
                &inst.curve,
                &inst.d1,
                &bad_d2,
                inst.r,
                5,
                1.0,
                false,
                true,
                true
            )
            .0
            .verified
        );
        assert!(
            !solve_r4_hyperelliptic_stack(
                &inst.curve,
                &MumfordDiv3::IDENTITY,
                &inst.d2,
                inst.r,
                5,
                1.0,
                false,
                true,
                true
            )
            .0
            .verified
        );
        assert!(
            !solve_r4_hyperelliptic_stack(
                &inst.curve,
                &inst.d1,
                &inst.d2,
                inst.r + 2,
                5,
                1.0,
                false,
                true,
                true
            )
            .0
            .verified
        );

        // Bitwise identical-seed deterministic replay:
        let (r1, _) = solve_r4_hyperelliptic_stack(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            999,
            1.0,
            true,
            true,
            true,
        );
        let (r2, _) = solve_r4_hyperelliptic_stack(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            999,
            1.0,
            true,
            true,
            true,
        );
        assert!(r1.verified && r2.verified);
        assert_eq!(r1.recovered_d, r2.recovered_d);
        assert_eq!(r1.total_ops, r2.total_ops);

        // Independent-seed zero-walk A/A check on R4-L4a:
        let (aa1, _) = solve_r4_hyperelliptic_stack(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            1001,
            1.0,
            false,
            true,
            true,
        );
        let (aa2, _) = solve_r4_hyperelliptic_stack(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            2002,
            1.0,
            false,
            true,
            true,
        );
        assert!(aa1.verified && aa2.verified);
        assert_eq!(aa1.recovered_d, aa2.recovered_d);
    }

    #[test]
    fn test_14_p4099_curve_certification_and_r4_l4_solve() {
        let inst = ChallengeInstance::generate_general_ordinary(4099, 101, 64)
            .expect("general ordinary genus-3 curve at p=4099");
        let (rec, tel) = solve_r4_hyperelliptic_stack(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            42,
            1.0,
            false,
            true,
            true,
        );
        assert!(
            rec.verified,
            "R4-L4a failed at p=4099: {:?}",
            rec.rejected_reason
        );
        assert_eq!(rec.recovered_d, Some(inst.planted_scalar_for_assert_only));
        assert_eq!(tel.block_width, 8);
    }
}

#![forbid(unsafe_code)]
//! Round-5 Pure Index Calculus Frontier at Genus 3 (`g = 3`):
//! 100% Zero-Dependency Pure-Rust (`edition = "2021"`) implementation of:
//! - `CompactQuarticJac3`: Pre-Factored Lagrange-RREF Kamal-Khuri-Makdisi Jacobian arithmetic on
//!   ordinary smooth plane quartics `Q_4 / F_p` (`Aut(Q_4) = {id}`, exact `3x3` Hasse-Witt rank `3`)
//!   with signed-`addflip` NAF `scalar_mul` slashing `[d_hat] D_1 == D_2` verification by `15x..30x`;
//! - 6-Rung Live Coordinate-Only Non-Hyperelliptic `Jac(Q_4)(F_p)` DLP Ladder (`p = 73..2053`)
//!   with Pointed-Line `deg 4 -> 3` (`R5-L2a`) and 2-Hit 3-Anchor+Tangent Conic Slope-Bucketing
//!   (`deg 8 -> 4 -> 2` zero-Frobenius Pellet, `R5-L2b`) + zero-walk 2D-pencil target descent;
//! - Sign-Split (`+1 / -1 / +2 / -2 / gen`) Zero-Mul CSR Delayed-Reduction Adaptive `b = 4 / b = 8`
//!   Block Wiedemann (`R5-L3a/b/c`) closing Round 4's `K = 1` scalar gap at `p = 4099`;
//! - Unimodular `+-1` Markowitz `Z`-SGE Order-Free (`r = None`) Multi-Target `K in {1, 4, 16, 32}`.

pub mod block_wiedemann;
pub mod block_wiedemann_b8;
pub mod compact_quartic_jac;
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
pub mod r5_bw_signsplit;
pub mod r5_quartic_solver;
pub mod sge;
pub mod solvers;
pub mod split_even_gray;
pub mod splitting;

#[cfg(test)]
mod tests {
    use crate::compact_quartic_jac::CompactQuarticJac3;
    use crate::curve::{validate_elliptic_non_special, ChallengeInstance, Genus3Curve};
    use crate::field::{Fp, OpCount, QuadTable, Rng64};
    use crate::plane_quartic::PlaneQuartic;
    use crate::quartic_ic::{solve_quartic_dlp, QuarticSolverMethod};
    use crate::quartic_jac::QuarticJacobian3;
    use crate::r4_bigray_sieve::{solve_r4_hyperelliptic_stack, solve_r4_order_free_multi_target};
    use crate::r4_pellet_ntt::benchmark_pellet_prefilter;
    use crate::r5_bw_signsplit::{solve_r5_hyperelliptic_signsplit, SignSplitCsrModR};
    use crate::r5_quartic_solver::{
        generate_compact_quartic_challenge, solve_compact_quartic_dlp, R5QuarticMethod,
    };

    #[test]
    fn test_01_programmatic_curve_rejection_guards() {
        assert!(validate_elliptic_non_special(1031, 0, 7, Some(1021)).is_err());
        assert!(validate_elliptic_non_special(1031, 5, 0, Some(1021)).is_err());
        assert!(validate_elliptic_non_special(1031, 1028, 2, Some(1021)).is_err());
        assert!(validate_elliptic_non_special(1031, 1, 2, Some(1032)).is_err());
        assert!(validate_elliptic_non_special(1031, 1, 2, Some(1031)).is_err());
        assert!(validate_elliptic_non_special(1031, 1, 2, Some(103)).is_err());
        assert!(Genus3Curve::new_general_ordinary(127, [5, 0, 0, 0, 0, 0, 0, 1]).is_err());
        assert!(Genus3Curve::new_general_ordinary(127, [0, 5, 0, 0, 0, 0, 0, 1]).is_err());
        assert!(Genus3Curve::new_general_ordinary(127, [0, 3, 0, 7, 0, 11, 0, 1]).is_err());
        assert!(Genus3Curve::new_general_ordinary(127, [0, 0, 3, 5, 7, 11, 13, 1]).is_err());
        let mut fermat = [0u64; 15];
        fermat[0] = 1;
        fermat[10] = 1;
        fermat[14] = 1;
        assert!(PlaneQuartic::new_general_smooth(127, fermat).is_err());
    }

    #[test]
    fn test_02_compact_quartic_jac3_group_axioms_and_homomorphism_vs_r4() {
        let quartic = PlaneQuartic::generate_general(127, 101).expect("smooth Q_4");
        let jac_r4 = QuarticJacobian3::new(&quartic).expect("R4 QuarticJacobian3");
        let jac_r5 = CompactQuarticJac3::new_with_certified_hw(
            &quartic,
            jac_r4.hw_matrix,
            jac_r4.hw_det_mod_p,
            jac_r4.n1_points,
        )
        .expect("R5 CompactQuarticJac3");

        let mut ops_r4 = OpCount::ZERO;
        let mut ops_r5 = OpCount::ZERO;
        let pts = quartic.find_factor_base_points(12, &mut ops_r5);
        let da = jac_r5.point_div(pts[3], &mut ops_r5);
        let db = jac_r5.point_div(pts[5], &mut ops_r5);
        let dc = jac_r5.point_div(pts[7], &mut ops_r5);
        assert!(jac_r5.is_valid_divisor(&da, &mut ops_r5));
        assert!(jac_r5.is_zero(&jac_r5.sub(&da, &da, &mut ops_r5), &mut ops_r5));
        let ab = jac_r5.add(&da, &db, &mut ops_r5);
        let ba = jac_r5.add(&db, &da, &mut ops_r5);
        assert!(jac_r5.equal(&ab, &ba, &mut ops_r5));
        let lhs = jac_r5.add(&ab, &dc, &mut ops_r5);
        let rhs = jac_r5.add(&da, &jac_r5.add(&db, &dc, &mut ops_r5), &mut ops_r5);
        assert!(jac_r5.equal(&lhs, &rhs, &mut ops_r5));

        let s7 = jac_r5.scalar_mul(&da, 7, &mut ops_r5);
        let s6 = jac_r5.scalar_mul(&da, 6, &mut ops_r5);
        let s13 = jac_r5.scalar_mul(&da, 13, &mut ops_r5);
        assert!(jac_r5.equal(&jac_r5.add(&s7, &s6, &mut ops_r5), &s13, &mut ops_r5));

        let qt = QuadTable::new_counted(127, &mut ops_r5);
        let mut checked_hom = false;
        for i in 0..8 {
            for j in (i + 1)..10 {
                if let Some((r1, r2)) =
                    quartic.intersect_line_2pts(pts[i], pts[j], &qt, &mut ops_r5)
                {
                    if r1 != pts[i] && r1 != pts[j] && r2 != pts[i] && r2 != pts[j] && r1 != r2 {
                        let sum_r5 = jac_r5.add(
                            &jac_r5.add(
                                &jac_r5.point_div(pts[i], &mut ops_r5),
                                &jac_r5.point_div(pts[j], &mut ops_r5),
                                &mut ops_r5,
                            ),
                            &jac_r5.add(
                                &jac_r5.point_div(r1, &mut ops_r5),
                                &jac_r5.point_div(r2, &mut ops_r5),
                                &mut ops_r5,
                            ),
                            &mut ops_r5,
                        );
                        assert!(jac_r5.equal(&sum_r5, &jac_r5.kappa_div, &mut ops_r5));
                        let sum_r4 = jac_r4.add(
                            &jac_r4.add(
                                &jac_r4.point_div(pts[i], &mut ops_r4),
                                &jac_r4.point_div(pts[j], &mut ops_r4),
                                &mut ops_r4,
                            ),
                            &jac_r4.add(
                                &jac_r4.point_div(r1, &mut ops_r4),
                                &jac_r4.point_div(r2, &mut ops_r4),
                                &mut ops_r4,
                            ),
                            &mut ops_r4,
                        );
                        assert!(jac_r4.equal(&sum_r4, &jac_r4.kappa_div, &mut ops_r4));
                        checked_hom = true;
                        break;
                    }
                }
            }
            if checked_hom {
                break;
            }
        }
        assert!(checked_hom);
    }

    #[test]
    fn test_03_compact_quartic_jac3_scalar_mul_speedup_over_r4() {
        let quartic = PlaneQuartic::generate_general(127, 202).expect("Q_4");
        let jac_r4 = QuarticJacobian3::new(&quartic).expect("R4");
        let jac_r5 = CompactQuarticJac3::new_with_certified_hw(
            &quartic,
            jac_r4.hw_matrix,
            jac_r4.hw_det_mod_p,
            jac_r4.n1_points,
        )
        .expect("R5");
        let mut dummy = OpCount::ZERO;
        let pt = quartic.find_factor_base_points(6, &mut dummy)[4];
        let g4 = jac_r4.point_div(pt, &mut dummy);
        let g5 = jac_r5.point_div(pt, &mut dummy);

        let mut ops_r4 = OpCount::ZERO;
        let _ = jac_r4.scalar_mul(&g4, 65537, &mut ops_r4);
        let mut ops_r5 = OpCount::ZERO;
        let _ = jac_r5.scalar_mul(&g5, 65537, &mut ops_r5);
        assert!(
            ops_r4.fpm() >= ops_r5.fpm() * 10,
            "CompactQuarticJac3 scalar_mul must be >= 10x faster than R4: r4={} vs r5={}",
            ops_r4.fpm(),
            ops_r5.fpm()
        );
    }

    #[test]
    fn test_04_live_compact_quartic_dlp_r5_l2a_and_r5_l2b_conic_2hit() {
        let ch = generate_compact_quartic_challenge(127, 17).expect("compact Q_4 challenge");
        let rec_a = solve_compact_quartic_dlp(
            &ch.jac,
            &ch.d1,
            &ch.d2,
            ch.r,
            17,
            R5QuarticMethod::R5L2aPointedLineCompact,
        );
        assert!(rec_a.verified, "R5-L2a failed: {:?}", rec_a.rejected_reason);
        assert_eq!(rec_a.recovered_d, Some(ch.planted_scalar_for_assert_only));

        let rec_b = solve_compact_quartic_dlp(
            &ch.jac,
            &ch.d1,
            &ch.d2,
            ch.r,
            17,
            R5QuarticMethod::R5L2bConic2HitSlopeBucket,
        );
        assert!(rec_b.verified, "R5-L2b failed: {:?}", rec_b.rejected_reason);
        assert_eq!(rec_b.recovered_d, Some(ch.planted_scalar_for_assert_only));
        assert!(rec_b.conic_2hit_relations > 0);
    }

    #[test]
    fn test_05_compact_quartic_head_to_head_vs_r4_on_same_curve() {
        let ch = generate_compact_quartic_challenge(73, 41).expect("p=73 Q_4");
        let jac_r4 = QuarticJacobian3::new(&ch.quartic).expect("R4 jac");
        let mut ops = OpCount::ZERO;
        let pts = ch.quartic.find_factor_base_points(8, &mut ops);
        let mut d1_r4_opt = None;
        for &pt in &pts {
            let b4 = jac_r4.point_div(pt, &mut ops);
            let cand = jac_r4.scalar_mul(&b4, ch.group_order_mult / ch.r, &mut ops);
            if !jac_r4.is_zero(&cand, &mut ops)
                && jac_r4.is_zero(&jac_r4.scalar_mul(&cand, ch.r, &mut ops), &mut ops)
            {
                d1_r4_opt = Some(cand);
                break;
            }
        }
        let d1_r4 = d1_r4_opt.expect("R4 generator");
        let d2_r4 = jac_r4.scalar_mul(&d1_r4, ch.planted_scalar_for_assert_only, &mut ops);

        let rec_r4 = solve_quartic_dlp(
            &jac_r4,
            &d1_r4,
            &d2_r4,
            ch.r,
            41,
            QuarticSolverMethod::R4L2aPointedLinePencil,
        );
        let rec_r5 = solve_compact_quartic_dlp(
            &ch.jac,
            &ch.d1,
            &ch.d2,
            ch.r,
            41,
            R5QuarticMethod::R5L2aPointedLineCompact,
        );
        assert!(rec_r4.verified && rec_r5.verified);
        assert_eq!(rec_r4.recovered_d, rec_r5.recovered_d);
        assert!(
            rec_r4.verify_ops.fpm() >= rec_r5.verify_ops.fpm() * 10,
            "R5 verify must be >= 10x faster than R4: r4={} vs r5={}",
            rec_r4.verify_ops.fpm(),
            rec_r5.verify_ops.fpm()
        );
    }

    #[test]
    fn test_06_live_compact_quartic_dlp_at_p521() {
        let ch = generate_compact_quartic_challenge(521, 9).expect("p=521 Q_4");
        let rec = solve_compact_quartic_dlp(
            &ch.jac,
            &ch.d1,
            &ch.d2,
            ch.r,
            9,
            R5QuarticMethod::R5L2aPointedLineCompact,
        );
        assert!(
            rec.verified,
            "p=521 compact Q_4 failed: {:?}",
            rec.rejected_reason
        );
        assert_eq!(rec.recovered_d, Some(ch.planted_scalar_for_assert_only));
        assert!(
            rec.verify_ops.fpm() < 800_000,
            "p=521 compact verify should be < 800k FPM, got {}",
            rec.verify_ops.fpm()
        );
    }

    #[test]
    fn test_07_signsplit_csr_zero_mul_exactness_mod_r() {
        let r = 1_000_000_007u128;
        let rows = vec![
            (vec![(0u32, 1u128), (1, r - 1), (2, 2), (3, r - 2)], 0u128),
            (vec![(0, 7), (2, r - 1), (3, 1)], 0),
        ];
        let csr = SignSplitCsrModR::from_sparse_rows(&rows, 4, r);
        assert_eq!(csr.nnz_unit, 4);
        assert_eq!(csr.nnz_two, 2);
        assert_eq!(csr.nnz_gen, 1);
        let v = [[11u128, 13], [17, 19], [23, 29], [31, 37]];
        let mut out = [[0u128; 2]; 2];
        let mut ops = OpCount::ZERO;
        let (mut md, mut mn) = (0u64, 0u64);
        csr.spmv_block_delayed(&v, &mut out, r, &mut ops, &mut md, &mut mn);
        assert_eq!(ops.fmul, 2);
        assert_eq!(out[0][0], r - 22);
        assert_eq!(out[1][0], 85);
    }

    #[test]
    fn test_08_r5_signsplit_bw_b4_and_b8_e2e_hyperelliptic() {
        let inst = ChallengeInstance::generate_general_ordinary(521, 15, 64).expect("p=521");
        let (rec4, tel4) = solve_r5_hyperelliptic_signsplit(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            15,
            1.0,
            false,
            9999,
            "R5-L3a-BW4",
        );
        assert!(rec4.verified, "R5-L3a failed: {:?}", rec4.rejected_reason);
        assert_eq!(rec4.recovered_d, Some(inst.planted_scalar_for_assert_only));
        assert!(tel4.zero_mul_entry_frac > 0.40);

        let (rec8, tel8) = solve_r5_hyperelliptic_signsplit(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            15,
            1.0,
            true,
            64,
            "R5-L3c-BiGray-BW8",
        );
        assert!(rec8.verified, "R5-L3c failed: {:?}", rec8.rejected_reason);
        assert_eq!(rec8.recovered_d, Some(inst.planted_scalar_for_assert_only));
        assert!(tel8.bw.mod_reds_delayed < tel8.bw.mod_reds_naive_equiv);
    }

    #[test]
    fn test_09_r5_signsplit_p4099_beats_r4_bw_b8() {
        let inst = ChallengeInstance::generate_general_ordinary(4099, 10, 64).expect("p=4099");
        let (r4_bw, _) = solve_r4_hyperelliptic_stack(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            10,
            1.0,
            false,
            true,
            true,
        );
        let (r5_bw, tel5) = solve_r5_hyperelliptic_signsplit(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            10,
            1.0,
            false,
            64,
            "R5-L3b-SignSplit-BW8",
        );
        assert!(r4_bw.verified && r5_bw.verified);
        assert_eq!(r4_bw.recovered_d, Some(inst.planted_scalar_for_assert_only));
        assert_eq!(r5_bw.recovered_d, Some(inst.planted_scalar_for_assert_only));
        assert_eq!(tel5.bw.block_width, 8);
        assert!(
            r5_bw.total_ops.fpm() < r4_bw.total_ops.fpm(),
            "R5 SignSplit b=8 ({}) must beat R4 b=8 ({}) at p=4099",
            r5_bw.total_ops.fpm(),
            r4_bw.total_ops.fpm()
        );
    }

    #[test]
    fn test_10_order_free_unimodular_sge_multi_target_k32() {
        let inst = ChallengeInstance::generate_general_ordinary(127, 21, 64).expect("p=127");
        let mut rng = Rng64::new(0x3232);
        let mut ops = OpCount::ZERO;
        let targets: Vec<_> = (0..32)
            .map(|_| {
                let d = rng.gen_nonzero_u128(inst.r);
                inst.curve.scalar_mul(&inst.d1, d, &mut ops)
            })
            .collect();
        let rec = solve_r4_order_free_multi_target(&inst.curve, &inst.d1, &targets, 21, 0.8);
        assert_eq!(rec.base.r_recovered, Some(inst.r));
        assert_eq!(rec.base.targets_verified, 32);
        assert!(rec.z_sge_stats.core_cols < rec.z_sge_stats.orig_cols);
    }

    #[test]
    fn test_11_pellet_stickelberger_parity() {
        let sw = benchmark_pellet_prefilter(2053, 250, 77);
        assert_eq!(sw.parity_matches, 250);
        assert!(sw.pellet_kill_rate > 0.40 && sw.pellet_kill_rate < 0.60);
    }

    #[test]
    fn test_12_negative_controls_and_bitwise_replay() {
        let inst = ChallengeInstance::generate_general_ordinary(257, 77, 64).expect("p=257");
        let (r1, _) = solve_r5_hyperelliptic_signsplit(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            77,
            1.0,
            false,
            64,
            "replay",
        );
        let (r2, _) = solve_r5_hyperelliptic_signsplit(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            77,
            1.0,
            false,
            64,
            "replay",
        );
        assert!(r1.verified && r2.verified);
        assert_eq!(r1.total_ops, r2.total_ops);
        assert_eq!(r1.recovered_d, r2.recovered_d);

        let (bad, _) = solve_r5_hyperelliptic_signsplit(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r + 2,
            77,
            1.0,
            false,
            64,
            "neg",
        );
        assert!(!bad.verified);
        let _ = Fp::new(257);
    }
}

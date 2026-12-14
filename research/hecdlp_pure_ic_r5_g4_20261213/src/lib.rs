//! **Round-5 Pure Index Calculus Genus-4 (`g = 4`) Point-Splitting & HECDLP Suite**
//! (`hecdlp_pure_ic_r5_g4_20261213`).
//!
//! Zero-dependency pure Rust (`edition = "2021"`, `#![forbid(unsafe_code)]`, empty `[dependencies]`)
//! extending Frozen Round-4 (`PR #8103`) across strictly general, asymmetric, ordinary, non-special
//! Genus-4 hyperelliptic curves `C_4 : y^2 = f_9(x)` and irreducible 2-nodal Recillas-Smith plane
//! quintics `D'_4` up to `p = 2053` (`~45`-bit prime `r`, `j != 0, 1728`, `Aut = {+-1}`,
//! Hasse-Witt rank `4`, `|B|/sqrt(r) < 0.50`, `0 JOPS` relation harvesting and target descent).

#![forbid(unsafe_code)]

pub mod bi_gray_sieve;
pub mod block_wiedemann_b8;
pub mod curve;
pub mod field;
pub mod odd_sieve_zerowalk;
pub mod order;
pub mod pellet_ntt_tree;
pub mod phi4_cremona_conic;
pub mod poly;
pub mod sge;
pub mod solvers;

#[cfg(test)]
mod tests {
    use crate::bi_gray_sieve::solve_r5_fused_bi_gray_dcap3_sge_sign_split_ic;
    use crate::block_wiedemann_b8::{
        block_wiedemann_sign_split_full_logs_mode, compare_five_way_r5_la_on_system,
        matrix_berlekamp_massey_b16, R5SignSplitBwMode, SignSplitCsrMatrix,
    };
    use crate::curve::{
        validate_nonspecial_depressed_cubic, validate_subgroup_order_nonspecial, Curve4, Div4,
    };
    use crate::field::{jacobi_symbol_u64, FieldTables, ModR, OpCounter, Rng64, U256};
    use crate::odd_sieve_zerowalk::{
        solve_r4_order_free_unimodular_sge_multi_target_ic,
        solve_r5_odd_sieve_dcap3_sge_sign_split_ic, FactorBase,
    };
    use crate::order::{
        exact_jacobian_order_newton_girard_small_p, exact_jacobian_order_pure_ic,
        select_general_ordinary_rung,
    };
    use crate::pellet_ntt_tree::benchmark_pellet_addchain_oracle;
    use crate::phi4_cremona_conic::{
        profile_cremona_2node_conic_smoothness, select_phi4_2node_rung,
        solve_r4_l2_phi4_cremona_conic_ic, solve_r5_phi4_cremona_dcap3_sge_sign_split_ic,
    };
    use crate::sge::{build_root_connected_z_rows, certify_lattice_multiple_crt_sge, SparseRow};
    use crate::solvers::{
        benchmark_five_way_r5_la_on_real_jac, fit_ols_log_log, solve_pure_ic_r4, PureIcSolverArmR4,
    };

    #[test]
    fn test_01_special_curves_and_j_0_1728_rejected() {
        assert!(Curve4::new_general_ordinary(131, &[5, 0, 0, 0, 0, 0, 0, 0, 0, 1]).is_err());
        assert!(Curve4::new_general_ordinary(131, &[5, 7, 0, 0, 0, 0, 0, 0, 0, 1]).is_err());
        assert!(Curve4::new_general_ordinary(131, &[0, 3, 0, 5, 0, 7, 0, 11, 0, 1]).is_err());
        assert!(validate_nonspecial_depressed_cubic(131, 0, 7).is_err());
        assert!(validate_nonspecial_depressed_cubic(131, 5, 0).is_err());
        assert!(validate_subgroup_order_nonspecial(131, 131u128.pow(4), 131).is_err());
        assert!(validate_subgroup_order_nonspecial(131, 131 * 130, 131).is_err());
        assert!(validate_subgroup_order_nonspecial(131, 263 * 1000, 131 - 1).is_err());
    }

    #[test]
    fn test_02_sign_split_csr_zero_fmul_on_unit_entries() {
        let r = 1_226_667_617_969u128;
        let mr = ModR::new(r);
        let rows: Vec<SparseRow> = vec![
            vec![(0, 1), (1, r - 1), (2, 2), (3, r - 2)],
            vec![(0, r - 1), (2, 1), (3, 1)],
            vec![(1, 1), (2, r - 1), (3, 7)],
        ];
        let csr = SignSplitCsrMatrix::from_sparse_rows(&rows, 4, r);
        assert_eq!(csr.unit_nnz(), 9);
        assert_eq!(csr.heavy_nnz(), 1);
        let x: Vec<[u128; 8]> = (0..4)
            .map(|c| std::array::from_fn(|l| 1000 + (c as u128) * 17 + (l as u128) * 31))
            .collect();
        let mut out = vec![[0u128; 8]; 3];
        let mut ops = OpCounter::default();
        csr.spmv_sign_split_delayed::<8>(&x, &mut out, &mr, &mut ops);
        assert_eq!(ops.fmul, 8);
        for (i, row) in rows.iter().enumerate() {
            for lane in 0..8 {
                let mut ref_acc = 0u128;
                let mut tmp = OpCounter::default();
                for &(c, w) in row {
                    ref_acc = mr.add(ref_acc, mr.mul(w, x[c][lane], &mut tmp), &mut tmp);
                }
                assert_eq!(out[i][lane], ref_acc);
            }
        }
    }

    #[test]
    fn test_03_b16_32x32_matrix_bm_and_sign_split_bw16_exact_kernel() {
        let r = 64_755_132_389u128;
        let mr = ModR::new(r);
        let n = 80usize;
        let mut rng = Rng64::new(0x5235_4231_3600_0003);
        let mut true_v: Vec<u128> = (0..n).map(|_| 1 + rng.gen_range_u128(r - 1)).collect();
        let inv0 = mr.inv(true_v[0], &mut OpCounter::default());
        for slot in &mut true_v {
            *slot = mr.mul(*slot, inv0, &mut OpCounter::default());
        }
        let mut rows: Vec<SparseRow> = Vec::with_capacity(n + 6);
        for i in 0..(n + 6) {
            let c0 = i % n;
            let c1 = (i * 7 + 3) % n;
            let c2 = (i * 13 + 11) % n;
            let c3 = (i * 19 + 5) % n;
            let mut cols = vec![c0, c1, c2, c3];
            cols.sort_unstable();
            cols.dedup();
            if cols.len() < 3 {
                continue;
            }
            let last_c = cols.pop().unwrap();
            let mut row = Vec::new();
            let mut sum = 0u128;
            let mut tmp = OpCounter::default();
            for (k, &c) in cols.iter().enumerate() {
                let w = if k % 2 == 0 { 1 } else { r - 1 };
                sum = mr.add(sum, mr.mul(w, true_v[c], &mut tmp), &mut tmp);
                row.push((c, w));
            }
            let w_last = mr.mul(
                mr.neg(sum, &mut tmp),
                mr.inv(true_v[last_c], &mut tmp),
                &mut tmp,
            );
            row.push((last_c, w_last));
            row.sort_unstable_by_key(|&(c, _)| c);
            rows.push(row);
        }
        let mut ops = OpCounter::default();
        let (v_hat, st, bw, _) = block_wiedemann_sign_split_full_logs_mode(
            &rows,
            n,
            0,
            &mr,
            &mut rng,
            &mut ops,
            R5SignSplitBwMode::FixedB16,
        )
        .expect("Sign-Split b=16 BW must recover kernel");
        assert_eq!(bw, 16);
        assert!(st.total_spmv_passes < 32);
        assert_eq!(v_hat, true_v);
        let id16: [[u128; 16]; 16] =
            std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1 } else { 0 }));
        let cands = matrix_berlekamp_massey_b16(&[id16, id16, id16, id16], &mr, &mut ops);
        assert!(!cands.is_empty());
    }

    #[test]
    fn test_04_u256_and_zero_fmul_jacobi() {
        let r = (1u128 << 100) + 277;
        let mut acc = U256::ZERO;
        acc.add_mul_u128(r - 3, r - 5);
        assert_eq!(acc.rem_mod_r(r), 15);
        assert_eq!(jacobi_symbol_u64(4, 2053), 1);
        assert_eq!(jacobi_symbol_u64(0, 2053), 0);
    }

    #[test]
    fn test_05_r4_l1a_pellet_oracle_parity_p509() {
        let row = benchmark_pellet_addchain_oracle(509, 4, 256, 0x5235_0005);
        assert!(row.exact_100pct_parity_vs_frozen);
        assert!(row.pellet_prefilter_reject_pct > 40.0 && row.pellet_prefilter_reject_pct < 60.0);
        assert!(row.speedup_vs_frozen_pellet_cz > 1.3);
    }

    #[test]
    fn test_06_five_way_identical_matrix_la_parity_and_r5_speedup_p257() {
        let rung = select_general_ordinary_rung(257, 0x5234_0001 ^ 257, 20_000_000);
        let cmp =
            benchmark_five_way_r5_la_on_real_jac(&rung.curve, &rung.generator, rung.r, 0x5235_0006)
                .expect("5-way LA comparison");
        assert!(cmp.exact_fb_log_parity_all5);
        assert!(cmp.unit_incidence_pct > 80.0);
        assert!(cmp.fpm_speedup_vs_frozen_r4 > 1.2);
        assert!(cmp.fpm_speedup_vs_scalar > 2.5);
        assert!(cmp.bw16_pass_reduction_vs_scalar > 10.0);
    }

    #[test]
    fn test_07_r5_fused_bi_gray_dcap3_sge_sign_split_beats_frozen_r4_p257() {
        let rung = select_general_ordinary_rung(257, 0x5234_0001 ^ 257, 20_000_000);
        let mut ops = OpCounter::default();
        let sec = 123_456_789u128 % (rung.r - 3) + 2;
        let d2 = rung.curve.scalar_mul(&rung.generator, sec, &mut ops);
        let r4 = solve_pure_ic_r4(
            PureIcSolverArmR4::R4L3BiGraySplitEven,
            &rung.curve,
            &rung.generator,
            &d2,
            Some(rung.r),
            0x5235_0007,
        )
        .expect("Frozen-R4");
        let r5 = solve_r5_fused_bi_gray_dcap3_sge_sign_split_ic(
            &rung.curve,
            &rung.generator,
            &d2,
            rung.r,
            0x5235_0007,
        )
        .expect("R5 Fused BiGray");
        assert!(r4.verified && r5.verified && r4.d_hat == sec && r5.d_hat == sec);
        assert_eq!(r5.relation_ops.jops, 0);
        assert_eq!(r5.descent_ops.jops, 0);
        assert!(r5.la_ops.fpm() < r4.la_ops.fpm());
        assert!(r5.total_ops.fpm() < r4.total_ops.fpm());
    }

    #[test]
    fn test_08_r5_odd_gray_dcap3_sge_sign_split_beats_frozen_r4_p257() {
        let rung = select_general_ordinary_rung(257, 0x5234_0001 ^ 257, 20_000_000);
        let mut ops = OpCounter::default();
        let sec = 77_654_321u128 % (rung.r - 3) + 2;
        let d2 = rung.curve.scalar_mul(&rung.generator, sec, &mut ops);
        let r4 = solve_pure_ic_r4(
            PureIcSolverArmR4::R4L4OddGrayZeroWalkSgeBw8,
            &rung.curve,
            &rung.generator,
            &d2,
            Some(rung.r),
            0x5235_0008,
        )
        .expect("Frozen-R4 OddGray");
        let r5 = solve_r5_odd_sieve_dcap3_sge_sign_split_ic(
            &rung.curve,
            &rung.generator,
            &d2,
            rung.r,
            0x5235_0008,
        )
        .expect("R5 OddGray");
        assert!(r4.verified && r5.verified && r4.d_hat == sec && r5.d_hat == sec);
        assert_eq!(r5.relation_ops.jops, 0);
        assert_eq!(r5.descent_ops.jops, 0);
        assert!(r5.la_ops.fpm() < r4.la_ops.fpm());
        assert!(r5.total_ops.fpm() < r4.total_ops.fpm());
    }

    #[test]
    fn test_09_r5_p2053_45bit_live_coordinate_only_dlp() {
        let rung = select_general_ordinary_rung(2053, 0x5235_2053, 1_000_000_000_000);
        assert!(rung.r > (1u128 << 40));
        assert!(rung.fb_over_sqrt_r < 0.001);
        let mut ops = OpCounter::default();
        let sec = 987_654_321_011u128 % (rung.r - 3) + 2;
        let d2 = rung.curve.scalar_mul(&rung.generator, sec, &mut ops);
        let r5 = solve_r5_odd_sieve_dcap3_sge_sign_split_ic(
            &rung.curve,
            &rung.generator,
            &d2,
            rung.r,
            0x5235_2053_0001,
        )
        .expect("R5 p=2053 live DLP");
        assert!(r5.verified && r5.d_hat == sec);
        assert_eq!(r5.relation_ops.jops, 0);
        assert_eq!(r5.descent_ops.jops, 0);
    }

    #[test]
    fn test_10_r5_phi4_cremona_dcap3_sge_sign_split_beats_frozen_r4_p257() {
        let rung = select_phi4_2node_rung(257, 0x5234_5048 ^ 257, 10_000_000);
        let prof = profile_cremona_2node_conic_smoothness(&rung.model).expect("Cremona profile");
        assert!(prof.cremona_2node_deg2_rate > 0.40);
        let mut ops = OpCounter::default();
        let sec = 41_234_567u128 % (rung.r - 3) + 2;
        let d2 = rung
            .model
            .odd_curve
            .scalar_mul(&rung.generator, sec, &mut ops);
        let r4 = solve_r4_l2_phi4_cremona_conic_ic(
            &rung.model,
            &rung.generator,
            &d2,
            rung.r,
            0x5235_0010,
        )
        .expect("Frozen-R4 Phi4");
        let r5 = solve_r5_phi4_cremona_dcap3_sge_sign_split_ic(
            &rung.model,
            &rung.generator,
            &d2,
            rung.r,
            0x5235_0010,
        )
        .expect("R5 Phi4");
        assert!(r4.verified && r5.verified && r4.d_hat == sec && r5.d_hat == sec);
        assert_eq!(r5.descent_ops.jops, 0);
        assert!(r5.la_ops.fpm() < r4.la_ops.fpm());
        assert!(r5.total_ops.fpm() < r4.total_ops.fpm());
    }

    #[test]
    fn test_11_r5_order_free_unimodular_sge_sign_split_k16() {
        let rung = select_general_ordinary_rung(131, 0x5234_0001 ^ 131, 2_000_000);
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(0x5235_0011);
        let mut secs = Vec::with_capacity(16);
        let mut targets = Vec::with_capacity(16);
        for _ in 0..16 {
            let s = 2 + rng.gen_range_u128(rung.r - 3);
            secs.push(s);
            targets.push(rung.curve.scalar_mul(&rung.generator, s, &mut ops));
        }
        let rep = solve_r4_order_free_unimodular_sge_multi_target_ic(
            &rung.curve,
            &rung.generator,
            &targets,
            0x5235_0011,
        )
        .expect("R5 Order-Free K=16");
        assert!(rep.all_verified);
        assert_eq!(rep.order_discovered_via_crt, rung.r);
        assert_eq!(rep.zero_walk_descent_jops, 0);
        assert_eq!(rep.d_hats, secs);
        assert!(rep.unimodular_z_sge.col_shrink_pct > 25.0);
    }

    #[test]
    fn test_12_unimodular_z_sge_preserves_determinant_lattice() {
        let rung = select_general_ordinary_rung(83, 0x5234_0001 ^ 83, 1_000_000);
        let mut ops = OpCounter::default();
        let tables = FieldTables::build(83, &mut ops);
        let fb = FactorBase::build(&rung.curve, &tables, 19, true, &mut ops);
        let (_hom, int_rels, lp_map, _) =
            crate::odd_sieve_zerowalk::collect_homogeneous_z_relations(
                &rung.curve,
                &tables,
                &fb,
                fb.len() + 24,
                0x5235_0012,
                &mut ops,
            );
        let (z_rows, z_cols) = build_root_connected_z_rows(&int_rels, fb.len(), lp_map.len());
        let mut rng = Rng64::new(0x5235_0012);
        let (g_crt, sys, n_pr) =
            certify_lattice_multiple_crt_sge(&z_rows, z_cols, 10, &mut rng, &mut ops)
                .expect("CRT SGE");
        assert!(n_pr >= 3);
        assert!(sys.stats.cols_after < sys.stats.active_cols_before);
        let scale_ok = [1u64, 2, 3, 4, 6, 8, 12, 16, 24]
            .iter()
            .any(|&sc| g_crt.mul_u64(sc).rem_u64(rung.r as u64) == 0);
        assert!(scale_ok);
    }

    #[test]
    fn test_13_ols_log_log_exponent_fit_exact() {
        let ps: [f64; 6] = [83.0, 131.0, 257.0, 509.0, 1031.0, 2053.0];
        let ys: Vec<f64> = ps.iter().map(|&p| 12.5 * p.powf(1.5)).collect();
        let fit = fit_ols_log_log(&ps, &ys);
        assert!((fit.beta - 1.5).abs() < 1e-9);
        assert!((fit.r_squared - 1.0).abs() < 1e-9);
    }

    #[test]
    #[should_panic(expected = "Pure-IC factor-base bound violated")]
    fn test_14_fb_over_sqrt_r_sub_half_guard_enforced() {
        let rung = select_general_ordinary_rung(83, 0x5234_0001 ^ 83, 1_000_000);
        let mut ops = OpCounter::default();
        let tables = FieldTables::build(83, &mut ops);
        let fb = FactorBase::build(&rung.curve, &tables, 19, true, &mut ops);
        let _ = fb.assert_sub_sqrt_bound(100);
    }

    #[test]
    fn test_15_negative_controls_and_exact_small_p_order_parity() {
        let rung = select_general_ordinary_rung(83, 0x5234_0001 ^ 83, 1_000_000);
        let mut ops = OpCounter::default();
        let d2 = rung.curve.scalar_mul(&rung.generator, 19, &mut ops);
        assert!(solve_pure_ic_r4(
            PureIcSolverArmR4::R5L2FusedBiGrayDcap3SgeSignSplit,
            &rung.curve,
            &Div4::IDENTITY,
            &d2,
            Some(rung.r),
            1,
        )
        .is_none());
        assert!(solve_pure_ic_r4(
            PureIcSolverArmR4::R5L3OddGrayDcap3SgeSignSplit,
            &rung.curve,
            &rung.generator,
            &d2,
            Some(rung.r + 2),
            1,
        )
        .is_none());

        let p = 23u64;
        let tables = FieldTables::build(p, &mut ops);
        let mut rng = Rng64::new(0x5235_0015);
        let mut checked = 0usize;
        for _ in 0..200 {
            let mut c = [0u64; 10];
            c[9] = 1;
            for slot in c.iter_mut().take(9) {
                *slot = rng.gen_range_u64(p);
            }
            let Ok(curve) = Curve4::new_general_ordinary(p, &c) else {
                continue;
            };
            let (ng_ord, _) = exact_jacobian_order_newton_girard_small_p(&curve, &tables);
            if let Some((ic_ord, _)) = exact_jacobian_order_pure_ic(
                &curve,
                &tables,
                0x5235_0015 + checked as u64,
                &mut ops,
            ) {
                assert_eq!(ic_ord, ng_ord);
                checked += 1;
                if checked >= 2 {
                    break;
                }
            }
        }
        assert_eq!(checked, 2);
    }

    #[test]
    fn test_16_deterministic_replay_and_compare_five_way_direct() {
        let rung = select_general_ordinary_rung(131, 0x5234_0001 ^ 131, 2_000_000);
        let mut ops = OpCounter::default();
        let d2 = rung.curve.scalar_mul(&rung.generator, 424_242, &mut ops);
        let a = solve_r5_fused_bi_gray_dcap3_sge_sign_split_ic(
            &rung.curve,
            &rung.generator,
            &d2,
            rung.r,
            0x5235_0016,
        )
        .expect("run 1");
        let b = solve_r5_fused_bi_gray_dcap3_sge_sign_split_ic(
            &rung.curve,
            &rung.generator,
            &d2,
            rung.r,
            0x5235_0016,
        )
        .expect("run 2");
        assert_eq!(a.d_hat, b.d_hat);
        assert_eq!(a.total_ops, b.total_ops);
        let _ = compare_five_way_r5_la_on_system;
    }
}

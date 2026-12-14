//! Round-5 Pure Index Calculus Frontier (`g = 7`):
//! - **R5-L1**: Division-Free Pellet–Stickelberger Prefilter (`src/pellet.rs`) + Scaled 2-Prime NTT Remainder Tree (`src/ntt.rs`)
//! - **R5-L2a**: Minimal-Degree `d_0 = 15 = 2g + 1` Pre-Factored Kamal–Khuri–Makdisi `FastKmJac7` (`dim = (9, 24, 39)`, `src/fast_km_jac7.rs`)
//!   + Multi-Prime Live Coordinate-Only `J(D'_7)(F_p)` DLP Ladder (Known-Order & Order-Free) vs Frozen-R4 `KmJacobian7` (`src/khuri_makdisi.rs`)
//! - **R5-L2b**: 2-Hit 8-Node Adjoint Cubic Slope Bucketing (`deg 7 -> deg 5 -> deg 3`) + `0-finv` Pellet `deg 3` Prefilter (`src/adjoint_cubic.rs`)
//! - **R5-L3 & R5-L4**: 2D Bi-Gray Split-Even Sieve + Exact Markowitz SGE + Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction
//!   Adaptive `b = 4 / 8 / 16` Block Wiedemann (`0` Gaussian fallback) + Zero-Walk Kedlaya Ladder & `K = 32` Unimodular `Z`-SGE Order-Free CRT
#![forbid(unsafe_code)]

pub mod adjoint_cubic;
pub mod curve;
pub mod fast_km_jac7;
pub mod field;
pub mod kedlaya;
pub mod khuri_makdisi;
pub mod linalg;
pub mod ntt;
pub mod pellet;
pub mod plane_septic;
pub mod poly;
pub mod solvers;
pub mod splitting;

#[cfg(test)]
mod tests {
    use crate::adjoint_cubic::AdjointCubicPencil7;
    use crate::curve::{
        assert_ordinary_nonspecial_elliptic, sample_random_divisor, Curve7, CurveRejectReason,
        Divisor7, GENUS,
    };
    use crate::fast_km_jac7::{solve_fast_km_jacobian7_dlp, FastKmJac7};
    use crate::field::{FieldTables, OpCounter, Rng64};
    use crate::kedlaya::select_canonical_kedlaya_rung;
    use crate::khuri_makdisi::KmJacobian7;
    use crate::linalg::{
        beckermann_labahn_matrix_bm, block_wiedemann_delayed_solve, order_free_crt_left_kernel,
        sparse_wiedemann_solve, unimodular_sge_int,
    };
    use crate::ntt::{div_rem_ntt, ntt_mul, NttRemainderOracle};
    use crate::pellet::{
        jacobi_symbol_zero_fmul, pellet_allows_even_parity_split, pellet_deg2_splits,
    };
    use crate::plane_septic::PlaneSeptic7;
    use crate::poly::{Poly, VecPoly};
    use crate::solvers::{solve_order_free_crt_multi_target, solve_pure_ic, PureIcMethod};
    use crate::splitting::{try_split_divisor, BernsteinRemainderOracle, FactorBase7, SplitMode};

    #[test]
    fn test_01_programmatic_rejection_of_special_and_degenerate_curves() {
        assert_eq!(
            assert_ordinary_nonspecial_elliptic(61, 0, 5),
            Err(CurveRejectReason::SpecialEllipticJInvariant)
        );
        assert_eq!(
            assert_ordinary_nonspecial_elliptic(61, 5, 0),
            Err(CurveRejectReason::SpecialEllipticJInvariant)
        );
        assert!(assert_ordinary_nonspecial_elliptic(61, 2, 3).is_ok());

        let mut cyc = [0u64; 16];
        cyc[0] = 3;
        cyc[15] = 1;
        assert!(Curve7::try_new_ordinary_general(31, &cyc).is_err());

        let curve = Curve7::select_canonical_general(41);
        assert_eq!(curve.cartier_manin_rank, GENUS);
        assert!(curve.validate_order_non_degenerate(None, 41).is_err());
        assert!(curve.validate_order_non_degenerate(None, 40).is_err());
    }

    #[test]
    fn test_02_r5_l1_pellet_stickelberger_zero_fmul_jacobi_and_deg2() {
        let p = 1009u64;
        assert_eq!(jacobi_symbol_zero_fmul(4, p), 1);
        let mut ops = OpCounter::new();
        let mut u_split = Poly::ZERO;
        u_split.c[0] = 33;
        u_split.c[1] = p - 14;
        u_split.c[2] = 1;
        u_split.len = 3;
        assert!(pellet_deg2_splits(&u_split, p, &mut ops));
        assert!(pellet_allows_even_parity_split(&u_split, p, &mut ops));

        let mut u7 = Poly::ZERO;
        u7.c[0] = 1;
        u7.len = 1;
        for &r in &[2u64, 5, 11, 17, 23, 31, 41] {
            u7 = u7.mul_linear(r, p, &mut ops);
        }
        assert!(pellet_allows_even_parity_split(&u7, p, &mut ops));
    }

    #[test]
    fn test_03_r5_l1_ntt_mul_div_rem_and_scaled_parity() {
        let p = 1009u64;
        let mut rng = Rng64::new(0x0501);
        let a = VecPoly {
            c: (0..120).map(|_| rng.gen_range_u64(p)).collect(),
        };
        let mut b_c: Vec<u64> = (0..55).map(|_| rng.gen_range_u64(p)).collect();
        b_c[54] = 1 + rng.gen_range_u64(p - 1);
        let b = VecPoly { c: b_c };
        let mut ops_sb = OpCounter::new();
        let mut ops_ntt = OpCounter::new();
        assert_eq!(a.mul(&b, p, &mut ops_sb), ntt_mul(&a, &b, p, &mut ops_ntt));
        assert_eq!(
            a.div_rem(&b, p, &mut ops_sb),
            div_rem_ntt(&a, &b, p, &mut ops_ntt)
        );
        assert!(ops_ntt.fmul > 0);
    }

    #[test]
    fn test_04_r5_l1_ntt_remainder_tree_parity_at_p61() {
        let p = 61u64;
        let curve = Curve7::select_canonical_general(p);
        let mut ops = OpCounter::new();
        let tables = FieldTables::build(p, &mut ops);
        let fb = FactorBase7::build(&curve, &tables, &mut ops);
        let sb = BernsteinRemainderOracle::build(&fb, &mut ops);
        let ntt = NttRemainderOracle::build(&fb, &mut ops);
        let mut rng = Rng64::new(0x5161);
        let divs: Vec<Divisor7> = (0..32)
            .map(|_| sample_random_divisor(&curve, &mut rng, &mut ops))
            .collect();
        let mut r1 = Rng64::new(0xAA01);
        let mut r2 = Rng64::new(0xAA01);
        let mut r3 = Rng64::new(0xAA01);
        let rs = sb.classify_batch(&divs, &fb, &tables, &mut r1, &mut ops);
        let rn = ntt.classify_batch(&divs, &fb, &tables, &mut r2, &mut ops);
        for (i, d) in divs.iter().enumerate() {
            let rf = try_split_divisor(d, SplitMode::Quad2Lp, &fb, &tables, &mut r3, &mut ops);
            assert_eq!(rs[i].is_some(), rn[i].is_some());
            assert_eq!(rf.is_some(), rn[i].is_some());
        }
    }

    #[test]
    fn test_05_r5_l2b_adjoint_cubic_2hit_deg3_pellet_sieve() {
        let mut ops = OpCounter::new();
        let septic127 = PlaneSeptic7::construct_nodal_septic(127, 0x7700 ^ 127, &mut ops);
        let pencil =
            AdjointCubicPencil7::build(&septic127).expect("8-node adjoint cubic pencil must build");
        let (rep, _secs) = pencil.run_sieve(&septic127);
        assert_eq!(rep.cubics_sieved, 127);
        assert!(rep.two_hit_buckets > 0 && rep.deg3_residuals_certified > 0);
        assert!(rep.deg3_pellet_rejected > 0);
    }

    #[test]
    fn test_06_r5_l2a_fast_km_jac7_d15_axioms_and_speedup_vs_r4() {
        let mut ops_setup = OpCounter::new();
        let septic127 = PlaneSeptic7::construct_nodal_septic(127, 0x7700 ^ 127, &mut ops_setup);

        let mut ops_r4 = OpCounter::new();
        let km_r4 = KmJacobian7::build(&septic127, &mut ops_r4).unwrap();
        let a4 = km_r4.divisor_from_eval_point(0, &mut ops_r4).unwrap();
        let b4 = km_r4.divisor_from_eval_point(25, &mut ops_r4).unwrap();
        let mut ops_r4_grp = OpCounter::new();
        let ab4 = km_r4.add(&a4, &b4, &mut ops_r4_grp).unwrap();
        let ba4 = km_r4.add(&b4, &a4, &mut ops_r4_grp).unwrap();
        assert!(km_r4.equal(&ab4, &ba4, &mut ops_r4_grp));

        let mut ops_r5 = OpCounter::new();
        let km_r5 = FastKmJac7::build(&septic127, &mut ops_r5).unwrap();
        assert_eq!(km_r5.d0, 15);
        assert_eq!(km_r5.m_eval, 80);
        assert_eq!(km_r5.v1.len(), 9);
        assert_eq!(km_r5.v2.len(), 24);
        assert_eq!(km_r5.v3.len(), 39);
        let a5 = km_r5.divisor_from_eval_point(0, &mut ops_r5).unwrap();
        let b5 = km_r5.divisor_from_eval_point(25, &mut ops_r5).unwrap();
        let mut ops_r5_grp = OpCounter::new();
        let ab5 = km_r5.add(&a5, &b5, &mut ops_r5_grp).unwrap();
        let ba5 = km_r5.add(&b5, &a5, &mut ops_r5_grp).unwrap();
        assert!(km_r5.equal(&ab5, &ba5, &mut ops_r5_grp));
        assert!(
            ops_r5_grp.fpm() * 4 < ops_r4_grp.fpm(),
            "FastKmJac7 must be >4x cheaper than R4 KmJacobian7 ({} vs {})",
            ops_r5_grp.fpm(),
            ops_r4_grp.fpm()
        );
        let neg_a5 = km_r5.neg(&a5, &mut ops_r5).unwrap();
        let a_minus_a5 = km_r5.add(&a5, &neg_a5, &mut ops_r5).unwrap();
        assert!(km_r5.is_zero(&a_minus_a5, &mut ops_r5));
        let two_a5 = km_r5.scalar_mul(&a5, 2, &mut ops_r5).unwrap();
        let dbl_a5 = km_r5.add(&a5, &a5, &mut ops_r5).unwrap();
        assert!(km_r5.equal(&two_a5, &dbl_a5, &mut ops_r5));
    }

    #[test]
    fn test_07_r5_l2a_fast_km_jac7_live_dlp_order_free_and_known_order() {
        let mut ops = OpCounter::new();
        let septic = PlaneSeptic7::construct_nodal_septic(127, 0x7700 ^ 127, &mut ops);
        let km = FastKmJac7::build(&septic, &mut ops).unwrap();
        let a = km.divisor_from_eval_point(0, &mut ops).unwrap();
        let b = km.divisor_from_eval_point(25, &mut ops).unwrap();
        let d1 = km.add(&a, &b, &mut ops).unwrap();

        let d2_of = km.scalar_mul(&d1, 29, &mut ops).unwrap();
        let out_of = solve_fast_km_jacobian7_dlp(&septic, &km, &d1, &d2_of, None, 0x5127, &mut ops);
        assert!(
            out_of.solved,
            "Order-Free FastKmJac7 DLP must solve (rank={}, ord={})",
            out_of.pic0_basis_rank, out_of.recovered_order_multiple
        );
        let w_of = out_of.witness.unwrap();
        assert!(km.equal(
            &km.scalar_mul(&d1, w_of, &mut ops).unwrap(),
            &d2_of,
            &mut ops
        ));

        let ord_cert = out_of.recovered_order_multiple;
        let d2_ko = km.scalar_mul(&d1, 41, &mut ops).unwrap();
        let out_ko = solve_fast_km_jacobian7_dlp(
            &septic,
            &km,
            &d1,
            &d2_ko,
            Some(ord_cert),
            0x5128,
            &mut ops,
        );
        assert!(out_ko.solved, "Known-Order FastKmJac7 DLP must solve");
        let w_ko = out_ko.witness.unwrap();
        assert!(km.equal(
            &km.scalar_mul(&d1, w_ko, &mut ops).unwrap(),
            &d2_ko,
            &mut ops
        ));
    }

    #[test]
    fn test_08_r5_l4_delayed_reduction_bw_b4_b8_and_b16() {
        let r = 1_000_000_007u128;
        let mut rng = Rng64::new(0x5516);
        let mut ops_bw = OpCounter::new();

        for &(dim, b_sz) in &[(16usize, 4usize), (64usize, 8usize), (128usize, 16usize)] {
            let d_deg = dim / b_sz;
            let seq_len = 2 * d_deg + 2;
            let diag_m: Vec<u128> = (0..dim).map(|i| 7 + (i as u128) * 13).collect();
            let u_p: Vec<Vec<u128>> = (0..b_sz)
                .map(|_| (0..dim).map(|_| rng.gen_range_u128(r)).collect())
                .collect();
            let mut cur_y: Vec<Vec<u128>> = (0..b_sz)
                .map(|_| (0..dim).map(|_| rng.gen_range_u128(r)).collect())
                .collect();
            let mut seq_s = vec![vec![vec![0u128; b_sz]; b_sz]; seq_len];
            for sk in &mut seq_s {
                for ui in 0..b_sz {
                    for vi in 0..b_sz {
                        let mut dot = 0u128;
                        for j in 0..dim {
                            dot = (dot + u_p[ui][j] * cur_y[vi][j]) % r;
                        }
                        sk[ui][vi] = dot;
                    }
                }
                for col_y in &mut cur_y {
                    for (j, yj) in col_y.iter_mut().enumerate() {
                        *yj = (*yj * diag_m[j]) % r;
                    }
                }
            }
            let c_vecs = beckermann_labahn_matrix_bm(&seq_s, b_sz, d_deg, r, &mut ops_bw)
                .expect("beckermann_labahn_matrix_bm must succeed directly for b=4,8,16");
            assert_eq!(c_vecs[0][0], 1);
            assert!(c_vecs[0][1..b_sz].iter().all(|&v| v == 0));
        }

        for &(n, exp_b) in &[(16usize, 4usize), (64usize, 8usize), (128usize, 16usize)] {
            let true_x: Vec<u128> = (0..n).map(|i| 101 + (i as u128) * 37).collect();
            let mut rows = Vec::new();
            for i in 0..(n + 8) {
                let mut entries = Vec::new();
                let mut rhs = 0u128;
                for k in 0..4 {
                    let col = (i + k * 7) % n;
                    let c = if k < 2 {
                        1
                    } else if k == 2 {
                        r - 1
                    } else {
                        2 + rng.gen_range_u128(9)
                    };
                    entries.push((col, c));
                    rhs = (rhs + c * true_x[col]) % r;
                }
                entries.sort_unstable_by_key(|&(c, _)| c);
                entries.dedup_by(|b, a| {
                    if a.0 == b.0 {
                        a.1 = (a.1 + b.1) % r;
                        true
                    } else {
                        false
                    }
                });
                entries.retain(|&(_, c)| c != 0);
                rows.push((entries, rhs));
            }
            let mut r_sol = Rng64::new(0x1111 ^ n as u64);
            let (sol_bw, passes_bw, b_used) =
                block_wiedemann_delayed_solve(&rows, n, r, &mut r_sol, &mut ops_bw).unwrap();
            assert_eq!(sol_bw, true_x);
            assert_eq!(b_used, exp_b);
            assert!(passes_bw < n);
            if n == 16 {
                let mut ops_sc = OpCounter::new();
                let mut r_sc = Rng64::new(0x1111);
                let sol_sc = sparse_wiedemann_solve(&rows, n, r, &mut r_sc, &mut ops_sc).unwrap();
                assert_eq!(sol_sc, true_x);
            }
        }
    }

    #[test]
    fn test_09_r5_l4_markowitz_sge_delayed_bw_live_e2e_hecdlp() {
        let rung = select_canonical_kedlaya_rung(41);
        let mut rng = Rng64::new(0x5541);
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
        let secret_d = 98765u128 % rung.r;
        let d2 = d1.scalar_mul_u128(secret_d, &rung.curve, &mut ops);
        let out = solve_pure_ic(
            PureIcMethod::R4L4MarkowitzDelayedBw(4),
            &rung.curve,
            &d1,
            &d2,
            Some(rung.r),
            0x5541,
        );
        assert!(out.solved && out.witness == Some(secret_d));
    }

    #[test]
    fn test_10_r5_l4_order_free_crt_multi_target_k4() {
        let rung = select_canonical_kedlaya_rung(17);
        let mut rng = Rng64::new(0x1704);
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
        let targets: Vec<Divisor7> = [101u128, 777, 2026, 4219]
            .iter()
            .map(|&s| d1.scalar_mul_u128(s % rung.r, &rung.curve, &mut ops))
            .collect();
        let mt = solve_order_free_crt_multi_target(&rung.curve, &d1, &targets, 0x1704);
        assert_eq!(mt.solved_count, 4);
        for (k, qk) in targets.iter().enumerate() {
            assert_eq!(
                d1.scalar_mul_u128(mt.witnesses[k].unwrap(), &rung.curve, &mut ops),
                *qk
            );
        }
    }

    #[test]
    fn test_11_unimodular_sge_int_exact_over_z() {
        let d_sec = 42i128;
        let rows = vec![
            (vec![(0usize, 1i64), (1, 2)], 10i128, 0i128),
            (vec![(0, -1), (1, 1)], 5, 0),
            (vec![(1, 3)], 15 - d_sec, 1),
        ];
        let (sge_rows, elim) = unimodular_sge_int(&rows, 2);
        assert_eq!(elim, 1);
        assert_eq!(sge_rows.len(), 2);
        let remapped: Vec<_> = sge_rows
            .into_iter()
            .map(|(es, a, b)| (es.into_iter().map(|(_, c)| (0usize, c)).collect(), a, b))
            .collect();
        let mut rng = Rng64::new(0x1010);
        let mut ops = OpCounter::new();
        let (u, v) = order_free_crt_left_kernel(&remapped, 1, &mut rng, &mut ops).unwrap();
        assert!(v != 0 && u + v * d_sec == 0);
    }

    #[test]
    fn test_12_deterministic_replay_exact() {
        let rung = select_canonical_kedlaya_rung(41);
        let mut rng = Rng64::new(0x1313);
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
        let d2 = d1.scalar_mul_u128(5555 % rung.r, &rung.curve, &mut ops);
        let o1 = solve_pure_ic(
            PureIcMethod::R4L4MarkowitzDelayedBw(4),
            &rung.curve,
            &d1,
            &d2,
            Some(rung.r),
            0xDE7E,
        );
        let o2 = solve_pure_ic(
            PureIcMethod::R4L4MarkowitzDelayedBw(4),
            &rung.curve,
            &d1,
            &d2,
            Some(rung.r),
            0xDE7E,
        );
        assert!(o1.solved && o1.witness == o2.witness && o1.phase_ops == o2.phase_ops);
    }
}

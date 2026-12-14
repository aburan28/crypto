//! Round-4 Pure Index Calculus Frontier (`g = 7`):
//! - **R4-L1**: Pellet–Stickelberger Discriminant-Parity Prefilter (`src/pellet.rs`) + Scaled 2-Prime NTT Remainder Tree (`src/ntt.rs`)
//! - **R4-L2**: 8-Node Adjoint Cubic Pencil (`deg 7 -> deg 5 -> deg 4`, `src/adjoint_cubic.rs`) + Genuine `KmJacobian7` (`src/khuri_makdisi.rs`)
//! - **R4-L3**: 2D Bi-Gray Split-Even Sieve + Exact Markowitz SGE (`weight <= 3`, `max_fill <= 4`, `src/linalg.rs`)
//! - **R4-L4**: Delayed-Reduction Adaptive `b = 8` / `b = 4` Block Wiedemann + Order-Free Multi-Target `K in {1, 4, 16, 32}`

pub mod adjoint_cubic;
pub mod curve;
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
    use crate::field::{FieldTables, OpCounter, Rng64};
    use crate::kedlaya::select_canonical_kedlaya_rung;
    use crate::khuri_makdisi::KmJacobian7;
    use crate::linalg::{block_wiedemann_delayed_solve, sparse_wiedemann_solve};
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
    fn test_02_r4_l1_pellet_stickelberger_zero_fmul_jacobi_and_deg2() {
        let p = 1009u64;
        assert_eq!(jacobi_symbol_zero_fmul(4, p), 1);
        let mut ops = OpCounter::new();
        // `(x - 3)(x - 11) = x^2 - 14x + 33` splits over F_1009
        let mut u_split = Poly::ZERO;
        u_split.c[0] = 33;
        u_split.c[1] = p - 14;
        u_split.c[2] = 1;
        u_split.len = 3;
        assert!(pellet_deg2_splits(&u_split, p, &mut ops));
        assert!(pellet_allows_even_parity_split(&u_split, p, &mut ops));

        // Product of 7 distinct linear factors MUST pass `pellet_allows_even_parity_split`!
        let mut u7 = Poly::ZERO;
        u7.c[0] = 1;
        u7.len = 1;
        for &r in &[2u64, 5, 11, 17, 23, 31, 41] {
            u7 = u7.mul_linear(r, p, &mut ops);
        }
        assert!(pellet_allows_even_parity_split(&u7, p, &mut ops));
    }

    #[test]
    fn test_03_r4_l1_ntt_mul_div_rem_and_scaled_parity() {
        let p = 1009u64;
        let mut rng = Rng64::new(0x0401);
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
    fn test_04_r4_l1_ntt_remainder_tree_parity_at_p61() {
        let p = 61u64;
        let curve = Curve7::select_canonical_general(p);
        let mut ops = OpCounter::new();
        let tables = FieldTables::build(p, &mut ops);
        let fb = FactorBase7::build(&curve, &tables, &mut ops);
        let sb = BernsteinRemainderOracle::build(&fb, &mut ops);
        let ntt = NttRemainderOracle::build(&fb, &mut ops);
        let mut rng = Rng64::new(0x4161);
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
    fn test_05_r4_l2_adjoint_cubic_pencil_and_km_jacobian_scalar_mul() {
        let mut ops = OpCounter::new();
        let septic127 = PlaneSeptic7::construct_nodal_septic(127, 0x7700 ^ 127, &mut ops);
        let pencil =
            AdjointCubicPencil7::build(&septic127).expect("8-node adjoint cubic pencil must build");
        let (rep, _secs) = pencil.run_sieve(&septic127);
        assert_eq!(rep.cubics_sieved, 127);
        assert!(rep.relation_fpm > 0);

        let km = KmJacobian7::build(&septic127, &mut ops)
            .expect("KmJacobian7 must build on 8-nodal Phi_7 at p=127");
        let a = km.divisor_from_eval_point(0, &mut ops).unwrap();
        let b = km.divisor_from_eval_point(25, &mut ops).unwrap();
        let ab = km.add(&a, &b, &mut ops).unwrap();
        let ba = km.add(&b, &a, &mut ops).unwrap();
        let neg_a = km.neg(&a, &mut ops).unwrap();
        let a_minus_a = km.add(&a, &neg_a, &mut ops).unwrap();
        assert!(km.equal(&ab, &ba, &mut ops));
        assert!(km.is_zero(&a_minus_a, &mut ops));
    }

    #[test]
    fn test_06_r4_l4_delayed_reduction_bw_b4_and_b8() {
        let r = 1_000_000_007u128;
        let n = 16usize;
        let mut rng = Rng64::new(0x4408);
        let true_x: Vec<u128> = (0..n).map(|i| 101 + (i as u128) * 37).collect();
        let mut rows = Vec::new();
        for i in 0..(n + 6) {
            let mut entries = Vec::new();
            let mut rhs = 0u128;
            for k in 0..4 {
                let col = (i + k * 3) % n;
                let c = 1 + rng.gen_range_u128(19);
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
            rows.push((entries, rhs));
        }
        let mut ops_sc = OpCounter::new();
        let mut ops_bw = OpCounter::new();
        let mut r1 = Rng64::new(0x1111);
        let mut r2 = Rng64::new(0x1111);
        let sol_sc = sparse_wiedemann_solve(&rows, n, r, &mut r1, &mut ops_sc).unwrap();
        let (sol_bw, passes_bw, b_used) =
            block_wiedemann_delayed_solve(&rows, n, r, &mut r2, &mut ops_bw).unwrap();
        assert_eq!(sol_sc, true_x);
        assert_eq!(sol_bw, true_x);
        assert_eq!(b_used, 4);
        assert!(passes_bw < 2 * n);

        // Directly assert `beckermann_labahn_matrix_bm(...).is_some()` for BOTH `b = 4` and `b = 8`!
        for &(dim, b_sz) in &[(16usize, 4usize), (64usize, 8usize)] {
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
            let bm_res =
                crate::linalg::beckermann_labahn_matrix_bm(&seq_s, b_sz, d_deg, r, &mut ops_bw);
            assert!(
                bm_res.is_some(),
                "beckermann_labahn_matrix_bm must return Some directly for b = {b_sz}"
            );
            let c_vecs = bm_res.unwrap();
            assert_eq!(c_vecs[0][0], 1);
            assert!(c_vecs[0][1..b_sz].iter().all(|&v| v == 0));
        }

        // Also explicitly exercise the `b = 8` (`ncols >= 64`) adaptive path!
        let n64 = 64usize;
        let true_x64: Vec<u128> = (0..n64).map(|i| 203 + (i as u128) * 19).collect();
        let mut rows64 = Vec::new();
        for i in 0..(n64 + 8) {
            let mut entries = Vec::new();
            let mut rhs = 0u128;
            for k in 0..4 {
                let col = (i + k * 7) % n64;
                let c = 1 + rng.gen_range_u128(13);
                entries.push((col, c));
                rhs = (rhs + c * true_x64[col]) % r;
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
            rows64.push((entries, rhs));
        }
        let (sol_bw64, passes_bw64, b_used64) =
            block_wiedemann_delayed_solve(&rows64, n64, r, &mut r2, &mut ops_bw).unwrap();
        assert_eq!(sol_bw64, true_x64);
        assert_eq!(
            b_used64, 8,
            "ncols = 64 must exercise the b = 8 Block Wiedemann path"
        );
        assert!(passes_bw64 < n64);
    }

    #[test]
    fn test_07_r4_l4_markowitz_sge_delayed_bw_live_e2e_hecdlp() {
        let rung = select_canonical_kedlaya_rung(41);
        let mut rng = Rng64::new(0x4441);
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
            0x4441,
        );
        assert!(
            out.solved && out.witness == Some(secret_d),
            "R4-L4 Markowitz+DelayedBW failed: {}",
            out.status
        );
    }

    #[test]
    fn test_08_r4_l4_order_free_crt_multi_target_k4() {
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
        assert_eq!(
            mt.solved_count, 4,
            "cold_fpm={} total_fpm={} witnesses={:?}",
            mt.cold_basis_fpm, mt.total_fpm, mt.witnesses
        );
        for (k, qk) in targets.iter().enumerate() {
            assert_eq!(
                d1.scalar_mul_u128(mt.witnesses[k].unwrap(), &rung.curve, &mut ops),
                *qk
            );
        }
    }

    #[test]
    fn test_09_negative_controls_and_deterministic_replay() {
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
        assert!(
            o1.solved && o1.witness == o2.witness && o1.phase_ops == o2.phase_ops,
            "o1.solved={} status={} w1={:?} w2={:?} ops_eq={}",
            o1.solved,
            o1.status,
            o1.witness,
            o2.witness,
            o1.phase_ops == o2.phase_ops
        );
    }

    #[test]
    fn test_10_unimodular_sge_int_exact_over_z_and_km_2d_pencil() {
        use crate::linalg::{order_free_crt_left_kernel, unimodular_sge_int};

        // 1. Exact unimodular `pivot in {+-1}` Markowitz SGE over Z:
        //    Col 0 appears in 2 rows with coeff +1, -1 -> eliminated exactly over Z!
        let d_sec = 42i128;
        let rows = vec![
            (vec![(0usize, 1i64), (1, 2)], 10i128, 0i128),
            (vec![(0, -1), (1, 1)], 5, 0),
            (vec![(1, 3)], 15 - d_sec, 1),
        ];
        let (sge_rows, elim) = unimodular_sge_int(&rows, 2);
        assert_eq!(elim, 1, "Unimodular SGE must eliminate degree-2 +-1 column");
        assert_eq!(sge_rows.len(), 2);
        // Remap remaining col 1 -> 0 and verify exact Order-Free CRT left-kernel!
        let remapped: Vec<_> = sge_rows
            .into_iter()
            .map(|(es, a, b)| (es.into_iter().map(|(_, c)| (0usize, c)).collect(), a, b))
            .collect();
        let mut rng = Rng64::new(0x1010);
        let mut ops = OpCounter::new();
        let (u, v) = order_free_crt_left_kernel(&remapped, 1, &mut rng, &mut ops)
            .expect("CRT on unimodular-SGE-compressed rows must succeed");
        assert!(v != 0 && u + v * d_sec == 0);

        // 2. Coordinate-only 11-point 2D-pencil decomposition + Live Coordinate-Only DLP solve
        //    on KmJacobian7 J(D'_7)(F_127) (secret_d NEVER passed to solver!):
        let septic127 = PlaneSeptic7::construct_nodal_septic(127, 0x7700 ^ 127, &mut ops);
        let km = KmJacobian7::build(&septic127, &mut ops).unwrap();
        let a = km.divisor_from_eval_point(0, &mut ops).unwrap();
        let b = km.divisor_from_eval_point(25, &mut ops).unwrap();
        let d1_km = km.add(&a, &b, &mut ops).unwrap();
        let zeros = km
            .decompose_w_2d_pencil(&d1_km, 0x1027, 8000, &mut ops)
            .expect("11-point 2D pencil must decompose W into 19 exact smooth eval_pts");
        assert_eq!(zeros.len(), 19);

        let secret_d_km = 37u128;
        let d2_km = km.scalar_mul(&d1_km, secret_d_km, &mut ops).unwrap();
        let km_dlp = crate::khuri_makdisi::solve_km_jacobian7_dlp(
            &septic127, &km, &d1_km, &d2_km, 0x1277, &mut ops,
        );
        assert!(
            km_dlp.solved,
            "Live coordinate-only KmJacobian7 DLP must solve (rank={}, rels={}, ord_mult={})",
            km_dlp.pic0_basis_rank,
            km_dlp.pic0_relations_harvested,
            km_dlp.recovered_order_multiple
        );
        let d_hat_km = km_dlp.witness.unwrap();
        let check_lhs = km.scalar_mul(&d1_km, d_hat_km, &mut ops).unwrap();
        assert!(
            km.equal(&check_lhs, &d2_km, &mut ops),
            "[d_hat] D_1 == D_2 must verify on KmJacobian7"
        );
    }
}

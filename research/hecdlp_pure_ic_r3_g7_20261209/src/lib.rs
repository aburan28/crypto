//! Round-3 Pure Index Calculus Frontier (`g = 7`):
//! - **R3-L1**: Multi-Prime NTT + Newton-Reciprocal Fast Subproduct & Remainder Tree (`src/ntt.rs`)
//! - **R3-L2**: Fused Split-Even (`Y^2 = F_{16}(X)`) Degree-`<= 7` Gray-Code Padé Norm Sieve (`src/solvers.rs`)
//! - **R3-L3**: Node-Anchored (`deg 7 -> deg 5`, `42x` yield!) Line-Pencil Sieve + Coordinate-Only `Phi_7` DLP (`src/plane_septic.rs`)
//! - **R3-L4**: Block Wiedemann (`b = 4`) + Order-Free Multi-Target (`K in {1, 4, 16}`) Algebraic Descent (`src/linalg.rs`, `src/solvers.rs`)

pub mod curve;
pub mod field;
pub mod kedlaya;
pub mod khuri_makdisi;
pub mod linalg;
pub mod ntt;
pub mod plane_septic;
pub mod poly;
pub mod solvers;
pub mod splitting;

#[cfg(test)]
mod tests {
    use crate::curve::{
        assert_ordinary_nonspecial_elliptic, sample_random_divisor, Curve7, CurveRejectReason,
        Divisor7, SplitEvenModel7, GENUS,
    };
    use crate::field::{FieldTables, OpCounter, Rng64};
    use crate::kedlaya::{kedlaya_jac_order_g7, select_canonical_kedlaya_rung};
    use crate::linalg::{
        block_wiedemann_b4_solve, order_free_crt_left_kernel, sparse_wiedemann_solve,
    };
    use crate::ntt::{div_rem_ntt, ntt_mul, NttRemainderOracle};
    use crate::plane_septic::PlaneSeptic7;
    use crate::poly::VecPoly;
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
    fn test_02_r3_l1_ntt_mul_and_div_rem_exact_parity() {
        let p = 1009u64;
        let mut rng = Rng64::new(0x0102_0304);
        let a = VecPoly {
            c: (0..95).map(|_| rng.gen_range_u64(p)).collect(),
        };
        let mut b_c: Vec<u64> = (0..45).map(|_| rng.gen_range_u64(p)).collect();
        b_c[44] = 1 + rng.gen_range_u64(p - 1);
        let b = VecPoly { c: b_c };

        let mut ops_sb = OpCounter::new();
        let mut ops_ntt = OpCounter::new();
        let prod_sb = a.mul(&b, p, &mut ops_sb);
        let prod_ntt = ntt_mul(&a, &b, p, &mut ops_ntt);
        assert_eq!(prod_sb, prod_ntt, "2-prime NTT mul must match schoolbook");
        assert!(ops_ntt.fmul > 0, "NTT ops must be honestly charged");

        let (q_sb, r_sb) = a.div_rem(&b, p, &mut ops_sb);
        let (q_ntt, r_ntt) = div_rem_ntt(&a, &b, p, &mut ops_ntt);
        assert_eq!(
            q_sb, q_ntt,
            "Newton-reciprocal quotient must match schoolbook"
        );
        assert_eq!(
            r_sb, r_ntt,
            "Newton-reciprocal remainder must match schoolbook"
        );
    }

    #[test]
    fn test_03_r3_l1_ntt_remainder_tree_100pct_parity_with_r2_schoolbook() {
        let p = 61u64;
        let curve = Curve7::select_canonical_general(p);
        let mut ops = OpCounter::new();
        let tables = FieldTables::build(p, &mut ops);
        let fb = FactorBase7::build(&curve, &tables, &mut ops);
        let sb_oracle = BernsteinRemainderOracle::build(&fb, &mut ops);
        let ntt_oracle = NttRemainderOracle::build(&fb, &mut ops);

        let mut rng = Rng64::new(0x3131);
        let divs: Vec<Divisor7> = (0..32)
            .map(|_| sample_random_divisor(&curve, &mut rng, &mut ops))
            .collect();

        let mut rng_a = Rng64::new(0xAA01);
        let mut rng_b = Rng64::new(0xAA01);
        let mut rng_c = Rng64::new(0xAA01);
        let res_sb = sb_oracle.classify_batch(&divs, &fb, &tables, &mut rng_a, &mut ops);
        let res_ntt = ntt_oracle.classify_batch(&divs, &fb, &tables, &mut rng_b, &mut ops);
        for (i, d) in divs.iter().enumerate() {
            let res_frob =
                try_split_divisor(d, SplitMode::Quad2Lp, &fb, &tables, &mut rng_c, &mut ops);
            assert_eq!(res_sb[i].is_some(), res_ntt[i].is_some());
            assert_eq!(res_frob.is_some(), res_ntt[i].is_some());
        }
    }

    #[test]
    fn test_04_r3_l2_fused_split_even_gray_pade_live_e2e_hecdlp() {
        let rung = select_canonical_kedlaya_rung(41);
        let mut rng = Rng64::new(0x3241);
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
        let secret_d = 23456u128 % rung.r;
        let d2 = d1.scalar_mul_u128(secret_d, &rung.curve, &mut ops);

        let out = solve_pure_ic(
            PureIcMethod::R3L2FusedSplitEvenGraySieve,
            &rung.curve,
            &d1,
            &d2,
            Some(rung.r),
            0x3241,
        );
        assert!(
            out.solved && out.witness == Some(secret_d),
            "R3-L2 FusedSplitEvenGraySieve failed: {}",
            out.status
        );
        assert!(out.gray_swaps > 0);
    }

    #[test]
    fn test_05_r3_l3_node_anchored_phi7_sieve_and_khuri_makdisi_jacobian() {
        use crate::khuri_makdisi::KmJacobian7;

        let mut setup_ops = OpCounter::new();
        let septic31 = PlaneSeptic7::construct_nodal_septic(31, 0x7700 ^ 31, &mut setup_ops);
        let (rep, rels) = septic31.run_node_anchored_pencil_sieve(setup_ops.fpm());
        assert_eq!(rep.nodes_sieved, 8);
        assert_eq!(rep.lines_sieved, 8 * 31);
        assert!(
            !rels.is_empty(),
            "Node-anchored deg-5 pencil sieve must harvest relations at p=31"
        );

        // Genuine Khuri-Makdisi Jacobian arithmetic on J(D'_7)(F_127) (dim V1=13, V2=32, V3=51)!
        let mut km_ops = OpCounter::new();
        let septic127 = PlaneSeptic7::construct_nodal_septic(127, 0x7700 ^ 127, &mut km_ops);
        let km = KmJacobian7::build(&septic127, &mut km_ops)
            .expect("KmJacobian7 must build on 8-nodal Phi_7 at p=127");
        assert_eq!(km.v1.len(), 13);
        assert_eq!(km.v2.len(), 32);
        assert_eq!(km.v3.len(), 51);

        let a = km.divisor_from_eval_point(0, &mut km_ops).unwrap();
        let b = km.divisor_from_eval_point(25, &mut km_ops).unwrap();
        assert!(
            km.is_zero(&km.zero, &mut km_ops),
            "Zero class must pass is_zero"
        );
        assert!(
            !km.is_zero(&a, &mut km_ops),
            "Generator A must be non-identity in J(D'_7)"
        );
        assert!(
            !km.is_zero(&b, &mut km_ops),
            "Generator B must be non-identity in J(D'_7)"
        );
        let a_plus_0 = km.add(&a, &km.zero, &mut km_ops).unwrap();
        assert!(
            km.equal(&a_plus_0, &a, &mut km_ops),
            "Identity law [A + 0] == [A] in J(D'_7)"
        );
        let neg_a = km.neg(&a, &mut km_ops).unwrap();
        let a_minus_a = km.add(&a, &neg_a, &mut km_ops).unwrap();
        assert!(
            km.is_zero(&a_minus_a, &mut km_ops),
            "Inverse law [A + (-A)] == 0 in J(D'_7)"
        );
        let ab = km.add(&a, &b, &mut km_ops).unwrap();
        let ba = km.add(&b, &a, &mut km_ops).unwrap();
        assert!(
            km.equal(&ab, &ba, &mut km_ops),
            "Commutativity [A + B] == [B + A] in J(D'_7)"
        );
    }

    #[test]
    fn test_06_r3_l4_block_wiedemann_b4_vs_scalar_wiedemann() {
        let r = 1_000_000_007u128;
        let n = 16usize;
        let mut rng = Rng64::new(0x4404);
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
        let sol_sc = sparse_wiedemann_solve(&rows, n, r, &mut r1, &mut ops_sc)
            .expect("scalar Wiedemann must solve");
        let (sol_bw, passes_bw) = block_wiedemann_b4_solve(&rows, n, r, &mut r2, &mut ops_bw)
            .expect("Block Wiedemann b=4 must solve");
        assert_eq!(sol_sc, true_x);
        assert_eq!(sol_bw, true_x);
        assert!(
            passes_bw < 2 * n,
            "Block Wiedemann b=4 must use fewer sequential SpMV passes than scalar Wiedemann ({passes_bw} vs {})",
            2 * n
        );
    }

    #[test]
    fn test_07_r3_l4_block_wiedemann_live_e2e_hecdlp() {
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
            PureIcMethod::R3L4BlockWiedemannB4(3),
            &rung.curve,
            &d1,
            &d2,
            Some(rung.r),
            0x4441,
        );
        assert!(
            out.solved && out.witness == Some(secret_d),
            "R3-L4 Block Wiedemann b=4 failed live E2E HECDLP: {}",
            out.status
        );
    }

    #[test]
    fn test_08_r3_l4_order_free_crt_multi_target_k4() {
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
        let secrets = [101u128, 777, 2026, 4219];
        let targets: Vec<Divisor7> = secrets
            .iter()
            .map(|&s| d1.scalar_mul_u128(s % rung.r, &rung.curve, &mut ops))
            .collect();

        let mt = solve_order_free_crt_multi_target(&rung.curve, &d1, &targets, 0x1704);
        assert_eq!(mt.solved_count, 4, "All 4 order-free targets must solve");
        for (k, qk) in targets.iter().enumerate() {
            let d_hat = mt.witnesses[k].unwrap();
            assert_eq!(d1.scalar_mul_u128(d_hat, &rung.curve, &mut ops), *qk);
        }
    }

    #[test]
    fn test_09_kedlaya_multi_rung_p23_p31_p53_exact_order() {
        for &p in &[23u64, 31, 53] {
            let rung = select_canonical_kedlaya_rung(p);
            assert_eq!(rung.curve.cartier_manin_rank, GENUS);
            let mut rng = Rng64::new(0x9000 ^ p);
            let mut ops = OpCounter::new();
            let d = sample_random_divisor(&rung.curve, &mut rng, &mut ops);
            assert!(
                d.scalar_mul_u128(rung.jac_order, &rung.curve, &mut ops)
                    .is_identity(),
                "Kedlaya #J(C_7)(F_{p}) = {} must annihilate random divisor",
                rung.jac_order
            );
            assert_eq!(kedlaya_jac_order_g7(&rung.curve), rung.jac_order);
        }
    }

    #[test]
    fn test_10_split_even_model_birational_roundtrip() {
        let curve = Curve7::select_canonical_general(47);
        let mut ops = OpCounter::new();
        let tables = FieldTables::build(47, &mut ops);
        let fb = FactorBase7::build(&curve, &tables, &mut ops);
        let (x0, y0) = fb.points.iter().copied().find(|&(_, y)| y != 0).unwrap();
        let em = SplitEvenModel7::from_odd_curve(&curve, x0, y0, &mut ops);
        for &(x, y) in &fb.points {
            if x == em.x0 {
                continue;
            }
            let (bx, by) = em.odd_to_even_point(x, y, &mut ops).unwrap();
            let (ox, oy) = em.even_to_odd_point(bx, by, &mut ops).unwrap();
            assert_eq!((ox, oy), (x, y));
        }
    }

    #[test]
    fn test_11_negative_controls_and_coordinate_only_guard() {
        let curve = Curve7::select_canonical_general(41);
        let mut ops = OpCounter::new();
        let mut rng = Rng64::new(0x1111);
        let d1 = sample_random_divisor(&curve, &mut rng, &mut ops);
        let mut bad_d2 = d1.scalar_mul_u128(7, &curve, &mut ops);
        bad_d2.v.c[0] = (bad_d2.v.c[0] + 1) % 41;
        bad_d2.v.normalize();
        assert!(
            !solve_pure_ic(
                PureIcMethod::FrozenR1Quad2LpIc,
                &curve,
                &d1,
                &bad_d2,
                Some(1009),
                1
            )
            .solved
        );
        assert!(
            !solve_pure_ic(
                PureIcMethod::FrozenR1Quad2LpIc,
                &curve,
                &Divisor7::identity(41),
                &d1,
                Some(1009),
                1
            )
            .solved
        );
    }

    #[test]
    fn test_12_order_free_crt_left_kernel_nonzero_d() {
        let mut ops = OpCounter::new();
        let mut rng = Rng64::new(0x1212);
        let d_sec = 73i128;
        let rows = vec![
            (vec![(0usize, 1i64), (1, 2)], 10i128, 0i128),
            (vec![(0, 3), (1, 1)], 25, 0),
            (vec![(0, 2), (1, -1)], 15 - d_sec, 1),
        ];
        let (u, v) = order_free_crt_left_kernel(&rows, 2, &mut rng, &mut ops)
            .expect("order-free CRT must recover non-zero d");
        assert!(v != 0 && u + v * d_sec == 0);
    }

    #[test]
    fn test_13_deterministic_replay_bitwise_exact() {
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
            PureIcMethod::R3L4BlockWiedemannB4(3),
            &rung.curve,
            &d1,
            &d2,
            Some(rung.r),
            0xDE7E,
        );
        let o2 = solve_pure_ic(
            PureIcMethod::R3L4BlockWiedemannB4(3),
            &rung.curve,
            &d1,
            &d2,
            Some(rung.r),
            0xDE7E,
        );
        assert!(o1.solved && o1.witness == o2.witness && o1.phase_ops == o2.phase_ops);
    }
}

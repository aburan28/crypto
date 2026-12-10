//! Round-3 Pure Index Calculus Frontier at Genus 9 (`g = 9`):
//! - **R3-L1 (`ntt`)**: Multi-Prime NTT + Newton-Reciprocal Fast Subproduct & Remainder Tree (`O(M log^2 M)`).
//! - **R3-L2 (`even_pade`)**: Fused Split-Even (`Y^2 = F_{20}(X)`) Degree-`<= 9` Binary-Reflected Gray-Code Padé Norm Sieve.
//! - **R3-L3 (`phi9_octic`)**: Node-Anchored (`deg 8 -> deg 5`, `336x` yield!) Line-Pencil Sieve +
//!   Pure-Rust Khuri–Makdisi Jacobian Arithmetic (`KhuriMakdisiJac9`) & Live Coordinate-Only DLP on Non-Special `Phi_9` 12-Nodal Plane Octics (`d(9) = 8`, `j != 0, 1728`).
//! - **R3-L4 (`block_wiedemann`, `solver`)**: Pure-Rust Block Wiedemann (`b = 4`) with Exact Matrix
//!   Berlekamp–Massey / Beckermann–Labahn Sigma-Basis (`M-Padé`) over `F_r^{4 x 4}[x]` + Order-Free
//!   (`r_opt = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`) Algebraic Descent.

pub mod block_wiedemann;
pub mod even_pade;
pub mod field;
pub mod jacobian;
pub mod ntt;
pub mod order;
pub mod phi9_octic;
pub mod poly;
pub mod solver;
pub mod splitting;
pub mod u256;
pub mod wiedemann;

#[cfg(test)]
mod tests {
    use crate::block_wiedemann::solve_block_wiedemann_b4;
    use crate::even_pade::SplitEvenModel9;
    use crate::field::{Fp, OpCounter};
    use crate::jacobian::{
        validate_non_special_cubic_cover, CurvePolicyError, Div9, HypCurve9, DEG_F, GENUS,
    };
    use crate::ntt::{
        benchmark_ntt_vs_schoolbook_crossover, poly_div_rem_ntt, poly_mul_ntt,
        NttRemainderTreeOracle,
    };
    use crate::order::kedlaya_order_g9;
    use crate::phi9_octic::{
        construct_phi9_with_rational_node, run_phi9_node_pencil_benchmark,
        solve_phi9_node_octic_dlp, KhuriMakdisiJac9,
    };
    use crate::poly::Poly;
    use crate::solver::{
        solve, solve_order_free_multi_target_descent, R3PureIcArm, R3PureIcConfig, SolveError,
    };
    use crate::splitting::{PrimePlace, RemainderTreeOracle, SplitMode};
    use crate::u256::{is_prime_u256, ModR, Rng64, U256};
    use crate::wiedemann::{solve_bounded_2core_wiedemann, SparseRelation};

    fn point_divisor(curve: &HypCurve9, x: u64, y: u64) -> Div9 {
        let p = curve.fp.p;
        Div9 {
            u: Poly::from_vec(vec![(p - (x % p)) % p, 1], p),
            v: Poly::constant(y % p, p),
        }
    }

    fn build_prime_subgroup_instance(
        curve: &HypCurve9,
        jac_order: U256,
        r: U256,
        seed: u64,
    ) -> (Div9, Div9, U256) {
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(seed ^ 0xA11C_E009 ^ curve.fp.p);
        let (cof, rem) = jac_order.div_rem(&r);
        assert!(rem.is_zero());
        let d1 = loop {
            let cand = curve.random_divisor(&mut rng, &mut ops);
            let g = curve.scalar_mul(&cof, &cand, &mut ops);
            if !curve.is_zero(&g) && curve.is_zero(&curve.scalar_mul(&r, &g, &mut ops)) {
                break g;
            }
        };
        let secret_d = rng.next_nonzero_mod_r(&r);
        let d2 = curve.scalar_mul(&secret_d, &d1, &mut ops);
        (d1, d2, secret_d)
    }

    fn reconstruct_even_pade_relation(
        curve: &HypCurve9,
        d_odd: &Div9,
        p0_div: &Div9,
        odd_terms: &[(PrimePlace, i64)],
        reg_p0_coeff: i64,
        ops: &mut OpCounter,
    ) -> Div9 {
        let mut sum = d_odd.clone();
        for (place, coeff) in odd_terms {
            let pd = match place {
                PrimePlace::Deg1 { x, y_canon } => point_divisor(curve, *x, *y_canon),
                PrimePlace::Deg2 {
                    q1,
                    q0,
                    v1_canon,
                    v0_canon,
                } => Div9 {
                    u: Poly::from_vec(vec![*q0, *q1, 1], curve.fp.p),
                    v: Poly::from_vec(vec![*v0_canon, *v1_canon], curve.fp.p),
                },
            };
            let mag = coeff.unsigned_abs();
            let term = curve.scalar_mul(&U256::from_u64(mag), &pd, ops);
            let signed = if *coeff >= 0 {
                term
            } else {
                curve.neg(&term, ops)
            };
            sum = curve.add(&sum, &signed, ops);
        }
        let mag_reg = reg_p0_coeff.unsigned_abs();
        if mag_reg > 0 {
            let reg_term = curve.scalar_mul(&U256::from_u64(mag_reg), p0_div, ops);
            let signed_reg = if reg_p0_coeff >= 0 {
                reg_term
            } else {
                curve.neg(&reg_term, ops)
            };
            sum = curve.add(&sum, &signed_reg, ops);
        }
        sum
    }

    #[test]
    fn test_01_policy_rejects_special_and_degenerate_curves() {
        assert_eq!(
            validate_non_special_cubic_cover(199, 0, 5),
            Err(CurvePolicyError::SpecialEllipticJInvariant { j_mod_p: 0 })
        );
        assert_eq!(
            validate_non_special_cubic_cover(199, 7, 0),
            Err(CurvePolicyError::SpecialEllipticJInvariant {
                j_mod_p: 1728 % 199
            })
        );
        assert_eq!(
            validate_non_special_cubic_cover(199, 196, 2),
            Err(CurvePolicyError::SingularDiscriminant)
        );
        let mut c_iso = vec![0u64; DEG_F + 1];
        c_iso[0] = 3;
        c_iso[DEG_F] = 1;
        assert_eq!(
            HypCurve9::try_new_ordinary_asymmetric(191, Poly::from_vec(c_iso, 191)).unwrap_err(),
            CurvePolicyError::IsotrivialOrSpecialAutomorphism
        );
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 1);
        let mut p9 = U256::ONE;
        for _ in 0..9 {
            p9 = p9.mul_u64(19);
        }
        assert_eq!(
            curve.validate_order_and_subgroup(p9, U256::from_u64(19)),
            Err(CurvePolicyError::AnomalousOrder)
        );
        assert_eq!(
            curve.validate_order_and_subgroup(U256::from_u64(500), U256::from_u64(5)),
            Err(CurvePolicyError::LowEmbeddingDegree { k: 2 })
        );
        assert_eq!(
            HypCurve9::validate_factor_base_size(10, U256::from_u64(399)),
            Err(CurvePolicyError::FactorBaseTooLarge)
        );
    }

    #[test]
    fn test_02_ntt_mul_and_newton_div_rem_exact_parity() {
        // Test both 2-prime NTT (p = 1009) and 3-prime CRT NTT (p = 1_000_000_007)!
        for &p in &[101u64, 1009, 1_000_000_007] {
            let fp = Fp::new(p);
            let mut rng = Rng64::new(0x4771_0009 ^ p);
            let mut ops_sb = OpCounter::default();
            let mut ops_ntt = OpCounter::default();
            let a = Poly::from_vec((0..210).map(|_| rng.next_bounded(p)).collect(), p);
            let b = Poly::from_vec((0..95).map(|_| rng.next_bounded(p)).collect(), p);

            let prod_sb = a.mul(&b, &fp, &mut ops_sb);
            let prod_ntt = poly_mul_ntt(&a, &b, &fp, &mut ops_ntt);
            assert_eq!(prod_sb, prod_ntt, "NTT mul mismatch at p={p}");

            let (q_sb, r_sb) = a.div_rem(&b, &fp, &mut ops_sb);
            let (q_ntt, r_ntt) = poly_div_rem_ntt(&a, &b, &fp, &mut ops_ntt);
            assert_eq!(q_sb, q_ntt, "Newton div quotient mismatch at p={p}");
            assert_eq!(r_sb, r_ntt, "Newton div remainder mismatch at p={p}");
            assert!(ops_ntt.fmul > 0, "NTT ops must be honestly charged");
        }
    }

    #[test]
    fn test_03_ntt_remainder_tree_beats_schoolbook_at_large_m_with_100pct_parity() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(257, 777);
        let pts = benchmark_ntt_vs_schoolbook_crossover(&curve, 256, &[16, 64, 256], 17);
        assert_eq!(pts.len(), 3);
        for pt in &pts {
            assert_eq!(pt.parity_matches, pt.total_candidates);
        }
        // At M = 256, O(M log^2 M) NTT + Newton reciprocal must clearly beat schoolbook O(d^2)!
        assert!(
            pts[2].speedup_vs_schoolbook > 1.5,
            "expected NTT > 1.5x over schoolbook at M=256, got {:.3}x",
            pts[2].speedup_vs_schoolbook
        );
    }

    #[test]
    fn test_04_fused_split_even_gray_pade_deg9_identity_and_zero_step_fmul() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(29, 42);
        let mut ops = OpCounter::default();
        let fb = curve.factor_base_deg1(&mut ops);
        let even_model = SplitEvenModel9::from_odd_curve(&curve, &fb, &mut ops).unwrap();
        let p0_div = point_divisor(&curve, even_model.x0, even_model.y0);

        let mut rng = Rng64::new(0xF05E_0009);
        let mut trials = 0u64;
        let mut verified = 0usize;
        let mut step_fmuls = 0u64;
        let mut max_deg = 0usize;

        for _ in 0..120 {
            let d_odd = curve.random_divisor(&mut rng, &mut ops);
            if d_odd.u.deg() != GENUS as isize {
                continue;
            }
            let (rels, gm) = even_model.fused_gray_pade_deg9_sieve(
                &curve,
                &d_odd,
                &fb,
                2,
                12,
                8,
                SplitMode::EngeGaudryB2,
                &mut rng,
                &mut trials,
                &mut ops,
            );
            step_fmuls += gm.sieve_update_fmuls;
            max_deg = max_deg.max(gm.max_tested_residual_deg);
            for rel in rels {
                assert!(
                    rel.residual_degree <= GENUS,
                    "Fused Gray-code Padé residual deg must be <= 9, got {}",
                    rel.residual_degree
                );
                let sum = reconstruct_even_pade_relation(
                    &curve,
                    &d_odd,
                    &p0_div,
                    &rel.odd_terms,
                    rel.reg_p0_coeff,
                    &mut ops,
                );
                assert!(
                    curve.is_zero(&curve.double(&sum, &mut ops)),
                    "R3-L2 Fused Gray-code Padé relation failed exact Jac(C_9) identity!"
                );
                verified += 1;
            }
            if verified >= 6 {
                break;
            }
        }
        assert!(
            verified >= 4,
            "expected >= 4 verified fused Gray-code Padé rels"
        );
        assert_eq!(
            step_fmuls, 0,
            "Gray-code stepping must use 0 fmuls inside step!"
        );
        assert!(max_deg <= GENUS, "max tested residual deg must stay <= 9");
    }

    #[test]
    fn test_05_phi9_node_anchored_pencil_shatters_secant_threshold() {
        let rec = run_phi9_node_pencil_benchmark(101, 1, 2_000)
            .expect("must construct ordinary non-special Phi_9 with rational node at p=101");
        assert_ne!(rec.cubic_j_invariant, 0);
        assert_ne!(rec.cubic_j_invariant, 1728 % 101);
        assert_eq!(rec.cartier_manin_rank, GENUS);
        assert_eq!(rec.exact_plane_degree, 8);
        assert_eq!(rec.heldout_vanish, rec.heldout_total);
        assert!(rec.rational_nodes_found >= 1);
        assert!(rec.anchor_node_multiplicity >= 2);
        assert_eq!(rec.dual_2x_passed, rec.dual_2x_checks);
        assert_eq!(rec.tetragonal_fiber_passed, rec.tetragonal_fiber_checks);
        assert!(
            rec.r3_node_b2_rels >= 5,
            "Node-anchored deg-5 pencil must harvest >= 5 B=2 line sections at p=101, got {}",
            rec.r3_node_b2_rels
        );
        assert!(
            rec.speedup_b2_fpm_per_rel > 1.5,
            "Node-anchored deg-5 pencil must slash FPM/rel >1.5x vs Round-2 secant, got {:.2}x",
            rec.speedup_b2_fpm_per_rel
        );
    }

    #[test]
    fn test_06_phi9_node_anchored_pullback_equality_p401() {
        let rec = run_phi9_node_pencil_benchmark(401, 1, 4_000)
            .expect("must construct ordinary non-special Phi_9 with >=2 rational nodes at p=401");
        assert!(rec.rational_nodes_found >= 2);
        assert!(
            rec.r3_node_b2_rels >= 40,
            "expected >= 40 B=2 node-anchored lines at p=401, got {}",
            rec.r3_node_b2_rels
        );
        assert!(
            rec.speedup_b2_fpm_per_rel > 1.5,
            "expected >1.5x FPM/rel speedup at p=401, got {:.2}x",
            rec.speedup_b2_fpm_per_rel
        );
        assert_eq!(
            rec.r3_node_6pt_pullback_passed, rec.r3_node_6pt_pullback_checks,
            "100% of 6-pt node-pencil pullback pairs must agree on Jac(C_9)!"
        );
    }

    #[test]
    fn test_07_khuri_makdisi_j_d9_group_law_and_phi9_homomorphism() {
        // Construct an ordinary non-special Phi_9 plane octic at p = 199 with >= 145 smooth D_9(F_199) points!
        let (fam, _octic, smooth_pts, _pt_lu, _zu_lu, _fibers, _nodes, _hv, _ht) =
            construct_phi9_with_rational_node(199, 1, 145)
                .expect("must find p=199 Phi_9 family with >= 145 smooth D_9 points");
        let mut ops = OpCounter::default();
        let km = KhuriMakdisiJac9::build(&fam, &smooth_pts, &mut ops).expect(
            "KhuriMakdisiJac9 Max Noether basis (9 -> 24 -> 56 -> 88) must construct cleanly",
        );
        assert_eq!(km.dim_v1, 24);
        assert_eq!(km.dim_v2, 56);
        assert_eq!(km.dim_v3, 88);

        let a = km.point_class(1, 0, &mut ops).expect("point_class(1, 0)");
        let b = km.point_class(2, 0, &mut ops).expect("point_class(2, 0)");
        let c = km.point_class(3, 0, &mut ops).expect("point_class(3, 0)");

        assert!(km.is_zero(&km.zero(), &mut ops));
        assert!(!km.is_zero(&a, &mut ops), "non-trivial point class A != 0");

        // Identity: A + 0 == A
        let a_plus_0 = km.add(&a, &km.zero(), &mut ops).unwrap();
        assert!(km.eq_class(&a_plus_0, &a, &mut ops));
        // Inverse: A + (-A) == 0
        let neg_a = km.neg(&a, &mut ops).unwrap();
        let a_minus_a = km.add(&a, &neg_a, &mut ops).unwrap();
        assert!(km.is_zero(&a_minus_a, &mut ops));
        // Commutativity: A + B == B + A
        let ab = km.add(&a, &b, &mut ops).unwrap();
        let ba = km.add(&b, &a, &mut ops).unwrap();
        assert!(km.eq_class(&ab, &ba, &mut ops));
        // Associativity: (A + B) + C == A + (B + C)
        let ab_c = km.add(&ab, &c, &mut ops).unwrap();
        let bc = km.add(&b, &c, &mut ops).unwrap();
        let a_bc = km.add(&a, &bc, &mut ops).unwrap();
        assert!(km.eq_class(&ab_c, &a_bc, &mut ops));
        // Scalar mul & doubling consistency: [3] A == (A + A) + A, and [2] A != 0!
        let three_a = km.scalar_mul(&U256::from_u64(3), &a, &mut ops).unwrap();
        let a2 = km.double(&a, &mut ops).unwrap();
        assert!(!km.is_zero(&a2, &mut ops));
        let a2_plus_a = km.add(&a2, &a, &mut ops).unwrap();
        assert!(km.eq_class(&three_a, &a2_plus_a, &mut ops));
    }

    #[test]
    fn test_08_block_wiedemann_b4_matches_scalar_and_cuts_spmv_passes() {
        let r = U256::from_u64(1_000_000_007);
        let mod_r = ModR::new(r);
        let n_cols = 28usize; // 28 unknowns (col 0 = beta + 27 other cols)
        let mut rng = Rng64::new(0xB404_0009);
        let secret: Vec<U256> = (0..n_cols).map(|_| rng.next_nonzero_mod_r(&r)).collect();

        // Build 38 sparse full-rank relations (weight 6 each, protecting all cols).
        let mut rels = Vec::new();
        for ri in 0..38usize {
            let beta = if ri < 6 {
                rng.next_nonzero_mod_r(&r)
            } else {
                U256::ZERO
            };
            let mut sum = mod_r.mul(beta, secret[0]);
            let mut terms = Vec::new();
            for j in 0..5usize {
                let col = (ri * 5 + j * 7 + (rng.next_u64() as usize)) % (n_cols - 1);
                if terms.iter().any(|&(c, _)| c == col) {
                    continue;
                }
                let val = mod_r.from_u64(1 + rng.next_bounded(13));
                sum = mod_r.add(sum, mod_r.mul(val, secret[col + 1]));
                terms.push((col, val));
            }
            rels.push(SparseRelation {
                alpha: mod_r.neg(sum),
                beta,
                terms,
            });
        }

        let mut ops_s = OpCounter::default();
        let mut rng_s = Rng64::new(42);
        let sol_s = solve_bounded_2core_wiedemann(&rels, n_cols, 1, &mod_r, &mut rng_s, &mut ops_s)
            .expect("Scalar Wiedemann must succeed");

        let mut ops_b = OpCounter::default();
        let mut rng_b = Rng64::new(42);
        let sol_b = solve_block_wiedemann_b4(&rels, n_cols, 1, &mod_r, &mut rng_b, &mut ops_b)
            .expect("Block Wiedemann b=4 must succeed");

        assert_eq!(sol_s.d_hat, secret[0]);
        assert_eq!(sol_b.d_hat, secret[0]);
        // Verify Block Wiedemann recovered ALL 28 column logs exactly!
        assert_eq!(sol_b.col_logs.len(), n_cols);
        for (c, &expected) in secret.iter().enumerate() {
            assert_eq!(
                sol_b.col_logs[&c], expected,
                "full-vector log mismatch at col {c}"
            );
        }
        // Verify ~3x–4x fewer sequential SpMV passes!
        assert!(
            sol_b.seq_spmv_passes * 2 < sol_s.seq_spmv_passes,
            "Block Wiedemann b=4 ({} passes) must cut sequential SpMV passes >2x below scalar ({} passes)",
            sol_b.seq_spmv_passes,
            sol_s.seq_spmv_passes
        );
    }

    #[test]
    fn test_09_e2e_r3_l2_fused_gray_and_r3_l4_block_wiedemann_on_jac_c9() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 101);
        let cert = kedlaya_order_g9(&curve);
        assert!(is_prime_u256(cert.largest_prime));
        let (d1, d2, secret_d) =
            build_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 1);

        let cfg_r2_odd =
            R3PureIcConfig::default_for(R3PureIcArm::FrozenR2OddPencilSieveIc, 250_000);
        let rec_odd = solve(&curve, &d1, &d2, cert.largest_prime, &cfg_r2_odd, 1).unwrap();
        assert_eq!(rec_odd.d_hat, secret_d);

        let cfg_r3_l2 =
            R3PureIcConfig::default_for(R3PureIcArm::R3L2FusedEvenPadeGraySieveIc, 250_000);
        let rec_l2 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg_r3_l2, 1).unwrap();
        assert_eq!(rec_l2.d_hat, secret_d);
        assert_eq!(rec_l2.gray_metrics.unwrap().sieve_update_fmuls, 0);

        let cfg_sc =
            R3PureIcConfig::default_for(R3PureIcArm::FrozenR2ScalarWiedemannDcap(4), 250_000);
        let rec_sc = solve(&curve, &d1, &d2, cert.largest_prime, &cfg_sc, 1).unwrap();
        assert_eq!(rec_sc.d_hat, secret_d);

        let cfg_bw = R3PureIcConfig::default_for(R3PureIcArm::R3L4BlockWiedemannB4Dcap(4), 250_000);
        let rec_bw = solve(&curve, &d1, &d2, cert.largest_prime, &cfg_bw, 1).unwrap();
        assert_eq!(rec_bw.d_hat, secret_d);
        assert!(rec_bw.seq_spmv_passes < rec_sc.seq_spmv_passes);
    }

    #[test]
    fn test_10_e2e_r3_l1_ntt_batch_ic_on_jac_c9() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 101);
        let cert = kedlaya_order_g9(&curve);
        let (d1, d2, secret_d) =
            build_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 2);
        let cfg = R3PureIcConfig::default_for(R3PureIcArm::R3L1NttRemTreeBatchIc, 250_000);
        let rec = solve(&curve, &d1, &d2, cert.largest_prime, &cfg, 2).unwrap();
        assert!(rec.verified);
        assert_eq!(rec.d_hat, secret_d);
    }

    #[test]
    fn test_11_e2e_r3_l3_phi9_node_octic_coordinate_dlp_p59() {
        let (fam, octic, smooth_pts, pt_lu, zu_lu, fibers, nodes, _hv, _ht) =
            construct_phi9_with_rational_node(59, 1, 56)
                .expect("must find p=59 ordinary non-special Phi_9 with rational node");
        let cert = kedlaya_order_g9(&fam.curve_odd);
        assert!(fam
            .curve_odd
            .validate_order_and_subgroup(cert.jacobian_order, cert.largest_prime)
            .is_ok());
        let (d1, d2, secret_d) = build_prime_subgroup_instance(
            &fam.curve_odd,
            cert.jacobian_order,
            cert.largest_prime,
            3,
        );
        let dlp = solve_phi9_node_octic_dlp(
            &fam,
            &octic,
            &smooth_pts,
            &pt_lu,
            &zu_lu,
            &fibers,
            &nodes,
            &d1,
            &d2,
            cert.largest_prime,
            11,
        )
        .expect("R3-L3 Phi_9 node-octic DLP must succeed");
        assert!(dlp.verified_c9);
        assert_eq!(dlp.d_hat, secret_d);
    }

    #[test]
    fn test_12_e2e_r3_l4_order_free_multi_target_k4_descent() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 101);
        let cert = kedlaya_order_g9(&curve);
        let (d1, _, _) =
            build_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 1);
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(0x4444_0009);
        let mut targets = Vec::new();
        let mut secrets = Vec::new();
        for _ in 0..4 {
            let s = rng.next_nonzero_mod_r(&cert.largest_prime);
            targets.push(curve.scalar_mul(&s, &d1, &mut ops));
            secrets.push(s);
        }

        // TRUE ORDER-FREE MULTI-TARGET (`r_opt = None`, K = 4)!
        let rec = solve_order_free_multi_target_descent(&curve, &d1, &targets, 300_000, 7)
            .expect("R3-L4 Order-Free Multi-Target K=4 descent must succeed");
        assert!(rec.all_verified);
        assert_eq!(rec.recovered_order, cert.largest_prime);
        assert_eq!(rec.d_hats, secrets);
        assert!(rec.known_places_count >= rec.fb_size);
    }

    #[test]
    fn test_13_negative_controls_and_deterministic_replay() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 101);
        let cert = kedlaya_order_g9(&curve);
        let (d1, d2, secret_d) =
            build_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 5);
        let cfg = R3PureIcConfig::default_for(R3PureIcArm::R3L2FusedEvenPadeGraySieveIc, 250_000);

        let mut bad = d2.clone();
        bad.v.c[0] = (bad.v.c[0] + 1) % 19;
        assert_eq!(
            solve(&curve, &d1, &bad, cert.largest_prime, &cfg, 5).unwrap_err(),
            SolveError::InvalidDivisor
        );
        assert_eq!(
            solve(&curve, &d1, &d2, U256::from_u64(100), &cfg, 5).unwrap_err(),
            SolveError::InvalidOrder
        );

        let r1 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg, 5).unwrap();
        let r2 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg, 5).unwrap();
        assert_eq!(r1.d_hat, secret_d);
        assert_eq!(r1.d_hat, r2.d_hat);
        assert_eq!(r1.ops_total.fpm(), r2.ops_total.fpm());
        assert_eq!(r1.trials, r2.trials);
        assert_eq!(r1.seq_spmv_passes, r2.seq_spmv_passes);
    }

    #[test]
    fn test_14_ntt_vs_schoolbook_oracle_direct_batch_parity() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(101, 55);
        let mut ops = OpCounter::default();
        let fb = curve.factor_base_deg1(&mut ops);
        let mut rng = Rng64::new(99);
        let cands: Vec<(Poly, Poly)> = (0..64)
            .map(|_| {
                let d = curve.random_divisor(&mut rng, &mut ops);
                (d.u, d.v)
            })
            .collect();
        let mut ops_ntt = OpCounter::default();
        let mut ops_sb = OpCounter::default();
        let o_ntt = NttRemainderTreeOracle::build(&fb, &curve.fp, &mut ops_ntt);
        let o_sb = RemainderTreeOracle::build(&fb, &curve.fp, &mut ops_sb);
        let mut r1 = Rng64::new(1);
        let mut r2 = Rng64::new(1);
        let res_ntt = o_ntt.batch_split_candidates(&curve, &cands, true, &mut r1, &mut ops_ntt);
        let res_sb = o_sb.batch_split_candidates(&curve, &cands, true, &mut r2, &mut ops_sb);
        for (a, b) in res_ntt.iter().zip(res_sb.iter()) {
            assert_eq!(a.0, b.0);
            assert_eq!(a.1.is_some(), b.1.is_some());
        }
    }

    #[test]
    fn test_15_khuri_makdisi_tetragonal_fiber_equivalence_on_j_d9() {
        // Certify that two distinct 4-point tetragonal fibers F_1, F_2 on the non-hyperelliptic
        // Phi_9 plane octic D'_9 define the EXACT SAME divisor class in KhuriMakdisiJac9 J(D'_9)(F_199)!
        let (fam, _octic, smooth_pts, _pt_lu, _zu_lu, fibers, _nodes, _hv, _ht) =
            construct_phi9_with_rational_node(199, 1, 145)
                .expect("must find p=199 Phi_9 family with >= 145 smooth D_9 points");
        let mut ops = OpCounter::default();
        let km = KhuriMakdisiJac9::build(&fam, &smooth_pts, &mut ops).unwrap();

        // Find two complete 4-point tetragonal fibers whose all 4 points lie in km.eval_pts_zu!
        let mut usable_fibers: Vec<[usize; 4]> = Vec::new();
        for fib in &fibers {
            let mut idxs = Vec::with_capacity(4);
            for &(z, u) in fib {
                if let Some(pos) = km.eval_pts_zu.iter().position(|&p| p == (z, u)) {
                    idxs.push(pos);
                }
            }
            if idxs.len() == 4 {
                usable_fibers.push([idxs[0], idxs[1], idxs[2], idxs[3]]);
                if usable_fibers.len() == 2 {
                    break;
                }
            }
        }
        assert_eq!(
            usable_fibers.len(),
            2,
            "need 2 complete 4-point tetragonal fibers inside KM eval points"
        );
        let sum_fiber = |f: [usize; 4], ops: &mut OpCounter| {
            let p0 = km.point_class(f[0], 0, ops).unwrap();
            let p1 = km.point_class(f[1], 0, ops).unwrap();
            let p2 = km.point_class(f[2], 0, ops).unwrap();
            let p3 = km.point_class(f[3], 0, ops).unwrap();
            let s01 = km.add(&p0, &p1, ops).unwrap();
            let s23 = km.add(&p2, &p3, ops).unwrap();
            km.add(&s01, &s23, ops).unwrap()
        };
        let f1_km = sum_fiber(usable_fibers[0], &mut ops);
        let f2_km = sum_fiber(usable_fibers[1], &mut ops);
        assert!(
            km.eq_class(&f1_km, &f2_km, &mut ops),
            "Two 4-point tetragonal fibers must be linearly equivalent directly in KhuriMakdisiJac9 J(D'_9)!"
        );
    }
}

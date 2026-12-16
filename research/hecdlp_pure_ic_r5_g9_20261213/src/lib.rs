#![forbid(unsafe_code)]
//! Round-5 Pure Index Calculus Frontier Suite at Genus 9 (`g = 9`).

pub mod bigray_sge;
pub mod block_wiedemann;
pub mod block_wiedemann_b8;
pub mod even_pade;
pub mod fast_km_jac9;
pub mod field;
pub mod jacobian;
pub mod ntt;
pub mod order;
pub mod pellet_ntt;
pub mod phi9_octic;
pub mod phi9_r4;
pub mod poly;
pub mod signsplit_bw8;
pub mod solver;
pub mod splitting;
pub mod u256;
pub mod wiedemann;

#[cfg(test)]
mod tests {
    use crate::bigray_sge::{fused_bigray_pade_deg9_sieve, markowitz_sge_reduce, IntRelation};
    use crate::even_pade::SplitEvenModel9;
    use crate::fast_km_jac9::{
        benchmark_2hit_adjoint_quartic_bucketing, fast_km_from_r4_instance,
        find_certified_fast_km_d9_instance, make_fast_km_d9_prime_subgroup_instance,
        solve_standalone_fast_km_j_d9_dlp,
    };
    use crate::field::{Fp, OpCounter};
    use crate::jacobian::{validate_non_special_cubic_cover, CurvePolicyError, Div9, HypCurve9};
    use crate::order::kedlaya_order_g9;
    use crate::pellet_ntt::{
        benchmark_r4_l1_pellet_and_scaled_ntt, poly_disc_jacobi_divfree, poly_disc_subresultant,
        FixedPFrobeniusChain,
    };
    use crate::phi9_octic::construct_phi9_with_rational_node;
    use crate::phi9_r4::{compute_phi9_adjoint_spaces, find_certified_km_d9_instance};
    use crate::poly::Poly;
    use crate::signsplit_bw8::{solve_dcap_signsplit_bw8_ablation, solve_sge_signsplit_bw8_int};
    use crate::solver::{
        solve, solve_r4_order_free_multi_target_descent, R3PureIcArm, R3PureIcConfig, SolveError,
    };
    use crate::splitting::SplitMode;
    use crate::u256::{ModR, Rng64, U256};
    use crate::wiedemann::SparseRelation;

    fn make_prime_subgroup_instance(
        curve: &HypCurve9,
        jac_order: U256,
        r: U256,
        seed: u64,
    ) -> (Div9, Div9, U256) {
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(seed ^ 0x5EED_9005);
        let cofactor = jac_order.div_rem(&r).0;
        let d1 = loop {
            let cand = curve.random_divisor(&mut rng, &mut ops);
            let g = curve.scalar_mul(&cofactor, &cand, &mut ops);
            if !curve.is_zero(&g) && curve.is_zero(&curve.scalar_mul(&r, &g, &mut ops)) {
                break g;
            }
        };
        let secret_d = rng.next_nonzero_mod_r(&r);
        let d2 = curve.scalar_mul(&secret_d, &d1, &mut ops);
        (d1, d2, secret_d)
    }

    #[test]
    fn test_01_policy_rejects_special_and_degenerate_curves() {
        assert_eq!(
            validate_non_special_cubic_cover(101, 0, 1),
            Err(CurvePolicyError::SpecialEllipticJInvariant { j_mod_p: 0 })
        );
        assert_eq!(
            validate_non_special_cubic_cover(101, 1, 0),
            Err(CurvePolicyError::SpecialEllipticJInvariant {
                j_mod_p: 1728 % 101
            })
        );
        let mut iso = vec![0u64; 20];
        iso[0] = 3;
        iso[19] = 1;
        assert!(matches!(
            HypCurve9::try_new_ordinary_asymmetric(23, Poly::from_vec(iso, 23)),
            Err(CurvePolicyError::IsotrivialOrSpecialAutomorphism)
        ));
        let c19 = HypCurve9::deterministic_ordinary_asymmetric(19, 1);
        assert_eq!(c19.cartier_manin_rank, 9);
        assert_eq!(
            c19.validate_order_and_subgroup(U256::from_u64(333_744_801_244), U256::from_u64(19)),
            Err(CurvePolicyError::AnomalousOrder)
        );
        assert_eq!(
            HypCurve9::validate_factor_base_size(100, U256::from_u64(15_439)),
            Err(CurvePolicyError::FactorBaseTooLarge)
        );
    }

    #[test]
    fn test_02_fast_km_jac9_axioms_parity_and_group_op_speedup_vs_r4() {
        let inst = find_certified_km_d9_instance(59, 87, 1).unwrap();
        let (fkm, _setup_fpm) = fast_km_from_r4_instance(&inst);
        let km = &inst.km;
        let mut ops_r4 = OpCounter::default();
        let mut ops_r5 = OpCounter::default();

        let a = km.point_class(1, 0, &mut ops_r4).unwrap();
        let b = km.point_class(2, 0, &mut ops_r4).unwrap();
        let c = km.point_class(3, 0, &mut ops_r4).unwrap();

        let r4_before = ops_r4;
        let ab_r4 = km.add(&a, &b, &mut ops_r4).unwrap();
        let a2_r4 = km.add(&a, &a, &mut ops_r4).unwrap();
        let a5_r4 = km.scalar_mul(&U256::from_u64(5), &a, &mut ops_r4).unwrap();
        let r4_fpm = ops_r4.delta_since(&r4_before).fpm();

        let r5_before = ops_r5;
        let ab_r5 = fkm.add(&a, &b, &mut ops_r5).unwrap();
        let a2_r5 = fkm.double(&a, &mut ops_r5).unwrap();
        let a5_r5 = fkm.scalar_mul(&U256::from_u64(5), &a, &mut ops_r5).unwrap();
        let r5_fpm = ops_r5.delta_since(&r5_before).fpm();

        assert!(fkm.eq_class(&ab_r4, &ab_r5, &mut ops_r5));
        assert!(fkm.eq_class(&a2_r4, &a2_r5, &mut ops_r5));
        assert!(fkm.eq_class(&a5_r4, &a5_r5, &mut ops_r5));
        let ba_r5 = fkm.add(&b, &a, &mut ops_r5).unwrap();
        assert!(fkm.eq_class(&ab_r5, &ba_r5, &mut ops_r5));
        let ab_c = fkm.add(&ab_r5, &c, &mut ops_r5).unwrap();
        let bc = fkm.add(&b, &c, &mut ops_r5).unwrap();
        let a_bc = fkm.add(&a, &bc, &mut ops_r5).unwrap();
        assert!(fkm.eq_class(&ab_c, &a_bc, &mut ops_r5));
        let neg_a = fkm.neg(&a, &mut ops_r5).unwrap();
        let zero_chk = fkm.add(&a, &neg_a, &mut ops_r5).unwrap();
        assert!(fkm.is_zero(&zero_chk, &mut ops_r5));
        assert!(
            r5_fpm * 3 < r4_fpm,
            "FastKmJac9 ({}) must beat Round-4 KhuriMakdisiJac9 ({}) by > 3x in FPM!",
            r5_fpm,
            r4_fpm
        );
    }

    #[test]
    fn test_03_r5_l2_2hit_adjoint_quartic_bucketing_drops_to_deg5_and_deg4() {
        let mut ops = OpCounter::default();
        let inst = find_certified_fast_km_d9_instance(101, 130, 1).unwrap();
        let rec = benchmark_2hit_adjoint_quartic_bucketing(
            &inst.fam,
            &inst.adj,
            &inst.smooth_pts,
            &inst.fibers,
            64,
            &mut ops,
        );
        assert_eq!(rec.adjoint_quartic_dim, 3);
        assert!(rec.deg5_2hit_buckets > 0);
        assert!(rec.deg4_3hit_buckets + rec.deg_le3_4plus_hit_buckets > 0);
        assert!(rec.tetragonal_deg4_fibers > 0);
    }

    #[test]
    fn test_04_r5_l2_standalone_fast_km_j_d9_dlp_p59_known_order_and_massive_speedup() {
        let inst = find_certified_fast_km_d9_instance(59, 87, 1).unwrap();
        let (w_d1, w_d2, sd) = make_fast_km_d9_prime_subgroup_instance(&inst, 1).unwrap();
        let rec = solve_standalone_fast_km_j_d9_dlp(
            &inst,
            &w_d1,
            &w_d2,
            Some(inst.cert.largest_prime),
            1,
        )
        .unwrap();
        assert!(rec.verified_direct_fast_km);
        assert!(rec.d1_descent_km_verified && rec.d2_descent_km_verified);
        assert_eq!(rec.d_hat, sd);
        assert!(rec.fb_over_sqrt_r < 0.50);
        assert!(
            rec.total_fpm < 500_000_000,
            "FastKmJac9 DLP at p=59 ({}) must crush R4's 3.69B FPM by > 7x!",
            rec.total_fpm
        );
    }

    #[test]
    fn test_05_r5_l2_standalone_fast_km_j_d9_dlp_order_free_r_none_p59() {
        let inst = find_certified_fast_km_d9_instance(59, 87, 1).unwrap();
        let (w_d1, w_d2, sd) = make_fast_km_d9_prime_subgroup_instance(&inst, 2).unwrap();
        let rec = solve_standalone_fast_km_j_d9_dlp(&inst, &w_d1, &w_d2, None, 2).unwrap();
        assert!(rec.order_free);
        assert!(rec.verified_direct_fast_km);
        assert_eq!(rec.subgroup_r, inst.cert.largest_prime);
        assert_eq!(rec.d_hat, sd);
    }

    #[test]
    fn test_06_r5_l2_standalone_fast_km_j_d9_dlp_higher_prime_p73() {
        let inst = find_certified_fast_km_d9_instance(73, 326, 1).unwrap();
        let (w_d1, w_d2, sd) = make_fast_km_d9_prime_subgroup_instance(&inst, 1).unwrap();
        let rec = solve_standalone_fast_km_j_d9_dlp(
            &inst,
            &w_d1,
            &w_d2,
            Some(inst.cert.largest_prime),
            1,
        )
        .unwrap();
        assert!(rec.verified_direct_fast_km);
        assert_eq!(rec.d_hat, sd);
        assert!(rec.jacobian_order_bits >= 54);
    }

    #[test]
    fn test_07_r5_l4_signsplit_bw8_exact_and_faster_than_r4_delayed_bw8() {
        let r = U256::from_u64(4_173_223);
        let mod_r = ModR::new(r);
        let mut rng = Rng64::new(0x55B8_0009);
        let n_cols = 76usize;
        let secret_d = rng.next_nonzero_mod_r(&r);
        let true_logs: Vec<U256> = (0..n_cols).map(|_| rng.next_nonzero_mod_r(&r)).collect();

        let mut sp_rels = Vec::new();
        let mut int_rels = Vec::new();
        for ri in 0..108 {
            let beta = rng.next_nonzero_mod_r(&r);
            let mut used = std::collections::BTreeSet::new();
            let mut sp_terms = Vec::new();
            let mut it_terms = Vec::new();
            for j in 0..5 {
                let c = (ri * 13 + j * 17 + (rng.next_u64() as usize)) % n_cols;
                if used.insert(c) {
                    let sv = if (j & 1) == 0 { 1i64 } else { -1i64 };
                    let uv = if sv > 0 {
                        U256::ONE
                    } else {
                        mod_r.neg(U256::ONE)
                    };
                    sp_terms.push((c, uv));
                    it_terms.push((c, sv));
                }
            }
            let mut sum = mod_r.mul(beta, secret_d);
            for &(c, cv) in &sp_terms {
                sum = mod_r.add(sum, mod_r.mul(cv, true_logs[c]));
            }
            sp_rels.push(SparseRelation {
                alpha: mod_r.neg(sum),
                beta,
                terms: sp_terms,
            });
            int_rels.push(IntRelation {
                alpha: mod_r.neg(sum),
                beta,
                terms: it_terms,
            });
        }
        let mut ops_r5 = OpCounter::default();
        let mut rng_r5 = Rng64::new(0x7777);
        let sol_r5 = solve_dcap_signsplit_bw8_ablation(
            &sp_rels,
            n_cols,
            1,
            &mod_r,
            &mut rng_r5,
            &mut ops_r5,
        )
        .unwrap();
        let mut ops_r4 = OpCounter::default();
        let mut rng_r4 = Rng64::new(0x7777);
        let sol_r4 = crate::block_wiedemann_b8::solve_dcap_block_wiedemann_b8_ablation(
            &sp_rels,
            n_cols,
            1,
            &mod_r,
            &mut rng_r4,
            &mut ops_r4,
        )
        .unwrap();

        assert_eq!(sol_r5.d_hat, secret_d);
        assert_eq!(sol_r4.d_hat, secret_d);
        assert_eq!(sol_r5.block_b, 8);
        assert!(sol_r5.zero_mul_spmv_ops > 0);
        assert!(sol_r5.seq_spmv_passes < sol_r4.seq_spmv_passes);
        assert!(ops_r5.fpm() < ops_r4.fpm());

        let mut ops_sge = OpCounter::default();
        let sol_sge =
            solve_sge_signsplit_bw8_int(&int_rels, n_cols, &mod_r, &mut rng, &mut ops_sge).unwrap();
        assert_eq!(sol_sge.d_hat, secret_d);
    }

    #[test]
    fn test_08_r5_l3_bigray_signsplit_beats_frozen_r4_on_identical_relations_p23() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(23, 1);
        let cert = kedlaya_order_g9(&curve);
        let (d1, d2, sd) =
            make_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 1);

        let cfg_r4 = R3PureIcConfig::default_for(R3PureIcArm::R4L3BiGraySgeBlockB8Ic, 300_000);
        let rec_r4 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg_r4, 1).unwrap();
        let cfg_r5 = R3PureIcConfig::default_for(R3PureIcArm::R5L3BiGraySgeSignSplitBw8Ic, 300_000);
        let rec_r5 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg_r5, 1).unwrap();

        assert!(rec_r4.verified && rec_r5.verified);
        assert_eq!(rec_r4.d_hat, sd);
        assert_eq!(rec_r5.d_hat, sd);
        assert!(rec_r5.zero_mul_spmv_ops > 0);
        assert!(rec_r5.ops_la.fpm() < rec_r4.ops_la.fpm());
        assert!(rec_r5.ops_total.fpm() < rec_r4.ops_total.fpm());
    }

    #[test]
    fn test_09_r5_l4_dcap4_signsplit_ablation_beats_frozen_r4_at_p29() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(29, 1);
        let cert = kedlaya_order_g9(&curve);
        let (d1, d2, sd) =
            make_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 1);

        let cfg_r4 =
            R3PureIcConfig::default_for(R3PureIcArm::R4L4DelayedBlockWiedemannB8Dcap(4), 400_000);
        let rec_r4 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg_r4, 1).unwrap();
        let cfg_r5 = R3PureIcConfig::default_for(R3PureIcArm::R5L4SignSplitBw8Dcap(4), 400_000);
        let rec_r5 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg_r5, 1).unwrap();

        assert!(rec_r4.verified && rec_r5.verified);
        assert_eq!(rec_r4.d_hat, sd);
        assert_eq!(rec_r5.d_hat, sd);
        assert_eq!(rec_r4.active_cols, rec_r5.active_cols);
        assert!(rec_r5.seq_spmv_passes < rec_r4.seq_spmv_passes);
        assert!(rec_r5.ops_la.fpm() < rec_r4.ops_la.fpm());
    }

    #[test]
    fn test_10_r5_l3_extends_hyperelliptic_ladder_to_p53_52bit_jac() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(53, 1);
        let cert = kedlaya_order_g9(&curve);
        assert!(cert.jacobian_order.bits() >= 51);
        let (d1, d2, sd) =
            make_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 1);
        let cfg_r5 = R3PureIcConfig::default_for(R3PureIcArm::R5L3BiGraySgeSignSplitBw8Ic, 600_000);
        let rec_r5 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg_r5, 1).unwrap();
        assert!(rec_r5.verified);
        assert_eq!(rec_r5.d_hat, sd);
    }

    #[test]
    fn test_11_r5_order_free_unimodular_sge_k4_exact() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 1);
        let cert = kedlaya_order_g9(&curve);
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(0x05F5_CAFE);
        let cofactor = cert.jacobian_order.div_rem(&cert.largest_prime).0;
        let d1 = loop {
            let c = curve.random_divisor(&mut rng, &mut ops);
            let g = curve.scalar_mul(&cofactor, &c, &mut ops);
            if !curve.is_zero(&g)
                && curve.is_zero(&curve.scalar_mul(&cert.largest_prime, &g, &mut ops))
            {
                break g;
            }
        };
        let mut targets = Vec::new();
        let mut secrets = Vec::new();
        for _ in 0..4 {
            let s = rng.next_nonzero_mod_r(&cert.largest_prime);
            targets.push(curve.scalar_mul(&s, &d1, &mut ops));
            secrets.push(s);
        }
        let rec =
            solve_r4_order_free_multi_target_descent(&curve, &d1, &targets, 400_000, 1).unwrap();
        assert!(rec.all_verified);
        assert_eq!(rec.recovered_order, cert.largest_prime);
        assert_eq!(rec.d_hats, secrets);
    }

    #[test]
    fn test_12_pellet_stickelberger_and_scaled_ntt_5way_parity() {
        let cells = benchmark_r4_l1_pellet_and_scaled_ntt(1009, 512, &[256], 256, 1);
        let cell = &cells[0];
        assert_eq!(cell.parity_matches_5way, cell.total_candidates);
        assert!(cell.r4_pellet_addchain_b2_fpm_per_cand < cell.frozen_r3_frob_b2_fpm_per_cand);

        let fp = Fp::new(257);
        let mut rng = Rng64::new(0xD15C_0005);
        let mut ops = OpCounter::default();
        for deg in 2..=9usize {
            let mut c: Vec<u64> = (0..deg).map(|_| rng.next_bounded(257)).collect();
            c.push(1);
            let u = Poly::from_vec(c, 257);
            let before = ops;
            let j_fast = poly_disc_jacobi_divfree(&u, &fp, &mut ops);
            assert_eq!(ops.delta_since(&before).finv, 0);
            let d_ref = poly_disc_subresultant(&u, &fp, &mut ops);
            assert_eq!(j_fast, crate::pellet_ntt::jacobi_symbol(d_ref, 257));
        }
    }

    #[test]
    fn test_13_bigray_zero_fmul_both_axes_and_unimodular_sge_exactness() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(23, 1);
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(0xB16A_0005);
        let fb = curve.factor_base_deg1(&mut ops);
        let even_model = SplitEvenModel9::from_odd_curve(&curve, &fb, &mut ops).unwrap();
        let chain = FixedPFrobeniusChain::new(23);
        let d = curve.random_divisor(&mut rng, &mut ops);
        let mut trials = 0u64;
        let (_rels, m) = fused_bigray_pade_deg9_sieve(
            &even_model,
            &curve,
            &d,
            &fb,
            true,
            &chain,
            4,
            16,
            6,
            SplitMode::EngeGaudryB2,
            &mut rng,
            &mut trials,
            &mut ops,
        );
        assert_eq!(m.gray_axis_fmuls, 0);
        assert_eq!(m.fd_axis_fmuls, 0);

        let r = U256::from_u64(15_439);
        let mod_r = ModR::new(r);
        let prot = vec![false; 8];
        let rels = vec![
            IntRelation {
                alpha: U256::ZERO,
                beta: U256::ONE,
                terms: vec![(0, 1), (1, -1)],
            },
            IntRelation {
                alpha: U256::ZERO,
                beta: U256::ZERO,
                terms: vec![(1, 1), (2, -1)],
            },
        ];
        let sge = markowitz_sge_reduce(&rels, 8, Some(&mod_r), &prot, 10, 10, 34);
        assert!(sge.peeled_singletons + sge.markowitz_eliminated_cols >= 2);
    }

    #[test]
    fn test_14_phi9_adjoint_quintic_and_quartic_vanishing() {
        let mut ops = OpCounter::default();
        let (fam, _octic, smooth_pts, _, _, _, nodes, _, _) =
            construct_phi9_with_rational_node(101, 1, 54).unwrap();
        let adj = compute_phi9_adjoint_spaces(&fam, &smooth_pts, &nodes, &mut ops).unwrap();
        assert_eq!(adj.quintic_basis.len(), 9);
        assert_eq!(adj.quartic_basis.len(), 3);
        assert!(adj.rational_nodes_vanish_all);
    }

    #[test]
    fn test_15_negative_controls_and_deterministic_replay() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 1);
        let cert = kedlaya_order_g9(&curve);
        let (d1, d2, sd) =
            make_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 99);
        let cfg = R3PureIcConfig::default_for(R3PureIcArm::R5L3BiGraySgeSignSplitBw8Ic, 300_000);
        let r1 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg, 99).unwrap();
        let r2 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg, 99).unwrap();
        assert_eq!(r1.d_hat, sd);
        assert_eq!(r1.d_hat, r2.d_hat);
        assert_eq!(r1.ops_total.fpm(), r2.ops_total.fpm());
        assert_eq!(r1.seq_spmv_passes, r2.seq_spmv_passes);

        let mut bad = d2.clone();
        bad.v.c[0] = (bad.v.c[0] + 1) % 19;
        assert!(matches!(
            solve(&curve, &d1, &bad, cert.largest_prime, &cfg, 99),
            Err(SolveError::InvalidDivisor)
        ));
        assert!(matches!(
            solve(&curve, &d1, &d2, U256::from_u64(100), &cfg, 99),
            Err(SolveError::InvalidOrder)
        ));
    }

    #[test]
    fn test_16_kedlaya_order_certifies_p53_and_p139_over_64bit_jac() {
        let c53 = HypCurve9::deterministic_ordinary_asymmetric(53, 1);
        let cert53 = kedlaya_order_g9(&c53);
        assert!(cert53.jacobian_order.bits() >= 51);
        assert!(cert53.largest_prime > U256::from_u64(100_000));

        let c139 = HypCurve9::deterministic_ordinary_asymmetric(139, 1);
        let cert139 = kedlaya_order_g9(&c139);
        assert!(
            cert139.jacobian_order.bits() >= 64,
            "p=139 must have >= 64-bit #Jac (got {} bits)!",
            cert139.jacobian_order.bits()
        );
    }
}

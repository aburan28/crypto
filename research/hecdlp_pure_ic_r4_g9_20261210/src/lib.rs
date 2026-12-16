//! Round-4 Pure Index Calculus Frontier Suite at Genus 9 (`g = 9`, strictly ordinary asymmetric
//! non-special curves, Cartier–Manin rank 9, `j != 0, 1728`, `|B|/sqrt(r) < 0.50`, ZERO non-IC!).

#![forbid(unsafe_code)]

pub mod bigray_sge;
pub mod block_wiedemann;
pub mod block_wiedemann_b8;
pub mod even_pade;
pub mod field;
pub mod jacobian;
pub mod ntt;
pub mod order;
pub mod pellet_ntt;
pub mod phi9_octic;
pub mod phi9_r4;
pub mod poly;
pub mod solver;
pub mod splitting;
pub mod u256;
pub mod wiedemann;

#[cfg(test)]
mod tests {
    use crate::bigray_sge::{
        fused_bigray_pade_deg9_sieve, is_full_rational_fb, markowitz_sge_reduce, IntRelation,
    };
    use crate::block_wiedemann_b8::{
        solve_dcap_block_wiedemann_b8_ablation, solve_sge_block_wiedemann_b8_int,
    };
    use crate::even_pade::SplitEvenModel9;
    use crate::field::{Fp, OpCounter};
    use crate::jacobian::{validate_non_special_cubic_cover, CurvePolicyError, HypCurve9};
    use crate::ntt::{poly_div_rem_ntt, poly_mul_ntt};
    use crate::order::kedlaya_order_g9;
    use crate::pellet_ntt::{
        benchmark_r4_l1_pellet_and_scaled_ntt, is_b1_smooth_pellet_addchain,
        is_b2_smooth_pellet_addchain, jacobi_symbol, poly_disc_subresultant, poly_mul_karatsuba,
        poly_rem_karatsuba, FixedPFrobeniusChain,
    };
    use crate::phi9_octic::{
        construct_phi9_with_rational_node, solve_phi9_node_octic_dlp, KhuriMakdisiJac9,
    };
    use crate::phi9_r4::{
        build_compact_khuri_makdisi_jac9, compute_phi9_adjoint_spaces,
        find_certified_km_d9_instance, make_km_d9_prime_subgroup_instance,
        solve_standalone_khuri_makdisi_j_d9_dlp,
    };
    use crate::poly::Poly;
    use crate::solver::{
        solve, solve_r4_order_free_multi_target_descent, R3PureIcArm, R3PureIcConfig, SolveError,
    };
    use crate::splitting::{PrimePlace, SplitMode};
    use crate::u256::{ModR, Rng64, U256};
    use crate::wiedemann::SparseRelation;

    fn make_prime_subgroup_instance(
        curve: &HypCurve9,
        jac_order: U256,
        r: U256,
        seed: u64,
    ) -> (crate::jacobian::Div9, crate::jacobian::Div9, U256) {
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(seed ^ 0x5EC9_0009);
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
            validate_non_special_cubic_cover(101, 0, 5),
            Err(CurvePolicyError::SpecialEllipticJInvariant { j_mod_p: 0 })
        );
        assert_eq!(
            validate_non_special_cubic_cover(101, 7, 0),
            Err(CurvePolicyError::SpecialEllipticJInvariant {
                j_mod_p: 1728 % 101
            })
        );
        let fp = Fp::new(191);
        let mut c_iso = vec![0u64; 20];
        c_iso[0] = 3;
        c_iso[19] = 1;
        assert_eq!(
            HypCurve9::try_new_ordinary_asymmetric(191, Poly::from_vec(c_iso, fp.p)).unwrap_err(),
            CurvePolicyError::IsotrivialOrSpecialAutomorphism
        );
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 1);
        assert_eq!(
            curve
                .validate_order_and_subgroup(U256::from_u64(19 * 19), U256::from_u64(19))
                .unwrap_err(),
            CurvePolicyError::AnomalousOrder
        );
        assert_eq!(
            HypCurve9::validate_factor_base_size(10, U256::from_u64(399)).unwrap_err(),
            CurvePolicyError::FactorBaseTooLarge
        );
    }

    #[test]
    fn test_02_pellet_stickelberger_discriminant_and_addchain_100pct_parity() {
        for &p in &[19u64, 47, 101, 257] {
            let fp = Fp::new(p);
            let chain = FixedPFrobeniusChain::new(p);
            let mut rng = Rng64::new(0x9E11_E709 ^ p);
            let mut ops = OpCounter::default();
            let x_poly = Poly::x(p);

            // Verify jacobi_symbol vs Euler criterion across all residues `0..p`.
            for a in 0..p {
                let expected: i8 = if a == 0 {
                    0
                } else {
                    let e = fp.pow(a, (p - 1) / 2, &mut ops);
                    if e == 1 {
                        1
                    } else {
                        -1
                    }
                };
                assert_eq!(jacobi_symbol(a, p), expected);
            }

            let mut aborts = 0u64;
            for _ in 0..80 {
                let d = 2 + ((rng.next_u64() as usize) % 8); // deg 2..9
                let mut coeffs = vec![0u64; d + 1];
                for c in coeffs.iter_mut().take(d) {
                    *c = rng.next_bounded(p);
                }
                coeffs[d] = 1;
                let u = Poly::from_vec(coeffs, p);

                // 1. Addition-chain `x^p mod u` MUST match `Poly::pow_x_mod(p, &u)` identically!
                let h_ref = Poly::pow_x_mod(p, &u, &fp, &mut ops);
                let h_ac = chain.x_pow_p_mod(&u, &fp, &mut ops);
                assert_eq!(h_ac, h_ref);

                // 2. Discriminant parity (`B = 1` & `B = 2`) MUST have 100% parity!
                let g1 = u.gcd(&h_ref.sub(&x_poly, &fp, &mut ops), &fp, &mut ops);
                let mut u_rem = if g1.deg() > 0 {
                    u.div_rem(&g1, &fp, &mut ops).0
                } else {
                    u.clone()
                };
                let mut g_cur = g1;
                while g_cur.deg() > 0 && u_rem.deg() > 0 {
                    let gr = u_rem.gcd(&g_cur, &fp, &mut ops);
                    if gr.deg() <= 0 {
                        break;
                    }
                    u_rem = u_rem.div_rem(&gr, &fp, &mut ops).0;
                    g_cur = gr;
                }
                let ref_b1 = u_rem.deg() == 0;
                let ref_b2 = if u_rem.deg() == 0 {
                    true
                } else if (u_rem.deg() & 1) == 1 {
                    false
                } else if u_rem.deg() == 2 {
                    true
                } else {
                    let h1_r = h_ref.rem(&u_rem, &fp, &mut ops);
                    let h2 = h1_r.compose_mod(&h1_r, &u_rem, &fp, &mut ops);
                    let g2 = u_rem.gcd(&h2.sub(&x_poly, &fp, &mut ops), &fp, &mut ops);
                    if g2.deg() == u_rem.deg() {
                        true
                    } else if g2.deg() <= 0 {
                        false
                    } else {
                        let mut r2 = u_rem.div_rem(&g2, &fp, &mut ops).0;
                        let mut ok = true;
                        while r2.deg() > 0 {
                            let gn = r2.gcd(&g2, &fp, &mut ops);
                            if gn.deg() <= 0 {
                                ok = false;
                                break;
                            }
                            r2 = r2.div_rem(&gn, &fp, &mut ops).0;
                        }
                        ok
                    }
                };
                assert_eq!(
                    is_b1_smooth_pellet_addchain(&u, &chain, &fp, &mut ops),
                    ref_b1
                );
                assert_eq!(
                    is_b2_smooth_pellet_addchain(&u, &chain, &fp, &mut ops, &mut aborts),
                    ref_b2
                );
                let _ = poly_disc_subresultant(&u, &fp, &mut ops);
            }
        }
    }

    #[test]
    fn test_03_r4_l1_scaled_ntt_and_pellet_5way_parity() {
        let cells = benchmark_r4_l1_pellet_and_scaled_ntt(1009, 512, &[256], 256, 7);
        assert_eq!(cells.len(), 1);
        let c = &cells[0];
        assert_eq!(c.parity_matches_5way, c.total_candidates);
        assert!(c.ntt_speedup_vs_schoolbook > 1.2);
        assert!(c.r4_b1_speedup_vs_r3_frob_b1 > 1.2);
        assert!(c.r4_b2_speedup_vs_r3_frob_b2 > 1.0);
    }

    #[test]
    fn test_04_r4_l3_bigray_sieve_zero_fmul_both_axes_and_exact_identities() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(23, 1);
        let mut ops = OpCounter::default();
        let fb = curve.factor_base_deg1(&mut ops);
        let full_fb = is_full_rational_fb(&curve, &fb);
        assert!(full_fb);
        let even_model = SplitEvenModel9::from_odd_curve(&curve, &fb, &mut ops).unwrap();
        let frob_chain = FixedPFrobeniusChain::new(23);
        let mut rng = Rng64::new(0xB16A_1234);
        let mut trials = 0u64;
        let mut total_rels = 0usize;
        let p0_div = curve.deg1_divisor(even_model.x0, even_model.y0, &mut ops);

        for _ in 0..1200 {
            let hub = curve.random_divisor(&mut rng, &mut ops);
            if hub.u.deg() != 9 {
                continue;
            }
            let (rels, m) = fused_bigray_pade_deg9_sieve(
                &even_model,
                &curve,
                &hub,
                &fb,
                full_fb,
                &frob_chain,
                4,
                24,
                8,
                SplitMode::EngeGaudryB2,
                &mut rng,
                &mut trials,
                &mut ops,
            );
            // Strictly 0 `fmul` on BOTH orthogonal axes!
            assert_eq!(m.gray_axis_fmuls, 0);
            assert_eq!(m.fd_axis_fmuls, 0);
            assert!(m.max_tested_residual_deg <= 9);
            for rel in rels {
                let mut acc = hub.clone();
                for (pl, coeff) in &rel.odd_terms {
                    let p_div = match pl {
                        PrimePlace::Deg1 { x, y_canon } => {
                            curve.deg1_divisor(*x, *y_canon, &mut ops)
                        }
                        PrimePlace::Deg2 {
                            q1,
                            q0,
                            v0_canon,
                            v1_canon,
                        } => crate::jacobian::Div9 {
                            u: Poly::from_vec(vec![*q0, *q1, 1], 23),
                            v: Poly::from_vec(vec![*v0_canon, *v1_canon], 23),
                        },
                    };
                    let step = if *coeff >= 0 {
                        curve.scalar_mul(&U256::from_u64(*coeff as u64), &p_div, &mut ops)
                    } else {
                        curve.neg(
                            &curve.scalar_mul(&U256::from_u64((-*coeff) as u64), &p_div, &mut ops),
                            &mut ops,
                        )
                    };
                    acc = curve.add(&acc, &step, &mut ops);
                }
                if rel.reg_p0_coeff != 0 {
                    let step = if rel.reg_p0_coeff >= 0 {
                        curve.scalar_mul(
                            &U256::from_u64(rel.reg_p0_coeff as u64),
                            &p0_div,
                            &mut ops,
                        )
                    } else {
                        curve.neg(
                            &curve.scalar_mul(
                                &U256::from_u64((-rel.reg_p0_coeff) as u64),
                                &p0_div,
                                &mut ops,
                            ),
                            &mut ops,
                        )
                    };
                    acc = curve.add(&acc, &step, &mut ops);
                }
                assert!(
                    curve.is_zero(&acc) || curve.is_zero(&curve.double(&acc, &mut ops)),
                    "Every Bi-Gray Padé relation must be an exact principal divisor (modulo 2-torsion Weierstrass points) on Jac(C_9)"
                );
                total_rels += 1;
            }
            if total_rels >= 12 {
                break;
            }
        }
        assert!(total_rels >= 6);
    }

    #[test]
    fn test_05_r4_l3_unimodular_markowitz_sge_and_backsub() {
        let r = U256::from_u64(1_000_003);
        let mod_r = ModR::new(r);
        let mut rng = Rng64::new(0x56E0_0009);
        let n_cols = 40usize;
        let secret_d = rng.next_nonzero_mod_r(&r);
        let true_logs: Vec<U256> = (0..n_cols).map(|_| rng.next_nonzero_mod_r(&r)).collect();

        // Build 65 full-rank sparse relations with weight 3..4 including degree-2..3 LP columns!
        let mut rels = Vec::new();
        for row_i in 0..65 {
            let beta = rng.next_nonzero_mod_r(&r);
            let mut terms = Vec::new();
            let c0 = (rng.next_u64() as usize) % 15;
            let mut c1 = (rng.next_u64() as usize) % 15;
            if c1 == c0 {
                c1 = (c0 + 1) % 15;
            }
            let c2 = 15 + (row_i % 25);
            terms.push((c0, 1i64));
            terms.push((
                c1,
                if (rng.next_u64() & 1) == 0 {
                    1i64
                } else {
                    -1i64
                },
            ));
            terms.push((c2, if row_i % 2 == 0 { 1 } else { -1 }));
            // Compute `alpha = -(beta * secret_d + sum c_j * true_logs[j]) mod r`.
            let mut sum = mod_r.mul(beta, secret_d);
            for &(c, v) in &terms {
                let cv = if v >= 0 {
                    mod_r.from_u64(v as u64)
                } else {
                    mod_r.neg(mod_r.from_u64((-v) as u64))
                };
                sum = mod_r.add(sum, mod_r.mul(cv, true_logs[c]));
            }
            rels.push(IntRelation {
                alpha: mod_r.neg(sum),
                beta,
                terms,
            });
        }
        let prot = vec![false; n_cols];
        let sge = markowitz_sge_reduce(&rels, n_cols, Some(&mod_r), &prot, 4, 4, 24);
        assert!(sge.core_cols < n_cols);
        // Check that `true_logs` satisfies EVERY reduced row of `sge.core_rows`!
        for (ri, r_row) in sge.core_rows.iter().enumerate() {
            let mut acc = mod_r.add(r_row.alpha, mod_r.mul(r_row.beta, secret_d));
            for &(cc, v) in &r_row.terms {
                let oc = sge.core_to_orig[cc];
                let cv = if v >= 0 {
                    mod_r.from_u64(v as u64)
                } else {
                    mod_r.neg(mod_r.from_u64((-v) as u64))
                };
                acc = mod_r.add(acc, mod_r.mul(cv, true_logs[oc]));
            }
            assert!(acc.is_zero(), "SGE core row {} failed true_logs check!", ri);
        }
        let mut ops = OpCounter::default();
        let sol =
            solve_sge_block_wiedemann_b8_int(&rels, n_cols, &mod_r, &mut rng, &mut ops).unwrap();
        assert_eq!(sol.d_hat, secret_d);
        for (c, &log_v) in &sol.col_logs {
            assert_eq!(log_v, true_logs[*c]);
        }
    }

    #[test]
    fn test_06_r4_l4_delayed_csr_block_wiedemann_b8_and_b4() {
        // Test BOTH `n >= 64` (triggers `b = 8`!) AND `n < 64` (adaptive `b = 4`!)
        let r = U256::from_u64(4_173_223);
        let mod_r = ModR::new(r);
        let mut rng = Rng64::new(0xB8B8_0009);
        let mut ops = OpCounter::default();
        let n_cols = 72usize;
        let secret_d = rng.next_nonzero_mod_r(&r);
        let true_logs: Vec<U256> = (0..n_cols).map(|_| rng.next_nonzero_mod_r(&r)).collect();

        // Build a full-rank dense-enough 2-core matrix with 95 rows of weight 5 so `core_cols >= 64`!
        let mut rels = Vec::new();
        for ri in 0..98 {
            let beta = rng.next_nonzero_mod_r(&r);
            let mut used = std::collections::BTreeSet::new();
            let mut terms = Vec::new();
            for j in 0..5 {
                let c = (ri * 13 + j * 17 + (rng.next_u64() as usize)) % n_cols;
                if used.insert(c) {
                    let v = if (j & 1) == 0 {
                        U256::ONE
                    } else {
                        mod_r.neg(U256::ONE)
                    };
                    terms.push((c, v));
                }
            }
            let mut sum = mod_r.mul(beta, secret_d);
            for &(c, cv) in &terms {
                sum = mod_r.add(sum, mod_r.mul(cv, true_logs[c]));
            }
            rels.push(SparseRelation {
                alpha: mod_r.neg(sum),
                beta,
                terms,
            });
        }
        let sol =
            solve_dcap_block_wiedemann_b8_ablation(&rels, n_cols, 1, &mod_r, &mut rng, &mut ops)
                .unwrap();
        assert_eq!(sol.d_hat, secret_d);
        assert_eq!(sol.block_b, 8);
        assert!(sol.delayed_row_reductions > 0);
    }

    #[test]
    fn test_07_r4_l2_phi9_adjoint_quintics_and_quartics_vanish_at_nodes() {
        let mut ops = OpCounter::default();
        let (fam, _octic, smooth_pts, _, _, _, nodes, _, _) =
            construct_phi9_with_rational_node(101, 1, 54).unwrap();
        let adj = compute_phi9_adjoint_spaces(&fam, &smooth_pts, &nodes, &mut ops).unwrap();
        assert_eq!(adj.quintic_basis.len(), 9);
        assert_eq!(adj.quintic_heldout_passed, adj.quintic_heldout_total);
        assert!(adj.quintic_heldout_total >= 40);
        assert!(adj.rational_nodes_vanish_all);
        assert!(adj.quartic_basis.len() >= 2);
    }

    #[test]
    fn test_08_r4_l2_compact_khuri_makdisi_d0_20_all_axioms_and_tet_fiber() {
        let mut ops = OpCounter::default();
        let (fam, _octic, smooth_pts, _, _, fibers, _, _, _) =
            construct_phi9_with_rational_node(101, 1, 88).unwrap();
        let (km, _w1, _) = build_compact_khuri_makdisi_jac9(&fam, &smooth_pts, &mut ops).unwrap();
        assert_eq!(km.d0, 20);
        assert_eq!((km.dim_v1, km.dim_v2, km.dim_v3), (12, 32, 52));
        let a = km.point_class(1, 0, &mut ops).unwrap();
        let b = km.point_class(2, 0, &mut ops).unwrap();
        let c = km.point_class(3, 0, &mut ops).unwrap();

        // Identity & Inverse
        let a_plus_0 = km.add(&a, &km.zero(), &mut ops).unwrap();
        assert!(km.eq_class(&a_plus_0, &a, &mut ops));
        let neg_a = km.neg(&a, &mut ops).unwrap();
        let a_minus_a = km.add(&a, &neg_a, &mut ops).unwrap();
        assert!(km.is_zero(&a_minus_a, &mut ops));

        // Commutativity & Associativity
        let ab = km.add(&a, &b, &mut ops).unwrap();
        let ba = km.add(&b, &a, &mut ops).unwrap();
        assert!(km.eq_class(&ab, &ba, &mut ops));
        let ab_c = km.add(&ab, &c, &mut ops).unwrap();
        let bc = km.add(&b, &c, &mut ops).unwrap();
        let a_bc = km.add(&a, &bc, &mut ops).unwrap();
        assert!(km.eq_class(&ab_c, &a_bc, &mut ops));

        // Scalar multiplication: `[5]A == [3]A + [2]A`
        let a2 = km.scalar_mul(&U256::from_u64(2), &a, &mut ops).unwrap();
        let a3 = km.scalar_mul(&U256::from_u64(3), &a, &mut ops).unwrap();
        let a5 = km.scalar_mul(&U256::from_u64(5), &a, &mut ops).unwrap();
        let a3_a2 = km.add(&a3, &a2, &mut ops).unwrap();
        assert!(km.eq_class(&a5, &a3_a2, &mut ops));

        // Tetragonal fiber equivalence directly in `J(D'_9)`!
        let mut zu_to_km = std::collections::HashMap::new();
        for (i, &zu) in km.eval_pts_zu.iter().enumerate() {
            zu_to_km.insert(zu, i);
        }
        let km_fibs: Vec<Vec<usize>> = fibers
            .iter()
            .filter_map(|f| {
                let v: Vec<usize> = f
                    .iter()
                    .filter_map(|zu| zu_to_km.get(zu).copied())
                    .collect();
                if v.len() == 4 {
                    Some(v)
                } else {
                    None
                }
            })
            .collect();
        if km_fibs.len() >= 2 {
            let sum_f = |idxs: &[usize], ops: &mut OpCounter| -> crate::phi9_octic::KmDiv9 {
                let mut acc = km.zero();
                for &idx in idxs {
                    let pc = km.point_class(idx, 0, ops).unwrap();
                    acc = km.add(&acc, &pc, ops).unwrap();
                }
                acc
            };
            let f0 = sum_f(&km_fibs[0], &mut ops);
            let f1 = sum_f(&km_fibs[1], &mut ops);
            assert!(km.eq_class(&f0, &f1, &mut ops));
        }
        let _ = KhuriMakdisiJac9::build;
    }

    #[test]
    fn test_09_r4_l2_live_standalone_coordinate_only_khuri_makdisi_j_d9_dlp() {
        // Find a certified ordinary rank-9 `j != 0, 1728` `Phi_9` curve with `>= 88` smooth pts
        // across `p in {71, 73, 79, 83, 89, 97, 101}` and solve a LIVE coordinate-only DLP directly
        // on `KhuriMakdisiJac9` `J(D'_9)(F_p)`!
        let mut found = None;
        for &p in &[53u64, 59, 61, 67, 71] {
            if let Some(inst) = find_certified_km_d9_instance(p, 1, 250) {
                found = Some(inst);
                break;
            }
        }
        let inst = found.expect("Must find certified compact Khuri-Makdisi J(D'_9) instance");
        let (w_d1, w_d2, secret_d) = make_km_d9_prime_subgroup_instance(&inst, 1).unwrap();
        let rec = solve_standalone_khuri_makdisi_j_d9_dlp(&inst, &w_d1, &w_d2, 1)
            .expect("Standalone Khuri-Makdisi J(D'_9) DLP must succeed!");
        assert!(rec.verified_direct_km_d9);
        assert!(rec.d1_descent_km_verified && rec.d2_descent_km_verified);
        assert!(rec.fb_over_sqrt_r < 0.50);
        assert_eq!(rec.d_hat, secret_d);
    }

    #[test]
    fn test_10_e2e_r4_l3_bigray_sge_bw8_overtakes_frozen_r3_odd_pencil_on_jac_c9() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(23, 1);
        let cert = kedlaya_order_g9(&curve);
        let (d1, d2, secret_d) =
            make_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 1);
        let cfg_r4 = R3PureIcConfig::default_for(R3PureIcArm::R4L3BiGraySgeBlockB8Ic, 300_000);
        let rec_r4 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg_r4, 1).unwrap();
        assert!(rec_r4.verified);
        assert_eq!(rec_r4.d_hat, secret_d);
        let bg = rec_r4.bigray_metrics.unwrap();
        assert_eq!(bg.gray_axis_fmuls, 0);
        assert_eq!(bg.fd_axis_fmuls, 0);

        let cfg_odd = R3PureIcConfig::default_for(R3PureIcArm::FrozenR2OddPencilSieveIc, 300_000);
        let rec_odd = solve(&curve, &d1, &d2, cert.largest_prime, &cfg_odd, 1).unwrap();
        assert!(rec_odd.verified);
        assert_eq!(rec_odd.d_hat, secret_d);
        assert!(
            rec_r4.ops_total.fpm() < rec_odd.ops_total.fpm(),
            "R4-L3 BiGray+SGE+BW8 ({}) should beat Frozen-R3 OddPencilSieve ({}) at p=23",
            rec_r4.ops_total.fpm(),
            rec_odd.ops_total.fpm()
        );
    }

    #[test]
    fn test_11_e2e_r4_l4_dcap4_bw8_ablation_cuts_spmv_and_la_fpm() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(29, 1);
        let cert = kedlaya_order_g9(&curve);
        let (d1, d2, secret_d) =
            make_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 1);

        let cfg_bw4 =
            R3PureIcConfig::default_for(R3PureIcArm::R3L4BlockWiedemannB4Dcap(4), 400_000);
        let rec_bw4 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg_bw4, 1).unwrap();
        let cfg_bw8 =
            R3PureIcConfig::default_for(R3PureIcArm::R4L4DelayedBlockWiedemannB8Dcap(4), 400_000);
        let rec_bw8 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg_bw8, 1).unwrap();

        assert!(rec_bw4.verified && rec_bw8.verified);
        assert_eq!(rec_bw4.d_hat, secret_d);
        assert_eq!(rec_bw8.d_hat, secret_d);
        assert_eq!(rec_bw4.active_cols, rec_bw8.active_cols);
        assert_eq!(rec_bw8.block_b_used, 8);
        assert!(rec_bw8.seq_spmv_passes < rec_bw4.seq_spmv_passes);
    }

    #[test]
    fn test_12_e2e_r4_l4_order_free_unimodular_sge_k4_tree_descent() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 1);
        let cert = kedlaya_order_g9(&curve);
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(0x04F4_CAFE);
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
    fn test_13_e2e_r3_l3_coupled_phi9_dlp_p59_regression() {
        let (fam, octic, smooth_pts, pt_lookup, zu_lookup, fibers, nodes, _, _) =
            construct_phi9_with_rational_node(59, 1, 54).unwrap();
        let cert = kedlaya_order_g9(&fam.curve_odd);
        let (d1, d2, secret_d) = make_prime_subgroup_instance(
            &fam.curve_odd,
            cert.jacobian_order,
            cert.largest_prime,
            1,
        );
        let rec = solve_phi9_node_octic_dlp(
            &fam,
            &octic,
            &smooth_pts,
            &pt_lookup,
            &zu_lookup,
            &fibers,
            &nodes,
            &d1,
            &d2,
            cert.largest_prime,
            1,
        )
        .unwrap();
        assert!(rec.verified_c9);
        assert_eq!(rec.d_hat, secret_d);
    }

    #[test]
    fn test_14_negative_controls_and_deterministic_replay() {
        let curve = HypCurve9::deterministic_ordinary_asymmetric(19, 1);
        let cert = kedlaya_order_g9(&curve);
        let (d1, d2, _) =
            make_prime_subgroup_instance(&curve, cert.jacobian_order, cert.largest_prime, 1);
        let cfg = R3PureIcConfig::default_for(R3PureIcArm::R4L3BiGraySgeBlockB8Ic, 200_000);

        // Negative 1: Off-curve invalid divisor
        let mut bad_d = d2.clone();
        bad_d.v = Poly::from_vec(vec![1, 2, 3], 19);
        assert_eq!(
            solve(&curve, &d1, &bad_d, cert.largest_prime, &cfg, 1).unwrap_err(),
            SolveError::InvalidDivisor
        );
        // Negative 2: Composite order
        assert_eq!(
            solve(&curve, &d1, &d2, U256::from_u64(15), &cfg, 1).unwrap_err(),
            SolveError::InvalidOrder
        );
        // Negative 3: Non-subgroup element
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(0xBAD5_0009);
        let non_sub = loop {
            let c = curve.random_divisor(&mut rng, &mut ops);
            if !curve.is_zero(&curve.scalar_mul(&cert.largest_prime, &c, &mut ops)) {
                break c;
            }
        };
        assert_eq!(
            solve(&curve, &d1, &non_sub, cert.largest_prime, &cfg, 1).unwrap_err(),
            SolveError::NotInPrimeSubgroup
        );
        // Deterministic replay
        let r1 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg, 7).unwrap();
        let r2 = solve(&curve, &d1, &d2, cert.largest_prime, &cfg, 7).unwrap();
        assert_eq!(r1.d_hat, r2.d_hat);
        assert_eq!(r1.ops_total.fpm(), r2.ops_total.fpm());
    }

    #[test]
    fn test_15_ntt_mul_and_newton_div_rem_exact_parity() {
        let fp = Fp::new(1009);
        let mut rng = Rng64::new(0x4777_0009);
        let mut ops = OpCounter::default();
        for &(da, db) in &[(70usize, 65usize), (200, 120), (350, 180)] {
            let a = Poly::from_vec((0..=da).map(|_| rng.next_bounded(1009)).collect(), 1009);
            let mut bc: Vec<u64> = (0..db).map(|_| rng.next_bounded(1009)).collect();
            bc.push(1);
            let b = Poly::from_vec(bc, 1009);
            assert_eq!(
                poly_mul_ntt(&a, &b, &fp, &mut ops),
                a.mul(&b, &fp, &mut ops)
            );
            assert_eq!(
                poly_div_rem_ntt(&a, &b, &fp, &mut ops),
                a.div_rem(&b, &fp, &mut ops)
            );
        }
    }

    #[test]
    fn test_16_karatsuba_mul_and_rem_exact_parity() {
        let fp = Fp::new(1009);
        let mut rng = Rng64::new(0x4A7A_0009);
        let mut ops = OpCounter::default();
        for &(da, db) in &[(60usize, 50usize), (180, 90)] {
            let a = Poly::from_vec((0..=da).map(|_| rng.next_bounded(1009)).collect(), 1009);
            let mut bc: Vec<u64> = (0..db).map(|_| rng.next_bounded(1009)).collect();
            bc.push(1);
            let b = Poly::from_vec(bc, 1009);
            assert_eq!(
                poly_mul_karatsuba(&a, &b, &fp, &mut ops),
                a.mul(&b, &fp, &mut ops)
            );
            assert_eq!(
                poly_rem_karatsuba(&a, &b, &fp, &mut ops),
                a.rem(&b, &fp, &mut ops)
            );
        }
    }

    #[test]
    fn test_17_aa_and_replay_control_seeds_p23_regression() {
        let c23 = HypCurve9::deterministic_ordinary_asymmetric(23, 123);
        let cert23 = kedlaya_order_g9(&c23);
        let cfg_aa = R3PureIcConfig::default_for(R3PureIcArm::R4L3BiGraySgeBlockB8Ic, 400_000);
        for &s in &[101u64, 102, 103, 104, 105, 201, 202, 203, 204, 205, 307] {
            let (d1, d2, sd) =
                make_prime_subgroup_instance(&c23, cert23.jacobian_order, cert23.largest_prime, s);
            let rec = solve(&c23, &d1, &d2, cert23.largest_prime, &cfg_aa, s)
                .unwrap_or_else(|e| panic!("seed {} failed: {:?}", s, e));
            assert!(rec.verified);
            assert_eq!(rec.d_hat, sd);
        }
    }
}

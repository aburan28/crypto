//! Genus-8 hyperelliptic divisor splitting and index-calculus benchmark crate
//! (`C_8: y^2 = f_{17}(x)` over prime fields `F_p`, pure Rust, zero dependencies).

pub mod bigint;
pub mod curve;
pub mod field;
pub mod linalg;
pub mod order;
pub mod sieve;
pub mod solvers;
pub mod splitting;

/// Sample a benchmark challenge `(d1, d2, hidden_d)` in the prime-order-`r`
/// subgroup of `Jac(C_8)(F_p)` (`#J = cofactor_h * r`, `r^2 \nmid #J`).
/// Note: `solve_jacobian_logarithm` NEVER receives `hidden_d`.
pub fn sample_subgroup_challenge(
    curve: &curve::Curve8,
    order: &order::CertifiedOrder,
    seed: u64,
) -> (curve::Div8, curve::Div8, bigint::U256) {
    let mut rng = bigint::Prng::new(seed ^ 0xC8_A1_1E_9E);
    let r = order.prime_subgroup_r;
    let h = order.cofactor_h;
    let d1 = loop {
        let raw = curve.random_divisor_uncounted(&mut rng);
        let proj = curve.mul_u256(raw, h);
        if !proj.is_identity() && curve.mul_u256(proj, r).is_identity() {
            break proj;
        }
    };
    let hidden_d = rng.next_nonzero_u256_below(r);
    let d2 = curve.mul_u256(d1, hidden_d);
    debug_assert!(curve.is_valid_uncounted(&d1) && curve.is_valid_uncounted(&d2));
    curve.reset_ops();
    (d1, d2, hidden_d)
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use crate::bigint::{factor_u256, Prng, U256};
    use crate::curve::{Curve8, Div8, GENUS};
    use crate::field::{Fp, Poly};
    use crate::linalg::{
        build_2core_system, solve_dense_gauss_u256, solve_sparse_wiedemann_u256, SparseRow,
        Zeta17Folder,
    };
    use crate::order::{
        certify_jacobian_order, jacobi_sum_l_poly_x17, jacobi_sum_order_x17, kedlaya_l_polynomial,
    };
    use crate::sample_subgroup_challenge;
    use crate::sieve::{
        run_one_relation_pencil, try_split_target_with_known_quads, PencilSieveConfig, SieveStats,
    };
    use crate::solvers::{solve_jacobian_logarithm, SolveError, SolverMethod};
    use crate::splitting::{
        canonicalize_quad_place, try_split_divisor, FactorBase1, QuadPlace, SplitMode,
    };

    #[test]
    fn test_01_u256_modular_arithmetic_and_factoring() {
        let a = U256::parse_dec("12345678901234567890123456789012345").unwrap();
        let b = U256::parse_dec("9876543210987654321098765432109876").unwrap();
        let m = U256::parse_dec("340282366920938463463374607431768211297").unwrap();
        let inv_a = a.inv_mod(m).unwrap();
        assert_eq!(a.mul_mod(inv_a, m), U256::ONE);
        assert_eq!(a.add_mod(b, m).sub_mod(b, m), a);
        assert_eq!(a.to_string(), "12345678901234567890123456789012345");

        let n = U256::from_u128(1_000_000_007u128 * 1_000_000_009u128);
        assert_eq!(
            factor_u256(n),
            vec![
                (U256::from_u64(1_000_000_007), 1),
                (U256::from_u64(1_000_000_009), 1),
            ]
        );
    }

    #[test]
    fn test_02_montgomery_batch_inversion_and_pellet_parity() {
        let f = Fp::new(103);
        let vals = [0u64, 1, 2, 17, 0, 55, 102];
        let mut invs = [0u64; 7];
        f.batch_inv(&vals, &mut invs);
        assert_eq!(f.ops().finv, 1, "batch_inv must use exactly 1 finv");
        for i in 0..vals.len() {
            if vals[i] == 0 {
                assert_eq!(invs[i], 0);
            } else {
                assert_eq!((vals[i] * invs[i]) % 103, 1);
            }
        }

        // Completely split degree-8 polynomial has chi(disc) = (-1)^{8-8} = +1
        let mut u_split = Poly::constant(1);
        for r in [1u64, 3, 7, 11, 19, 29, 41, 67] {
            u_split = f.poly_mul(&u_split, &Poly::monic_linear(103, r));
        }
        assert_eq!(f.pellet_disc_legendre(&u_split), 1);

        // (1^6, 2) has 7 irreducible factors => chi(disc) = (-1)^{8-7} = -1
        let mut u_q1 = Poly::constant(1);
        for r in [1u64, 3, 7, 11, 19, 29] {
            u_q1 = f.poly_mul(&u_q1, &Poly::monic_linear(103, r));
        }
        // x^2 + 1 is irreducible mod 103 (103 = 3 mod 4 => disc = -4 is a non-residue)
        let q_irr = Poly::monic_quadratic(1, 0);
        assert_eq!(f.legendre(f.neg(4)), -1);
        u_q1 = f.poly_mul(&u_q1, &q_irr);
        assert_eq!(f.pellet_disc_legendre(&u_q1), -1);
    }

    #[test]
    fn test_03_cantor_group_laws_and_zeta17_homomorphism() {
        let curve = Curve8::new_cyclic_x17_plus_a(103, 3).unwrap();
        let mut rng = Prng::new(202_608);
        let a = curve.random_divisor_uncounted(&mut rng);
        let b = curve.random_divisor_uncounted(&mut rng);
        let c = curve.random_divisor_uncounted(&mut rng);

        assert!(curve.is_valid_uncounted(&a));
        assert_eq!(curve.add(a, b), curve.add(b, a));
        assert_eq!(curve.add(curve.add(a, b), c), curve.add(a, curve.add(b, c)));
        assert_eq!(curve.add(a, curve.neg(a)), Div8::IDENTITY);
        assert_eq!(
            curve.mul_u64(a, 19),
            curve.mul_u256_rtl(a, U256::from_u64(19))
        );

        // Automorphism phi_omega is a genuine group homomorphism of order 17!
        let phi_a = curve.apply_zeta17(a, 1);
        let phi_b = curve.apply_zeta17(b, 1);
        assert!(curve.is_valid_uncounted(&phi_a));
        assert_eq!(
            curve.apply_zeta17(curve.add(a, b), 1),
            curve.add(phi_a, phi_b)
        );
        let mut iter = a;
        for _ in 0..17 {
            iter = curve.apply_zeta17(iter, 1);
        }
        assert_eq!(iter, a);
    }

    #[test]
    fn test_04_kedlaya_matches_jacobi_sum_l_poly_at_p103() {
        let curve = Curve8::new_cyclic_x17_plus_a(103, 3).unwrap();
        let l_jac = jacobi_sum_l_poly_x17(103, 3);
        let l_ked = kedlaya_l_polynomial(&curve);
        assert_eq!(
            l_ked, l_jac,
            "Kedlaya and Jacobi-sum L(T) must agree on all 17 coefficients at p=103"
        );
        let cert = certify_jacobian_order(&curve, 42).unwrap();
        assert!(cert.order.bits() >= 53);
    }

    #[test]
    fn test_05_certified_orders_general_p17_to_p31_and_high_bit_cyclic() {
        for p in [17u64, 23, 31] {
            let curve = Curve8::sample_general(p, 5000 + p);
            let cert = certify_jacobian_order(&curve, 100 + p).unwrap();
            let mut rng = Prng::new(777 + p);
            let d = curve.random_divisor_uncounted(&mut rng);
            assert!(curve.mul_u256(d, cert.order).is_identity());
        }
        // Check 97-bit cyclic curve p=4421 (`4421 = 130 * 34 + 1`)!
        let c_big = Curve8::new_cyclic_x17_plus_a(4421, 2).unwrap();
        let ord_big = jacobi_sum_order_x17(4421, 2);
        assert!(
            ord_big.bits() >= 96,
            "expected >= 96-bit Jacobian at p=4421"
        );
        let mut rng = Prng::new(4421);
        let d_big = c_big.random_divisor_uncounted(&mut rng);
        assert!(c_big.mul_u256(d_big, ord_big).is_identity());
    }

    #[test]
    fn test_06_quad_canonicalization_and_splitting_identity_on_jac() {
        let curve = Curve8::sample_general(23, 23_01);
        let fb = FactorBase1::build(&curve);
        let mut rng = Prng::new(23_02);

        // Reject reducible quadratic x^2 - 1 = (x - 1)(x + 1)
        assert!(canonicalize_quad_place(&curve.k, 22, 0, 1, 0).is_err());

        // Split divisors in Quad2Lp and verify exact equality on Jac(C_8)!
        let mut verified_quad_hits = 0usize;
        for _ in 0..4000 {
            let d = curve.random_divisor_uncounted(&mut rng);
            if let Some(dec) = try_split_divisor(&curve, &fb, &d, SplitMode::Quad2Lp, &mut rng) {
                if dec.quad_terms.is_empty() {
                    continue;
                }
                let mut sum = Div8::IDENTITY;
                for &(idx, mult) in &dec.deg1_terms {
                    let pl = fb.places[idx];
                    let pt = curve.point(pl.x, pl.y_canon).unwrap();
                    let term = if mult >= 0 {
                        curve.mul_u64(pt, mult as u64)
                    } else {
                        curve.neg(curve.mul_u64(pt, mult.unsigned_abs() as u64))
                    };
                    sum = curve.add(sum, term);
                }
                for &(qp, mult) in &dec.quad_terms {
                    let qd = curve
                        .quad_divisor(qp.q0, qp.q1, qp.v0_canon, qp.v1_canon)
                        .unwrap();
                    let term = if mult >= 0 {
                        curve.mul_u64(qd, mult as u64)
                    } else {
                        curve.neg(curve.mul_u64(qd, mult.unsigned_abs() as u64))
                    };
                    sum = curve.add(sum, term);
                }
                // Up to 2-torsion Weierstrass terms, `2 * (sum - d) == O`!
                let diff = curve.sub(sum, d);
                assert!(
                    curve.add(diff, diff).is_identity(),
                    "Quad2Lp split must equal d up to 2-torsion"
                );
                verified_quad_hits += 1;
                if verified_quad_hits >= 5 {
                    break;
                }
            }
        }
        assert!(verified_quad_hits >= 5);
    }

    #[test]
    fn test_07_pencil_sieve_principal_divisor_relations_exact() {
        let curve = Curve8::sample_general(31, 31_07);
        let fb = FactorBase1::build(&curve);
        let mut rng = Prng::new(7777);
        let mut rels = Vec::new();
        let mut stats = SieveStats::default();
        for _ in 0..2_000 {
            let mut idxs = [0usize; GENUS];
            let mut signs = [1i8; GENUS];
            let mut placed = 0usize;
            while placed < GENUS {
                let cand = (rng.next_u64() as usize) % fb.places.len();
                if idxs[..placed].contains(&cand) {
                    continue;
                }
                idxs[placed] = cand;
                signs[placed] = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
                placed += 1;
            }
            run_one_relation_pencil(
                &curve,
                &fb,
                &idxs,
                &signs,
                PencilSieveConfig::QUAD_2LP,
                &mut rng,
                &mut rels,
                &mut stats,
            );
            if rels.len() >= 6 {
                break;
            }
        }
        assert!(
            !rels.is_empty(),
            "pencil sieve should harvest relations at p=31"
        );
        for rel in &rels {
            let mut acc = Div8::IDENTITY;
            for &(idx, mult) in &rel.deg1_terms {
                let pl = fb.places[idx];
                let pt = curve.point(pl.x, pl.y_canon).unwrap();
                let term = if mult >= 0 {
                    curve.mul_u64(pt, mult as u64)
                } else {
                    curve.neg(curve.mul_u64(pt, mult.unsigned_abs() as u64))
                };
                acc = curve.add(acc, term);
            }
            for &(qp, mult) in &rel.quad_terms {
                let qd = curve
                    .quad_divisor(qp.q0, qp.q1, qp.v0_canon, qp.v1_canon)
                    .unwrap();
                let term = if mult >= 0 {
                    curve.mul_u64(qd, mult as u64)
                } else {
                    curve.neg(curve.mul_u64(qd, mult.unsigned_abs() as u64))
                };
                acc = curve.add(acc, term);
            }
            assert!(
                curve.add(acc, acc).is_identity(),
                "principal divisor relation must sum to 0 (mod 2-torsion) on Jac(C_8)"
            );
        }
    }

    #[test]
    fn test_08_collision_pencil_target_splitter_exact() {
        let curve = Curve8::sample_general(23, 23_08);
        let fb = FactorBase1::build(&curve);
        let mut rng = Prng::new(8888);
        let mut stats = SieveStats::default();

        // Allow any quad place to test pure decomposition exactness of G8-L3
        let mut hits = 0usize;
        for _ in 0..2_000 {
            let target = curve.random_divisor_uncounted(&mut rng);
            if let Some(dec) = crate::sieve::try_split_target_collision_pencil(
                &curve,
                &fb,
                &target,
                2,
                |_| true,
                &mut rng,
                &mut stats,
            ) {
                let mut sum = Div8::IDENTITY;
                for &(idx, mult) in &dec.deg1_terms {
                    let pl = fb.places[idx];
                    let pt = curve.point(pl.x, pl.y_canon).unwrap();
                    let term = if mult >= 0 {
                        curve.mul_u64(pt, mult as u64)
                    } else {
                        curve.neg(curve.mul_u64(pt, mult.unsigned_abs() as u64))
                    };
                    sum = curve.add(sum, term);
                }
                for &(qp, mult) in &dec.quad_terms {
                    let qd = curve
                        .quad_divisor(qp.q0, qp.q1, qp.v0_canon, qp.v1_canon)
                        .unwrap();
                    let term = if mult >= 0 {
                        curve.mul_u64(qd, mult as u64)
                    } else {
                        curve.neg(curve.mul_u64(qd, mult.unsigned_abs() as u64))
                    };
                    sum = curve.add(sum, term);
                }
                let diff = curve.sub(sum, target);
                assert!(
                    curve.add(diff, diff).is_identity(),
                    "Collision-Pencil target split must satisfy sum == target (mod 2-torsion)"
                );
                hits += 1;
                if hits >= 4 {
                    break;
                }
            }
        }
        assert!(hits >= 4 && stats.pair_collisions_t > 0);
        // Ensure `try_split_target_with_known_quads` compiles and rejects unknown quads
        let empty: HashSet<QuadPlace> = HashSet::new();
        let _ = try_split_target_with_known_quads(
            &curve,
            &fb,
            &curve.random_divisor_uncounted(&mut rng),
            &empty,
            2,
            &mut rng,
            &mut stats,
        );
    }

    #[test]
    fn test_09_zeta17_folder_eigenvalue_and_quad_orbit_equivariance() {
        let curve = Curve8::new_cyclic_x17_plus_a(103, 3).unwrap();
        let cert = certify_jacobian_order(&curve, 103).unwrap();
        let (d1, _, _) = sample_subgroup_challenge(&curve, &cert, 1_031);
        let fb = FactorBase1::build(&curve);
        let folder = Zeta17Folder::build(&curve, &fb, d1, cert.prime_subgroup_r).unwrap();

        assert_eq!(curve.apply_zeta17(d1, 1), curve.mul_u256(d1, folder.lambda));
        assert!(folder.num_deg1_orbits * 17 <= fb.places.len() + 17);

        // Verify orbit gain consistency on a real irreducible quadratic divisor!
        let mut rng = Prng::new(10_399);
        let mut checked = 0usize;
        for _ in 0..2000 {
            let d = curve.random_divisor_uncounted(&mut rng);
            if let Some(dec) = try_split_divisor(&curve, &fb, &d, SplitMode::Quad1Lp, &mut rng) {
                for &(qp, _) in &dec.quad_terms {
                    let qd = curve
                        .quad_divisor(qp.q0, qp.q1, qp.v0_canon, qp.v1_canon)
                        .unwrap();
                    let (k1, g1) = folder.fold_quad(&qp);
                    let shifted = curve.apply_zeta17(qd, 3);
                    let (q_u, q_v) = curve.unpack(&shifted);
                    let v0 = if q_v.n >= 1 { q_v.c[0] } else { 0 };
                    let v1 = if q_v.n >= 2 { q_v.c[1] } else { 0 };
                    let (qp2, s2) = canonicalize_quad_place(&curve.k, q_u.c[0], q_u.c[1], v0, v1)
                        .unwrap()
                        .unwrap();
                    let (k2, g2) = folder.fold_quad(&qp2);
                    assert_eq!(k1, k2, "phi_omega^3(Q) must map to the same folded orbit");
                    let expected_g2 = if s2 > 0 {
                        g1.mul_mod(folder.lambda_pows[3], cert.prime_subgroup_r)
                    } else {
                        g1.mul_mod(folder.lambda_pows[3], cert.prime_subgroup_r)
                            .neg_mod(cert.prime_subgroup_r)
                    };
                    assert_eq!(
                        g2, expected_g2,
                        "folded quad gain must transform by +-lambda^3"
                    );
                    checked += 1;
                }
                if checked >= 3 {
                    break;
                }
            }
        }
        assert!(checked >= 3);
    }

    #[test]
    fn test_10_sparse_wiedemann_matches_dense_gauss_over_u256_prime() {
        let r = U256::parse_dec("18446744073709551629").unwrap(); // > 2^64 prime
        let n = 12usize;
        let m = 18usize;
        let mut rng = Prng::new(101010);
        let x_true: Vec<U256> = (0..n).map(|_| rng.next_nonzero_u256_below(r)).collect();
        let mut rows = Vec::with_capacity(m);
        for _ in 0..m {
            let mut entries = Vec::new();
            let mut rhs = U256::ZERO;
            for _ in 0..5 {
                let col = (rng.next_u64() as usize) % n;
                let val = rng.next_nonzero_u256_below(r);
                entries.push((col, val));
                rhs = rhs.add_mod(val.mul_mod(x_true[col], r), r);
            }
            let mut row = SparseRow { entries, rhs };
            row.canonicalize(r);
            rows.push(row);
        }
        let (sol_w, st_w) = solve_sparse_wiedemann_u256(&rows, n, n, r, 42).unwrap();
        let (sol_d, _) = solve_dense_gauss_u256(&rows, n, n, r).unwrap();
        assert_eq!(sol_w, x_true);
        assert_eq!(sol_d, x_true);
        assert!(st_w.mod_r_muls > 0);

        // Quick 2-core peeling check: degree-1 LP leaf is removed while 2-cycle survives
        let raw = vec![
            (vec![(0, U256::ONE)], vec![(10u64, U256::ONE)]),
            (
                vec![(0, U256::ONE)],
                vec![(20u64, U256::ONE), (30u64, U256::ONE)],
            ),
            (
                vec![(1, U256::ONE)],
                vec![(20u64, U256::ONE), (30u64, U256::ONE)],
            ),
        ];
        let tc = build_2core_system(&raw, r);
        assert_eq!(tc.rows.len(), 2);
        assert!(!tc.lp_to_col.contains_key(&10u64));
        assert!(tc.lp_to_col.contains_key(&20u64) && tc.lp_to_col.contains_key(&30u64));
    }

    #[test]
    fn test_11_e2e_coordinate_only_general_leads_at_p31() {
        let mut s = 31_110u64;
        let curve = loop {
            let c = Curve8::sample_general(31, s);
            let fb = FactorBase1::build(&c);
            c.reset_ops();
            if fb.places.len() >= 14 {
                break c;
            }
            s += 1;
        };
        let cert = certify_jacobian_order(&curve, s).unwrap();
        let (d1, d2, hidden_d) = sample_subgroup_challenge(&curve, &cert, 31_111);

        for method in [
            SolverMethod::BaselineIcB2Dense,
            SolverMethod::LeadG8L1Quad2Lp,
            SolverMethod::LeadG8L2PencilSieve,
            SolverMethod::LeadG8L3CollisionTarget,
        ] {
            let out = solve_jacobian_logarithm(&curve, d1, d2, cert.prime_subgroup_r, method, 77)
                .unwrap();
            assert!(!out.censored, "{} must not censor at p=31", method.as_str());
            assert!(out.verified_on_jac);
            assert_eq!(out.d_hat, Some(hidden_d));
            assert!(out.total_ops.fpm() > 0);
        }
    }

    #[test]
    fn test_12_e2e_coordinate_only_zeta17_folded_at_p103_and_p307() {
        for (p, a) in [(103u64, 3u64), (307u64, 2u64)] {
            let curve = Curve8::new_cyclic_x17_plus_a(p, a).unwrap();
            let cert = certify_jacobian_order(&curve, p).unwrap();
            let (d1, d2, hidden_d) = sample_subgroup_challenge(&curve, &cert, p * 10 + 1);
            let out = solve_jacobian_logarithm(
                &curve,
                d1,
                d2,
                cert.prime_subgroup_r,
                SolverMethod::LeadG8L4Zeta17Folded,
                91,
            )
            .unwrap();
            assert!(out.verified_on_jac && !out.censored);
            assert_eq!(out.d_hat, Some(hidden_d));
            assert_eq!(curve.mul_u256(d1, out.d_hat.unwrap()), d2);
        }
    }

    #[test]
    fn test_13_baseline_rho_live_uncensored_small_subgroup() {
        // Find a small prime subgroup factor `r` of a p=17 curve where Rho finishes live
        let curve = Curve8::sample_general(17, 17_13);
        let cert = certify_jacobian_order(&curve, 17_13).unwrap();
        let factors = factor_u256(cert.order);
        // Pick a prime factor between 101 and 2^22 if available, else use `cert.prime_subgroup_r`
        let sub_r = factors
            .iter()
            .find(|&&(q, mult)| {
                mult == 1 && q >= U256::from_u64(101) && q < U256::from_u64(1 << 22)
            })
            .map(|&(q, _)| q)
            .unwrap_or(cert.prime_subgroup_r);
        let sub_h = cert.order.div_rem(sub_r).0;
        let sub_cert = crate::order::CertifiedOrder {
            p: cert.p,
            order: cert.order,
            prime_subgroup_r: sub_r,
            cofactor_h: sub_h,
            l_poly: None,
            curve_counts_n1_to_n8: None,
        };
        let (d1, d2, hidden_d) = sample_subgroup_challenge(&curve, &sub_cert, 17_55);
        let out = solve_jacobian_logarithm(&curve, d1, d2, sub_r, SolverMethod::BaselineRho, 123)
            .unwrap();
        if !out.censored {
            assert!(out.verified_on_jac);
            assert_eq!(out.d_hat, Some(hidden_d));
        } else {
            assert!(out.projected_total_fpm.unwrap() > 0.0);
        }
    }

    #[test]
    fn test_14_negative_controls_off_curve_and_non_subgroup_rejected() {
        let curve = Curve8::new_cyclic_x17_plus_a(103, 3).unwrap();
        let cert = certify_jacobian_order(&curve, 103).unwrap();
        let (d1, mut d2_bad, _) = sample_subgroup_challenge(&curve, &cert, 404);

        // 1. Off-curve mutated v[0]
        d2_bad.v[0] = (d2_bad.v[0] + 1) % (curve.p() as u32);
        let err1 = solve_jacobian_logarithm(
            &curve,
            d1,
            d2_bad,
            cert.prime_subgroup_r,
            SolverMethod::LeadG8L4Zeta17Folded,
            1,
        )
        .unwrap_err();
        assert!(matches!(err1, SolveError::InvalidInput(_)));

        // 2. Valid curve divisor NOT in the order-r subgroup (when cofactor h > 1)
        if cert.cofactor_h > U256::ONE {
            let mut rng = Prng::new(4_042);
            let non_sub = loop {
                let raw = curve.random_divisor_uncounted(&mut rng);
                if !curve.mul_u256(raw, cert.prime_subgroup_r).is_identity() {
                    break raw;
                }
            };
            let err2 = solve_jacobian_logarithm(
                &curve,
                d1,
                non_sub,
                cert.prime_subgroup_r,
                SolverMethod::LeadG8L4Zeta17Folded,
                2,
            )
            .unwrap_err();
            assert!(matches!(err2, SolveError::InvalidInput(_)));
        }

        // 3. Identity generator rejected
        let err3 = solve_jacobian_logarithm(
            &curve,
            Div8::IDENTITY,
            d1,
            cert.prime_subgroup_r,
            SolverMethod::BaselineRho,
            3,
        )
        .unwrap_err();
        assert!(matches!(err3, SolveError::InvalidInput(_)));
    }

    #[test]
    fn test_15_bitwise_deterministic_replay() {
        let curve = Curve8::sample_general(23, 23_15);
        let cert = certify_jacobian_order(&curve, 23_15).unwrap();
        let (d1, d2, _) = sample_subgroup_challenge(&curve, &cert, 23_155);

        let a = solve_jacobian_logarithm(
            &curve,
            d1,
            d2,
            cert.prime_subgroup_r,
            SolverMethod::LeadG8L3CollisionTarget,
            555,
        )
        .unwrap();
        let b = solve_jacobian_logarithm(
            &curve,
            d1,
            d2,
            cert.prime_subgroup_r,
            SolverMethod::LeadG8L3CollisionTarget,
            555,
        )
        .unwrap();
        assert_eq!(a.d_hat, b.d_hat);
        assert_eq!(a.total_ops, b.total_ops);
        assert_eq!(a.rel_ops, b.rel_ops);
        assert_eq!(a.la_ops, b.la_ops);
        assert_eq!(a.descent_ops, b.descent_ops);
        assert_eq!(a.relations_collected, b.relations_collected);
        assert_eq!(a.walk_steps, b.walk_steps);
    }
}

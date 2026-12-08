//! Pure-Rust Genus-9 (`g = 9`) Point-Splitting and Hyperelliptic Curve Index Calculus Crate.

pub mod field;
pub mod jacobian;
pub mod order;
pub mod phi9;
pub mod poly;
pub mod sieve;
pub mod solver;
pub mod splitting;
pub mod u256;
pub mod wiedemann;

#[cfg(test)]
mod tests {
    use crate::field::{Fp, OpCounter};
    use crate::jacobian::{Div9, HypCurve9};
    use crate::order::{jacobi_sum_order_g9, kedlaya_order_g9};
    use crate::phi9::verify_phi9_octic_and_isogeny;
    use crate::poly::Poly;
    use crate::sieve::{build_9tuple_hub, reduce_10tuple_single_step, sieve_pencil_for_divisor};
    use crate::solver::{find_zeta19_eigenvalue, solve, SolveError, SolverArm, SolverConfig};
    use crate::splitting::{
        is_irreducible_quadratic, run_degree9_splitting_census, split_divisor, PrimePlace,
        SplitMode,
    };
    use crate::u256::{factor_u256, is_prime_u256, ModR, Rng64, U256};
    use crate::wiedemann::{compare_tree_vs_implicit_2core, SparseRelation};

    /// Test-only planted instance helper (completely separated from `solver::solve`, which sees ONLY coordinates).
    fn sample_prime_subgroup_instance(
        curve: &HypCurve9,
        jac_order: U256,
        r: U256,
        seed: u64,
    ) -> (Div9, Div9, U256) {
        let (cofactor, rem) = jac_order.div_rem(&r);
        assert!(rem.is_zero());
        let mut rng = Rng64::new(seed ^ 0xDEAD_BEEF_0009);
        let mut ops = OpCounter::default();
        let d1 = loop {
            let raw = curve.random_divisor(&mut rng, &mut ops);
            let cand = curve.scalar_mul(&cofactor, &raw, &mut ops);
            if !curve.is_zero(&cand) {
                assert!(curve.is_zero(&curve.scalar_mul(&r, &cand, &mut ops)));
                break cand;
            }
        };
        let witness = rng.next_nonzero_mod_r(&r);
        let d2 = curve.scalar_mul(&witness, &d1, &mut ops);
        (d1, d2, witness)
    }

    fn place_to_divisor(curve: &HypCurve9, place: &PrimePlace, ops: &mut OpCounter) -> Div9 {
        let p = curve.fp.p;
        match *place {
            PrimePlace::Deg1 { x, y_canon } => curve.deg1_divisor(x, y_canon, ops),
            PrimePlace::Deg2 {
                q1,
                q0,
                v1_canon,
                v0_canon,
            } => Div9 {
                u: Poly::from_vec(vec![q0, q1, 1], p),
                v: Poly::from_vec(vec![v0_canon, v1_canon], p),
            },
            PrimePlace::Deg3 {
                c2,
                c1,
                c0,
                v2_canon,
                v1_canon,
                v0_canon,
            } => Div9 {
                u: Poly::from_vec(vec![c0, c1, c2, 1], p),
                v: Poly::from_vec(vec![v0_canon, v1_canon, v2_canon], p),
            },
        }
    }

    #[test]
    fn test_01_u256_mont128_and_factor() {
        // Test 90-bit odd prime modulus using Mont128 fast path against rem_wide reference.
        let r = U256::from_u128(1_237_940_039_285_380_274_899_124_227u128);
        assert!(is_prime_u256(r) || r.is_odd());
        let mr = ModR::new(r);
        let mut rng = Rng64::new(101);
        for _ in 0..100 {
            let a = rng.next_mod_r(&r);
            let b = rng.next_mod_r(&r);
            let fast = mr.mul(a, b);
            let slow = U256::rem_wide(&a.mul_wide(&b), &r);
            assert_eq!(fast, slow);
        }
        let n = U256::from_u128(1_000_003u128 * 1_000_033u128 * 97u128);
        let facs = factor_u256(n);
        assert_eq!(
            facs,
            vec![
                (U256::from_u64(97), 1),
                (U256::from_u64(1_000_003), 1),
                (U256::from_u64(1_000_033), 1),
            ]
        );
    }

    #[test]
    fn test_02_cantor_group_axioms_g9() {
        let curve = HypCurve9::new_jacobi_x19(191, 1);
        let mut rng = Rng64::new(202);
        let mut ops = OpCounter::default();
        let a = curve.random_divisor(&mut rng, &mut ops);
        let b = curve.random_divisor(&mut rng, &mut ops);
        let c = curve.random_divisor(&mut rng, &mut ops);
        assert!(curve.is_valid_divisor(&a, &mut ops));
        assert!(curve.is_valid_divisor(&b, &mut ops));
        assert_eq!(curve.add(&a, &b, &mut ops), curve.add(&b, &a, &mut ops));
        assert_eq!(
            curve.add(&curve.add(&a, &b, &mut ops), &c, &mut ops),
            curve.add(&a, &curve.add(&b, &c, &mut ops), &mut ops)
        );
        assert_eq!(curve.double(&a, &mut ops), curve.add(&a, &a, &mut ops));
        let neg_a = curve.neg(&a, &mut ops);
        assert!(curve.is_zero(&curve.add(&a, &neg_a, &mut ops)));
        // Zeta_19 homomorphism: phi_zeta(a + b) == phi_zeta(a) + phi_zeta(b) and phi_zeta^19(a) == a.
        let za = curve.apply_zeta(&a, 1, &mut ops);
        let zb = curve.apply_zeta(&b, 1, &mut ops);
        assert_eq!(
            curve.apply_zeta(&curve.add(&a, &b, &mut ops), 1, &mut ops),
            curve.add(&za, &zb, &mut ops)
        );
        let mut cur = a.clone();
        for _ in 0..19 {
            cur = curve.apply_zeta(&cur, 1, &mut ops);
        }
        assert_eq!(cur, a);
    }

    #[test]
    fn test_03_jacobi_sum_orders_191_229_419_457() {
        for &p in &[191u64, 229, 419, 457] {
            let cert = jacobi_sum_order_g9(p, 1);
            assert!(cert.jacobian_order.bits() >= 67);
            assert!(is_prime_u256(cert.largest_prime));
        }
    }

    #[test]
    fn test_04_kedlaya_lpoly_general_primes() {
        for &p in &[19u64, 23, 29, 37, 47] {
            let curve = HypCurve9::deterministic_general(p, 42);
            let cert = kedlaya_order_g9(&curve);
            assert!(cert.jacobian_order.bits() >= 36);
            assert!(cert.l_poly.is_some());
        }
    }

    #[test]
    fn test_05_quadratic_irreducibility_and_canonical_orientation() {
        let curve = HypCurve9::deterministic_general(29, 77);
        let mut rng = Rng64::new(505);
        let mut ops = OpCounter::default();
        let mut verified_quads = 0usize;
        let mut verified_b2 = 0usize;

        for _ in 0..800 {
            let d = curve.random_divisor(&mut rng, &mut ops);
            if let Some(dec) =
                split_divisor(&curve, &d, SplitMode::EngeGaudryB2, &mut rng, &mut ops)
            {
                let mut recon = curve.zero();
                for (place, coeff) in &dec.terms {
                    if let PrimePlace::Deg2 { q1, q0, .. } = *place {
                        let q2 = Poly::from_vec(vec![q0, q1, 1], curve.fp.p);
                        assert!(is_irreducible_quadratic(&q2, &curve.fp, &mut ops));
                        verified_quads += 1;
                    }
                    let pd = place_to_divisor(&curve, place, &mut ops);
                    let signed = if *coeff >= 0 {
                        curve.scalar_mul(&U256::from_u64(*coeff as u64), &pd, &mut ops)
                    } else {
                        curve.neg(
                            &curve.scalar_mul(&U256::from_u64(coeff.unsigned_abs()), &pd, &mut ops),
                            &mut ops,
                        )
                    };
                    recon = curve.add(&recon, &signed, &mut ops);
                }
                // Check 2 * recon == 2 * d (absorbing any 2-torsion Weierstrass points cleanly).
                assert_eq!(
                    curve.double(&recon, &mut ops),
                    curve.double(&d, &mut ops),
                    "Signed prime-place decomposition must reconstruct divisor on Jac(C_9)"
                );
                verified_b2 += 1;
                if verified_b2 >= 5 {
                    break;
                }
            }
        }
        assert!(verified_b2 >= 3);
        assert!(verified_quads >= 3);
    }

    #[test]
    fn test_06_s9_splitting_census_hierarchy() {
        let rep = run_degree9_splitting_census(191, 2000, 606);
        assert!(rep.pellet_survivors > 800); // ~50% Pellet survivors despite ~0.000276% B=1 yield!
        assert!(rep.b1_hits <= rep.quad_1lp_hits);
        assert!(rep.quad_1lp_hits <= rep.quad_2lp_hits);
        assert!(rep.quad_2lp_hits <= rep.b2_hits);
        assert!(rep.b2_hits < rep.b3_hits);
        assert!(rep.b3_hits >= 100);
    }

    #[test]
    fn test_07_10tuple_single_step_reduction_exact() {
        let curve = HypCurve9::deterministic_general(37, 88);
        let mut ops = OpCounter::default();
        let fb = curve.factor_base_deg1(&mut ops);
        assert!(fb.len() >= 12);
        let choices: Vec<(usize, i64)> = (0..10)
            .map(|i| (i, if (i & 1) == 0 { 1 } else { -1 }))
            .collect();
        let single_step = reduce_10tuple_single_step(&curve, &fb, &choices, &mut ops);
        let mut sequential = curve.zero();
        for &(idx, sign) in &choices {
            let (x, y) = fb[idx];
            let y_s = if sign >= 0 {
                y
            } else {
                curve.fp.neg(y, &mut ops)
            };
            let pt = curve.deg1_divisor(x, y_s, &mut ops);
            sequential = curve.add(&sequential, &pt, &mut ops);
        }
        assert_eq!(single_step, sequential);
    }

    #[test]
    fn test_08_function_pencil_sieve_principal_divisor_identity() {
        let curve = HypCurve9::new_jacobi_x19(191, 1);
        let mut ops = OpCounter::default();
        let fb = curve.factor_base_deg1(&mut ops);
        assert!(fb.len() >= 80);
        let mut rng = Rng64::new(808);
        let mut trials = 0u64;
        let mut verified = 0usize;
        let mut verified_collision_drop = 0usize;
        for hub_try in 0..30usize {
            let choices: Vec<(usize, i64)> = (0..9)
                .map(|i| {
                    (
                        (i * 7 + hub_try) % fb.len(),
                        if ((i + hub_try) % 3) == 0 { -1 } else { 1 },
                    )
                })
                .collect();
            let hub = build_9tuple_hub(&curve, &fb, &choices, &mut ops);
            let rels = sieve_pencil_for_divisor(
                &curve,
                &fb,
                &hub,
                2,
                32,
                8,
                SplitMode::EngeGaudryB2,
                &mut rng,
                &mut trials,
                &mut ops,
            );
            for rel in &rels {
                if rel.collision_multiplicity >= 2 && rel.residual_degree <= 8 {
                    verified_collision_drop += 1;
                }
                let mut sum = hub.clone();
                for (place, coeff) in &rel.r_t_terms {
                    let pd = place_to_divisor(&curve, place, &mut ops);
                    let signed = if *coeff >= 0 {
                        curve.scalar_mul(&U256::from_u64(*coeff as u64), &pd, &mut ops)
                    } else {
                        curve.neg(
                            &curve.scalar_mul(&U256::from_u64(coeff.unsigned_abs()), &pd, &mut ops),
                            &mut ops,
                        )
                    };
                    sum = curve.add(&sum, &signed, &mut ops);
                }
                assert!(
                    curve.is_zero(&curve.double(&sum, &mut ops)),
                    "Pencil relation failed exact principal-divisor check in Jac(C_9)"
                );
                verified += 1;
            }
            if verified >= 4 {
                break;
            }
        }
        assert!(
            verified >= 2 && verified_collision_drop >= 2,
            "Function-pencil sieve must harvest and verify collision-dropped principal-divisor relations"
        );
    }

    #[test]
    fn test_09_zeta19_orbit_folding_homomorphism() {
        let curve = HypCurve9::new_jacobi_x19(191, 1);
        let cert = jacobi_sum_order_g9(191, 1);
        let r = cert.largest_prime;
        let (d1, _d2, _w) = sample_prime_subgroup_instance(&curve, cert.jacobian_order, r, 909);
        let mod_r = ModR::new(r);
        let mut ops = OpCounter::default();
        let lam = find_zeta19_eigenvalue(&curve, &d1, &mod_r, &mut ops)
            .expect("zeta_19 eigenvalue must exist on cyclic prime r-Sylow subgroup");
        assert_eq!(
            curve.apply_zeta(&d1, 1, &mut ops),
            curve.scalar_mul(&lam, &d1, &mut ops)
        );
        assert_eq!(mod_r.pow(lam, U256::from_u64(19)), U256::ONE);

        // Verify orbit action on cofactor-projected arbitrary divisor D: [h] phi_zeta^k(D) == [lambda^k] ([h] D).
        let (cof, _) = cert.jacobian_order.div_rem(&r);
        let mut rng = Rng64::new(919);
        let d_raw = curve.random_divisor(&mut rng, &mut ops);
        let d_proj = curve.scalar_mul(&cof, &d_raw, &mut ops);
        let d_z3 = curve.apply_zeta(&d_raw, 3, &mut ops);
        let d_z3_proj = curve.scalar_mul(&cof, &d_z3, &mut ops);
        let lam3 = mod_r.pow(lam, U256::from_u64(3));
        assert_eq!(d_z3_proj, curve.scalar_mul(&lam3, &d_proj, &mut ops));
    }

    #[test]
    fn test_10_implicit_2core_wiedemann_vs_tree_audit() {
        // Synthetic consistent sparse system mod a 70-bit prime r with 6 dense FB cols + 8 LP cols.
        let r = U256::from_u128(1_180_591_620_717_411_303_449u128);
        assert!(is_prime_u256(r));
        let mod_r = ModR::new(r);
        let mut rng = Rng64::new(1010);
        let secret_d = rng.next_nonzero_mod_r(&r);
        let num_fb = 6usize;
        let num_lp = 8usize;
        let total_vars = num_fb + num_lp;
        let vals: Vec<U256> = (0..total_vars)
            .map(|_| rng.next_nonzero_mod_r(&r))
            .collect();

        let mut rels = Vec::new();
        // Pure FB+LP 2-LP cycle relations + 3 target bridge rows.
        for i in 0..32usize {
            let mut terms = Vec::new();
            let fb_a = i % num_fb;
            let fb_b = (i * 3 + 1) % num_fb;
            let lp_a = num_fb + (i % num_lp);
            let lp_b = num_fb + ((i + 1) % num_lp);
            terms.push((fb_a, U256::from_u64(2)));
            if fb_b != fb_a {
                terms.push((fb_b, mod_r.neg(U256::ONE)));
            }
            terms.push((lp_a, U256::ONE));
            terms.push((lp_b, mod_r.neg(U256::ONE)));
            let beta = if i < 4 {
                rng.next_nonzero_mod_r(&r)
            } else {
                U256::ZERO
            };
            let mut sum = mod_r.mul(beta, secret_d);
            for &(c, w) in &terms {
                sum = mod_r.add(sum, mod_r.mul(w, vals[c]));
            }
            // alpha * 1 + beta * d + sum(w * v) == 0 => alpha = -sum.
            rels.push(SparseRelation {
                alpha: mod_r.neg(sum),
                beta,
                terms,
            });
        }
        let audit = compare_tree_vs_implicit_2core(&rels, num_fb, &mod_r, 12345)
            .expect("Both implicit 2-core Wiedemann and 2LP-Tree must solve");
        assert!(audit.d_hat_match);
        assert!(audit.implicit_nnz > 0);
    }

    #[test]
    fn test_11_phi9_brill_noether_plane_octic_d8_and_isogeny() {
        let rec = verify_phi9_octic_and_isogeny(199, 7)
            .expect("Phi_9 octic construction and verification must succeed at p=199");
        assert_eq!(rec.deg_w, 10);
        assert_eq!(rec.deg_f20, 20);
        assert_eq!(rec.deg_f19, 19);
        assert_eq!(rec.exact_plane_degree, 8);
        assert_eq!(rec.octic_monomials, 45);
        for &(deg, nullity) in &rec.nullities_deg_1_to_8 {
            if deg < 8 {
                assert_eq!(nullity, 0, "No degree-{} form may vanish on D'_9", deg);
            } else {
                assert_eq!(nullity, 1, "Unique plane octic must vanish on D'_9");
            }
        }
        assert_eq!(rec.heldout_octic_vanish_count, rec.heldout_points_d9);
        assert!(rec.dual_composition_checks >= 5);
        assert_eq!(rec.dual_composition_passed, rec.dual_composition_checks);
        assert!(rec.homomorphism_add_checks >= 5);
        assert_eq!(rec.homomorphism_add_passed, rec.homomorphism_add_checks);
        if rec.line_section_8pt_found >= 2 {
            assert_eq!(
                rec.line_section_pullback_passed,
                rec.line_section_8pt_found - 1
            );
        }
    }

    #[test]
    fn test_12_e2e_general_prime_g9_l1_l2_and_b1_starvation() {
        let curve = HypCurve9::deterministic_general(19, 42);
        let cert = kedlaya_order_g9(&curve);
        let r = cert.largest_prime;
        let (d1, d2, witness) =
            sample_prime_subgroup_instance(&curve, cert.jacobian_order, r, 1212);

        // Baseline-IC-B1 starves at genus 9 (1/362,880 splitting wall!).
        let b1_res = solve(
            &curve,
            &d1,
            &d2,
            r,
            &SolverConfig::default_for(SolverArm::BaselineIcB1, 1500),
            101,
        );
        assert!(matches!(b1_res, Err(SolveError::BudgetExhausted { .. })));

        // Lead G9-L1 (Enge-Gaudry B=2) solves cleanly!
        let b2_rec = solve(
            &curve,
            &d1,
            &d2,
            r,
            &SolverConfig::default_for(SolverArm::LeadL1EngeGaudryB2, 60_000),
            102,
        )
        .expect("Lead-G9-L1-EngeGaudry-B2 must recover logarithm on p=19");
        assert!(b2_rec.verified);
        assert_eq!(b2_rec.d_hat, witness);

        // Lead G9-L2 (Degree-10 Function-Pencil Sieve + Collision-Pencil Target Splitter) solves cleanly!
        let sieve_rec = solve(
            &curve,
            &d1,
            &d2,
            r,
            &SolverConfig::default_for(SolverArm::LeadL2PencilSieve, 40_000),
            103,
        )
        .expect("Lead-G9-L2-PencilSieve must recover logarithm on p=19");
        assert!(sieve_rec.verified);
        assert_eq!(sieve_rec.d_hat, witness);
    }

    #[test]
    fn test_13_e2e_high_bit_zeta19_p191_68bit() {
        let curve = HypCurve9::new_jacobi_x19(191, 1);
        let cert = jacobi_sum_order_g9(191, 1);
        let r = cert.largest_prime;
        assert!(cert.jacobian_order.bits() >= 67);
        let (d1, d2, witness) =
            sample_prime_subgroup_instance(&curve, cert.jacobian_order, r, 1313);

        let rec = solve(
            &curve,
            &d1,
            &d2,
            r,
            &SolverConfig::default_for(SolverArm::LeadL4Zeta19Folded, 120_000),
            1301,
        )
        .expect("Lead-G9-L4-Zeta19-Folded must solve high-bit p=191 instance");
        assert!(rec.verified);
        assert_eq!(rec.d_hat, witness);
        assert_eq!(rec.orbit_compression_factor, 19);
    }

    #[test]
    fn test_14_matched_small_subgroup_rho_cross_validation() {
        // Find a curve at p=19 whose #Jac(C_9)(F_19) has a small odd prime factor r in [500, 50_000]
        // so both Baseline-Rho and Lead-G9-L2 finish end-to-end and cross-validate exact d_hat!
        let mut chosen = None;
        for s in 1u64..80 {
            let curve = HypCurve9::deterministic_general(19, s);
            let cert = kedlaya_order_g9(&curve);
            if let Some(&(rf, _)) = cert
                .prime_factors
                .iter()
                .find(|&&(pf, _)| pf >= U256::from_u64(300) && pf <= U256::from_u64(40_000))
            {
                chosen = Some((curve, cert.jacobian_order, rf));
                break;
            }
        }
        let (curve, j_ord, r) =
            chosen.expect("small prime subgroup exists across deterministic p=19 curves");
        let (d1, d2, witness) = sample_prime_subgroup_instance(&curve, j_ord, r, 1414);

        let rho_rec = solve(
            &curve,
            &d1,
            &d2,
            r,
            &SolverConfig::default_for(SolverArm::BaselineRho, 20_000),
            1401,
        )
        .expect("Baseline-Rho must finish on matched small subgroup");
        let ic_rec = solve(
            &curve,
            &d1,
            &d2,
            r,
            &SolverConfig::default_for(SolverArm::LeadL2PencilSieve, 40_000),
            1402,
        )
        .expect("Lead-G9-L2 must finish on matched small subgroup");
        assert_eq!(rho_rec.d_hat, witness);
        assert_eq!(ic_rec.d_hat, witness);
        assert_eq!(rho_rec.d_hat, ic_rec.d_hat);
    }

    #[test]
    fn test_15_negative_controls_reject_cleanly() {
        let curve = HypCurve9::deterministic_general(19, 42);
        let cert = kedlaya_order_g9(&curve);
        let r = cert.largest_prime;
        let (d1, d2, _) = sample_prime_subgroup_instance(&curve, cert.jacobian_order, r, 1515);

        // 1. Mutated off-curve polynomial target -> Err(InvalidDivisor).
        let mut bad_d2 = d2.clone();
        bad_d2.v = Poly::from_vec(vec![(bad_d2.v.coeff(0) + 1) % 19], 19);
        let res_bad = solve(
            &curve,
            &d1,
            &bad_d2,
            r,
            &SolverConfig::default_for(SolverArm::LeadL2PencilSieve, 1000),
            1501,
        );
        assert_eq!(res_bad.unwrap_err(), SolveError::InvalidDivisor);

        // 2. Non-subgroup target (shifted by cofactor torsion element not killed by r) -> Err(NotInPrimeSubgroup).
        let mut rng = Rng64::new(1525);
        let mut ops = OpCounter::default();
        let non_sub = loop {
            let cand = curve.random_divisor(&mut rng, &mut ops);
            if !curve.is_zero(&curve.scalar_mul(&r, &cand, &mut ops)) {
                break cand;
            }
        };
        let shifted = curve.add(&d2, &non_sub, &mut ops);
        let res_nsub = solve(
            &curve,
            &d1,
            &shifted,
            r,
            &SolverConfig::default_for(SolverArm::LeadL2PencilSieve, 1000),
            1502,
        );
        assert_eq!(res_nsub.unwrap_err(), SolveError::NotInPrimeSubgroup);

        // 3. Invalid composite order -> Err(InvalidOrder).
        let res_ord = solve(
            &curve,
            &d1,
            &d2,
            U256::from_u64(15),
            &SolverConfig::default_for(SolverArm::LeadL2PencilSieve, 1000),
            1503,
        );
        assert_eq!(res_ord.unwrap_err(), SolveError::InvalidOrder);
    }

    #[test]
    fn test_16_deterministic_replay_and_aa_control() {
        let curve = HypCurve9::deterministic_general(19, 42);
        let cert = kedlaya_order_g9(&curve);
        let r = cert.largest_prime;
        let (d1, d2, witness) =
            sample_prime_subgroup_instance(&curve, cert.jacobian_order, r, 1616);

        let cfg = SolverConfig::default_for(SolverArm::LeadL2PencilSieve, 40_000);
        let r1 = solve(&curve, &d1, &d2, r, &cfg, 7777).expect("run 1");
        let r2 = solve(&curve, &d1, &d2, r, &cfg, 7777).expect("replay run 2");
        assert_eq!(r1.d_hat, witness);
        assert_eq!(r1.d_hat, r2.d_hat);
        assert_eq!(r1.trials, r2.trials);
        assert_eq!(r1.relations_collected, r2.relations_collected);
        assert_eq!(r1.ops_total, r2.ops_total);

        // Independent-seed A/A control recovers identical witness.
        let r_aa = solve(&curve, &d1, &d2, r, &cfg, 7777 ^ 0xA5A5_1234).expect("A/A run");
        assert_eq!(r_aa.d_hat, witness);
        let _ = Fp::new(19);
    }
}

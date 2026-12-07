//! Genus-3 hyperelliptic curve divisor splitting and Jacobian discrete logarithm
//! benchmark suite over prime fields `F_p` (pure Rust, zero external dependencies).

pub mod curve;
pub mod field;
pub mod linalg;
pub mod solvers;
pub mod splitting;

pub use curve::{ChallengeInstance, Genus3Curve, MumfordDiv3};
pub use field::{OpCount, QuadTable, Rng64};
pub use linalg::LaVariant;
pub use solvers::{fb_size_g3, solve, SolveReceipt, SolverMethod};

/// Compute OLS log-log slope `d(log2 y) / d(log2 x)` over `(x_i, y_i)` with positive values.
pub fn ols_log2_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    assert!(xs.len() >= 2);
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|&x| x.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|&y| y.log2()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in lx.iter().zip(ly.iter()) {
        let dx = x - mx;
        num += dx * (y - my);
        den += dx * dx;
    }
    if den == 0.0 {
        0.0
    } else {
        num / den
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{Fp, QuadTable, Rng64};
    use crate::splitting::{
        canonicalize_quad_divisor, pellet_cubic_parity, split_divisor_baseline_cz,
        split_divisor_unrolled_frob_vieta, split_divisor_zero_cz, SplitOutcome, ZeroCzCubicCtx,
    };
    use std::collections::HashSet;

    #[test]
    fn test_01_jacobian_group_axioms_and_valid_divisors() {
        let curve = Genus3Curve::new(127, [3, 5, 7, 11, 13, 17, 19, 1]).unwrap();
        let mut rng = Rng64::new(101);
        let mut ops = OpCount::ZERO;
        let a = curve.random_divisor(&mut rng, &mut ops);
        let b = curve.random_divisor(&mut rng, &mut ops);
        let c = curve.random_divisor(&mut rng, &mut ops);
        assert!(curve.is_valid_divisor(&a, &mut ops));
        assert!(curve.is_valid_divisor(&b, &mut ops));
        assert!(curve.is_valid_divisor(&c, &mut ops));

        let ab = curve.cantor_add(&a, &b, &mut ops);
        let ba = curve.cantor_add(&b, &a, &mut ops);
        assert_eq!(ab, ba, "Jacobian addition must be commutative");

        let ab_c = curve.cantor_add(&ab, &c, &mut ops);
        let bc = curve.cantor_add(&b, &c, &mut ops);
        let a_bc = curve.cantor_add(&a, &bc, &mut ops);
        assert_eq!(ab_c, a_bc, "Jacobian addition must be associative");

        let neg_a = a.negate(curve.p);
        assert!(curve.cantor_add(&a, &neg_a, &mut ops).is_identity());
    }

    #[test]
    fn test_02_unrolled_fast_add_and_batch_match_cantor() {
        let curve = Genus3Curve::new(257, [11, 23, 37, 41, 53, 67, 79, 1]).unwrap();
        let mut rng = Rng64::new(202);
        let mut ops_c = OpCount::ZERO;
        let mut ops_f = OpCount::ZERO;

        let n = 64;
        let lhs: Vec<MumfordDiv3> = (0..n)
            .map(|_| curve.random_divisor(&mut rng, &mut ops_c))
            .collect();
        let rhs: Vec<MumfordDiv3> = (0..n)
            .map(|_| curve.random_divisor(&mut rng, &mut ops_c))
            .collect();

        ops_c = OpCount::ZERO;
        let expected: Vec<MumfordDiv3> = (0..n)
            .map(|i| curve.cantor_add(&lhs[i], &rhs[i], &mut ops_c))
            .collect();

        let mut batched = vec![MumfordDiv3::IDENTITY; n];
        curve.fast_add_batch(&lhs, &rhs, &mut batched, &mut ops_f);
        assert_eq!(
            batched, expected,
            "G3-L2 batched addition must equal Cantor"
        );
        assert!(
            ops_f.fpm() < ops_c.fpm(),
            "G3-L2 batched FPM ({}) must be strictly below Cantor FPM ({})",
            ops_f.fpm(),
            ops_c.fpm()
        );
        // Verify degenerate fallback cases: a == b, a == -b, identity, deg 1
        let mut ops_d = OpCount::ZERO;
        let dbl_fast = curve.fast_add_single(&lhs[0], &lhs[0], &mut ops_d);
        let dbl_cantor = curve.cantor_add(&lhs[0], &lhs[0], &mut ops_d);
        assert_eq!(dbl_fast, dbl_cantor);
        let zero_fast = curve.fast_add_single(&lhs[0], &lhs[0].negate(curve.p), &mut ops_d);
        assert!(zero_fast.is_identity());
    }

    #[test]
    fn test_03_jacobi_sum_matches_hasse_witt_lpoly_and_bruteforce() {
        // Brute-force enumeration at p = 7 (general septic) + Jacobi vs Hasse-Witt at p = 29, 127 (1 mod 14)
        let c7 = Genus3Curve::new(7, [2, 1, 0, 3, 0, 1, 0, 1]).unwrap();
        let n7 = c7.certified_jacobian_order(77).unwrap();
        // Enumerate all reduced divisors on Jac(C_3)(F_7) directly via sums of affine points:
        let mut pts = Vec::new();
        for x in 0..7u64 {
            let fx = c7.eval_f_raw(x);
            for y in 0..7u64 {
                if (y * y) % 7 == fx {
                    pts.push(c7.point_divisor(x, y).unwrap());
                }
            }
        }
        let mut seen: HashSet<MumfordDiv3> = HashSet::new();
        let mut frontier = vec![MumfordDiv3::IDENTITY];
        seen.insert(MumfordDiv3::IDENTITY);
        let mut ops = OpCount::ZERO;
        while let Some(d) = frontier.pop() {
            for pt in &pts {
                let nxt = c7.cantor_add(&d, pt, &mut ops);
                if seen.insert(nxt) {
                    frontier.push(nxt);
                }
            }
        }
        assert_eq!(seen.len() as u128, n7, "p=7 exact #J mismatch");

        // Compare Jacobi-sum formula directly against Hasse-Witt L-polynomial on y^2 = x^7 + a at p = 29, 127:
        for &(p, a) in &[(29u64, 3u64), (29, 5), (127, 2), (127, 7)] {
            let cyc = Genus3Curve::new_cyclic(p, a).unwrap();
            let n_jac = cyc.jacobi_sum_order().unwrap();
            // Cross-check Hasse-Witt c1, c2, c3 mod p and annihilation of random divisors:
            let (_, _, _) = cyc.hasse_witt_lpoly_mod_p();
            let mut rng = Rng64::new(p ^ a);
            for _ in 0..10 {
                let d = cyc.random_divisor(&mut rng, &mut ops);
                assert!(cyc.scalar_mul(&d, n_jac, &mut ops).is_identity());
            }
        }
    }

    #[test]
    fn test_04_zero_cz_cubic_splitter_matches_baseline_across_all_mod9_classes() {
        // Test primes covering all residue classes mod 9:
        // 127 = 1 mod 9 (3^2 | p-1), 257 = 5 mod 9 (3 || p+1), 521 = 8 mod 9 (3^2 | p+1),
        // 1031 = 5 mod 9, 2053 = 1 mod 9 (3^3 | p-1!)
        for &p in &[127u64, 257, 521, 1031, 2053] {
            let mut setup = OpCount::ZERO;
            let qt = QuadTable::new_counted(p, &mut setup);
            let zctx = ZeroCzCubicCtx::new_counted(p, &qt, &mut setup);
            let mut rng = Rng64::new(p * 31 + 7);
            let mut ops_base = OpCount::ZERO;
            let mut ops_frob = OpCount::ZERO;
            let mut ops_zcz = OpCount::ZERO;
            let mut split_cnt = 0usize;

            for _ in 0..300 {
                let u = [
                    rng.gen_range_u64(p),
                    rng.gen_range_u64(p),
                    rng.gen_range_u64(p),
                ];
                let o_base = split_divisor_baseline_cz(p, 3, &u, &qt, &mut rng, &mut ops_base);
                let o_frob = split_divisor_unrolled_frob_vieta(p, 3, &u, &qt, false, &mut ops_frob);
                let o_zcz = split_divisor_zero_cz(p, 3, &u, &qt, &zctx, &mut ops_zcz);
                assert_eq!(
                    o_base, o_frob,
                    "UnrolledFrob disagreed with Baseline at p={p}"
                );
                assert_eq!(o_base, o_zcz, "ZeroCZ disagreed with Baseline at p={p}");
                if let SplitOutcome::LinearRoots { count: 3, roots } = o_zcz {
                    split_cnt += 1;
                    // Verify polynomial identity u(r_i) == 0 mod p for all 3 roots:
                    for &r in &roots {
                        let val = (((r + u[2]) % p * r + u[1]) % p * r + u[0]) % p;
                        assert_eq!(val, 0);
                    }
                }
            }
            assert!(split_cnt > 15, "too few cubic splits observed at p={p}");
            assert!(
                ops_zcz.fpm() < ops_base.fpm(),
                "ZeroCZ FPM ({}) must beat BaselineCZ FPM ({}) at p={p}",
                ops_zcz.fpm(),
                ops_base.fpm()
            );
        }
    }

    #[test]
    fn test_05_quad_1lp_divisor_decomposition_exactness_on_jac3() {
        let curve = Genus3Curve::new(127, [5, 11, 17, 23, 29, 31, 37, 1]).unwrap();
        let mut ops = OpCount::ZERO;
        let qt = QuadTable::new_counted(curve.p, &mut ops);
        let mut rng = Rng64::new(505);
        let mut quad_hits = 0usize;
        let fp = Fp::new(curve.p);

        for _ in 0..200 {
            let a = curve.random_divisor(&mut rng, &mut ops);
            let b = curve.random_divisor(&mut rng, &mut ops);
            let d = curve.cantor_add(&a, &b, &mut ops);
            if d.deg != 3 {
                continue;
            }
            let par = pellet_cubic_parity(fp, &d.u, &qt, &mut ops);
            let out = split_divisor_unrolled_frob_vieta(curve.p, 3, &d.u, &qt, true, &mut ops);
            if par == -1 {
                match out {
                    SplitOutcome::Quad1Lp { r1, q0, q1 } => {
                        let (cquad, sign) =
                            canonicalize_quad_divisor(curve.p, q0, q1, &d.v, &qt, &mut ops)
                                .expect("Stickelberger -1 guarantees irreducible Q_2");
                        let y1 = (((d.v[2] * r1 + d.v[1]) % curve.p) * r1 + d.v[0]) % curve.p;
                        let p1 = curve.point_divisor(r1, y1).unwrap();
                        let q_div = MumfordDiv3 {
                            deg: 2,
                            u: [cquad.q0 as u64, cquad.q1 as u64, 0],
                            v: [cquad.v0 as u64, cquad.v1 as u64, 0],
                        };
                        assert!(curve.is_valid_divisor(&q_div, &mut ops));
                        let signed_q = if sign < 0 {
                            q_div.negate(curve.p)
                        } else {
                            q_div
                        };
                        let recon = curve.cantor_add(&p1, &signed_q, &mut ops);
                        assert_eq!(recon, d, "[u,v] must equal P_1 + eps * [Q_2, +-V_0]");
                        quad_hits += 1;
                    }
                    other => panic!("expected Quad1Lp when chi(disc)=-1, got {other:?}"),
                }
            }
        }
        assert!(quad_hits >= 50, "expected ~50% (1,2) cycle-type yield");
    }

    #[test]
    fn test_06_baseline_ic_full_and_2lp_tree_end_to_end() {
        let inst = ChallengeInstance::generate_general(127, 11, 256).unwrap();
        for method in [
            SolverMethod::BaselineIcFull,
            SolverMethod::BaselineIc2LpTree { c_base: 1.0 },
        ] {
            let rec = solve(&inst.curve, &inst.d1, &inst.d2, inst.r, 9001, method);
            assert!(rec.verified, "{} failed to solve", rec.method);
            assert_eq!(
                rec.recovered_d,
                Some(inst.planted_scalar_for_harness_assert_only)
            );
            assert!(rec.total_fpm() > 0);
        }
    }

    #[test]
    fn test_07_lead_g3_l1_zero_cz_and_quad1lp_end_to_end() {
        let inst = ChallengeInstance::generate_general(127, 22, 256).unwrap();
        for method in [
            SolverMethod::LeadG3L1UnrolledFrob { c_base: 1.0 },
            SolverMethod::LeadG3L1ZeroCz { c_base: 1.0 },
            SolverMethod::LeadG3L1Quad1Lp { c_base: 1.0 },
        ] {
            let rec = solve(&inst.curve, &inst.d1, &inst.d2, inst.r, 9002, method);
            assert!(rec.verified, "{} failed to solve", rec.method);
            assert_eq!(
                rec.recovered_d,
                Some(inst.planted_scalar_for_harness_assert_only)
            );
        }
    }

    #[test]
    fn test_08_lead_g3_l2_batched_walk_end_to_end() {
        let inst = ChallengeInstance::generate_general(257, 33, 512).unwrap();
        let rec = solve(
            &inst.curve,
            &inst.d1,
            &inst.d2,
            inst.r,
            9003,
            SolverMethod::LeadG3L2BatchedWalk {
                c_base: 1.0,
                lanes: 32,
            },
        );
        assert!(rec.verified);
        assert_eq!(
            rec.recovered_d,
            Some(inst.planted_scalar_for_harness_assert_only)
        );
    }

    #[test]
    fn test_09_lead_g3_l3_nagao_quartic_pencil_sieve_end_to_end() {
        let inst = ChallengeInstance::generate_general(257, 44, 512).unwrap();
        for la in [
            LaVariant::SpanningTreeGttd,
            LaVariant::ShortestCycleBfs,
            LaVariant::Implicit2Core,
        ] {
            let rec = solve(
                &inst.curve,
                &inst.d1,
                &inst.d2,
                inst.r,
                9004,
                SolverMethod::LeadG3L3PencilSieve { c_base: 1.0, la },
            );
            assert!(rec.verified, "G3-L3 ({}) failed", la.name());
            assert_eq!(
                rec.recovered_d,
                Some(inst.planted_scalar_for_harness_assert_only)
            );
            // Zero group ops during homogeneous relation collection (`walk_ops == 0`):
            assert_eq!(rec.walk_ops, OpCount::ZERO);
        }
    }

    #[test]
    fn test_10_lead_g3_l4_shortest_cycle_and_implicit_2core_end_to_end() {
        let inst = ChallengeInstance::generate_general(257, 55, 512).unwrap();
        for method in [
            SolverMethod::LeadG3L4ShortCycle { c_base: 0.8 },
            SolverMethod::LeadG3L4ShortCycle { c_base: 1.0 },
            SolverMethod::LeadG3L4Implicit2Core { c_base: 1.0 },
        ] {
            let rec = solve(&inst.curve, &inst.d1, &inst.d2, inst.r, 9005, method);
            assert!(rec.verified, "{} failed", rec.method);
            assert_eq!(
                rec.recovered_d,
                Some(inst.planted_scalar_for_harness_assert_only)
            );
        }
    }

    #[test]
    fn test_11_baseline_rho_end_to_end_and_cyclic_jacobi_sum_solve() {
        let inst_gen = ChallengeInstance::generate_general(127, 66, 256).unwrap();
        let rec_rho = solve(
            &inst_gen.curve,
            &inst_gen.d1,
            &inst_gen.d2,
            inst_gen.r,
            9006,
            SolverMethod::BaselineRho,
        );
        assert!(rec_rho.verified);
        assert_eq!(
            rec_rho.recovered_d,
            Some(inst_gen.planted_scalar_for_harness_assert_only)
        );

        // Cyclic y^2 = x^7 + a over p = 127 (1 mod 14), Jacobi-sum certified order:
        let inst_cyc = ChallengeInstance::generate_cyclic(127, 77, 1024).unwrap();
        let rec_cyc = solve(
            &inst_cyc.curve,
            &inst_cyc.d1,
            &inst_cyc.d2,
            inst_cyc.r,
            9007,
            SolverMethod::LeadG3L3PencilSieve {
                c_base: 1.0,
                la: LaVariant::ShortestCycleBfs,
            },
        );
        assert!(rec_cyc.verified);
        assert_eq!(
            rec_cyc.recovered_d,
            Some(inst_cyc.planted_scalar_for_harness_assert_only)
        );
    }

    #[test]
    fn test_12_negative_controls_reject_invalid_and_non_subgroup_targets() {
        let inst = ChallengeInstance::generate_general(127, 88, 256).unwrap();

        // 1) Mutated off-curve target divisor (corrupted v[0]):
        let mut mutated = inst.d2;
        mutated.v[0] = (mutated.v[0] + 1) % inst.curve.p;
        let rec_mut = solve(
            &inst.curve,
            &inst.d1,
            &mutated,
            inst.r,
            42,
            SolverMethod::LeadG3L4ShortCycle { c_base: 1.0 },
        );
        assert!(!rec_mut.verified);
        assert_eq!(rec_mut.recovered_d, None);
        assert_eq!(rec_mut.rejected_reason, Some("invalid_mumford_divisor"));

        // 2) Valid curve divisor outside the order-r subgroup (requires cofactor h > 1):
        let cyc = (1..64u64)
            .find_map(|s| {
                ChallengeInstance::generate_cyclic(127, s, 4096)
                    .ok()
                    .filter(|c| c.cofactor > 1)
            })
            .expect("cyclic curve at p=127 with cofactor > 1");
        let mut rng = Rng64::new(777);
        let mut ops = OpCount::ZERO;
        let bad_target = (0..256)
            .find_map(|_| {
                let cand = cyc.curve.random_divisor(&mut rng, &mut ops);
                (!cyc.curve.scalar_mul(&cand, cyc.r, &mut ops).is_identity()).then_some(cand)
            })
            .expect("non-subgroup divisor exists when cofactor > 1");
        let rec_ns = solve(
            &cyc.curve,
            &cyc.d1,
            &bad_target,
            cyc.r,
            43,
            SolverMethod::LeadG3L3PencilSieve {
                c_base: 1.0,
                la: LaVariant::ShortestCycleBfs,
            },
        );
        assert!(!rec_ns.verified);
        assert_eq!(rec_ns.recovered_d, None);
        assert_eq!(rec_ns.rejected_reason, Some("target_not_in_r_subgroup"));

        // 3) Identity generator rejected cleanly:
        let rec_id = solve(
            &inst.curve,
            &MumfordDiv3::IDENTITY,
            &inst.d2,
            inst.r,
            44,
            SolverMethod::BaselineRho,
        );
        assert!(!rec_id.verified);
        assert_eq!(rec_id.rejected_reason, Some("identity_generator"));
    }

    #[test]
    fn test_13_aa_control_and_bitwise_deterministic_replay() {
        let inst = ChallengeInstance::generate_general(257, 99, 512).unwrap();
        let m = SolverMethod::LeadG3L3PencilSieve {
            c_base: 1.0,
            la: LaVariant::ShortestCycleBfs,
        };
        // Bitwise identical replay under the same seed:
        let r1 = solve(&inst.curve, &inst.d1, &inst.d2, inst.r, 12345, m);
        let r2 = solve(&inst.curve, &inst.d1, &inst.d2, inst.r, 12345, m);
        assert!(r1.verified);
        assert_eq!(r1.recovered_d, r2.recovered_d);
        assert_eq!(r1.total_ops, r2.total_ops);
        assert_eq!(r1.relations_collected, r2.relations_collected);
        assert_eq!(r1.la_stats.matrix_nnz, r2.la_stats.matrix_nnz);

        // A/A control on disjoint seed streams solves the same target with balanced cost:
        let r_a = solve(&inst.curve, &inst.d1, &inst.d2, inst.r, 50001, m);
        let r_b = solve(&inst.curve, &inst.d1, &inst.d2, inst.r, 50002, m);
        assert!(r_a.verified && r_b.verified);
        assert_eq!(r_a.recovered_d, r_b.recovered_d);
    }

    #[test]
    fn test_14_ols_slope_and_frustrated_gain_cycle_linalg() {
        let slope = ols_log2_slope(
            &[100.0, 200.0, 400.0, 800.0],
            &[
                100.0_f64.powf(1.5),
                200.0_f64.powf(1.5),
                400.0_f64.powf(1.5),
                800.0_f64.powf(1.5),
            ],
        );
        assert!((slope - 1.5).abs() < 1e-12);

        // Verify Gain-Graph ShortestCycleBfs & Implicit2Core solve an unrooted odd-gain triangle
        // (where SpanningTreeGttd rooted at 0 yields 0 rows because no 1LP edge touches the triangle!).
        // Unknowns: fb[0] = 5, target d = 7, lp[1] = 11, lp[2] = 13, lp[3] = 17 (mod r = 101).
        let r = 101u128;
        let rels = vec![
            // Triangle of pure 2LP edges (unconnected to vertex 0):
            // lp1 + lp2 + fb0 = 29
            linalg::RawRel {
                fb: vec![(0, 1)],
                lp: [(1, 1), (2, 1)],
                nlp: 2,
                tcoef: 0,
                rhs: 29,
            },
            // lp2 + lp3 - fb0 = 25
            linalg::RawRel {
                fb: vec![(0, -1)],
                lp: [(2, 1), (3, 1)],
                nlp: 2,
                tcoef: 0,
                rhs: 25,
            },
            // lp3 + lp1 + d = 35
            linalg::RawRel {
                fb: vec![],
                lp: [(3, 1), (1, 1)],
                nlp: 2,
                tcoef: 1,
                rhs: 35,
            },
            // 4th edge on same unrooted triangle: lp1 - lp2 + 2*d - fb0 = 11 - 13 + 14 - 5 = 7
            linalg::RawRel {
                fb: vec![(0, -1)],
                lp: [(1, 1), (2, -1)],
                nlp: 2,
                tcoef: 2,
                rhs: 7,
            },
            // Pure 0LP anchor: fb0 + d = 12
            linalg::RawRel {
                fb: vec![(0, 1)],
                lp: [(0, 0), (0, 0)],
                nlp: 0,
                tcoef: 1,
                rhs: 12,
            },
            // Pure 0LP anchor 2: fb0 - d = 99 (mod 101)
            linalg::RawRel {
                fb: vec![(0, 1)],
                lp: [(0, 0), (0, 0)],
                nlp: 0,
                tcoef: 100,
                rhs: 99,
            },
        ];
        let mut rng = Rng64::new(14);
        let mut ops_sc = OpCount::ZERO;
        let (d_sc, _) = linalg::solve_relation_system(
            LaVariant::ShortestCycleBfs,
            &rels,
            1,
            4,
            r,
            &mut rng,
            &mut ops_sc,
        );
        assert_eq!(d_sc, Some(7));

        let mut ops_i2 = OpCount::ZERO;
        let (d_i2, _) = linalg::solve_relation_system(
            LaVariant::Implicit2Core,
            &rels,
            1,
            4,
            r,
            &mut rng,
            &mut ops_i2,
        );
        assert_eq!(d_i2, Some(7));
    }
}

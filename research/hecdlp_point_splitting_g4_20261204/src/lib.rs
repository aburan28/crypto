//! Pure-Rust Genus-4 (`g = 4`) Mumford divisor splitting and Jacobian discrete-logarithm
//! benchmark library over prime fields `F_p`.

pub mod curve;
pub mod fb;
pub mod field;
pub mod linalg;
pub mod order;
pub mod poly;
pub mod sieve;
pub mod solvers;
pub mod split;

use crate::curve::{Curve4, Div4};
use crate::field::{FieldTables, OpCounter, Rng64};
use crate::order::CertifiedOrder;

/// Public benchmark challenge instance on `Jac(C_4)(F_p)` generated for test / campaign evaluation.
/// Note: `solve(...)` NEVER receives `BenchmarkChallenge` — it receives ONLY `(curve, d1, d2, r, seed)`.
#[derive(Clone, Debug)]
pub struct BenchmarkChallenge {
    pub curve: Curve4,
    pub order_info: CertifiedOrder,
    pub d1: Div4,
    pub d2: Div4,
    pub scalar_witness: u128,
    pub instance_seed: u64,
}

/// Deterministically sample a generator `d1` of the certified prime-order-`r` subgroup and
/// `d2 = [scalar_witness] d1` (`1 < scalar_witness < r - 1`).
pub fn sample_challenge(
    curve: &Curve4,
    tables: &FieldTables,
    order_info: &CertifiedOrder,
    instance_seed: u64,
) -> Result<BenchmarkChallenge, String> {
    let mut rng = Rng64::new(instance_seed ^ 0xBEEF_C404_2026_1204);
    let mut ops = OpCounter::default();
    let h = order_info.cofactor;
    let r = order_info.r;

    let mut d1 = Div4::IDENTITY;
    for _ in 0..128 {
        let raw = curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
        let cand = curve.scalar_mul(&raw, h, &mut ops);
        if !cand.is_identity() && curve.scalar_mul(&cand, r, &mut ops).is_identity() {
            d1 = cand;
            break;
        }
    }
    if d1.is_identity() {
        return Err("failed to sample subgroup generator d1".into());
    }

    let scalar_witness = 2 + rng.gen_range_u128(r - 3);
    let d2 = curve.scalar_mul_rtl(&d1, scalar_witness, &mut ops);
    assert!(!d2.is_identity() && d2 != d1);

    Ok(BenchmarkChallenge {
        curve: curve.clone(),
        order_info: order_info.clone(),
        d1,
        d2,
        scalar_witness,
        instance_seed,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fb::discover_zeta_automorphism;
    use crate::field::{Fp, ModR};
    use crate::linalg::{berlekamp_massey_mod_r, solve_target_dlog_la, LaMode, Relation};
    use crate::order::{
        cartier_manin_lpoly_mod_p, certify_cyclic_curve, exact_order_general_nonic,
        jacobi_sum_order_cyclic_x9, select_cyclic_rung, select_general_nonic_rung,
    };
    use crate::poly::{disc_character, splits_completely_frobenius, Poly};
    use crate::solvers::{solve, SolverMethod};
    use crate::split::{
        split_baseline_pellet_cz, split_ferrari_and_quad1lp, split_ferrari_zero_cz, SplitOutcome,
    };

    #[test]
    fn test_01_field_ops_batch_inv_and_cbrt() {
        for &p in &[83u64, 109, 127, 199, 251, 397, 509, 739, 1021, 1459] {
            let mut setup = OpCounter::default();
            let tables = FieldTables::build(p, &mut setup);
            assert!(setup.fpm() > 0);

            let fp = &tables.fp;
            let mut ops = OpCounter::default();
            let vals = [2u64, 5, 11, 19, p - 3];
            let mut invs = [0u64; 5];
            fp.batch_inv(&vals, &mut invs, &mut ops);
            assert_eq!(ops.finv, 1);
            assert_eq!(ops.fmul, 12);
            assert_eq!(ops.fpm(), 22);
            for (&v, &iv) in vals.iter().zip(invs.iter()) {
                assert_eq!(fp.mul(v, iv, &mut ops), 1);
            }

            if p % 3 == 1 {
                for a in 1..p.min(80) {
                    let cube = fp.mul(fp.sqr(a, &mut ops), a, &mut ops);
                    let r = tables
                        .cbrt_in_fp(cube, &mut ops)
                        .expect("cube must have cbrt");
                    assert_eq!(fp.mul(fp.sqr(r, &mut ops), r, &mut ops), cube);
                }
            }
        }
    }

    #[test]
    fn test_02_poly_divrem_xgcd_and_eval() {
        let fp = Fp::new(251);
        let mut ops = OpCounter::default();
        let a = Poly::from_slice(&[7, 19, 0, 114, 203, 1]);
        let b = Poly::from_slice(&[13, 44, 99, 1]);
        let (q, r) = a.divrem(&b, &fp, &mut ops);
        let recon = q.mul(&b, &fp, &mut ops).add(&r, &fp, &mut ops);
        assert_eq!(recon, a);

        let (g, s, t) = a.xgcd(&b, &fp, &mut ops);
        let bez = s
            .mul(&a, &fp, &mut ops)
            .add(&t.mul(&b, &fp, &mut ops), &fp, &mut ops);
        assert_eq!(bez, g);
    }

    #[test]
    fn test_03_jacobian_cantor_group_laws_g4() {
        let mut setup = OpCounter::default();
        let tables = FieldTables::build(199, &mut setup);
        let curve = Curve4::new_cyclic_x9(199, 5).expect("valid cyclic curve");
        let mut rng = Rng64::new(0x1234_5678);
        let mut ops = OpCounter::default();

        for _ in 0..30 {
            let a = curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
            let b = curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
            let c = curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
            assert!(curve.is_valid_divisor(&a, &mut ops));
            assert!(curve.is_valid_divisor(&b, &mut ops));

            let ab = curve.add(&a, &b, &mut ops);
            let ba = curve.add(&b, &a, &mut ops);
            assert_eq!(ab, ba);
            assert!(curve.is_valid_divisor(&ab, &mut ops));

            let lhs = curve.add(&ab, &c, &mut ops);
            let rhs = curve.add(&a, &curve.add(&b, &c, &mut ops), &mut ops);
            assert_eq!(lhs, rhs);

            let na = curve.neg(&a, &mut ops);
            assert!(curve.add(&a, &na, &mut ops).is_identity());
            assert_eq!(
                curve.scalar_mul(&a, 37, &mut ops),
                curve.scalar_mul_rtl(&a, 37, &mut ops)
            );
        }
    }

    #[test]
    fn test_04_jacobi_sum_order_certified_across_cyclic_rungs() {
        for &p in &[109u64, 199, 397, 739, 1459] {
            let (curve, tables, cert) = certify_cyclic_curve(p, 2)
                .or_else(|_| select_cyclic_rung(p, 50, u128::MAX))
                .unwrap();
            let (ord, n_prim, n_sub, _) = jacobi_sum_order_cyclic_x9(&curve, &tables).unwrap();
            assert_eq!(ord, cert.order);
            assert_eq!(n_prim * n_sub, ord);
            assert_eq!(ord % cert.r, 0);
            assert_eq!(cert.r % 9, 1);
        }
    }

    #[test]
    fn test_05_general_nonic_cartier_manin_lpoly_order_certification() {
        let (curve, tables, cert) = select_general_nonic_rung(83, 0x777, 1_000, u128::MAX).unwrap();
        let cm = cartier_manin_lpoly_mod_p(&curve);
        assert_eq!(cm[0], 1);
        let (ord2, _) = exact_order_general_nonic(&curve, &tables, 0x999).unwrap();
        assert_eq!(ord2, cert.order);

        // Cross-check Cartier-Manin against exact Jacobi-sum L-poly on cyclic curve at p = 109:
        let (cyc_curve, cyc_tab, _) = certify_cyclic_curve(109, 3).unwrap();
        let (_, _, _, lc) = jacobi_sum_order_cyclic_x9(&cyc_curve, &cyc_tab).unwrap();
        let cm_cyc = cartier_manin_lpoly_mod_p(&cyc_curve);
        for k in 0..4 {
            assert_eq!(cm_cyc[k + 1], lc[k].rem_euclid(109) as u64);
        }
    }

    #[test]
    fn test_06_pellet_false_positive_rate_at_g4() {
        // Verify Pellet passes ~50% of random monic quartics while only ~1/24 (4.17%) split,
        // confirming ~11/12 (91.7%) Pellet survivors are false positives!
        let mut setup = OpCounter::default();
        let tables = FieldTables::build(251, &mut setup);
        let mut rng = Rng64::new(0xFA15_E905);
        let mut ops = OpCounter::default();

        let mut squarefree = 0u64;
        let mut pellet_survivors = 0u64;
        let mut true_splits = 0u64;
        for _ in 0..4000 {
            let u = Poly::from_slice(&[
                rng.gen_range_u64(251),
                rng.gen_range_u64(251),
                rng.gen_range_u64(251),
                rng.gen_range_u64(251),
                1,
            ]);
            let ch = disc_character(&tables.fp, &u, &tables.chi, &mut ops);
            if ch == 0 {
                continue;
            }
            squarefree += 1;
            if ch == 1 {
                pellet_survivors += 1;
                if splits_completely_frobenius(&tables.fp, &u, &mut ops) {
                    true_splits += 1;
                }
            }
        }
        assert!(squarefree > 3500);
        let fp_ratio = 1.0 - (true_splits as f64) / (pellet_survivors as f64);
        // Theoretical false-positive ratio among Pellet survivors is 11/12 = 0.9167:
        assert!(
            (0.87..=0.96).contains(&fp_ratio),
            "unexpected Pellet false-positive rate {fp_ratio}"
        );
    }

    #[test]
    fn test_07_ferrari_euler_zero_cz_exact_parity_across_residue_classes() {
        // Test p == 1 mod 9 (109, 199), p == 1 mod 3 != 1 mod 9 (127, 1021),
        // p == 2 mod 3 with 9 !| (p+1) (83, 509), AND p == 2 mod 3 with 9 | (p+1) (251)!
        for &p in &[83u64, 109, 127, 199, 251, 509, 1021] {
            let mut setup = OpCounter::default();
            let tables = FieldTables::build(p, &mut setup);
            let mut rng = Rng64::new(0xFE44_A410 ^ p);
            let mut ops_base = OpCounter::default();
            let mut ops_ferr = OpCounter::default();

            for deg in [1usize, 2, 3, 4] {
                let count = if deg == 4 { 800 } else { 150 };
                for _ in 0..count {
                    let mut coeffs = vec![0u64; deg + 1];
                    for c in coeffs.iter_mut().take(deg) {
                        *c = rng.gen_range_u64(p);
                    }
                    coeffs[deg] = 1;
                    let u = Poly::from_slice(&coeffs);

                    let b_out = split_baseline_pellet_cz(&tables, &u, &mut rng, &mut ops_base);
                    let f_out = split_ferrari_zero_cz(&tables, &u, &mut ops_ferr);

                    match (b_out, f_out) {
                        (SplitOutcome::LinearRoots(rb), SplitOutcome::LinearRoots(rf)) => {
                            assert_eq!(rb, rf, "root mismatch at p={p}, u={coeffs:?}");
                            for &r in &rf {
                                assert_eq!(u.eval(r, &tables.fp, &mut ops_ferr), 0);
                            }
                        }
                        (SplitOutcome::Rejected { .. }, SplitOutcome::Rejected { .. }) => {}
                        (left, right) => {
                            panic!("parity mismatch at p={p}, u={coeffs:?}: {left:?} vs {right:?}")
                        }
                    }
                }
            }
            // Ferrari must strictly beat Pellet + Frobenius + CZ in FPM:
            assert!(
                ops_ferr.fpm() < ops_base.fpm(),
                "Ferrari FPM {} not < Baseline FPM {} at p={p}",
                ops_ferr.fpm(),
                ops_base.fpm()
            );
        }
    }

    #[test]
    fn test_08_quad_1lp_cycle_yield_and_jacobian_decomposition() {
        let (curve, tables, _) = certify_cyclic_curve(199, 3).unwrap();
        let mut rng = Rng64::new(0x1120_C4C1);
        let mut ops = OpCounter::default();

        let mut count_0lp = 0u64;
        let mut count_quad1lp = 0u64;
        for _ in 0..1200 {
            let d = curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
            if d.deg != 4 {
                continue;
            }
            let (u, v) = curve.unpack(&d);
            match split_ferrari_and_quad1lp(&tables, &u, &v, &mut ops) {
                SplitOutcome::LinearRoots(rs) => {
                    if rs.len() == 4 {
                        count_0lp += 1;
                    }
                }
                SplitOutcome::Quad1Lp {
                    linear_roots,
                    quad_u,
                    quad_v_can,
                    quad_sign,
                } => {
                    count_quad1lp += 1;
                    // Verify exact Mumford reconstruction: d == P_1 + P_2 + quad_sign * [quad_u, quad_v_can]!
                    let y1 = v.eval(linear_roots[0], &curve.fp, &mut ops);
                    let y2 = v.eval(linear_roots[1], &curve.fp, &mut ops);
                    let p1 = curve.point_divisor(linear_roots[0], y1, &mut ops).unwrap();
                    let p2 = curve.point_divisor(linear_roots[1], y2, &mut ops).unwrap();
                    let mut q_div = Div4 {
                        deg: 2,
                        u: [quad_u[0], quad_u[1], 0, 0],
                        v: [quad_v_can[0], quad_v_can[1], 0, 0],
                    };
                    assert!(curve.is_valid_divisor(&q_div, &mut ops));
                    if quad_sign < 0 {
                        q_div = curve.neg(&q_div, &mut ops);
                    }
                    let sum = curve.add(&curve.add(&p1, &p2, &mut ops), &q_div, &mut ops);
                    assert_eq!(sum, d, "Quad-1LP divisor decomposition mismatch");
                }
                SplitOutcome::Rejected { .. } => {}
            }
        }
        // On Jac(C_4)(F_p), #(1,1,2) / #(1,1,1,1) = 6*(N_2 - N_1)/((N_1 - 3)*(N_1 - 4)) (~6.0 on average, >2.0 across Weil range):
        assert!(
            count_0lp >= 15 && count_quad1lp >= count_0lp * 2,
            "unexpected counts: 0lp={count_0lp}, quad1lp={count_quad1lp}"
        );
    }

    #[test]
    fn test_09_batched_w_lane_cantor_bitwise_equivalence() {
        let (curve, tables, _) = certify_cyclic_curve(397, 2).unwrap();
        let mut rng = Rng64::new(0xBA7C_4032);
        let mut init_ops = OpCounter::default();

        let w = 32usize;
        for _ in 0..20 {
            let lanes: Vec<Div4> = (0..w)
                .map(|_| curve.random_divisor(&tables.sqrt, &mut rng, &mut init_ops))
                .collect();
            let steps: Vec<Div4> = (0..w)
                .map(|_| curve.random_divisor(&tables.sqrt, &mut rng, &mut init_ops))
                .collect();

            let mut scalar_ops = OpCounter::default();
            let expected: Vec<Div4> = (0..w)
                .map(|i| curve.add(&lanes[i], &steps[i], &mut scalar_ops))
                .collect();

            let mut batch_ops = OpCounter::default();
            let mut got = vec![Div4::IDENTITY; w];
            curve.add_batch_lanes(&lanes, &steps, &mut got, &mut batch_ops);

            assert_eq!(got, expected);
            assert!(
                batch_ops.finv * 3 < scalar_ops.finv,
                "batch finv {} not much smaller than scalar finv {}",
                batch_ops.finv,
                scalar_ops.finv
            );
        }
    }

    #[test]
    fn test_10_sieve_2lp_coordinate_only_solve_general_and_cyclic() {
        let (curve, tables, cert) = select_cyclic_rung(109, 200, u128::MAX).unwrap();
        let chal = sample_challenge(&curve, &tables, &cert, 101).unwrap();
        let rec = solve(
            &chal.curve,
            &chal.d1,
            &chal.d2,
            chal.order_info.r,
            202,
            SolverMethod::LeadG4L2Sieve2Lp,
        );
        assert!(rec.certified);
        assert_eq!(rec.recovered, Some(chal.scalar_witness));
        assert!(
            rec.rels_by_lp[2] > 0,
            "must exercise genuine 2LP sieve relations at g=4"
        );
    }

    #[test]
    fn test_11_implicit_2core_vs_spanning_tree_gttd_solve() {
        let (curve, tables, cert) = select_cyclic_rung(199, 500, u128::MAX).unwrap();
        let chal = sample_challenge(&curve, &tables, &cert, 303).unwrap();

        let r_tree = solve(
            &chal.curve,
            &chal.d1,
            &chal.d2,
            chal.order_info.r,
            404,
            SolverMethod::BaselineIc2LpTree,
        );
        let r_2core = solve(
            &chal.curve,
            &chal.d1,
            &chal.d2,
            chal.order_info.r,
            404,
            SolverMethod::LeadG4L3BatchWied2Core,
        );
        assert!(r_tree.certified && r_2core.certified);
        assert_eq!(r_tree.recovered, Some(chal.scalar_witness));
        assert_eq!(r_2core.recovered, Some(chal.scalar_witness));
    }

    #[test]
    fn test_12_zeta9_automorphism_homomorphism_and_folded_solvers() {
        let (curve, tables, cert) = select_cyclic_rung(199, 500, u128::MAX).unwrap();
        let chal = sample_challenge(&curve, &tables, &cert, 505).unwrap();
        let mut ops = OpCounter::default();

        let za = discover_zeta_automorphism(&curve, &chal.d1, cert.r, &mut ops)
            .expect("order-9 automorphism must exist");
        assert_eq!(za.ord, 9);

        // Verify phi_zeta(A + B) == phi_zeta(A) + phi_zeta(B) on Jac(C_4):
        let mut rng = Rng64::new(0x9999);
        for _ in 0..20 {
            let a = curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
            let b = curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
            let ab = curve.add(&a, &b, &mut ops);
            let lhs = curve.apply_zeta(&ab, za.zeta, za.zeta_inv, &mut ops);
            let rhs = curve.add(
                &curve.apply_zeta(&a, za.zeta, za.zeta_inv, &mut ops),
                &curve.apply_zeta(&b, za.zeta, za.zeta_inv, &mut ops),
                &mut ops,
            );
            assert_eq!(lhs, rhs);
        }

        let r_fold = solve(
            &chal.curve,
            &chal.d1,
            &chal.d2,
            cert.r,
            606,
            SolverMethod::LeadG4L4ZetaFold,
        );
        let r_sieve_fold = solve(
            &chal.curve,
            &chal.d1,
            &chal.d2,
            cert.r,
            606,
            SolverMethod::LeadG4L4ZetaSieve,
        );
        assert!(r_fold.certified && r_sieve_fold.certified);
        assert_eq!(r_fold.recovered, Some(chal.scalar_witness));
        assert_eq!(r_sieve_fold.recovered, Some(chal.scalar_witness));
        assert!(
            r_fold.fb_cols <= 14,
            "folded FB at p=199 should be ~11 cols"
        );
    }

    #[test]
    fn test_13_baseline_rho_neg_and_auto18_coordinate_only() {
        let (curve, tables, cert) = select_cyclic_rung(109, 200, u128::MAX).unwrap();
        let chal = sample_challenge(&curve, &tables, &cert, 707).unwrap();

        let r_neg = solve(
            &chal.curve,
            &chal.d1,
            &chal.d2,
            cert.r,
            808,
            SolverMethod::BaselineRhoNeg,
        );
        let r_auto = solve(
            &chal.curve,
            &chal.d1,
            &chal.d2,
            cert.r,
            808,
            SolverMethod::BaselineRhoAuto,
        );
        assert!(r_neg.certified && r_auto.certified);
        assert_eq!(r_neg.recovered, Some(chal.scalar_witness));
        assert_eq!(r_auto.recovered, Some(chal.scalar_witness));
    }

    #[test]
    fn test_14_negative_controls_off_curve_and_non_subgroup_rejected() {
        let (curve, tables, cert) = select_cyclic_rung(109, 200, u128::MAX).unwrap();
        let chal = sample_challenge(&curve, &tables, &cert, 909).unwrap();

        // 1. Mutated off-Jacobian coordinate:
        let mut bad_off = chal.d2;
        bad_off.v[0] = (bad_off.v[0] + 1) % curve.p();
        for method in [
            SolverMethod::BaselineIcFull,
            SolverMethod::LeadG4L2Sieve2Lp,
            SolverMethod::LeadG4L4ZetaFold,
            SolverMethod::BaselineRhoNeg,
        ] {
            let out = solve(&curve, &chal.d1, &bad_off, cert.r, 42, method);
            assert!(!out.certified && out.recovered.is_none());
        }

        // 2. Valid Jacobian divisor NOT in the order-r subgroup (`[r] d_nonsub != 0`):
        assert!(cert.cofactor > 1);
        let mut rng = Rng64::new(0xDEAD_C0FE);
        let mut ops = OpCounter::default();
        let mut d_nonsub = Div4::IDENTITY;
        for _ in 0..64 {
            let cand = curve.random_divisor(&tables.sqrt, &mut rng, &mut ops);
            if !curve.scalar_mul(&cand, cert.r, &mut ops).is_identity() {
                d_nonsub = cand;
                break;
            }
        }
        assert!(!d_nonsub.is_identity());
        for method in [
            SolverMethod::BaselineIcFull,
            SolverMethod::LeadG4L2Sieve2Lp,
            SolverMethod::LeadG4L4ZetaFold,
            SolverMethod::BaselineRhoAuto,
        ] {
            let out = solve(&curve, &chal.d1, &d_nonsub, cert.r, 42, method);
            assert!(!out.certified && out.recovered.is_none());
        }
    }

    #[test]
    fn test_15_aa_control_and_bitwise_deterministic_replay() {
        let (curve, tables, cert) = select_cyclic_rung(109, 200, u128::MAX).unwrap();
        let chal = sample_challenge(&curve, &tables, &cert, 1111).unwrap();

        for method in [
            SolverMethod::BaselineIcFull,
            SolverMethod::LeadG4L1aFerrariFull,
            SolverMethod::LeadG4L2Sieve2Lp,
            SolverMethod::LeadG4L3BatchWied2Core,
            SolverMethod::LeadG4L4ZetaFold,
        ] {
            let run1 = solve(&curve, &chal.d1, &chal.d2, cert.r, 20261204, method);
            let run2 = solve(&curve, &chal.d1, &chal.d2, cert.r, 20261204, method);
            assert!(run1.certified);
            assert_eq!(run1.recovered, Some(chal.scalar_witness));
            assert_eq!(run1.recovered, run2.recovered);
            assert_eq!(run1.total_ops, run2.total_ops);
            assert_eq!(run1.relations_collected, run2.relations_collected);
        }
    }

    #[test]
    fn test_16_u128_modular_wiedemann_above_64_bits() {
        // Prime r = 2^80 + 65 (check or pick exact 70-bit prime):
        // 2^68 + 99? Let's find first prime >= (1u128 << 70):
        let mut r = (1u128 << 70) + 1;
        while !crate::field::is_prime_u128(r) {
            r += 2;
        }
        let mr = ModR::new(r);
        let mut ops = OpCounter::default();
        let mut rng = Rng64::new(0x70B1_7500);

        // Construct a known 6-variable sparse system over Z/rZ (`d` at col 5):
        let secret = [
            11_111_111_111_111_111_111u128,
            22_222_222_222_222_222_222u128,
            33_333_333_333_333_333_333u128,
            44_444_444_444_444_444_444u128,
            55_555_555_555_555_555_555u128,
            (1u128 << 67) + 123_456_789u128,
        ];
        let mut rels = Vec::new();
        for row_idx in 0..14usize {
            let c1 = (row_idx % 5) as u32;
            let c2 = ((row_idx + 2) % 5) as u32;
            let use_t = row_idx % 2 == 0;
            let mut rhs = mr.add(secret[c1 as usize], secret[c2 as usize], &mut ops);
            let t_coef = if use_t {
                rhs = mr.add(rhs, secret[5], &mut ops);
                1
            } else {
                0
            };
            rels.push(Relation::canonicalize(
                vec![(c1, 1), (c2, 1)],
                Vec::new(),
                t_coef,
                rhs,
                &mr,
                &mut ops,
            ));
        }
        let (d_opt, _) =
            solve_target_dlog_la(&rels, 5, 0, r, LaMode::Implicit2Core, &mut rng, &mut ops);
        assert_eq!(d_opt, Some(secret[5]));

        let seq = [1u128, 3, 9, 27, 81, 243];
        let bm = berlekamp_massey_mod_r(&seq, &mr, &mut ops);
        assert_eq!(bm.len(), 2);
        assert_eq!(bm[1], r - 3);
    }

    #[test]
    fn test_17_all_leads_agree_on_general_nonic_curve() {
        let (curve, tables, cert) = select_general_nonic_rung(83, 0x777, 1_000, u128::MAX).unwrap();
        let chal = sample_challenge(&curve, &tables, &cert, 4242).unwrap();

        for method in [
            SolverMethod::BaselineIcFull,
            SolverMethod::BaselineIc2LpTree,
            SolverMethod::LeadG4L1aFerrariFull,
            SolverMethod::LeadG4L1bQuad1Lp,
            SolverMethod::LeadG4L2Sieve2Lp,
            SolverMethod::LeadG4L3BatchWied2Core,
            SolverMethod::BaselineRhoNeg,
        ] {
            let out = solve(&curve, &chal.d1, &chal.d2, cert.r, 5150, method);
            assert!(
                out.certified && out.recovered == Some(chal.scalar_witness),
                "method {} failed on general nonic: {:?}",
                method.name(),
                out.recovered
            );
        }
    }
}

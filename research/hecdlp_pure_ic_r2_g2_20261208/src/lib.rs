//! Round-2 Pure Index Calculus and Next-Gen Divisor Splitting on Strictly General
//! Ordinary Non-Special Genus-2 Hyperelliptic Curves (`Jac(C_2)(F_p)`).

pub mod curve;
pub mod even_pade;
pub mod exterior_vieta;
pub mod field;
pub mod invariants;
pub mod linalg;
pub mod rem_tree;
pub mod solver;

use curve::{CurveG2, DivisorG2};
use solver::{solve_pure_ic, PureIcArm, PureIcOutcome};

/// Top-level coordinate-only Pure-IC HECDLP entrypoint.
///
/// Accepts ONLY `(curve, d1, d2, r_or_none, seed)` (zero access to planted scalar `d`):
/// - When `r_or_none = Some(r)`, runs `Lead-R2-L4-BoundedContract-IC` modulo `r`.
/// - When `r_or_none = None`, runs `Lead-R2-L4-OrderFree-CRT-IC` recovering both `ord(d1)` and `d`.
///
/// Verifies `[d_hat] d1 == d2` on `Jac(C_2)(F_p)` before returning `Some(d_hat)`.
pub fn solve(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r_or_none: Option<u64>,
    seed: u64,
) -> Option<u64> {
    let arm = if r_or_none.is_some() {
        PureIcArm::LeadR2L4BoundedContractIc
    } else {
        PureIcArm::LeadR2L4OrderFreeCrtIc
    };
    let out: PureIcOutcome = solve_pure_ic(curve, d1, d2, r_or_none, seed, arm);
    out.recovered_d
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::find_general_ordinary_g2_with_prime_subgroup;
    use crate::even_pade::SplitEvenModelG2;
    use crate::exterior_vieta::{
        collect_gray_window_sieve_relations, decompose_divisor_exterior_vieta_cubic,
        PairwiseInvTable,
    };
    use crate::field::{
        batch_inv, crt_and_rational_reconstruct_u128, crt_and_rational_reconstruct_u512,
        deterministic_30bit_crt_primes, fmul, pow_uncounted, FieldTables, OpCount, Rng64, U512,
    };
    use crate::invariants::{
        validate_ordinary_non_special_elliptic, validate_subgroup_security_invariants,
        CurveRejectReason,
    };
    use crate::linalg::{reduce_and_solve_mod_r, FactorBase, LpReduceMode, SignedPlace, ZRelation};
    use crate::rem_tree::{RemainderClassG2, RemainderTreeOracle};

    fn sample_challenge(curve: &CurveG2, h: u64, r: u64, seed: u64) -> (DivisorG2, DivisorG2, u64) {
        let mut rng = Rng64::new(seed);
        let mut ops = OpCount::ZERO;
        let mut d1 = DivisorG2::IDENTITY;
        for _ in 0..128 {
            let raw = curve.random_divisor_uncounted(&mut rng);
            let cand = curve.cantor_scalar_mul(&raw, h, &mut ops);
            if !cand.is_identity() && curve.cantor_scalar_mul(&cand, r, &mut ops).is_identity() {
                d1 = cand;
                break;
            }
        }
        assert!(!d1.is_identity());
        let secret_d = 2 + rng.gen_range(r - 3);
        let d2 = curve.cantor_scalar_mul(&d1, secret_d, &mut ops);
        (d1, d2, secret_d)
    }

    fn verify_z_relation_on_jacobian(
        curve: &CurveG2,
        fb: &FactorBase,
        reg_div: Option<&DivisorG2>,
        d1: &DivisorG2,
        d2: &DivisorG2,
        rel: &ZRelation,
    ) -> bool {
        let mut ops = OpCount::ZERO;
        let mut acc = DivisorG2::IDENTITY;
        let add_signed =
            |acc: DivisorG2, base: &DivisorG2, m: i64, ops: &mut OpCount| -> DivisorG2 {
                if m == 0 {
                    return acc;
                }
                let term = curve.cantor_scalar_mul(base, m.unsigned_abs(), ops);
                let signed_term = if m < 0 {
                    curve.negate(&term, ops)
                } else {
                    term
                };
                curve.cantor_add(&acc, &signed_term, ops)
            };

        for &(col, m) in &rel.base_terms {
            if Some(col) == fb.regulator_col() {
                let rd = reg_div.expect("regulator divisor provided");
                acc = add_signed(acc, rd, m, &mut ops);
            } else {
                let (x, y) = fb.fb_points[col as usize];
                let pt = curve.point_divisor(x, y, &mut ops).unwrap();
                acc = add_signed(acc, &pt, m, &mut ops);
            }
        }
        acc = add_signed(acc, d2, rel.t_mult, &mut ops);
        let rhs_div = add_signed(DivisorG2::IDENTITY, d1, rel.rhs_mult, &mut ops);
        acc == rhs_div
    }

    #[test]
    fn test_01_elliptic_guard_rejects_j0_j1728_singular_supersingular_anomalous() {
        let p = 131u64;
        // j == 0: y^2 = x^3 + 7 (a == 0)
        assert_eq!(
            validate_ordinary_non_special_elliptic(p, 0, 7),
            Err(CurveRejectReason::EllipticJZero)
        );
        // j == 1728: y^2 = x^3 + 5*x (b == 0)
        assert_eq!(
            validate_ordinary_non_special_elliptic(p, 5, 0),
            Err(CurveRejectReason::EllipticJ1728)
        );
        // Singular: y^2 = x^3 - 3*x + 2 (4*(-3)^3 + 27*4 = 0)
        assert_eq!(
            validate_ordinary_non_special_elliptic(p, p - 3, 2),
            Err(CurveRejectReason::SingularDiscriminantZero)
        );
        // Search p = 43 for anomalous (#E == 43) and supersingular (#E == 44) non-special curves:
        let mut saw_ss = false;
        let mut saw_anom = false;
        let mut saw_ok = false;
        for a in 1..43u64 {
            for b in 1..43u64 {
                match validate_ordinary_non_special_elliptic(43, a, b) {
                    Err(CurveRejectReason::SupersingularEllipticTraceZero) => saw_ss = true,
                    Err(CurveRejectReason::AnomalousOrder) => saw_anom = true,
                    Ok((j, _)) => {
                        assert!(j != 0 && j != (1728 % 43));
                        saw_ok = true;
                    }
                    _ => {}
                }
            }
        }
        assert!(saw_ss && saw_anom && saw_ok);
    }

    #[test]
    fn test_02_g2_guard_rejects_isotrivial_shifted_dihedral_bielliptic_singular() {
        let p = 251u64;
        // Pure cyclic isotrivial y^2 = x^5 + 7:
        assert_eq!(
            CurveG2::new_general_ordinary(p, [7, 0, 0, 0, 0, 1]),
            Err(CurveRejectReason::IsotrivialZeta5Family)
        );
        // Affine-shifted isotrivial y^2 = (x + 3)^5 + 7 = x^5 + 15 x^4 + 90 x^3 + 270 x^2 + 405 x + 250:
        let shifted_iso = [250 % p, 405 % p, 270 % p, 90 % p, 15 % p, 1];
        assert_eq!(
            CurveG2::new_general_ordinary(p, shifted_iso),
            Err(CurveRejectReason::IsotrivialZeta5Family)
        );
        // Special dihedral y^2 = x^5 + 11*x:
        assert_eq!(
            CurveG2::new_general_ordinary(p, [0, 11, 0, 0, 0, 1]),
            Err(CurveRejectReason::SpecialDihedralQuintic)
        );
        // Bielliptic involution y^2 = x^5 + 4*x^3 + 9*x:
        assert_eq!(
            CurveG2::new_general_ordinary(p, [0, 9, 0, 4, 0, 1]),
            Err(CurveRejectReason::BiellipticInvolutionQuintic)
        );
        // Singular repeated-root quintic y^2 = x^2 * (x^3 + x^2 + x + 1):
        assert_eq!(
            CurveG2::new_general_ordinary(p, [0, 0, 1, 1, 1, 1]),
            Err(CurveRejectReason::SingularDiscriminantZero)
        );
    }

    #[test]
    fn test_03_g2_guard_cartier_manin_and_subgroup_anomalous_mov_checks() {
        let (curve, ord, _h, r) =
            find_general_ordinary_g2_with_prime_subgroup(251, 20261208, 4).unwrap();
        assert_ne!(curve.invariants.det_hasse_witt, 0);
        assert_ne!(ord, 251 * 251);
        assert!(validate_subgroup_security_invariants(251, ord, r).is_ok());

        // Synthetic anomalous subgroup r == p must be rejected:
        assert_eq!(
            validate_subgroup_security_invariants(251, 251 * 200, 251),
            Err(CurveRejectReason::AnomalousOrder)
        );
        // Synthetic MOV subgroup r dividing p^2 - 1 (e.g. p = 131, p - 1 = 130 => r = 13 -> k = 1):
        assert_eq!(
            validate_subgroup_security_invariants(131, 13 * 1000, 13),
            Err(CurveRejectReason::LowEmbeddingDegree { k: 1 })
        );
    }

    #[test]
    fn test_04_factor_base_strict_sub_sqrt_bound() {
        for p in [131u64, 251, 521, 1031, 2081] {
            let (curve, _ord, _h, r) =
                find_general_ordinary_g2_with_prime_subgroup(p, 0x7416 + p, 4).unwrap();
            let mut ops = OpCount::ZERO;
            let tables = FieldTables::new_counted(p, &mut ops);
            let max_fb = ((p as f64).sqrt() * 2.4).ceil() as usize;
            let cap = (((r as f64).sqrt() * 0.45).floor() as usize).max(8);
            let fb = FactorBase::new(&curve, max_fb.min(cap), None, &tables, &mut ops);
            let ratio = fb.assert_sub_sqrt_bound(r);
            assert!(ratio < 0.50);
        }
    }

    #[test]
    fn test_05_montgomery_batch_inversion_and_crt_rational_reconstruction() {
        let p = 1031u64;
        let mut rng = Rng64::new(55);
        let vals: Vec<u64> = (0..32).map(|_| 1 + rng.gen_range(p - 1)).collect();
        let mut invs = vec![0u64; 32];
        let mut ops = OpCount::ZERO;
        batch_inv(p, &vals, &mut invs, &mut ops);
        assert_eq!(ops.finv, 1);
        assert_eq!(ops.fmul, 3 * 31);
        for i in 0..32 {
            assert_eq!(fmul(p, vals[i], invs[i], &mut ops), 1);
        }

        // Test Multi-Prime CRT rational reconstruction of -314159 / 274121:
        let primes = [998_244_353u64, 1_004_535_809, 1_045_430_273, 1_051_721_729];
        let num_true = -314_159i128;
        let den_true = 274_121u128;
        let residues: Vec<u64> = primes
            .iter()
            .map(|&q| {
                let nq = num_true.rem_euclid(q as i128) as u64;
                let dq = (den_true % (q as u128)) as u64;
                let inv_d = pow_uncounted(q, dq, q - 2);
                ((nq as u128 * inv_d as u128) % (q as u128)) as u64
            })
            .collect();
        let (num_rec, den_rec) =
            crt_and_rational_reconstruct_u128(&residues, &primes, 1u128 << 50, &mut ops).unwrap();
        assert_eq!((num_rec, den_rec), (num_true, den_true));

        // Test 14-prime U512 CRT rational reconstruction of a 170-bit fraction:
        let primes14 = deterministic_30bit_crt_primes(14);
        let big_num = U512::pow2(165)
            .add_checked(&U512::from_u64(314_159))
            .unwrap();
        let big_den = U512::pow2(170)
            .add_checked(&U512::from_u64(271_829))
            .unwrap();
        let res14: Vec<u64> = primes14
            .iter()
            .map(|&q| {
                let nq = (q - big_num.rem_u64(q)) % q;
                let dq = big_den.rem_u64(q);
                let inv_d = pow_uncounted(q, dq, q - 2);
                ((nq as u128 * inv_d as u128) % (q as u128)) as u64
            })
            .collect();
        let (is_neg, abs_n, den_u512) =
            crt_and_rational_reconstruct_u512(&res14, &primes14, &U512::pow2(204), &mut ops)
                .unwrap();
        assert!(is_neg);
        assert_eq!(abs_n, big_num);
        assert_eq!(den_u512, big_den);
    }

    #[test]
    fn test_06_harley_vs_cantor_equivalence_on_general_ordinary_g2() {
        let (curve, _, _, _) = find_general_ordinary_g2_with_prime_subgroup(521, 99, 4).unwrap();
        let mut rng = Rng64::new(0xABCD_1234);
        let divs: Vec<DivisorG2> = (0..64)
            .map(|_| curve.random_divisor_uncounted(&mut rng))
            .collect();
        let mut ops = OpCount::ZERO;
        for i in 0..32 {
            assert_eq!(
                curve.cantor_add(&divs[i], &divs[i], &mut ops),
                curve.harley_double(&divs[i], &mut ops)
            );
            assert_eq!(
                curve.cantor_add(&divs[i], &divs[i + 32], &mut ops),
                curve.harley_add(&divs[i], &divs[i + 32], &mut ops)
            );
        }
        let mut bat = divs[0..32].to_vec();
        curve.harley_batch_add_inplace(&mut bat, &divs[32..64], &mut ops);
        for i in 0..32 {
            assert_eq!(bat[i], curve.cantor_add(&divs[i], &divs[i + 32], &mut ops));
        }
    }

    #[test]
    fn test_07_r2_l1_split_even_model_birational_and_regulator_principal_divisors() {
        let (curve, _, h, r) = find_general_ordinary_g2_with_prime_subgroup(251, 77, 4).unwrap();
        let mut ops = OpCount::ZERO;
        let tables = FieldTables::new_counted(curve.p, &mut ops);
        let even = SplitEvenModelG2::from_odd_curve(&curve, &tables, &mut ops).unwrap();

        // Check F_6(X) - Y_inf(X)^2 == E_2(X) identically across all X in F_p:
        let p = curve.p;
        for x in 0..p {
            let mut f6_v = 1u64;
            for i in (0..6).rev() {
                f6_v = (f6_v * x + even.f6[i]) % p;
            }
            let y_inf = even.eval_y_inf(x, &mut ops);
            let e2_v = (even.e2[2] * ((x * x) % p) + even.e2[1] * x + even.e2[0]) % p;
            assert_eq!(f6_v, ((y_inf * y_inf) % p + e2_v) % p);
        }

        // Verify collected 0LP R2-L1 Split-Even Padé relations sum to 0 on Jac(C_2) WITH regulator D_inf!
        let fb = FactorBase::new(&curve, 60, Some((even.x0, even.y0)), &tables, &mut ops);
        let mut rng = Rng64::new(333);
        let rels = even.collect_even_pade_relations(&fb, &tables, 0, 20, &mut rng, &mut ops);
        assert!(!rels.is_empty());
        for rel in &rels {
            assert!(verify_z_relation_on_jacobian(
                &curve,
                &fb,
                Some(&even.regulator_div),
                &DivisorG2::IDENTITY,
                &DivisorG2::IDENTITY,
                rel
            ));
        }

        // Also test Half-GCD / Padé divisor splitter on random divisors:
        let (d1, _, _) = sample_challenge(&curve, h, r, 444);
        let mut cur = d1;
        let mut split_verified = 0usize;
        for _ in 0..40 {
            if let Some(rel) = even.pade_split_divisor_deg2(&cur, &fb, &tables, 0, -1, 0, &mut ops)
            {
                assert!(verify_z_relation_on_jacobian(
                    &curve,
                    &fb,
                    Some(&even.regulator_div),
                    &cur,
                    &DivisorG2::IDENTITY,
                    &rel
                ));
                split_verified += 1;
            }
            cur = curve.harley_add(&cur, &d1, &mut ops);
        }
        assert!(split_verified > 0);
    }

    #[test]
    fn test_08_r2_l2_remainder_tree_exact_classification_and_quad1lp() {
        let (curve, _, h, r) = find_general_ordinary_g2_with_prime_subgroup(251, 108, 4).unwrap();
        let (d1, _, _) = sample_challenge(&curve, h, r, 808);
        let mut ops = OpCount::ZERO;
        let tables = FieldTables::new_counted(curve.p, &mut ops);
        let mut fb = FactorBase::new(&curve, 32, None, &tables, &mut ops);
        let oracle = RemainderTreeOracle::new_cold(&fb, &mut ops);

        let mut cands = Vec::with_capacity(64);
        let mut cur = d1;
        for _ in 0..64 {
            cands.push(cur);
            cur = curve.harley_add(&cur, &d1, &mut ops);
        }

        let classes = oracle.classify_batch(&cands, &fb, &tables, &mut ops);
        let mut saw_quad_1lp = false;
        for (d, cls_opt) in cands.iter().zip(classes.iter()) {
            let cls = cls_opt.expect("non-identity deg-2 classified");
            match cls {
                RemainderClassG2::ZeroLp { count: 2, pts } => {
                    assert!(fb.is_fb_abscissa(pts[0].0) && fb.is_fb_abscissa(pts[1].0));
                }
                RemainderClassG2::Deg1OneLp { fb_pt, lp_pt } => {
                    assert!(fb.is_fb_abscissa(fb_pt.0) && !fb.is_fb_abscissa(lp_pt.0));
                }
                RemainderClassG2::Deg1TwoLp { pts } => {
                    assert!(!fb.is_fb_abscissa(pts[0].0) && !fb.is_fb_abscissa(pts[1].0));
                }
                RemainderClassG2::QuadOneLp { u0, u1, v0, v1 } => {
                    saw_quad_1lp = true;
                    let p = curve.p;
                    let disc = ((u1 * u1) % p + p - (4 * u0) % p) % p;
                    assert_eq!(tables.chi[disc as usize], -1);
                    let pos = fb
                        .classify_irreducible_quadratic(u0, u1, v0, v1, &tables, &mut ops)
                        .unwrap();
                    let neg_d = curve.negate(d, &mut ops);
                    let neg = fb
                        .classify_irreducible_quadratic(
                            u0, u1, neg_d.v[0], neg_d.v[1], &tables, &mut ops,
                        )
                        .unwrap();
                    match (pos, neg) {
                        (
                            SignedPlace::Quad1Lp {
                                lp_id: id1,
                                mult: m1,
                            },
                            SignedPlace::Quad1Lp {
                                lp_id: id2,
                                mult: m2,
                            },
                        ) => {
                            assert_eq!(id1, id2);
                            assert_eq!(m1, -m2);
                        }
                        _ => panic!("expected Quad1Lp"),
                    }
                }
                _ => {}
            }
        }
        assert!(saw_quad_1lp);
    }

    #[test]
    fn test_09_r2_l3_gray_window_sieve_and_zero_walk_exterior_vieta_principal_divisors() {
        let (curve, _, h, r) = find_general_ordinary_g2_with_prime_subgroup(251, 77, 4).unwrap();
        let (d1, d2, _) = sample_challenge(&curve, h, r, 909);
        let mut ops = OpCount::ZERO;
        let tables = FieldTables::new_counted(curve.p, &mut ops);
        let mut fb = FactorBase::new(&curve, 55, None, &tables, &mut ops);
        let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut ops);
        let mut rng = Rng64::new(1212);

        let (rels, _) = collect_gray_window_sieve_relations(
            &curve, &mut fb, &pair_inv, &tables, 0, false, 25, &mut rng, &mut ops,
        );
        assert!(!rels.is_empty());
        for rel in &rels {
            assert!(verify_z_relation_on_jacobian(
                &curve, &fb, None, &d1, &d2, rel
            ));
        }

        // Verify zero-walk Exterior-Vieta cubic decomposition of `d1` and `d2`:
        let mask_fb = vec![true; fb.num_fb];
        let mask_lp = vec![false; fb.total_lp_vertices() + 1];
        let dec1 = decompose_divisor_exterior_vieta_cubic(
            &curve, &d1, &fb, &mask_fb, &mask_lp, &pair_inv, &tables, 0, -1, 3, &mut ops,
        );
        assert!(!dec1.is_empty());
        for rel in &dec1 {
            assert!(verify_z_relation_on_jacobian(
                &curve, &fb, None, &d1, &d2, rel
            ));
        }
    }

    #[test]
    fn test_10_r2_l4a_bounded_degree_2core_contraction_sweep() {
        let (curve, _, h, r) = find_general_ordinary_g2_with_prime_subgroup(521, 7416, 4).unwrap();
        let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 1010);
        let mut ops = OpCount::ZERO;
        let tables = FieldTables::new_counted(curve.p, &mut ops);
        let mut fb = FactorBase::new(&curve, 55, None, &tables, &mut ops);
        let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut ops);
        let mut rng = Rng64::new(2020);

        let (mut rels, _) = collect_gray_window_sieve_relations(
            &curve, &mut fb, &pair_inv, &tables, 2, false, 360, &mut rng, &mut ops,
        );
        let mask_fb = vec![true; fb.num_fb];
        let mask_lp = vec![true; fb.total_lp_vertices() + 1];
        rels.extend(decompose_divisor_exterior_vieta_cubic(
            &curve, &d1, &fb, &mask_fb, &mask_lp, &pair_inv, &tables, 0, -1, 2, &mut ops,
        ));
        rels.extend(decompose_divisor_exterior_vieta_cubic(
            &curve, &d2, &fb, &mask_fb, &mask_lp, &pair_inv, &tables, 1, 0, 2, &mut ops,
        ));

        let (_, tel_raw) = reduce_and_solve_mod_r(
            &curve,
            &d1,
            &d2,
            r,
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            LpReduceMode::Implicit2Core,
            &mut Rng64::new(7),
            &mut ops,
        );
        for d_cap in [2usize, 3, 4] {
            let (d_opt, tel_c) = reduce_and_solve_mod_r(
                &curve,
                &d1,
                &d2,
                r,
                &rels,
                fb.dense_base_cols(),
                fb.total_lp_vertices(),
                LpReduceMode::BoundedContract { d_cap },
                &mut Rng64::new(7),
                &mut ops,
            );
            assert_eq!(d_opt, Some(secret_d));
            assert!(tel_c.reduced_cols < tel_raw.reduced_cols);
            assert!(tel_c.max_row_weight <= 18);
        }
    }

    #[test]
    fn test_11_r2_l4b_order_free_z_lattice_crt_wiedemann() {
        for p in [131u64, 251, 521] {
            let (curve, _ord, h, r) =
                find_general_ordinary_g2_with_prime_subgroup(p, 0x7416 + p, 4).unwrap();
            let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 1111 + p);
            let out = solve_pure_ic(
                &curve,
                &d1,
                &d2,
                None,
                20261208 + p,
                PureIcArm::LeadR2L4OrderFreeCrtIc,
            );
            assert!(out.verified, "Order-Free CRT failed at p={p}");
            assert_eq!(out.certified_r, Some(r));
            assert_eq!(out.recovered_d, Some(secret_d));
        }
    }

    #[test]
    fn test_12_e2e_all_8_pure_ic_arms_head_to_head() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(251, 0x7416 + 251, 4).unwrap();
        let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 1212);

        let arms = [
            PureIcArm::FrozenR1Cantor2LpIc,
            PureIcArm::FrozenR1HarleyVieta2LpIc,
            PureIcArm::FrozenR1OddPencilSieve2LpIc,
            PureIcArm::LeadR2L1SplitEvenPadeIc,
            PureIcArm::LeadR2L2RemainderTreeQuadIc,
            PureIcArm::LeadR2L3GrayExteriorVietaIc,
            PureIcArm::LeadR2L4BoundedContractIc,
            PureIcArm::LeadR2L4OrderFreeCrtIc,
        ];
        for arm in arms {
            let r_arg = if arm == PureIcArm::LeadR2L4OrderFreeCrtIc {
                None
            } else {
                Some(r)
            };
            let res = solve_pure_ic(&curve, &d1, &d2, r_arg, 9999, arm);
            assert!(res.verified, "arm {} failed verification", arm.name());
            assert_eq!(
                res.recovered_d,
                Some(secret_d),
                "arm {} mismatch",
                arm.name()
            );
            assert!(res.fb_over_sqrt_r_x1000 < 500);
        }
    }

    #[test]
    fn test_13_negative_control_off_curve_target_rejected() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(131, 0x7416 + 131, 4).unwrap();
        let (d1, mut d2_bad, _) = sample_challenge(&curve, h, r, 1313);
        d2_bad.v[0] = (d2_bad.v[0] + 1) % curve.p;

        for arm in [
            PureIcArm::FrozenR1OddPencilSieve2LpIc,
            PureIcArm::LeadR2L1SplitEvenPadeIc,
            PureIcArm::LeadR2L4BoundedContractIc,
            PureIcArm::LeadR2L4OrderFreeCrtIc,
        ] {
            let res = solve_pure_ic(&curve, &d1, &d2_bad, Some(r), 42, arm);
            assert_eq!(res.recovered_d, None);
            assert!(!res.verified);
        }
    }

    #[test]
    fn test_14_negative_control_non_subgroup_torsion_rejected() {
        let mut found = None;
        for s in 1..300u64 {
            if let Ok((c, ord, h, r)) = find_general_ordinary_g2_with_prime_subgroup(131, s, 16) {
                if h > 1 {
                    found = Some((c, ord, h, r));
                    break;
                }
            }
        }
        let (curve, _, h, r) = found.expect("cofactor > 1 curve exists");
        let (d1, d2, _) = sample_challenge(&curve, h, r, 1414);

        let mut rng = Rng64::new(888);
        let mut ops = OpCount::ZERO;
        let mut d2_coset = DivisorG2::IDENTITY;
        for _ in 0..64 {
            let cand = curve.random_divisor_uncounted(&mut rng);
            let bad = curve.cantor_add(&d2, &cand, &mut ops);
            if !curve.cantor_scalar_mul(&bad, r, &mut ops).is_identity() {
                d2_coset = bad;
                break;
            }
        }
        assert!(!d2_coset.is_identity());

        for arm in [
            PureIcArm::FrozenR1Cantor2LpIc,
            PureIcArm::LeadR2L1SplitEvenPadeIc,
            PureIcArm::LeadR2L4BoundedContractIc,
        ] {
            let res = solve_pure_ic(&curve, &d1, &d2_coset, Some(r), 77, arm);
            assert_eq!(res.recovered_d, None);
            assert!(!res.verified);
        }
    }

    #[test]
    fn test_15_negative_control_perturbed_relation_rejected_by_verification() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(131, 0x7416 + 131, 4).unwrap();
        let (d1, d2, _) = sample_challenge(&curve, h, r, 1515);
        let mut ops = OpCount::ZERO;
        let tables = FieldTables::new_counted(curve.p, &mut ops);
        let mut fb = FactorBase::new(&curve, 24, None, &tables, &mut ops);
        let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut ops);
        let mut rng = Rng64::new(3030);

        let (mut rels, _) = collect_gray_window_sieve_relations(
            &curve, &mut fb, &pair_inv, &tables, 1, false, 110, &mut rng, &mut ops,
        );
        let mask_fb = vec![true; fb.num_fb];
        let mask_lp = vec![true; fb.total_lp_vertices() + 1];
        rels.extend(decompose_divisor_exterior_vieta_cubic(
            &curve, &d1, &fb, &mask_fb, &mask_lp, &pair_inv, &tables, 0, -1, 1, &mut ops,
        ));
        let mut bad_tgt = decompose_divisor_exterior_vieta_cubic(
            &curve, &d2, &fb, &mask_fb, &mask_lp, &pair_inv, &tables, 1, 0, 1, &mut ops,
        );
        // Perturb the target decomposition RHS scalar by +5:
        bad_tgt[0].rhs_mult += 5;
        rels.extend(bad_tgt);

        let (d_opt, _) = reduce_and_solve_mod_r(
            &curve,
            &d1,
            &d2,
            r,
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            LpReduceMode::BoundedContract { d_cap: 3 },
            &mut rng,
            &mut ops,
        );
        assert_eq!(
            d_opt, None,
            "corrupted target relation must fail [d_hat]d1 == d2 verification"
        );
    }

    #[test]
    fn test_16_aa_paired_seed_control() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(251, 0x7416 + 251, 4).unwrap();
        let mut sum_a = 0f64;
        let mut sum_b = 0f64;
        for s in 0..6u64 {
            let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 1600 + s);
            let ra = solve_pure_ic(
                &curve,
                &d1,
                &d2,
                Some(r),
                0xAA10 + s,
                PureIcArm::LeadR2L4BoundedContractIc,
            );
            let rb = solve_pure_ic(
                &curve,
                &d1,
                &d2,
                Some(r),
                0xBB20 + s,
                PureIcArm::LeadR2L4BoundedContractIc,
            );
            assert_eq!(ra.recovered_d, Some(secret_d));
            assert_eq!(rb.recovered_d, Some(secret_d));
            sum_a += ra.total_ops.fpm() as f64;
            sum_b += rb.total_ops.fpm() as f64;
        }
        let ratio = sum_a / sum_b;
        assert!((0.75..=1.35).contains(&ratio));
    }

    #[test]
    fn test_17_deterministic_bitwise_replay() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(251, 0x7416 + 251, 4).unwrap();
        let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 1717);
        for arm in [
            PureIcArm::LeadR2L1SplitEvenPadeIc,
            PureIcArm::LeadR2L2RemainderTreeQuadIc,
            PureIcArm::LeadR2L4BoundedContractIc,
            PureIcArm::LeadR2L4OrderFreeCrtIc,
        ] {
            let r_arg = if arm == PureIcArm::LeadR2L4OrderFreeCrtIc {
                None
            } else {
                Some(r)
            };
            let run1 = solve_pure_ic(&curve, &d1, &d2, r_arg, 74167416, arm);
            let run2 = solve_pure_ic(&curve, &d1, &d2, r_arg, 74167416, arm);
            assert_eq!(run1.recovered_d, Some(secret_d));
            assert_eq!(run1.recovered_d, run2.recovered_d);
            assert_eq!(run1.certified_r, run2.certified_r);
            assert_eq!(run1.matrix_nnz, run2.matrix_nnz);
            assert_eq!(run1.total_ops, run2.total_ops);
        }
    }

    #[test]
    fn test_18_public_coordinate_only_api() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(131, 0x7416 + 131, 4).unwrap();
        let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 1818);
        assert_eq!(solve(&curve, &d1, &d2, Some(r), 2026), Some(secret_d));
        assert_eq!(solve(&curve, &d1, &d2, None, 2026), Some(secret_d));
    }
}

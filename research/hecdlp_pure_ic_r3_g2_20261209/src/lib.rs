//! Round-3 Pure Index Calculus Frontier on Strictly General Ordinary Non-Special
//! Genus-2 Hyperelliptic Curves (`Jac(C_2)(F_p)`):
//! - **R3-L1**: 2-Prime NTT + Newton-Reciprocal Fast Subproduct & Remainder Tree (`O(M log^2 M)`).
//! - **R3-L2**: Fused Split-Even (`Y^2 = F_6(X)`) Degree-`<= 2` Gray-Code / 1-Anchor Padé Norm Sieve.
//! - **R3-L3**: Riemann-Roch `L(3 D_inf)` Zero-Walk Algebraic Target Elimination + Projective `Quad-1LP` Sieve.
//! - **R3-L4**: Block Wiedemann (`b = 4`, Beckermann-Labahn Matrix Berlekamp-Massey over `F_r^{4x4}[x]`)
//!   & Order-Free (`r = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`) Algebraic Descent.

pub mod curve;
pub mod even_gray_sieve;
pub mod field;
pub mod invariants;
pub mod l3dinf_sieve;
pub mod linalg;
pub mod ntt_rem_tree;
pub mod solver;

use curve::{CurveG2, DivisorG2};
use linalg::WiedemannMode;
use solver::{solve_multi_target_pure_ic, solve_pure_ic_r3, PureIcArmR3};

/// Top-level coordinate-only single-target Pure-IC HECDLP entrypoint.
///
/// Accepts ONLY `(curve, d1, d2, r_or_none, seed)` (zero access to planted scalar `d`):
/// - When `r_or_none = Some(r)`, runs `Lead-R3-L2-FusedSplitEvenGrayPade-IC` (with `BlockB4` Wiedemann).
/// - When `r_or_none = None`, runs `Lead-R3-L4-OrderFree-CRT-Block4-IC` recovering both `ord(d1)` and `d`.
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
        PureIcArmR3::LeadR3L2FusedSplitEvenGrayPadeIc
    } else {
        PureIcArmR3::LeadR3L4OrderFreeCrtBlock4Ic
    };
    solve_pure_ic_r3(curve, d1, d2, r_or_none, seed, arm).recovered_d
}

/// Top-level coordinate-only multi-target (`K >= 1`) Pure-IC HECDLP entrypoint (`Some(r)` or `None`).
pub fn solve_multi_target(
    curve: &CurveG2,
    d1: &DivisorG2,
    targets: &[DivisorG2],
    r_or_none: Option<u64>,
    seed: u64,
) -> Option<(u64, Vec<u64>)> {
    let res =
        solve_multi_target_pure_ic(curve, d1, targets, r_or_none, seed, WiedemannMode::BlockB4);
    if !res.all_verified {
        return None;
    }
    let r_hat = res.certified_r?;
    let ds: Option<Vec<u64>> = res.recovered_ds.into_iter().collect();
    ds.map(|v| (r_hat, v))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::find_general_ordinary_g2_with_prime_subgroup;
    use crate::even_gray_sieve::SplitEvenModelG2;
    use crate::field::{
        batch_inv, crt_and_rational_reconstruct_u512, deterministic_30bit_crt_primes, fmul,
        pow_uncounted, FieldTables, OpCount, Rng64, U512,
    };
    use crate::invariants::{
        validate_ordinary_non_special_elliptic, validate_subgroup_security_invariants,
        CurveRejectReason,
    };
    use crate::l3dinf_sieve::{
        collect_gray_or_projective_quad_sieve_relations,
        decompose_target_riemann_roch_l3dinf_zero_walk, PairwiseInvTable,
    };
    use crate::linalg::{
        build_full_fb_kernel_mod_r, reduce_and_solve_mod_r, FactorBase, LpReduceMode,
        WiedemannMode, ZRelation,
    };
    use crate::ntt_rem_tree::{
        benchmark_ntt_vs_schoolbook_crossover, poly_add_vec, poly_mul_schoolbook, TwoPrimeNttPlan,
    };
    use crate::solver::cascading_2core_masks;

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

    fn verify_z_relation_deg1_only_on_jacobian(
        curve: &CurveG2,
        fb: &FactorBase,
        reg_div: Option<&DivisorG2>,
        d1: &DivisorG2,
        d2: &DivisorG2,
        rel: &ZRelation,
    ) -> bool {
        if !rel.lp_terms.is_empty() {
            return true;
        }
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
        assert_eq!(
            validate_ordinary_non_special_elliptic(p, 0, 7),
            Err(CurveRejectReason::EllipticJZero)
        );
        assert_eq!(
            validate_ordinary_non_special_elliptic(p, 5, 0),
            Err(CurveRejectReason::EllipticJ1728)
        );
        assert_eq!(
            validate_ordinary_non_special_elliptic(p, p - 3, 2),
            Err(CurveRejectReason::SingularDiscriminantZero)
        );
        let (mut saw_ss, mut saw_anom, mut saw_ok) = (false, false, false);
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
        assert_eq!(
            CurveG2::new_general_ordinary(p, [7, 0, 0, 0, 0, 1]),
            Err(CurveRejectReason::IsotrivialZeta5Family)
        );
        let shifted_iso = [250 % p, 405 % p, 270 % p, 90 % p, 15 % p, 1];
        assert_eq!(
            CurveG2::new_general_ordinary(p, shifted_iso),
            Err(CurveRejectReason::IsotrivialZeta5Family)
        );
        assert_eq!(
            CurveG2::new_general_ordinary(p, [0, 11, 0, 0, 0, 1]),
            Err(CurveRejectReason::SpecialDihedralQuintic)
        );
        assert_eq!(
            CurveG2::new_general_ordinary(p, [0, 9, 0, 4, 0, 1]),
            Err(CurveRejectReason::BiellipticInvolutionQuintic)
        );
        assert_eq!(
            CurveG2::new_general_ordinary(p, [0, 0, 1, 1, 1, 1]),
            Err(CurveRejectReason::SingularDiscriminantZero)
        );
    }

    #[test]
    fn test_03_g2_cartier_manin_and_subgroup_anomalous_mov_up_to_4099() {
        for p in [251u64, 4099] {
            let (curve, ord, _h, r) =
                find_general_ordinary_g2_with_prime_subgroup(p, 0x7586 + p, 4).unwrap();
            assert_ne!(curve.invariants.det_hasse_witt, 0);
            assert_ne!(ord, p * p);
            assert!(validate_subgroup_security_invariants(p, ord, r).is_ok());
        }
        assert_eq!(
            validate_subgroup_security_invariants(251, 251 * 200, 251),
            Err(CurveRejectReason::AnomalousOrder)
        );
        assert_eq!(
            validate_subgroup_security_invariants(131, 13 * 1000, 13),
            Err(CurveRejectReason::LowEmbeddingDegree { k: 1 })
        );
    }

    #[test]
    fn test_04_factor_base_strict_sub_sqrt_bound_across_all_6_rungs() {
        for p in [131u64, 251, 521, 1031, 2081, 4099] {
            let (curve, _ord, _h, r) =
                find_general_ordinary_g2_with_prime_subgroup(p, 0x7586 + p, 4).unwrap();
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
    fn test_05_montgomery_batch_inv_and_u512_crt_rational_reconstruction() {
        let p = 4099u64;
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
        assert!(is_neg && abs_n == big_num && den_u512 == big_den);
    }

    #[test]
    fn test_06_harley_vs_cantor_equivalence_on_general_ordinary_g2() {
        let (curve, _, _, _) = find_general_ordinary_g2_with_prime_subgroup(1031, 99, 4).unwrap();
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
    }

    #[test]
    fn test_07_r3_l1_two_prime_ntt_convolution_and_newton_reciprocal_div_rem() {
        let p = 4099u64;
        let mut ops = OpCount::ZERO;
        let plan = TwoPrimeNttPlan::new_cold(12, &mut ops);
        let mut rng = Rng64::new(0x7586_0707);

        for (deg_a, deg_b) in [(90usize, 37usize), (310, 129), (580, 256)] {
            let mut a: Vec<u64> = (0..=deg_a).map(|_| rng.gen_range(p)).collect();
            *a.last_mut().unwrap() = 1 + rng.gen_range(p - 1);
            let mut b: Vec<u64> = (0..deg_b).map(|_| rng.gen_range(p)).collect();
            b.push(1u64); // monic

            let prod_ntt = plan.poly_mul_ntt_raw(p, &a, &b, a.len() + b.len() - 1, &mut ops);
            let prod_sb = poly_mul_schoolbook(p, &a, &b, &mut ops);
            assert_eq!(prod_ntt, prod_sb);

            let (q, r) = plan.div_rem_ntt_monic(p, &a, &b, &mut ops);
            assert!(r.len() < b.len());
            let qb = poly_mul_schoolbook(p, &q, &b, &mut ops);
            let recon = poly_add_vec(p, &qb, &r, &mut ops);
            assert_eq!(recon, a);
        }
    }

    #[test]
    fn test_08_r3_l1_ntt_remainder_tree_100pct_parity_and_large_b_crossover() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(4099, 0x7586 + 4099, 2).unwrap();
        let (d1, _, _) = sample_challenge(&curve, h, r, 808);
        let mut ops = OpCount::ZERO;
        let tables = FieldTables::new_counted(curve.p, &mut ops);
        // At p = 4099 with cofactor <= 2, r >= 8_200_000 => 0.5 * sqrt(r) > 1430, so |B| = 1024 is strictly sub-sqrt(r)!
        assert!((1024.0 / (r as f64).sqrt()) < 0.50);
        let rows =
            benchmark_ntt_vs_schoolbook_crossover(&curve, &d1, 1024, &tables, &[16, 64, 256, 512]);
        for row in &rows {
            assert!(row.parity_100pct);
        }
        // Verify NTT remainder tree closes Round 2's M >= 16 blowup and beats schoolbook at M = 512:
        let r16 = &rows[0];
        let r512 = &rows[3];
        assert!(
            r512.ntt_steady_fpm_per_cand_x100 < r16.ntt_steady_fpm_per_cand_x100,
            "NTT steady FPM/cand must improve from M=16 ({}) to M=512 ({})",
            r16.ntt_steady_fpm_per_cand_x100,
            r512.ntt_steady_fpm_per_cand_x100
        );
        assert!(
            r512.ntt_steady_fpm_per_cand_x100 < r512.schoolbook_steady_fpm_per_cand_x100,
            "NTT ({}) must beat Schoolbook ({}) at |B|=1024, M=512",
            r512.ntt_steady_fpm_per_cand_x100,
            r512.schoolbook_steady_fpm_per_cand_x100
        );
    }

    #[test]
    fn test_09_r3_l2_fused_split_even_gray_code_zero_mul_step_and_principal_divisors() {
        let (curve, _, _, _) = find_general_ordinary_g2_with_prime_subgroup(251, 77, 4).unwrap();
        let mut ops = OpCount::ZERO;
        let tables = FieldTables::new_counted(curve.p, &mut ops);
        let even = SplitEvenModelG2::from_odd_curve(&curve, &tables, &mut ops).unwrap();
        let fb = FactorBase::new(&curve, 65, Some((even.x0, even.y0)), &tables, &mut ops);

        // Verify Gray-code window stepping executes cleanly:
        let (steps, hits) = even.gray_code_step_even_window(&fb, 0, 7, &mut ops);
        assert_eq!(steps, 127);
        assert!(hits > 0);

        // Verify EVERY 0LP relation from `collect_fused_even_gray_pade_relations` sums to 0 on Jac(C_2) WITH regulator D_inf!
        let mut rng = Rng64::new(333);
        let rels_0lp =
            even.collect_fused_even_gray_pade_relations(&fb, &tables, 0, 15, &mut rng, &mut ops);
        assert!(!rels_0lp.is_empty());
        for rel in &rels_0lp {
            assert!(verify_z_relation_deg1_only_on_jacobian(
                &curve,
                &fb,
                Some(&even.regulator_div),
                &DivisorG2::IDENTITY,
                &DivisorG2::IDENTITY,
                rel
            ));
        }

        // Also verify 1LP and 2LP relations on a full factor base (`max_fb = p` => all points are Base so 1LP/2LP branches are checked as 0LP!):
        let fb_full = FactorBase::new(&curve, 300, Some((even.x0, even.y0)), &tables, &mut ops);
        let rels_all = even
            .collect_fused_even_gray_pade_relations(&fb_full, &tables, 2, 40, &mut rng, &mut ops);
        assert_eq!(rels_all.len(), 40);
        for rel in &rels_all {
            assert!(verify_z_relation_deg1_only_on_jacobian(
                &curve,
                &fb_full,
                Some(&even.regulator_div),
                &DivisorG2::IDENTITY,
                &DivisorG2::IDENTITY,
                rel
            ));
        }
    }

    #[test]
    fn test_10_r3_l3_riemann_roch_l3dinf_zero_walk_and_projective_quad1lp_sieve() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(1031, 0x7586 + 1031, 4).unwrap();
        let (d1, d2, _) = sample_challenge(&curve, h, r, 1010);
        let mut ops = OpCount::ZERO;
        let tables = FieldTables::new_counted(curve.p, &mut ops);

        // Full FB check so every Stage-1 AND Stage-2 quadratic-cofactor relation is verified on Jac(C_2):
        let fb_full = FactorBase::new(&curve, 600, None, &tables, &mut ops);
        let pair_full = PairwiseInvTable::new_cold(curve.p, &fb_full, &mut ops);
        let mask_fb = vec![true; fb_full.num_fb];
        let mask_lp = vec![false; 2];
        let dec = decompose_target_riemann_roch_l3dinf_zero_walk(
            &curve, &d1, &fb_full, &mask_fb, &mask_lp, &pair_full, &tables, 0, -1, 12, &mut ops,
        );
        assert_eq!(dec.len(), 12);
        for rel in &dec {
            assert!(verify_z_relation_deg1_only_on_jacobian(
                &curve, &fb_full, None, &d1, &d2, rel
            ));
        }

        // Sub-sqrt(r) Projective Quad-1LP sieve test:
        let mut fb = FactorBase::new(&curve, 75, None, &tables, &mut ops);
        let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut ops);
        let mut rng = Rng64::new(2026);
        let (rels, quad_cols, _) = collect_gray_or_projective_quad_sieve_relations(
            &curve, &mut fb, &pair_inv, &tables, 2, true, 590, &mut rng, &mut ops,
        );
        assert!(rels.len() >= 590);
        let _ = quad_cols;
    }

    #[test]
    fn test_11_r3_l4a_block_wiedemann_b4_vs_scalar_4x_fewer_seq_spmv_passes() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(521, 0x7586 + 521, 4).unwrap();
        let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 1111);
        let mut ops = OpCount::ZERO;
        let tables = FieldTables::new_counted(curve.p, &mut ops);
        let mut fb = FactorBase::new(&curve, 55, None, &tables, &mut ops);
        let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut ops);
        let mut rng = Rng64::new(2020);

        let (mut rels, _, _) = collect_gray_or_projective_quad_sieve_relations(
            &curve, &mut fb, &pair_inv, &tables, 2, false, 310, &mut rng, &mut ops,
        );
        let (afb, alp) = cascading_2core_masks(&rels, fb.num_fb, fb.total_lp_vertices());
        rels.extend(decompose_target_riemann_roch_l3dinf_zero_walk(
            &curve, &d1, &fb, &afb, &alp, &pair_inv, &tables, 0, -1, 3, &mut ops,
        ));

        let k_scalar = build_full_fb_kernel_mod_r(
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            r,
            3,
            WiedemannMode::ScalarB1,
            &mut Rng64::new(99),
        )
        .expect("scalar kernel");
        let k_block4 = build_full_fb_kernel_mod_r(
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            r,
            3,
            WiedemannMode::BlockB4,
            &mut Rng64::new(99),
        )
        .expect("block4 kernel");

        assert!(
            k_block4.telemetry.seq_spmv_passes * 3 < k_scalar.telemetry.seq_spmv_passes,
            "BlockB4 passes ({}) should be ~4x lower than ScalarB1 passes ({})",
            k_block4.telemetry.seq_spmv_passes,
            k_scalar.telemetry.seq_spmv_passes
        );

        let known_fb: Vec<bool> = (0..fb.num_fb).map(|c| k_block4.known[c]).collect();
        let known_lp: Vec<bool> = (0..=fb.total_lp_vertices())
            .map(|id| id > 0 && k_block4.known[fb.dense_base_cols() + id - 1])
            .collect();
        let t_rels = decompose_target_riemann_roch_l3dinf_zero_walk(
            &curve, &d2, &fb, &known_fb, &known_lp, &pair_inv, &tables, 1, 0, 1, &mut ops,
        );
        assert_eq!(
            k_block4.evaluate_target_relation(&t_rels[0], &mut ops),
            Some(secret_d)
        );
        assert_eq!(
            k_scalar.evaluate_target_relation(&t_rels[0], &mut ops),
            Some(secret_d)
        );
    }

    #[test]
    fn test_12_r3_l4b_order_free_and_known_order_multi_target_k16() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(251, 0x7586 + 251, 4).unwrap();
        let (d1, _, _) = sample_challenge(&curve, h, r, 1200);
        let mut rng = Rng64::new(0x1616);
        let mut ops = OpCount::ZERO;
        let mut secrets = Vec::with_capacity(16);
        let mut targets = Vec::with_capacity(16);
        for _ in 0..16 {
            let dk = 2 + rng.gen_range(r - 3);
            secrets.push(dk);
            targets.push(curve.harley_scalar_mul(&d1, dk, &mut ops));
        }

        let known_res = solve_multi_target_pure_ic(
            &curve,
            &d1,
            &targets,
            Some(r),
            20261209,
            WiedemannMode::BlockB4,
        );
        assert!(known_res.all_verified);
        assert_eq!(known_res.group_steps, 0);
        let got_known: Vec<u64> = known_res.recovered_ds.into_iter().flatten().collect();
        assert_eq!(got_known, secrets);

        let of_res = solve_multi_target_pure_ic(
            &curve,
            &d1,
            &targets,
            None,
            20261209,
            WiedemannMode::BlockB4,
        );
        assert!(of_res.all_verified);
        assert_eq!(of_res.certified_r, Some(r));
        assert_eq!(of_res.group_steps, 0);
        let got_of: Vec<u64> = of_res.recovered_ds.into_iter().flatten().collect();
        assert_eq!(got_of, secrets);
    }

    #[test]
    fn test_13_e2e_all_8_pure_ic_r3_arms_head_to_head() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(251, 0x7586 + 251, 4).unwrap();
        let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 1313);

        for arm in [
            PureIcArmR3::FrozenR2OddGrayCodeSieveIc,
            PureIcArmR3::FrozenR2SplitEvenPadeIc,
            PureIcArmR3::FrozenR2ScalarWiedemannDcapIc,
            PureIcArmR3::LeadR3L1NttRemTreeIc,
            PureIcArmR3::LeadR3L2FusedSplitEvenGrayPadeIc,
            PureIcArmR3::LeadR3L3RiemannRochL3DinfQuadSieveIc,
            PureIcArmR3::LeadR3L4BlockWiedemann4DcapIc,
            PureIcArmR3::LeadR3L4OrderFreeCrtBlock4Ic,
        ] {
            let r_arg = if arm == PureIcArmR3::LeadR3L4OrderFreeCrtBlock4Ic {
                None
            } else {
                Some(r)
            };
            let res = solve_pure_ic_r3(&curve, &d1, &d2, r_arg, 7586, arm);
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
    fn test_14_e2e_zero_walk_p4099_general_ordinary_g2() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(4099, 0x7586 + 4099, 4).unwrap();
        let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 1414);
        for arm in [
            PureIcArmR3::LeadR3L2FusedSplitEvenGrayPadeIc,
            PureIcArmR3::LeadR3L3RiemannRochL3DinfQuadSieveIc,
            PureIcArmR3::LeadR3L4BlockWiedemann4DcapIc,
        ] {
            let res = solve_pure_ic_r3(&curve, &d1, &d2, Some(r), 4099_7586, arm);
            assert!(res.verified, "arm {} failed at p=4099", arm.name());
            assert_eq!(res.recovered_d, Some(secret_d));
            assert_eq!(res.group_steps, 0);
            assert!(res.fb_over_sqrt_r_x1000 < 500);
        }
    }

    #[test]
    fn test_15_negative_control_off_curve_target_rejected() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(131, 0x7586 + 131, 4).unwrap();
        let (d1, mut d2_bad, _) = sample_challenge(&curve, h, r, 1515);
        d2_bad.v[0] = (d2_bad.v[0] + 1) % curve.p;

        for arm in [
            PureIcArmR3::LeadR3L1NttRemTreeIc,
            PureIcArmR3::LeadR3L2FusedSplitEvenGrayPadeIc,
            PureIcArmR3::LeadR3L3RiemannRochL3DinfQuadSieveIc,
            PureIcArmR3::LeadR3L4BlockWiedemann4DcapIc,
            PureIcArmR3::LeadR3L4OrderFreeCrtBlock4Ic,
        ] {
            let res = solve_pure_ic_r3(&curve, &d1, &d2_bad, Some(r), 42, arm);
            assert_eq!(res.recovered_d, None);
            assert!(!res.verified);
        }
        assert!(solve_multi_target(&curve, &d1, &[d2_bad], None, 42).is_none());
    }

    #[test]
    fn test_16_negative_control_non_subgroup_torsion_rejected() {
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
        let (d1, d2, _) = sample_challenge(&curve, h, r, 1616);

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
            PureIcArmR3::LeadR3L2FusedSplitEvenGrayPadeIc,
            PureIcArmR3::LeadR3L3RiemannRochL3DinfQuadSieveIc,
            PureIcArmR3::LeadR3L4OrderFreeCrtBlock4Ic,
        ] {
            let r_arg = if arm == PureIcArmR3::LeadR3L4OrderFreeCrtBlock4Ic {
                None
            } else {
                Some(r)
            };
            let res = solve_pure_ic_r3(&curve, &d1, &d2_coset, r_arg, 77, arm);
            assert_eq!(res.recovered_d, None);
            assert!(!res.verified);
        }
    }

    #[test]
    fn test_17_negative_control_perturbed_relation_rejected_by_verification() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(131, 0x7586 + 131, 4).unwrap();
        let (d1, d2, _) = sample_challenge(&curve, h, r, 1717);
        let mut ops = OpCount::ZERO;
        let tables = FieldTables::new_counted(curve.p, &mut ops);
        let mut fb = FactorBase::new(&curve, 26, None, &tables, &mut ops);
        let pair_inv = PairwiseInvTable::new_cold(curve.p, &fb, &mut ops);
        let mut rng = Rng64::new(3030);

        let (mut rels, _, _) = collect_gray_or_projective_quad_sieve_relations(
            &curve, &mut fb, &pair_inv, &tables, 2, false, 110, &mut rng, &mut ops,
        );
        let (afb, alp) = cascading_2core_masks(&rels, fb.num_fb, fb.total_lp_vertices());
        rels.extend(decompose_target_riemann_roch_l3dinf_zero_walk(
            &curve, &d1, &fb, &afb, &alp, &pair_inv, &tables, 0, -1, 1, &mut ops,
        ));
        let mut bad_tgt = decompose_target_riemann_roch_l3dinf_zero_walk(
            &curve, &d2, &fb, &afb, &alp, &pair_inv, &tables, 1, 0, 1, &mut ops,
        );
        bad_tgt[0].rhs_mult += 7;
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
            WiedemannMode::BlockB4,
            &mut rng,
            &mut ops,
        );
        assert_eq!(d_opt, None);
    }

    #[test]
    fn test_18_aa_paired_seed_control() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(251, 0x7586 + 251, 4).unwrap();
        let mut sum_a = 0f64;
        let mut sum_b = 0f64;
        for s in 0..6u64 {
            let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 1800 + s);
            let ra = solve_pure_ic_r3(
                &curve,
                &d1,
                &d2,
                Some(r),
                0xAA10 + s,
                PureIcArmR3::LeadR3L4BlockWiedemann4DcapIc,
            );
            let rb = solve_pure_ic_r3(
                &curve,
                &d1,
                &d2,
                Some(r),
                0xBB20 + s,
                PureIcArmR3::LeadR3L4BlockWiedemann4DcapIc,
            );
            assert_eq!(ra.recovered_d, Some(secret_d));
            assert_eq!(rb.recovered_d, Some(secret_d));
            sum_a += ra.total_ops.fpm() as f64;
            sum_b += rb.total_ops.fpm() as f64;
        }
        let ratio = sum_a / sum_b;
        assert!((0.80..=1.25).contains(&ratio));
    }

    #[test]
    fn test_19_deterministic_bitwise_replay() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(251, 0x7586 + 251, 4).unwrap();
        let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 1919);
        for arm in [
            PureIcArmR3::LeadR3L1NttRemTreeIc,
            PureIcArmR3::LeadR3L2FusedSplitEvenGrayPadeIc,
            PureIcArmR3::LeadR3L3RiemannRochL3DinfQuadSieveIc,
            PureIcArmR3::LeadR3L4BlockWiedemann4DcapIc,
            PureIcArmR3::LeadR3L4OrderFreeCrtBlock4Ic,
        ] {
            let r_arg = if arm == PureIcArmR3::LeadR3L4OrderFreeCrtBlock4Ic {
                None
            } else {
                Some(r)
            };
            let run1 = solve_pure_ic_r3(&curve, &d1, &d2, r_arg, 75867586, arm);
            let run2 = solve_pure_ic_r3(&curve, &d1, &d2, r_arg, 75867586, arm);
            assert_eq!(run1.recovered_d, Some(secret_d));
            assert_eq!(run1.recovered_d, run2.recovered_d);
            assert_eq!(run1.certified_r, run2.certified_r);
            assert_eq!(run1.seq_spmv_passes, run2.seq_spmv_passes);
            assert_eq!(run1.total_ops, run2.total_ops);
        }
    }

    #[test]
    fn test_20_public_coordinate_only_single_and_multi_target_api() {
        let (curve, _, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(131, 0x7586 + 131, 4).unwrap();
        let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 2020);
        assert_eq!(solve(&curve, &d1, &d2, Some(r), 2026), Some(secret_d));
        assert_eq!(solve(&curve, &d1, &d2, None, 2026), Some(secret_d));
        assert_eq!(
            solve_multi_target(&curve, &d1, &[d2], None, 2026),
            Some((r, vec![secret_d]))
        );
    }
}

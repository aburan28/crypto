#![forbid(unsafe_code)]
//! Round-5 Pure Index Calculus HECDLP Crate for General Ordinary Non-Special Genus-2 Curves
//! (`Jac(C_2)(F_p)`, `y^2 = f_5(x)`, `j != 0, 1728`, `Aut(C_2) = {+-1}`, `|B| / sqrt(r) < 0.50`,
//! 100% pure zero-dependency Rust, zero non-IC subroutines, zero group-walk target descent):
//! - **8-Rung Scaling Ladder up to `p = 32771` (`>30`-bit prime `r`)** + exact OLS log-log
//!   empirical FPM exponent fits (`beta_R5` vs `beta_R4`, `R^2`, 95% CI).
//! - **`R5-L1/L3` Branchless Sign-Split `+-1` Zero-Multiply CSR Delayed-Reduction `b = 16` / `b = 8`
//!   Block Wiedemann (`32x32` / `16x16` Beckermann-Labahn Matrix BM)**.
//! - **`R5-L2/L4` 2-Hit `1LP` Collision-Graph Unimodular Contraction + Unit-Preferring Markowitz SGE
//!   + `K = 32` Order-Free (`r = None`) `U1024`/`U2048` CRT Descent up to `p = 16411 / 32771`**.

pub mod bigray_even_sieve;
pub mod curve;
pub mod field;
pub mod invariants;
pub mod linalg;
pub mod pellet_ntt;
pub mod solver;
pub mod tree_descent;

use crate::curve::{CurveG2, DivisorG2};
use crate::solver::{
    solve_multi_target_pure_ic_r5, solve_pure_ic_r5, MultiTargetOutcomeR5, PureIcArmR5,
    PureIcOutcomeR5,
};

/// Coordinate-only single-target Pure-IC HECDLP entrypoint (`secret d` NEVER passed in).
pub fn solve(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: Option<u64>,
    seed: u64,
) -> PureIcOutcomeR5 {
    let arm = if r.is_some() {
        PureIcArmR5::LeadR5L2TwoHit1LpContractSignSplitB4Ic
    } else {
        PureIcArmR5::LeadR5L4OrderFreeUnimodSgeSignSplitIc
    };
    solve_pure_ic_r5(curve, d1, d2, r, seed, arm)
}

/// Coordinate-only multi-target (`K >= 1`, including `K = 32`) Pure-IC HECDLP entrypoint
/// supporting both Known-Order (`r = Some(prime_order)`) and Order-Free (`r = None`).
pub fn solve_multi_target(
    curve: &CurveG2,
    d1: &DivisorG2,
    targets: &[DivisorG2],
    r: Option<u64>,
    seed: u64,
) -> MultiTargetOutcomeR5 {
    solve_multi_target_pure_ic_r5(curve, d1, targets, r, seed)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bigray_even_sieve::SplitEvenModelG2;
    use crate::curve::find_general_ordinary_g2_with_prime_subgroup;
    use crate::field::{
        crt_and_rational_reconstruct_biguint, crt_and_rational_reconstruct_u1024,
        deterministic_30bit_crt_primes, fadd, fmul, jacobi_symbol_u64, ols_log_log_exponent,
        FieldTables, OpCount, Rng64, U1024, U2048,
    };
    use crate::invariants::{
        count_curve_points_fp_and_fp2, validate_ordinary_non_special_elliptic,
        validate_subgroup_security_invariants, CurveRejectReason,
    };
    use crate::linalg::{
        benchmark_sign_split_vs_generic_spmv, build_full_fb_kernel_mod_r,
        dispatch_wiedemann_full_vector, verify_z_relation_deg1_only_on_jacobian, CsrModMatrix,
        FactorBase, ReduceStrategy, SignSplitCsrMatrix, SparseRow, WiedemannMode,
    };
    use crate::pellet_ntt::{
        benchmark_pellet_vs_frobenius_oracle, pellet_can_split_completely, poly_mul_schoolbook,
    };
    use crate::solver::{benchmark_identical_matrix_r5_la_ablation, cascading_2core_masks};
    use crate::tree_descent::{decompose_r4_l2_two_level_algebraic_tree, LazyAnchorInvCache};

    #[test]
    fn test_01_curve_and_subgroup_exclusion_guards() {
        assert_eq!(
            validate_ordinary_non_special_elliptic(251, 0, 7),
            Err(CurveRejectReason::EllipticJZero)
        );
        assert_eq!(
            validate_ordinary_non_special_elliptic(251, 5, 0),
            Err(CurveRejectReason::EllipticJ1728)
        );
        assert_eq!(
            CurveG2::new_general_ordinary(251, [7, 0, 0, 0, 0, 1]).unwrap_err(),
            CurveRejectReason::IsotrivialZeta5Family
        );
        assert_eq!(
            CurveG2::new_general_ordinary(251, [0, 9, 0, 4, 0, 1]).unwrap_err(),
            CurveRejectReason::BiellipticInvolutionQuintic
        );
        assert_eq!(
            validate_subgroup_security_invariants(251, 251, 251),
            Err(CurveRejectReason::AnomalousOrder)
        );
        assert_eq!(
            validate_subgroup_security_invariants(251, 1_471, 1_471),
            Err(CurveRejectReason::LowEmbeddingDegree { k: 3 })
        );
    }

    #[test]
    fn test_02_weil_annihilation_order_matches_exact_fp2_count() {
        for &p in &[251u64, 521, 1031] {
            let (curve, order, _h, r) =
                find_general_ordinary_g2_with_prime_subgroup(p, 0x2026_0502 ^ p, 8).unwrap();
            let (n1, n2) = count_curve_points_fp_and_fp2(p, &curve.f);
            let a1 = (n1 as i128) - (p as i128) - 1;
            let a2 = ((n2 as i128) - (p as i128) * (p as i128) - 1 + a1 * a1) / 2;
            let exact_order =
                (1i128 + (p as i128) * (p as i128) + a2 + (1 + (p as i128)) * a1) as u64;
            assert_eq!(order, exact_order);
            assert_eq!(order % r, 0);
        }
    }

    #[test]
    fn test_03_ols_log_log_exponent_exact_on_power_law() {
        let xs: [f64; 8] = [
            251.0, 521.0, 1031.0, 2081.0, 4099.0, 8209.0, 16411.0, 32771.0,
        ];
        let ys: Vec<f64> = xs.iter().map(|&x| 3.5 * x.powf(1.25)).collect();
        let fit = ols_log_log_exponent(&xs, &ys);
        assert_eq!(fit.n_points, 8);
        assert!((fit.beta - 1.25).abs() < 1e-10);
        assert!((fit.r_squared - 1.0).abs() < 1e-10);
        assert!(fit.ci95_low <= fit.beta && fit.beta <= fit.ci95_high);
    }

    #[test]
    fn test_04_pellet_zero_fmul_jacobi_and_division_free_subresultant() {
        let p = 1031u64;
        let tables = FieldTables::new_uncounted(p);
        let mut j_ops = OpCount::ZERO;
        for a in 0..p {
            assert_eq!(jacobi_symbol_u64(a, p, &mut j_ops), tables.chi[a as usize]);
        }
        assert_eq!(j_ops.fmul, 0);
        assert_eq!(j_ops.finv, 0);

        let mut rng = Rng64::new(0x9E11_E705);
        let mut prs_ops = OpCount::ZERO;
        let mut dummy = OpCount::ZERO;
        for deg in 2..=5usize {
            let mut poly = vec![1u64];
            for k in 1..=deg {
                let rx = (17 * k as u64 + rng.gen_range(50)) % p;
                poly = poly_mul_schoolbook(p, &poly, &[(p - rx) % p, 1], &mut dummy);
            }
            assert!(pellet_can_split_completely(p, &poly, &mut prs_ops));
        }
        assert_eq!(prs_ops.finv, 0);
    }

    #[test]
    fn test_05_pellet_zero_frob_oracle_100pct_parity_at_p32771() {
        let (curve, _ord, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(32771, 0xA5_2026_0000 ^ 32771, 1).unwrap();
        assert!(r > (1u64 << 30), "p=32771 prime r must exceed 30 bits");
        let tables = FieldTables::new_uncounted(32771);
        let mut rng = Rng64::new(0x3277_1005);
        let mut ops = OpCount::ZERO;
        let mut d1 = DivisorG2::IDENTITY;
        while d1.is_identity() {
            let raw = curve.random_divisor_uncounted(&mut rng);
            d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
        }
        let row = benchmark_pellet_vs_frobenius_oracle(&curve, &d1, 128, &tables);
        assert!(row.parity_100pct);
        assert!(row.r4_l1a_pellet_zero_frob_fpm_x100 * 10 < row.frozen_r3_frob_fpm_x100);
    }

    #[test]
    fn test_06_r5_sign_split_csr_spmv_100pct_parity_and_fmul_reduction() {
        let r = 1_073_807_359u64; // >30-bit prime
        let ncols = 160usize;
        let nrows = 192usize;
        let mut rows: Vec<SparseRow> = Vec::with_capacity(nrows);
        for i in 0..nrows {
            let mut cols = vec![
                i % ncols,
                (i * 7 + 3) % ncols,
                (i * 13 + 11) % ncols,
                (i * 23 + 5) % ncols,
                (i * 31 + 17) % ncols,
            ];
            cols.sort_unstable();
            cols.dedup();
            let mut terms = Vec::with_capacity(cols.len());
            for (k, &c) in cols.iter().enumerate() {
                // 90% `+-1` unit entries, 10% heavy entries (`2` or `3`):
                let v = if (i + k) % 10 == 0 {
                    2 + ((i % 2) as u64)
                } else if (i + k) % 2 == 0 {
                    1
                } else {
                    r - 1
                };
                terms.push((c as u32, v));
            }
            rows.push((terms, 1));
        }
        let bench = benchmark_sign_split_vs_generic_spmv(32771, &rows, ncols, r, 0x5164_0006);
        assert!(bench.parity_100pct);
        assert!(bench.unit_fraction_x1000 >= 850);
        assert!(
            bench.fmul_reduction_x100 >= 400,
            "Sign-Split must cut SpMV fmul by >= 4x on >=85% unit matrix, got {:.2}x",
            (bench.fmul_reduction_x100 as f64) / 100.0
        );
    }

    #[test]
    fn test_07_r5_sign_split_block_wiedemann_b16_matches_b8_b4_b1_on_n160() {
        let r = 65_537u64;
        let ncols = 160usize;
        let nrows = 184usize;
        let mut rng = Rng64::new(0xB160_0160);
        let truth: Vec<u64> = (0..ncols).map(|i| ((i as u64) * 257 + 29) % r).collect();

        let mut rows: Vec<SparseRow> = Vec::with_capacity(nrows);
        let mut dummy = OpCount::ZERO;
        for i in 0..nrows {
            let mut cols = vec![
                i % ncols,
                (i * 7 + 5) % ncols,
                (i * 13 + 11) % ncols,
                (i * 29 + 3) % ncols,
            ];
            cols.sort_unstable();
            cols.dedup();
            let mut terms = Vec::with_capacity(cols.len());
            let mut rhs = 0u64;
            for (k, &c) in cols.iter().enumerate() {
                let coeff = if (i + k) % 9 == 0 {
                    2
                } else if (i + k) % 2 == 0 {
                    1
                } else {
                    r - 1
                };
                terms.push((c as u32, coeff));
                rhs = fadd(r, rhs, fmul(r, coeff, truth[c], &mut dummy), &mut dummy);
            }
            rows.push((terms, rhs));
        }
        let csr = CsrModMatrix::from_sparse_rows(&rows, ncols);
        let scsr = SignSplitCsrMatrix::from_sparse_rows(&rows, ncols, r);

        let mut p1 = 0u64;
        let mut o1 = OpCount::ZERO;
        let (s1, bw1) = dispatch_wiedemann_full_vector(
            &rows,
            None,
            None,
            ncols,
            r,
            WiedemannMode::ScalarB1,
            &mut rng,
            &mut p1,
            &mut o1,
        );
        let mut p8 = 0u64;
        let mut o8 = OpCount::ZERO;
        let (s8, bw8) = dispatch_wiedemann_full_vector(
            &rows,
            Some(&csr),
            None,
            ncols,
            r,
            WiedemannMode::R4L4DelayedBlockB8,
            &mut rng,
            &mut p8,
            &mut o8,
        );
        let mut p16 = 0u64;
        let mut o16 = OpCount::ZERO;
        let (s16, bw16) = dispatch_wiedemann_full_vector(
            &rows,
            None,
            Some(&scsr),
            ncols,
            r,
            WiedemannMode::R5SignSplitDelayedBlockB16,
            &mut rng,
            &mut p16,
            &mut o16,
        );

        assert_eq!(bw1, 1);
        assert_eq!(bw8, 8);
        assert_eq!(bw16, 16);
        assert_eq!(s1.as_deref(), Some(truth.as_slice()));
        assert_eq!(s8.as_deref(), Some(truth.as_slice()));
        assert_eq!(s16.as_deref(), Some(truth.as_slice()));
        assert!(p16 * 10 < p1, "b=16 must cut passes >10x vs b=1");
        assert!(p16 < p8, "b=16 must cut passes below b=8");
    }

    #[test]
    fn test_08_r5_two_hit_1lp_contraction_recovers_100pct_fb_and_1lp_logs() {
        let (curve, _order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(2081, 0xA5_0808, 4).unwrap();
        let tables = FieldTables::new_uncounted(2081);
        let mut ops = OpCount::ZERO;
        let even_model = SplitEvenModelG2::from_odd_curve(&curve, &tables, &mut ops).unwrap();
        let fb = FactorBase::new(
            &curve,
            136,
            Some((even_model.x0, even_model.y0)),
            &tables,
            &mut ops,
        );
        let _ = fb.assert_sub_sqrt_bound(r);

        let mut rng = Rng64::new(0x2081_0808);
        let raw = curve.random_divisor_uncounted(&mut rng);
        let d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
        let mut inv_cache = LazyAnchorInvCache::new(2081, &fb);
        let mut rels = even_model.collect_r4_l3_bigray_even_pade_relations(
            &fb, &tables, 2, true, 240, &mut rng, &mut ops,
        );
        let (afb, alp) = cascading_2core_masks(&rels, fb.num_fb, fb.total_lp_vertices());
        rels.extend(decompose_r4_l2_two_level_algebraic_tree(
            &curve,
            &d1,
            &fb,
            &afb,
            &alp,
            &mut inv_cache,
            &tables,
            0,
            -1,
            2,
            &mut ops,
        ));

        let kernel = build_full_fb_kernel_mod_r(
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            r,
            ReduceStrategy::R5TwoHit1LpContractMarkowitzSge {
                max_deg: 4,
                max_fill: 4,
            },
            WiedemannMode::R5SignSplitDelayedBlockB8,
            &mut rng,
        )
        .expect("R5 2-Hit 1LP contracted SGE kernel");
        assert!(kernel.telemetry.one_lp_contracted > 50);
        assert!(kernel.telemetry.two_core_cols <= fb.dense_base_cols());
        assert!(kernel.telemetry.reduced_cols < fb.dense_base_cols());
        let fb_known = (0..fb.num_fb).filter(|&c| kernel.known[c]).count();
        assert_eq!(fb_known, fb.num_fb);
    }

    #[test]
    fn test_09_u1024_and_u2048_crt_rational_reconstruction_exact() {
        let mut ops = OpCount::ZERO;
        let den_u64 = 1_073_807_359u64; // >30-bit prime
        let num_i64 = -512_345_679i64;
        let p16 = deterministic_30bit_crt_primes(16);
        let r16: Vec<u64> = p16
            .iter()
            .map(|&qp| {
                let n = (num_i64 as i128).rem_euclid(qp as i128) as u64;
                fmul(
                    qp,
                    n,
                    crate::field::inv_uncounted(qp, den_u64 % qp),
                    &mut ops,
                )
            })
            .collect();
        let (neg1, n1, d1) =
            crt_and_rational_reconstruct_u1024(&r16, &p16, &U1024::pow2(200), &mut ops).unwrap();
        assert!(
            neg1 && n1.to_u64_opt() == Some(num_i64.unsigned_abs())
                && d1.to_u64_opt() == Some(den_u64)
        );

        let p36 = deterministic_30bit_crt_primes(36);
        let r36: Vec<u64> = p36
            .iter()
            .map(|&qp| {
                let n = (num_i64 as i128).rem_euclid(qp as i128) as u64;
                fmul(
                    qp,
                    n,
                    crate::field::inv_uncounted(qp, den_u64 % qp),
                    &mut ops,
                )
            })
            .collect();
        let (neg2, n2, d2) =
            crt_and_rational_reconstruct_biguint::<32>(&r36, &p36, &U2048::pow2(500), &mut ops)
                .unwrap();
        assert!(
            neg2 && n2.to_u64_opt() == Some(num_i64.unsigned_abs())
                && d2.to_u64_opt() == Some(den_u64)
        );
    }

    #[test]
    fn test_10_all_six_r5_arms_and_5way_ablation_agree_at_p1031() {
        let (curve, _order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(1031, 0xA5_1031, 4).unwrap();
        let mut rng = Rng64::new(0x1031_A510);
        let mut ops = OpCount::ZERO;
        let raw = curve.random_divisor_uncounted(&mut rng);
        let d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
        let secret = 2 + rng.gen_range(r - 3);
        let d2 = curve.harley_scalar_mul(&d1, secret, &mut ops);

        let arms = [
            PureIcArmR5::FrozenR4BiGraySgeDelayedB4Ic,
            PureIcArmR5::FrozenR4BiGraySgeDelayedB8Ic,
            PureIcArmR5::LeadR5L2TwoHit1LpContractSignSplitB4Ic,
            PureIcArmR5::LeadR5L1L3SignSplitDelayedBw8Ic,
            PureIcArmR5::LeadR5L1L3SignSplitDelayedBw16Ic,
            PureIcArmR5::LeadR5L4OrderFreeUnimodSgeSignSplitIc,
        ];
        for arm in arms {
            let r_arg = if arm == PureIcArmR5::LeadR5L4OrderFreeUnimodSgeSignSplitIc {
                None
            } else {
                Some(r)
            };
            let res = solve_pure_ic_r5(&curve, &d1, &d2, r_arg, 0x2026_1010, arm);
            assert!(res.verified && res.recovered_d == Some(secret));
            assert_eq!(res.certified_r, Some(r));
            assert_eq!(res.group_steps, 0);
            assert!(res.fb_over_sqrt_r_x1000 < 500);
        }

        let abl = benchmark_identical_matrix_r5_la_ablation(&curve, &d1, &d2, r, 0xAB1A_0010);
        assert!(abl.spmv_bench.parity_100pct);
        for v in &abl.variants {
            assert!(v.verified && v.recovered_d == Some(secret));
        }
    }

    #[test]
    fn test_11_rung8_p32771_31bit_subgroup_sign_split_b16_and_order_free_e2e() {
        let (curve, _order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(32771, 0xA5_2026_0000 ^ 32771, 1).unwrap();
        assert!(r > (1u64 << 30), "Rung 8 prime r must exceed 30 bits");
        let mut rng = Rng64::new(0x3277_1011);
        let mut ops = OpCount::ZERO;
        let raw = curve.random_divisor_uncounted(&mut rng);
        let d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
        let secret = 2 + rng.gen_range(r - 3);
        let d2 = curve.harley_scalar_mul(&d1, secret, &mut ops);

        let b4 = solve_pure_ic_r5(
            &curve,
            &d1,
            &d2,
            Some(r),
            0x3277_0004,
            PureIcArmR5::LeadR5L2TwoHit1LpContractSignSplitB4Ic,
        );
        assert!(b4.verified && b4.recovered_d == Some(secret) && b4.group_steps == 0);
        assert!(b4.fb_over_sqrt_r_x1000 < 500);

        let b16 = solve_pure_ic_r5(
            &curve,
            &d1,
            &d2,
            Some(r),
            0x3277_0016,
            PureIcArmR5::LeadR5L1L3SignSplitDelayedBw16Ic,
        );
        assert!(b16.verified && b16.recovered_d == Some(secret) && b16.group_steps == 0);
        assert_eq!(b16.block_width_used, 16);
        assert!(b16.seq_spmv_passes < b4.seq_spmv_passes / 2);
    }

    #[test]
    fn test_12_multi_target_k32_known_order_and_order_free_at_p16411() {
        let (curve, _order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(16411, 0xA5_16411, 2).unwrap();
        let mut rng = Rng64::new(0x1641_1032);
        let mut ops = OpCount::ZERO;
        let raw = curve.random_divisor_uncounted(&mut rng);
        let d1 = curve.harley_scalar_mul(&raw, h, &mut ops);

        let mut secrets = Vec::with_capacity(32);
        let mut targets = Vec::with_capacity(32);
        for _ in 0..32 {
            let s = 2 + rng.gen_range(r - 3);
            secrets.push(s);
            targets.push(curve.harley_scalar_mul(&d1, s, &mut ops));
        }

        let ko = solve_multi_target(&curve, &d1, &targets, Some(r), 0x1641_3201);
        let of = solve_multi_target(&curve, &d1, &targets, None, 0x1641_3202);
        assert!(ko.all_verified && of.all_verified);
        assert_eq!(of.certified_r, Some(r));
        assert_eq!(ko.group_steps, 0);
        assert_eq!(of.group_steps, 0);
        for i in 0..32 {
            assert_eq!(ko.recovered_ds[i], Some(secrets[i]));
            assert_eq!(of.recovered_ds[i], Some(secrets[i]));
        }
    }

    #[test]
    fn test_13_negative_controls_and_relation_tamper_rejected() {
        let (curve, _order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(251, 0xA5_1313, 4).unwrap();
        let mut rng = Rng64::new(0x2510_1313);
        let mut ops = OpCount::ZERO;
        let raw = curve.random_divisor_uncounted(&mut rng);
        let d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
        let d2 = curve.harley_scalar_mul(&d1, 23, &mut ops);

        let mut bad = d2;
        bad.v[0] = (bad.v[0] + 1) % curve.p;
        assert!(!solve(&curve, &d1, &bad, Some(r), 0x1301).verified);
        assert!(!solve(&curve, &DivisorG2::IDENTITY, &d2, Some(r), 0x1302).verified);

        let tables = FieldTables::new_uncounted(251);
        let even_model = SplitEvenModelG2::from_odd_curve(&curve, &tables, &mut ops).unwrap();
        let fb = FactorBase::new(
            &curve,
            34,
            Some((even_model.x0, even_model.y0)),
            &tables,
            &mut ops,
        );
        let mut rels = even_model.collect_r4_l3_bigray_even_pade_relations(
            &fb, &tables, 2, true, 16, &mut rng, &mut ops,
        );
        assert!(!rels.is_empty());
        assert!(verify_z_relation_deg1_only_on_jacobian(
            &curve,
            &fb,
            Some(&even_model.regulator_div),
            &d1,
            &d2,
            &rels[0]
        ));
        rels[0].base_terms[0].1 += 1;
        assert!(!verify_z_relation_deg1_only_on_jacobian(
            &curve,
            &fb,
            Some(&even_model.regulator_div),
            &d1,
            &d2,
            &rels[0]
        ));
    }

    #[test]
    fn test_14_paired_aa_and_deterministic_replay() {
        let (curve, _order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(2081, 0xA5_1414, 4).unwrap();
        let mut rng = Rng64::new(0x2081_1414);
        let mut ops = OpCount::ZERO;
        let raw = curve.random_divisor_uncounted(&mut rng);
        let d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
        let d2 = curve.harley_scalar_mul(&d1, 701, &mut ops);

        let a1 = solve(&curve, &d1, &d2, Some(r), 0xDE7E_5001);
        let a2 = solve(&curve, &d1, &d2, Some(r), 0xDE7E_5001);
        let b1 = solve(&curve, &d1, &d2, Some(r), 0xDE7E_9999);
        assert!(a1.verified && b1.verified);
        assert_eq!(a1.recovered_d, Some(701));
        assert_eq!(b1.recovered_d, Some(701));
        assert_eq!(a1.total_ops, a2.total_ops);
        assert_eq!(a1.seq_spmv_passes, a2.seq_spmv_passes);
    }
}

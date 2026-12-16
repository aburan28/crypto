#![forbid(unsafe_code)]
//! Round-4 Pure Index Calculus HECDLP Crate for General Ordinary Non-Special Genus-2 Curves
//! (`Jac(C_2)(F_p)`, `y^2 = f_5(x)`, `j != 0, 1728`, `Aut(C_2) = {+-1}`, `|B| / sqrt(r) < 0.50`,
//! 100% pure zero-dependency Rust, zero non-IC subroutines, zero group-walk target descent):
//! - **Lead `R4-L1`**: Division-Free Subresultant & Zero-`fmul` Integer-Jacobi Pellet-Stickelberger
//!   Discriminant-Parity Oracle (`0` Frobenius powers on deg-2 Mumford/Padé polynomials) + Scaled
//!   2-Prime/3-Prime NTT & Cyclic Bernstein-Harvey Remainder-Tree Crossover (`|B| in {1024, 2048, 4096}`).
//! - **Lead `R4-L2`**: 2-Level Deterministic Algebraic `L(4 D_inf)` / `1LP` Tree Target Descent
//!   (`0` random or sequential group-walk steps up to `p = 16411`, `28`-bit prime `r`).
//! - **Lead `R4-L3`**: 2D Bi-Gray Split-Even (`Y^2 = F_6(X)`) Division-Free Norm + Pellet-Prefiltered
//!   Padé Sieve + Exact Reverse-Backsubstituted Unimodular `+-1` & Modular Markowitz SGE.
//! - **Lead `R4-L4`**: CSR Row-Wise Delayed-Reduction `b = 8` Block Wiedemann (`16x16` `[0^8, 1^8]`-shifted
//!   Beckermann-Labahn Matrix Berlekamp-Massey over `F_r^{8x8}[x]`, adaptive `b = 4` fallback if `N_core < 64`)
//!   + Unimodular-SGE `U1024` CRT Order-Free (`r = None`) Multi-Target Descent (`K in {1, 4, 16, 32}`).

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
    solve_multi_target_pure_ic_r4, solve_pure_ic_r4, MultiTargetOutcomeR4, PureIcArmR4,
    PureIcOutcomeR4,
};

/// Coordinate-only single-target Pure-IC HECDLP entrypoint (`secret d` NEVER passed in).
/// Pass `r = Some(prime_order)` for Known-Order `Lead-R4-L4a` or `r = None` for Order-Free `Lead-R4-L4b`.
pub fn solve(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: Option<u64>,
    seed: u64,
) -> PureIcOutcomeR4 {
    let arm = if r.is_some() {
        PureIcArmR4::LeadR4L4BiGraySgeBw8DelayedIc
    } else {
        PureIcArmR4::LeadR4L4OrderFreeUnimodSgeBw8Ic
    };
    solve_pure_ic_r4(curve, d1, d2, r, seed, arm)
}

/// Coordinate-only multi-target (`K >= 1`, including `K = 32`) Pure-IC HECDLP entrypoint
/// supporting both Known-Order (`r = Some(prime_order)`) and Order-Free (`r = None`).
pub fn solve_multi_target(
    curve: &CurveG2,
    d1: &DivisorG2,
    targets: &[DivisorG2],
    r: Option<u64>,
    seed: u64,
) -> MultiTargetOutcomeR4 {
    solve_multi_target_pure_ic_r4(curve, d1, targets, r, seed)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bigray_even_sieve::SplitEvenModelG2;
    use crate::curve::find_general_ordinary_g2_with_prime_subgroup;
    use crate::field::{
        crt_and_rational_reconstruct_u1024, deterministic_30bit_crt_primes, fadd, fmul,
        jacobi_symbol_u64, FieldTables, OpCount, Rng64, U1024,
    };
    use crate::invariants::{
        count_curve_points_fp_and_fp2, validate_ordinary_non_special_elliptic,
        validate_subgroup_security_invariants, CurveRejectReason,
    };
    use crate::linalg::{
        build_full_fb_kernel_mod_r, certify_order_free_unimodular_sge_u1024_crt,
        dispatch_wiedemann_full_vector, verify_z_relation_deg1_only_on_jacobian, CsrModMatrix,
        FactorBase, ReduceStrategy, SparseRow, WiedemannMode,
    };
    use crate::pellet_ntt::{
        benchmark_pellet_vs_frobenius_oracle, benchmark_scaled_ntt_crossover,
        pellet_can_split_completely, poly_add_vec, poly_mul_schoolbook, poly_rem_schoolbook_monic,
        subresultant_discriminant_monic, MultiPrimeNttPlan,
    };
    use crate::solver::{benchmark_identical_matrix_la_ablation, cascading_2core_masks};
    use crate::tree_descent::{
        collect_odd_gray_pellet_sieve_relations, decompose_l4dinf_quartic_pencil_only,
        decompose_r4_l2_two_level_algebraic_tree, LazyAnchorInvCache,
    };

    #[test]
    fn test_01_elliptic_special_j0_j1728_anomalous_and_mov_rejected() {
        assert_eq!(
            validate_ordinary_non_special_elliptic(251, 0, 7),
            Err(CurveRejectReason::EllipticJZero)
        );
        assert_eq!(
            validate_ordinary_non_special_elliptic(251, 5, 0),
            Err(CurveRejectReason::EllipticJ1728)
        );
        assert_eq!(
            validate_subgroup_security_invariants(251, 251, 251),
            Err(CurveRejectReason::AnomalousOrder)
        );
        assert_eq!(
            validate_subgroup_security_invariants(251, 252, 63),
            Err(CurveRejectReason::AnomalousOrder)
        );
        // 251^3 - 1 = 15813250 = 250 * 43 * 1471 -> prime r = 1471 has MOV k = 3 <= 12:
        assert_eq!(
            validate_subgroup_security_invariants(251, 1_471, 1_471),
            Err(CurveRejectReason::LowEmbeddingDegree { k: 3 })
        );
    }

    #[test]
    fn test_02_genus2_special_dihedral_biquadratic_and_non_ordinary_rejected() {
        assert_eq!(
            CurveG2::new_general_ordinary(251, [7, 0, 0, 0, 0, 1]).unwrap_err(),
            CurveRejectReason::IsotrivialZeta5Family
        );
        assert_eq!(
            CurveG2::new_general_ordinary(251, [0, 9, 0, 4, 0, 1]).unwrap_err(),
            CurveRejectReason::BiellipticInvolutionQuintic
        );
        assert_eq!(
            CurveG2::new_general_ordinary(251, [0, 0, 0, 0, 0, 1]).unwrap_err(),
            CurveRejectReason::SingularDiscriminantZero
        );
    }

    #[test]
    fn test_03_weil_annihilation_order_matches_exact_fp2_count_across_rungs() {
        for &p in &[251u64, 521, 1031, 2081] {
            let (curve, order, _h, r) =
                find_general_ordinary_g2_with_prime_subgroup(p, 0x2026_0403 ^ p, 8).unwrap();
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
    fn test_04_cantor_vs_harley_and_batch_add_group_law() {
        let (curve, _order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(251, 0xA4_0004, 8).unwrap();
        let mut rng = Rng64::new(0x1234_5678);
        let mut ops = OpCount::ZERO;
        let base = curve.random_divisor_uncounted(&mut rng);
        let d1 = curve.harley_scalar_mul(&base, h, &mut ops);
        assert!(!d1.is_identity());
        assert!(curve.harley_scalar_mul(&d1, r, &mut ops).is_identity());

        let mut states = Vec::with_capacity(8);
        let mut steps = Vec::with_capacity(8);
        for k in 1..=8u64 {
            let a = curve.cantor_scalar_mul(&d1, k, &mut ops);
            let b = curve.harley_scalar_mul(&d1, k, &mut ops);
            assert_eq!(a, b);
            states.push(a);
            steps.push(d1);
        }
        let expected: Vec<DivisorG2> = states
            .iter()
            .map(|s| curve.cantor_add(s, &d1, &mut ops))
            .collect();
        curve.harley_batch_add_inplace(&mut states, &steps, &mut ops);
        assert_eq!(states, expected);
    }

    #[test]
    fn test_05_zero_fmul_jacobi_and_division_free_subresultant_pellet_oracle() {
        let p = 1031u64;
        let tables = FieldTables::new_uncounted(p);
        let mut j_ops = OpCount::ZERO;
        for a in 0..p {
            let jac = jacobi_symbol_u64(a, p, &mut j_ops);
            assert_eq!(jac, tables.chi[a as usize]);
        }
        assert_eq!(j_ops.fmul, 0);
        assert_eq!(j_ops.fsqr, 0);
        assert_eq!(j_ops.finv, 0);

        // Division-free subresultant PRS uses 0 inversions across degrees 2..=5 and accepts 100% of split polys:
        let mut rng = Rng64::new(0x9E11_E705);
        let mut prs_ops = OpCount::ZERO;
        for deg in 2..=5usize {
            for _ in 0..24 {
                let mut roots = Vec::with_capacity(deg);
                while roots.len() < deg {
                    let r_x = rng.gen_range(p);
                    if !roots.contains(&r_x) {
                        roots.push(r_x);
                    }
                }
                let mut poly = vec![1u64];
                let mut dummy = OpCount::ZERO;
                for &rx in &roots {
                    poly = poly_mul_schoolbook(p, &poly, &[(p - rx) % p, 1], &mut dummy);
                }
                assert!(pellet_can_split_completely(p, &poly, &mut prs_ops));
                let _ = subresultant_discriminant_monic(p, &poly, &mut prs_ops);
            }
        }
        assert_eq!(prs_ops.finv, 0);
    }

    #[test]
    fn test_06_r4_l1a_pellet_zero_frob_and_addchain_100pct_parity_vs_r3_frob() {
        for &p in &[521u64, 2081, 8209] {
            let (curve, _order, h, _r) =
                find_general_ordinary_g2_with_prime_subgroup(p, 0x009E_1106 ^ p, 8).unwrap();
            let tables = FieldTables::new_uncounted(p);
            let mut rng = Rng64::new(0x7777 ^ p);
            let mut ops = OpCount::ZERO;
            let mut d1 = DivisorG2::IDENTITY;
            while d1.is_identity() {
                let raw = curve.random_divisor_uncounted(&mut rng);
                d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
            }
            let row = benchmark_pellet_vs_frobenius_oracle(&curve, &d1, 48, &tables);
            assert!(row.parity_100pct);
            assert!(row.quad_irred_count >= 400 && row.split_count >= 400);
            assert!(row.r4_l1a_pellet_zero_frob_fpm_x100 * 6 < row.frozen_r3_frob_fpm_x100);
            assert!(row.pellet_addchain_frob_fpm_x100 < row.frozen_r3_frob_fpm_x100);
        }
    }

    #[test]
    fn test_07_r4_l1b_two_prime_and_three_prime_ntt_monic_div_rem_exact() {
        let p = 16411u64;
        let mut rng = Rng64::new(0x4770_0707);
        for num_primes in [2usize, 3] {
            let mut ops = OpCount::ZERO;
            let plan = MultiPrimeNttPlan::new_cold(num_primes, 11, &mut ops);
            let a: Vec<u64> = (0..380).map(|_| rng.gen_range(p)).collect();
            let mut b: Vec<u64> = (0..192).map(|_| rng.gen_range(p)).collect();
            b.push(1);
            let (q, rem_ntt) = plan.div_rem_ntt_monic(p, &a, &b, &mut ops);
            let rem_sb = poly_rem_schoolbook_monic(p, &a, &b, &mut ops);
            assert_eq!(rem_ntt, rem_sb);
            let qb = poly_mul_schoolbook(p, &q, &b, &mut ops);
            let mut recon = poly_add_vec(p, &qb, &rem_ntt, &mut ops);
            recon.resize(a.len(), 0);
            assert_eq!(recon, a);
        }
    }

    #[test]
    fn test_08_r4_l1b_scaled_ntt_crossover_fb_1024_and_2048_100pct_parity() {
        let (curve, _ord, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(8209, 0x4770_8209, 4).unwrap();
        let tables = FieldTables::new_uncounted(8209);
        let mut rng = Rng64::new(0x8209_1024);
        let mut ops = OpCount::ZERO;
        let mut d1 = DivisorG2::IDENTITY;
        while d1.is_identity() {
            let raw = curve.random_divisor_uncounted(&mut rng);
            d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
        }
        let rows = benchmark_scaled_ntt_crossover(&curve, r, &d1, 1024, &tables, &[256, 1024]);
        assert_eq!(rows.len(), 2);
        for row in &rows {
            assert!(row.parity_100pct);
            assert!(row.fb_over_sqrt_r_x1000 < 500);
            assert!(row.ntt_2prime_steady_fpm_x100 < row.schoolbook_steady_fpm_x100);
        }
        assert!(rows[1].ntt_2prime_cold_fpm_x100 < rows[1].schoolbook_cold_fpm_x100);
    }

    #[test]
    fn test_09_r4_l2_l4dinf_quartic_section_principal_divisor_identity_on_jacobian() {
        let (curve, _order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(521, 0xA4_0209, 8).unwrap();
        let tables = FieldTables::new_uncounted(521);
        let mut ops = OpCount::ZERO;
        let fb = FactorBase::new(&curve, 44, None, &tables, &mut ops);
        let _ = fb.assert_sub_sqrt_bound(r);

        let mut rng = Rng64::new(0x5210_4444);
        let raw = curve.random_divisor_uncounted(&mut rng);
        let d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
        let d2 = curve.harley_scalar_mul(&d1, 37, &mut ops);

        let active_fb = vec![true; fb.num_fb];
        let active_lp = vec![true; fb.total_lp_vertices() + 1];
        let rows = decompose_l4dinf_quartic_pencil_only(
            &curve, &d2, &fb, &active_fb, &active_lp, &tables, 1, 0, 4, &mut ops,
        );
        assert!(
            !rows.is_empty(),
            "L(4 D_inf) quartic section must find decompositions"
        );
        for rel in &rows {
            assert!(verify_z_relation_deg1_only_on_jacobian(
                &curve, &fb, None, &d1, &d2, rel
            ));
        }
    }

    #[test]
    fn test_10_r4_l2_two_level_1lp_tree_target_descent_zero_walk_on_jacobian() {
        let (curve, _order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(2081, 0xA4_0210, 8).unwrap();
        let tables = FieldTables::new_uncounted(2081);
        let mut ops = OpCount::ZERO;
        // Deliberately tight FB + empty `active_lp` so Level-2 `1LP` tree resolution is exercised!
        let fb = FactorBase::new(&curve, 68, None, &tables, &mut ops);
        let _ = fb.assert_sub_sqrt_bound(r);
        let mut inv_cache = LazyAnchorInvCache::new(2081, &fb);

        let mut rng = Rng64::new(0x2081_7788);
        let raw = curve.random_divisor_uncounted(&mut rng);
        let d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
        let d2 = curve.harley_scalar_mul(&d1, 193, &mut ops);

        let active_fb = vec![true; fb.num_fb];
        let active_lp = vec![false; fb.total_lp_vertices() + 1];
        let rows = decompose_r4_l2_two_level_algebraic_tree(
            &curve,
            &d2,
            &fb,
            &active_fb,
            &active_lp,
            &mut inv_cache,
            &tables,
            1,
            0,
            2,
            &mut ops,
        );
        assert!(
            !rows.is_empty(),
            "2-level algebraic tree descent must decompose into pure FB without LP active set"
        );
        for rel in &rows {
            assert!(rel.lp_terms.is_empty());
            assert!(verify_z_relation_deg1_only_on_jacobian(
                &curve, &fb, None, &d1, &d2, rel
            ));
        }
    }

    #[test]
    fn test_11_r4_l3_bigray_2d_zero_fmul_sign_cube_and_finite_diff_norm_exact() {
        let (curve, _order, _h, r) =
            find_general_ordinary_g2_with_prime_subgroup(1031, 0xA4_0311, 8).unwrap();
        let tables = FieldTables::new_uncounted(1031);
        let mut ops = OpCount::ZERO;
        let even_model = SplitEvenModelG2::from_odd_curve(&curve, &tables, &mut ops).unwrap();
        let fb = FactorBase::new(
            &curve,
            64,
            Some((even_model.x0, even_model.y0)),
            &tables,
            &mut ops,
        );
        let _ = fb.assert_sub_sqrt_bound(r);

        let mut bg_ops = OpCount::ZERO;
        let tel = even_model.bigray_2d_step_window(&fb, 0, 5, 16, true, &mut bg_ops);
        assert_eq!(tel.grid_points, 512);
        assert_eq!(tel.exact_norm_matches, 16);
        assert!(tel.r4_2d_bigray_ops.fpm() < tel.r3_1d_gray_ops.fpm());
    }

    #[test]
    fn test_12_r4_l3_bigray_split_even_1lp_and_2lp_pellet_relations_exact_on_jacobian() {
        let (curve, _order, _h, r) =
            find_general_ordinary_g2_with_prime_subgroup(521, 0xA4_0312, 8).unwrap();
        let tables = FieldTables::new_uncounted(521);
        let mut ops = OpCount::ZERO;
        let even_model = SplitEvenModelG2::from_odd_curve(&curve, &tables, &mut ops).unwrap();
        let fb = FactorBase::new(
            &curve,
            42,
            Some((even_model.x0, even_model.y0)),
            &tables,
            &mut ops,
        );
        let _ = fb.assert_sub_sqrt_bound(r);

        let mut rng = Rng64::new(0x5210_B162);
        for prefer_1lp in [true, false] {
            let rels = even_model.collect_r4_l3_bigray_even_pade_relations(
                &fb, &tables, 2, prefer_1lp, 36, &mut rng, &mut ops,
            );
            assert!(rels.len() >= 36);
            for rel in rels.iter().take(24) {
                assert!(verify_z_relation_deg1_only_on_jacobian(
                    &curve,
                    &fb,
                    Some(&even_model.regulator_div),
                    &DivisorG2::IDENTITY,
                    &DivisorG2::IDENTITY,
                    rel
                ));
            }
        }
    }

    #[test]
    fn test_13_r4_l3_markowitz_sge_100pct_fb_log_recovery_and_dimension_drop() {
        let (curve, _order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(1031, 0xA4_0313, 8).unwrap();
        let tables = FieldTables::new_uncounted(1031);
        let mut ops = OpCount::ZERO;
        let even_model = SplitEvenModelG2::from_odd_curve(&curve, &tables, &mut ops).unwrap();
        let fb = FactorBase::new(
            &curve,
            88,
            Some((even_model.x0, even_model.y0)),
            &tables,
            &mut ops,
        );
        let _ = fb.assert_sub_sqrt_bound(r);

        let mut rng = Rng64::new(0x1031_56E0);
        let raw = curve.random_divisor_uncounted(&mut rng);
        let d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
        let mut inv_cache = LazyAnchorInvCache::new(1031, &fb);
        let mut rels = even_model.collect_r4_l3_bigray_even_pade_relations(
            &fb, &tables, 2, true, 160, &mut rng, &mut ops,
        );
        let (afb, alp) = cascading_2core_masks(&rels, fb.num_fb, fb.total_lp_vertices());
        let gen_rows = decompose_r4_l2_two_level_algebraic_tree(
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
        );
        rels.extend(gen_rows);

        let kernel = build_full_fb_kernel_mod_r(
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            r,
            ReduceStrategy::R4L3MarkowitzSge {
                max_deg: 3,
                max_fill: 4,
            },
            WiedemannMode::R4L4DelayedBlockB8,
            &mut rng,
        )
        .expect("Markowitz SGE kernel");
        assert!(kernel.telemetry.sge_eliminated_pivots > 0);
        assert!(kernel.telemetry.reduced_cols < kernel.telemetry.two_core_cols);
        let fb_known = (0..fb.num_fb).filter(|&c| kernel.known[c]).count();
        assert_eq!(
            fb_known, fb.num_fb,
            "Markowitz SGE must recover 100% of FB logs via reverse back-substitution"
        );
    }

    #[test]
    fn test_14_r4_l4_csr_delayed_block_wiedemann_b8_matches_b4_and_b1_on_n96() {
        let r = 65_537u64;
        let ncols = 96usize;
        let nrows = 112usize;
        let mut rng = Rng64::new(0xB800_0096);
        let truth: Vec<u64> = (0..ncols).map(|i| ((i as u64) * 313 + 17) % r).collect();

        let mut rows: Vec<SparseRow> = Vec::with_capacity(nrows);
        let mut dummy = OpCount::ZERO;
        for i in 0..nrows {
            let c0 = i % ncols;
            let c1 = (i * 7 + 3) % ncols;
            let c2 = (i * 13 + 11) % ncols;
            let mut cols = vec![c0, c1, c2];
            cols.sort_unstable();
            cols.dedup();
            let mut terms = Vec::with_capacity(cols.len());
            let mut rhs = 0u64;
            for (k, &c) in cols.iter().enumerate() {
                let coeff = 1 + ((i + k * 5) as u64 % 19);
                terms.push((c as u32, coeff));
                rhs = fadd(r, rhs, fmul(r, coeff, truth[c], &mut dummy), &mut dummy);
            }
            rows.push((terms, rhs));
        }
        let csr = CsrModMatrix::from_sparse_rows(&rows, ncols);

        let mut p1 = 0u64;
        let mut ops1 = OpCount::ZERO;
        let (s1, bw1) = dispatch_wiedemann_full_vector(
            &rows,
            None,
            ncols,
            r,
            WiedemannMode::ScalarB1,
            &mut rng,
            &mut p1,
            &mut ops1,
        );
        let mut p4 = 0u64;
        let mut ops4 = OpCount::ZERO;
        let (s4, bw4) = dispatch_wiedemann_full_vector(
            &rows,
            None,
            ncols,
            r,
            WiedemannMode::FrozenR3BlockB4,
            &mut rng,
            &mut p4,
            &mut ops4,
        );
        let mut p8 = 0u64;
        let mut ops8 = OpCount::ZERO;
        let (s8, bw8) = dispatch_wiedemann_full_vector(
            &rows,
            Some(&csr),
            ncols,
            r,
            WiedemannMode::R4L4DelayedBlockB8,
            &mut rng,
            &mut p8,
            &mut ops8,
        );

        assert_eq!(bw1, 1);
        assert_eq!(bw4, 4);
        assert_eq!(bw8, 8);
        assert_eq!(s1.as_deref(), Some(truth.as_slice()));
        assert_eq!(s4.as_deref(), Some(truth.as_slice()));
        assert_eq!(s8.as_deref(), Some(truth.as_slice()));
        assert!(p8 < p4 && p4 < p1);
    }

    #[test]
    fn test_15_u1024_crt_rational_reconstruction_and_unimodular_sge_order_free() {
        let primes = deterministic_30bit_crt_primes(14);
        let den_u64 = 268_435_399u64; // 28-bit prime
        let num_i64 = -142_857_113i64;
        let mut ops = OpCount::ZERO;
        let residues: Vec<u64> = primes
            .iter()
            .map(|&qp| {
                let n_mod = (num_i64 as i128).rem_euclid(qp as i128) as u64;
                let inv_d = crate::field::inv_uncounted(qp, den_u64 % qp);
                fmul(qp, n_mod, inv_d, &mut ops)
            })
            .collect();
        let den_bound = U1024::pow2(180);
        let (neg, num_rec, den_rec) =
            crt_and_rational_reconstruct_u1024(&residues, &primes, &den_bound, &mut ops)
                .expect("U1024 rational reconstruction");
        assert!(neg);
        assert_eq!(num_rec.to_u64_opt(), Some(num_i64.unsigned_abs()));
        assert_eq!(den_rec.to_u64_opt(), Some(den_u64));

        // Direct Unimodular `+-1` SGE + `U1024` CRT order certification test:
        let (curve, _order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(521, 0xA4_0415, 8).unwrap();
        let tables = FieldTables::new_uncounted(521);
        let even_model = SplitEvenModelG2::from_odd_curve(&curve, &tables, &mut ops).unwrap();
        let fb = FactorBase::new(
            &curve,
            46,
            Some((even_model.x0, even_model.y0)),
            &tables,
            &mut ops,
        );
        let mut rng = Rng64::new(0x5210_0F15);
        let raw = curve.random_divisor_uncounted(&mut rng);
        let d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
        let mut inv_cache = LazyAnchorInvCache::new(521, &fb);
        let mut rels = even_model.collect_r4_l3_bigray_even_pade_relations(
            &fb, &tables, 2, true, 96, &mut rng, &mut ops,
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
        let mut passes = 0u64;
        let mut la_ops = OpCount::ZERO;
        let mut v_ops = OpCount::ZERO;
        let r_hat = certify_order_free_unimodular_sge_u1024_crt(
            &curve,
            &d1,
            &rels,
            fb.dense_base_cols(),
            fb.total_lp_vertices(),
            &mut rng,
            &mut passes,
            &mut la_ops,
            &mut v_ops,
        );
        assert_eq!(r_hat, Some(r));
    }

    #[test]
    fn test_16_all_seven_arms_agree_coordinate_only_at_p251_and_p1031() {
        for &p in &[251u64, 1031] {
            let (curve, _order, h, r) =
                find_general_ordinary_g2_with_prime_subgroup(p, 0xA4_1600 ^ p, 8).unwrap();
            let mut rng = Rng64::new(0x9988_7766 ^ p);
            let mut ops = OpCount::ZERO;
            let raw = curve.random_divisor_uncounted(&mut rng);
            let d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
            let secret = 2 + rng.gen_range(r - 3);
            let d2 = curve.harley_scalar_mul(&d1, secret, &mut ops);

            let arms = [
                PureIcArmR4::FrozenR3OddGraySpanningTreeIc,
                PureIcArmR4::FrozenR3FusedEvenGrayPadeBw4Ic,
                PureIcArmR4::FrozenR3Dcap3Bw4Ic,
                PureIcArmR4::LeadR4L2TwoLevelTreeDescentIc,
                PureIcArmR4::LeadR4L3BiGrayEvenPadeSgeIc,
                PureIcArmR4::LeadR4L4BiGraySgeBw8DelayedIc,
                PureIcArmR4::LeadR4L4OrderFreeUnimodSgeBw8Ic,
            ];
            for arm in arms {
                let r_arg = if arm == PureIcArmR4::LeadR4L4OrderFreeUnimodSgeBw8Ic {
                    None
                } else {
                    Some(r)
                };
                let res = solve_pure_ic_r4(&curve, &d1, &d2, r_arg, 0x2026_1616, arm);
                assert!(res.verified, "arm {} failed at p={}", arm.name(), p);
                assert_eq!(res.certified_r, Some(r));
                assert_eq!(res.recovered_d, Some(secret));
                assert!(res.fb_over_sqrt_r_x1000 < 500);
                assert_eq!(res.group_steps, 0);
            }

            let abl = benchmark_identical_matrix_la_ablation(&curve, &d1, &d2, r, 0xAB1A_0016);
            for v in &abl.variants {
                assert!(v.verified, "ablation variant {} failed at p={}", v.label, p);
                assert_eq!(v.recovered_d, Some(secret));
            }
        }
    }

    #[test]
    fn test_17_multi_target_k32_known_order_and_order_free_amortization() {
        let (curve, _order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(521, 0xA4_1732, 8).unwrap();
        let mut rng = Rng64::new(0x5210_0032);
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

        let k1 = solve_multi_target(&curve, &d1, &targets[..1], Some(r), 0x3201);
        let k32_known = solve_multi_target(&curve, &d1, &targets, Some(r), 0x3201);
        let k32_of = solve_multi_target(&curve, &d1, &targets, None, 0x3202);

        assert!(k1.all_verified && k32_known.all_verified && k32_of.all_verified);
        assert_eq!(k32_of.certified_r, Some(r));
        assert_eq!(k32_known.group_steps, 0);
        assert_eq!(k32_of.group_steps, 0);
        for i in 0..32 {
            assert_eq!(k32_known.recovered_ds[i], Some(secrets[i]));
            assert_eq!(k32_of.recovered_ds[i], Some(secrets[i]));
        }
        assert!(k32_known.total_ops.fpm() < k1.total_ops.fpm() * 4);
    }

    #[test]
    fn test_18_rung7_p16411_28bit_subgroup_zero_walk_e2e_and_order_free() {
        let (curve, _order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(16411, 0xA4_16411, 8).unwrap();
        let mut rng = Rng64::new(0x1641_1018);
        let mut ops = OpCount::ZERO;
        let raw = curve.random_divisor_uncounted(&mut rng);
        let d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
        let secret = 2 + rng.gen_range(r - 3);
        let d2 = curve.harley_scalar_mul(&d1, secret, &mut ops);

        let known = solve(&curve, &d1, &d2, Some(r), 0x1641_A401);
        assert!(known.verified);
        assert_eq!(known.recovered_d, Some(secret));
        assert_eq!(known.group_steps, 0);
        assert_eq!(known.block_width_used, 8);
        assert!(known.fb_over_sqrt_r_x1000 < 500);

        let order_free = solve(&curve, &d1, &d2, None, 0x1641_A402);
        assert!(order_free.verified);
        assert_eq!(order_free.certified_r, Some(r));
        assert_eq!(order_free.recovered_d, Some(secret));
        assert_eq!(order_free.group_steps, 0);
        assert!(order_free.fb_over_sqrt_r_x1000 < 500);
    }

    #[test]
    fn test_19_negative_controls_off_curve_non_subgroup_and_perturbed_rejected() {
        let (curve, _order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(251, 0xA4_1919, 8).unwrap();
        let mut rng = Rng64::new(0x2510_1919);
        let mut ops = OpCount::ZERO;
        let raw = curve.random_divisor_uncounted(&mut rng);
        let d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
        let d2 = curve.harley_scalar_mul(&d1, 19, &mut ops);

        // 1. Off-curve mutated v(x):
        let mut bad_div = d2;
        bad_div.v[0] = (bad_div.v[0] + 1) % curve.p;
        let neg1 = solve(&curve, &d1, &bad_div, Some(r), 0x1901);
        assert!(!neg1.verified && neg1.recovered_d.is_none());

        // 2. Identity generator rejected:
        let neg2 = solve(&curve, &DivisorG2::IDENTITY, &d2, Some(r), 0x1902);
        assert!(!neg2.verified && neg2.recovered_d.is_none());

        // 3. Perturbed relation rejected by Jacobian principal-divisor check:
        let tables = FieldTables::new_uncounted(251);
        let mut fb = FactorBase::new(&curve, 32, None, &tables, &mut ops);
        let mut inv_cache = LazyAnchorInvCache::new(251, &fb);
        let (mut rels, _) = collect_odd_gray_pellet_sieve_relations(
            &curve,
            &mut fb,
            &mut inv_cache,
            &tables,
            1,
            false,
            8,
            &mut rng,
            &mut ops,
        );
        assert!(!rels.is_empty());
        assert!(verify_z_relation_deg1_only_on_jacobian(
            &curve, &fb, None, &d1, &d2, &rels[0]
        ));
        rels[0].base_terms[0].1 += 1;
        assert!(!verify_z_relation_deg1_only_on_jacobian(
            &curve, &fb, None, &d1, &d2, &rels[0]
        ));
    }

    #[test]
    fn test_20_paired_aa_control_and_deterministic_replay_identical() {
        let (curve, _order, h, r) =
            find_general_ordinary_g2_with_prime_subgroup(1031, 0xA4_2020, 8).unwrap();
        let mut rng = Rng64::new(0x1031_2020);
        let mut ops = OpCount::ZERO;
        let raw = curve.random_divisor_uncounted(&mut rng);
        let d1 = curve.harley_scalar_mul(&raw, h, &mut ops);
        let d2 = curve.harley_scalar_mul(&d1, 419, &mut ops);

        let run1 = solve(&curve, &d1, &d2, Some(r), 0xDE7E_2026);
        let run2 = solve(&curve, &d1, &d2, Some(r), 0xDE7E_2026);
        assert!(run1.verified);
        assert_eq!(run1.recovered_d, Some(419));
        assert_eq!(run1.total_ops, run2.total_ops);
        assert_eq!(run1.seq_spmv_passes, run2.seq_spmv_passes);

        // Independent-seed paired A/A control on identical challenge:
        let aa_b = solve(&curve, &d1, &d2, Some(r), 0xDE7E_9999);
        assert!(aa_b.verified);
        assert_eq!(aa_b.recovered_d, run1.recovered_d);
    }
}

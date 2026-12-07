//! Standalone pure-Rust crate for Genus-2 (`g = 2`) point splitting and
//! hyperelliptic curve index calculus (`HECDLP`) over prime fields `F_p`.

pub mod curve;
pub mod field;
pub mod linalg;
pub mod rho;
pub mod sieve;
pub mod solver;
pub mod split;

use curve::{CurveG2, DivisorG2};
use solver::{solve_hecdlp, SolveOutcome, SolverArm};

/// Required coordinate-only HECDLP solver entrypoint:
/// takes ONLY `(curve, d1, d2, r, seed)` — never any secret scalar `d` —
/// and certifies `[d_hat] d1 == d2` on `Jac(C_2)(F_p)` before returning `Some(d_hat)`.
pub fn solve(curve: &CurveG2, d1: &DivisorG2, d2: &DivisorG2, r: u64, seed: u64) -> Option<u64> {
    let arm = if curve.zeta5_powers.is_some() && r > 5 && r % 5 == 1 {
        SolverArm::LeadG2L4Zeta5HarleyVieta
    } else {
        SolverArm::LeadG2L2HarleyBatchFull
    };
    let out: SolveOutcome = solve_hecdlp(curve, d1, d2, r, seed, arm);
    out.recovered
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::{
        find_cyclic_quintic_with_prime_subgroup, find_general_curve_with_prime_subgroup,
    };
    use crate::field::{batch_inv, fmul, FieldTables, OpCount, Rng64, TonelliShanks};
    use crate::linalg::{FactorBase, PlaceClass};
    use crate::sieve::{sieve_family_relations, SieveFamilyG2, SieveWorkspace};
    use crate::split::benchmark_point_splitting;

    fn sample_challenge(curve: &CurveG2, h: u64, r: u64, seed: u64) -> (DivisorG2, DivisorG2, u64) {
        let mut rng = Rng64::new(seed);
        let mut ops = OpCount::ZERO;
        let mut d1 = DivisorG2::IDENTITY;
        for _ in 0..64 {
            let raw = curve.random_divisor_uncounted(&mut rng);
            let cand = curve.cantor_scalar_mul(&raw, h, &mut ops);
            if !cand.is_identity() && curve.cantor_scalar_mul(&cand, r, &mut ops).is_identity() {
                d1 = cand;
                break;
            }
        }
        assert!(!d1.is_identity(), "generator of order r must exist");
        let secret_d = 2 + rng.gen_range(r - 3);
        let d2 = curve.cantor_scalar_mul(&d1, secret_d, &mut ops);
        (d1, d2, secret_d)
    }

    #[test]
    fn test_01_field_arithmetic_and_batch_inversion_cost() {
        let p = 2081u64;
        let mut rng = Rng64::new(0x1234_5678);
        let w = 32usize;
        let vals: Vec<u64> = (0..w).map(|_| 1 + rng.gen_range(p - 1)).collect();
        let mut invs = vec![0u64; w];
        let mut ops = OpCount::ZERO;
        batch_inv(p, &vals, &mut invs, &mut ops);

        assert_eq!(ops.finv, 1, "W-lane batch_inv must use exactly 1 finv");
        assert_eq!(
            ops.fmul,
            3 * (w as u64 - 1),
            "W-lane batch_inv must use exactly 3*(W-1) fmul"
        );
        let mut chk_ops = OpCount::ZERO;
        for i in 0..w {
            assert_eq!(fmul(p, vals[i], invs[i], &mut chk_ops), 1);
        }

        // Also verify zero-lane handling.
        let mut vals_z = vals.clone();
        vals_z[0] = 0;
        vals_z[15] = 0;
        vals_z[31] = 0;
        let mut invs_z = vec![99u64; w];
        batch_inv(p, &vals_z, &mut invs_z, &mut chk_ops);
        assert_eq!(invs_z[0], 0);
        assert_eq!(invs_z[15], 0);
        assert_eq!(invs_z[31], 0);
        for i in 0..w {
            if vals_z[i] != 0 {
                assert_eq!(invs_z[i], invs[i]);
            }
        }
    }

    #[test]
    fn test_02_tonelli_shanks_vs_field_tables() {
        for p in [131u64, 251, 521, 1031] {
            let mut ops = OpCount::ZERO;
            let tab = FieldTables::new_counted(p, &mut ops);
            let ts = TonelliShanks::new_counted(p, &mut ops);
            for a in 0..p {
                let leg = ts.legendre(a, &mut ops);
                assert_eq!(leg, tab.chi[a as usize]);
                if leg >= 0 {
                    let s = ts.sqrt_known_square(a, &mut ops);
                    assert_eq!(s, tab.sqrt_tab[a as usize] as u64);
                    assert_eq!((s * s) % p, a);
                }
            }
        }
    }

    #[test]
    fn test_03_certified_jacobian_order_general_and_cyclic() {
        let (c_gen, ord_g, h_g, r_g) = find_general_curve_with_prime_subgroup(131, 7, 16).unwrap();
        assert_eq!(ord_g, h_g * r_g);
        let mut ops = OpCount::ZERO;
        let mut rng = Rng64::new(99);
        for _ in 0..10 {
            let d = c_gen.random_divisor_uncounted(&mut rng);
            assert!(c_gen.cantor_scalar_mul(&d, ord_g, &mut ops).is_identity());
        }

        let (c_cyc, ord_c, h_c, r_c) = find_cyclic_quintic_with_prime_subgroup(251, 3).unwrap();
        assert_eq!(ord_c, h_c * r_c);
        assert_eq!(r_c % 5, 1);
        assert!(c_cyc.zeta5_powers.is_some());
    }

    #[test]
    fn test_04_harley_add_and_double_match_cantor_exhaustively() {
        let (curve, _, _, _) = find_general_curve_with_prime_subgroup(521, 42, 16).unwrap();
        let mut rng = Rng64::new(0xCAFE_BABE);
        let mut divs: Vec<DivisorG2> = (0..64)
            .map(|_| curve.random_divisor_uncounted(&mut rng))
            .collect();
        // Include degree-0 and degree-1 edge divisors.
        divs.push(DivisorG2::IDENTITY);
        let mut dummy = OpCount::ZERO;
        let tab = FieldTables::new_counted(curve.p, &mut dummy);
        for x in 0..curve.p {
            let y2 = curve.eval_f_uncounted(x);
            if tab.chi[y2 as usize] == 1 {
                let pt = curve
                    .point_divisor(x, tab.sqrt_tab[y2 as usize] as u64, &mut dummy)
                    .unwrap();
                divs.push(pt);
                break;
            }
        }

        let mut cantor_ops = OpCount::ZERO;
        let mut harley_ops = OpCount::ZERO;
        for a in &divs {
            let d_can = curve.cantor_add(a, a, &mut cantor_ops);
            let d_har = curve.harley_double(a, &mut harley_ops);
            assert_eq!(d_can, d_har, "Harley double mismatch on {a:?}");
            assert!(curve.is_valid_divisor(&d_har, &mut dummy));
            let neg_a = curve.negate(a, &mut dummy);
            assert!(curve.harley_add(a, &neg_a, &mut dummy).is_identity());
        }
        for i in 0..48 {
            for j in 0..48 {
                let s_can = curve.cantor_add(&divs[i], &divs[j], &mut cantor_ops);
                let s_har = curve.harley_add(&divs[i], &divs[j], &mut harley_ops);
                assert_eq!(s_can, s_har, "Harley add mismatch on pair ({i}, {j})");
            }
        }

        // Verify W=32 Montgomery batch Harley matches Cantor and achieves >2.5x lower FPM!
        let mut states_can: Vec<DivisorG2> = divs[0..32].to_vec();
        let mut states_bat: Vec<DivisorG2> = divs[0..32].to_vec();
        let jumps: Vec<DivisorG2> = divs[32..64].to_vec();
        let mut c_batch_ops = OpCount::ZERO;
        let mut h_batch_ops = OpCount::ZERO;
        for lane in 0..32 {
            states_can[lane] = curve.cantor_add(&states_can[lane], &jumps[lane], &mut c_batch_ops);
        }
        curve.harley_batch_add_inplace(&mut states_bat, &jumps, &mut h_batch_ops);
        assert_eq!(states_can, states_bat);
        assert!(
            h_batch_ops.fpm() * 2 < c_batch_ops.fpm(),
            "Harley batch FPM ({}) must beat Cantor FPM ({}) by >2x",
            h_batch_ops.fpm(),
            c_batch_ops.fpm()
        );
    }

    #[test]
    fn test_05_zeta5_automorphism_homomorphism() {
        let (curve, _, h, r) = find_cyclic_quintic_with_prime_subgroup(251, 5).unwrap();
        let (d1, d2, _) = sample_challenge(&curve, h, r, 101);
        let mut ops = OpCount::ZERO;

        // Order 5 check:
        assert_eq!(curve.apply_zeta5(&d1, 5, &mut ops), d1);
        assert_ne!(curve.apply_zeta5(&d1, 1, &mut ops), d1);

        // Homomorphism check: zeta_5(d1 + d2) == zeta_5(d1) + zeta_5(d2)
        let sum = curve.harley_add(&d1, &d2, &mut ops);
        let lhs = curve.apply_zeta5(&sum, 1, &mut ops);
        let z1 = curve.apply_zeta5(&d1, 1, &mut ops);
        let z2 = curve.apply_zeta5(&d2, 1, &mut ops);
        let rhs = curve.harley_add(&z1, &z2, &mut ops);
        assert_eq!(lhs, rhs);
        assert!(curve.is_valid_divisor(&lhs, &mut ops));
    }

    #[test]
    fn test_06_lead_g2_l1_vieta_splitting_matches_baseline() {
        let (curve, _, h, r) = find_general_curve_with_prime_subgroup(521, 11, 16).unwrap();
        let (d1, _, _) = sample_challenge(&curve, h, r, 202);
        let row = benchmark_point_splitting(&curve, &d1, 600, 999);
        assert!(row.splits_squarefree > 200);
        assert!(
            row.vieta_table_ops.fpm() * 15 < row.baseline_ops.fpm(),
            "Vieta-Table FPM ({}) should be >15x smaller than Baseline ({})",
            row.vieta_table_ops.fpm(),
            row.baseline_ops.fpm()
        );
        assert!(
            row.vieta_alg_ops.fpm() * 3 < row.baseline_ops.fpm(),
            "Vieta-Alg FPM ({}) should beat Baseline ({}) by >3x",
            row.vieta_alg_ops.fpm(),
            row.baseline_ops.fpm()
        );
    }

    #[test]
    fn test_07_lead_g2_l3_nagao_cubic_sieve_principal_divisors() {
        let (curve, _, _, r) = find_general_curve_with_prime_subgroup(131, 19, 16).unwrap();
        let mut ops = OpCount::ZERO;
        let tables = FieldTables::new_counted(curve.p, &mut ops);
        let fb = FactorBase::new_standard(&curve, r, 25, &tables, &mut ops);
        let all_abs: Vec<(u64, u64)> = fb
            .all_fb_abscissae()
            .into_iter()
            .map(|(x, y, _, _)| (x, y))
            .collect();

        let (xa, ya) = all_abs[0];
        let (xb, yb) = all_abs[1];
        let fam = SieveFamilyG2::from_two_points(&curve, xa, ya, xb, yb, &mut ops).unwrap();
        let gen_places = [
            fb.classify_point(xa, ya, &mut ops),
            fb.classify_point(xb, yb, &mut ops),
        ];
        let mut ws = SieveWorkspace::new(curve.p);
        let mut rels = Vec::new();
        sieve_family_relations(
            &fam,
            &gen_places,
            0,
            0,
            &all_abs,
            &fb,
            &tables,
            2,
            &mut ws,
            &mut rels,
            64,
            &mut ops,
        );
        assert!(!rels.is_empty());

        // Check on Jac(C_2) that for every t in 0..p where R_t splits completely, div(y - v_t) == 0!
        let p = curve.p;
        let pa = curve.point_divisor(xa, ya, &mut ops).unwrap();
        let pb = curve.point_divisor(xb, yb, &mut ops).unwrap();
        let d_uv = curve.cantor_add(&pa, &pb, &mut ops);
        let mut verified_principal = 0usize;
        for t in 0..p {
            // Evaluate R_t(x) = (f_5(x) - (v(x) + t*u(x))^2) / u(x) roots by trial on F_p:
            let mut roots_with_mult = Vec::new();
            for x in 0..p {
                let ux = (x * x + fam.u1 * x + fam.u0) % p;
                let vx = (fam.v1 * x + fam.v0) % p;
                let vt = (vx + t * ux) % p;
                // Check multiplicity of x in f_5(x) - v_t(x)^2 minus multiplicity in u(x)
                let f_val = curve.eval_f_uncounted(x);
                if (vt * vt) % p == f_val && ux != 0 {
                    roots_with_mult.push((x, vt));
                }
            }
            if roots_with_mult.len() == 3 {
                let mut sum = d_uv;
                for (rx, ry) in roots_with_mult {
                    let pt = curve.point_divisor(rx, ry, &mut ops).unwrap();
                    sum = curve.cantor_add(&sum, &pt, &mut ops);
                }
                assert!(
                    sum.is_identity(),
                    "principal divisor div(y - v_t) must sum to 0"
                );
                verified_principal += 1;
            }
        }
        assert!(verified_principal > 10);
        let _ = PlaceClass::ZeroLog;
    }

    #[test]
    fn test_08_lead_g2_l4_implicit_2core_vs_spanning_tree_fill() {
        let (curve, _, h, r) = find_general_curve_with_prime_subgroup(521, 11, 16).unwrap();
        let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 303);

        let out_tree = solve_hecdlp(
            &curve,
            &d1,
            &d2,
            r,
            777,
            SolverArm::LeadG2L3NagaoSieve2LpTree,
        );
        let out_2core = solve_hecdlp(
            &curve,
            &d1,
            &d2,
            r,
            777,
            SolverArm::LeadG2L4NagaoSieve2Lp2Core,
        );
        assert_eq!(out_tree.recovered, Some(secret_d));
        assert_eq!(out_2core.recovered, Some(secret_d));
        assert!(
            out_2core.max_row_weight <= 5,
            "Implicit 2-Core must preserve raw row weight <= 5 (got {})",
            out_2core.max_row_weight
        );
        assert!(
            out_tree.max_row_weight > out_2core.max_row_weight,
            "Spanning-Tree 2LP should exhibit path fill-in (tree max_w={} vs 2core max_w={})",
            out_tree.max_row_weight,
            out_2core.max_row_weight
        );
    }

    #[test]
    fn test_09_e2e_coordinate_only_general_quintic_all_arms() {
        let (curve, _, h, r) = find_general_curve_with_prime_subgroup(251, 21, 16).unwrap();
        let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 404);

        let arms = [
            SolverArm::BaselineRhoNeg2,
            SolverArm::BaselineIcFull,
            SolverArm::BaselineIc2LpTree,
            SolverArm::LeadG2L1VietaFull,
            SolverArm::LeadG2L2HarleyBatchFull,
            SolverArm::LeadG2L3NagaoSieve0Lp,
            SolverArm::LeadG2L3NagaoSieve2LpTree,
            SolverArm::LeadG2L4NagaoSieve2Lp2Core,
            SolverArm::LeadG2L4Walk2Lp2Core,
        ];
        for arm in arms {
            let res = solve_hecdlp(&curve, &d1, &d2, r, 20261204, arm);
            assert!(res.verified, "arm {} failed verification", arm.name());
            assert_eq!(
                res.recovered,
                Some(secret_d),
                "arm {} recovered wrong scalar",
                arm.name()
            );
            assert!(res.total_ops.fpm() > 0);
        }
    }

    #[test]
    fn test_10_e2e_coordinate_only_cyclic_zeta5_all_arms() {
        let (curve, _, h, r) = find_cyclic_quintic_with_prime_subgroup(251, 9).unwrap();
        let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 505);

        let unfolded = solve_hecdlp(
            &curve,
            &d1,
            &d2,
            r,
            8888,
            SolverArm::LeadG2L2HarleyBatchFull,
        );
        let z5_walk = solve_hecdlp(
            &curve,
            &d1,
            &d2,
            r,
            8888,
            SolverArm::LeadG2L4Zeta5HarleyVieta,
        );
        let z5_sieve = solve_hecdlp(
            &curve,
            &d1,
            &d2,
            r,
            8888,
            SolverArm::LeadG2L4Zeta5NagaoSieve,
        );
        let rho_auto = solve_hecdlp(&curve, &d1, &d2, r, 8888, SolverArm::BaselineRhoAuto10);

        assert_eq!(unfolded.recovered, Some(secret_d));
        assert_eq!(z5_walk.recovered, Some(secret_d));
        assert_eq!(z5_sieve.recovered, Some(secret_d));
        assert_eq!(rho_auto.recovered, Some(secret_d));
        assert!(
            z5_walk.fb_cols * 5 <= unfolded.fb_cols + 5,
            "zeta_5 folding must shrink FB columns ~5x ({} vs {})",
            z5_walk.fb_cols,
            unfolded.fb_cols
        );
    }

    #[test]
    fn test_11_negative_control_off_curve_divisor_rejected() {
        let (curve, _, h, r) = find_general_curve_with_prime_subgroup(131, 7, 16).unwrap();
        let (d1, mut d2_bad, _) = sample_challenge(&curve, h, r, 606);
        d2_bad.v[0] = (d2_bad.v[0] + 1) % curve.p;

        for arm in [
            SolverArm::BaselineRhoNeg2,
            SolverArm::BaselineIcFull,
            SolverArm::LeadG2L2HarleyBatchFull,
            SolverArm::LeadG2L3NagaoSieve0Lp,
        ] {
            let res = solve_hecdlp(&curve, &d1, &d2_bad, r, 1234, arm);
            assert_eq!(res.recovered, None, "off-curve target must be rejected");
            assert!(!res.verified);
        }
    }

    #[test]
    fn test_12_negative_control_non_subgroup_torsion_rejected() {
        // Find a curve at p = 131 with non-trivial cofactor h > 1 so Jac(C_2) \ Jac(C_2)[r] != empty.
        let mut found = None;
        for seed in 1..200u64 {
            if let Ok((c, ord, h, r)) = find_general_curve_with_prime_subgroup(131, seed, 32) {
                if h > 1 {
                    found = Some((c, ord, h, r));
                    break;
                }
            }
        }
        let (curve, _ord, h, r) = found.expect("curve with cofactor h > 1 exists");
        let (d1, d2, _) = sample_challenge(&curve, h, r, 707);

        let mut rng = Rng64::new(9090);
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
            SolverArm::BaselineRhoNeg2,
            SolverArm::BaselineIcFull,
            SolverArm::LeadG2L2HarleyBatchFull,
            SolverArm::LeadG2L3NagaoSieve0Lp,
        ] {
            let res = solve_hecdlp(&curve, &d1, &d2_coset, r, 5555, arm);
            assert_eq!(
                res.recovered, None,
                "non-subgroup target [r]d2 != 0 must be cleanly rejected"
            );
            assert!(!res.verified);
        }
    }

    #[test]
    fn test_13_trivial_boundary_targets_zero_and_one() {
        let (curve, _, h, r) = find_general_curve_with_prime_subgroup(131, 7, 16).unwrap();
        let (d1, _, _) = sample_challenge(&curve, h, r, 808);
        for arm in [
            SolverArm::BaselineRhoNeg2,
            SolverArm::LeadG2L2HarleyBatchFull,
            SolverArm::LeadG2L3NagaoSieve0Lp,
        ] {
            let r0 = solve_hecdlp(&curve, &d1, &DivisorG2::IDENTITY, r, 11, arm);
            assert_eq!(r0.recovered, Some(0));
            let r1 = solve_hecdlp(&curve, &d1, &d1, r, 11, arm);
            assert_eq!(r1.recovered, Some(1));
        }
    }

    #[test]
    fn test_14_aa_control_paired_consistency() {
        let (curve, _, h, r) = find_general_curve_with_prime_subgroup(251, 21, 16).unwrap();
        let mut sum_a = 0f64;
        let mut sum_b = 0f64;
        for s in 0..6u64 {
            let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 1000 + s);
            let run_a = solve_hecdlp(
                &curve,
                &d1,
                &d2,
                r,
                50_000 + s,
                SolverArm::LeadG2L2HarleyBatchFull,
            );
            let run_b = solve_hecdlp(
                &curve,
                &d1,
                &d2,
                r,
                60_000 + s,
                SolverArm::LeadG2L2HarleyBatchFull,
            );
            assert_eq!(run_a.recovered, Some(secret_d));
            assert_eq!(run_b.recovered, Some(secret_d));
            sum_a += run_a.total_ops.fpm() as f64;
            sum_b += run_b.total_ops.fpm() as f64;
        }
        let ratio = sum_a / sum_b;
        assert!(
            (0.70..=1.40).contains(&ratio),
            "A/A control ratio {ratio:.3} out of expected statistical band"
        );
    }

    #[test]
    fn test_15_deterministic_bitwise_replay() {
        let (curve, _, h, r) = find_cyclic_quintic_with_prime_subgroup(251, 9).unwrap();
        let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 909);

        for arm in [
            SolverArm::BaselineRhoAuto10,
            SolverArm::BaselineIcFull,
            SolverArm::LeadG2L4Zeta5HarleyVieta,
            SolverArm::LeadG2L4Zeta5NagaoSieve,
        ] {
            let r1 = solve_hecdlp(&curve, &d1, &d2, r, 424242, arm);
            let r2 = solve_hecdlp(&curve, &d1, &d2, r, 424242, arm);
            assert_eq!(r1.recovered, Some(secret_d));
            assert_eq!(r1.recovered, r2.recovered);
            assert_eq!(r1.walk_steps, r2.walk_steps);
            assert_eq!(r1.relations, r2.relations);
            assert_eq!(r1.matrix_nnz, r2.matrix_nnz);
            assert_eq!(r1.total_ops, r2.total_ops);
        }
    }

    #[test]
    fn test_16_no_secret_in_public_solve_signature() {
        let (curve, _, h, r) = find_cyclic_quintic_with_prime_subgroup(131, 3).unwrap();
        let (d1, d2, secret_d) = sample_challenge(&curve, h, r, 1616);
        let d_hat = solve(&curve, &d1, &d2, r, 2026);
        assert_eq!(d_hat, Some(secret_d));
    }
}

#![forbid(unsafe_code)]
#![allow(clippy::needless_range_loop, clippy::type_complexity)]

//! Zero-dependency pure-Rust Binary Koblitz Curve Pure Index Calculus engine across Tracks K1-K5:
//! - Strictly ordinary binary Koblitz curves `E_a / F_{2^n}: y^2 + x*y = x^3 + a*x^2 + 1`
//!   (`a in {0, 1}`, `j(E_a) = 1 != 0, 1728 mod 2`, non-anomalous, MOV `k > 12`, `4*|B|^2 < r`);
//! - Strictly pure algebraic index calculus only (zero non-IC or group-walk subroutines anywhere).

pub mod boolean_f4;
pub mod gf2n;
pub mod koblitz;
pub mod linalg;
pub mod solver;

#[cfg(test)]
mod tests {
    use crate::boolean_f4::{
        audit_ecc2k130_onb_vs_poly_density, solve_boolean_macaulay, PolyGf2nElem,
        PrecomputedTargetFreeBasis,
    };
    use crate::gf2n::{FieldCost, Gf2n, OnbType2};
    use crate::koblitz::{EligibilityError, KoblitzCurve, KoblitzPoint};
    use crate::linalg::{orbit_terms_to_mod_row, DelayedCsrMod, LaCost};
    use crate::solver::{
        solve_koblitz_order_free_crt, solve_koblitz_pure_ic, FactorBasePolicy, KoblitzSolveConfig,
    };

    #[test]
    fn test_01_gf2n_irreducibility_trace_and_half_trace() {
        for &n in &[7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 53] {
            let f = Gf2n::new(n);
            assert!(
                f.is_irreducible_prime_degree(),
                "mod_poly for n={n} not irreducible"
            );
            let mut cost = FieldCost::default();
            for x in [1u64, 2, 3, 5, 7, 19, (1u64 << (n - 1)) | 3] {
                let x = x & f.mask;
                let inv = f.inv(x, &mut cost);
                assert_eq!(f.mul_raw(x, inv), 1);
                let sq = f.sqr_raw(x);
                assert_eq!(f.sqrt_raw(sq), x);
                let tr = f.trace(x);
                assert_eq!(f.trace(sq), tr);
                if tr == 0 {
                    let z = f.solve_artin_schreier(x, &mut cost).unwrap();
                    assert_eq!(f.sqr_raw(z) ^ z, x);
                } else {
                    assert!(f.solve_artin_schreier(x, &mut cost).is_none());
                }
            }
        }
    }

    #[test]
    fn test_02_onb_type2_isomorphism_and_cyclic_squaring() {
        for &n in &[11usize, 23, 29, 41, 53] {
            assert!(OnbType2::exists(n));
            let f = Gf2n::new(n);
            let onb = OnbType2::new(n);
            assert_eq!(onb.mul_pairs.len(), 2 * n - 1);
            // Verify field isomorphism across test pairs:
            let samples = [1u64, 2, 5, 13, 73, (1u64 << (n - 1)) ^ 0x55 & f.mask];
            for &x_p in &samples {
                let x_o = onb.poly_to_onb(x_p);
                assert_eq!(onb.onb_to_poly(x_o), x_p);
                assert_eq!(onb.trace_u64(x_o), f.trace(x_p));
                // Verify 0-gate cyclic rotation squaring matches polynomial squaring!
                assert_eq!(onb.onb_to_poly(onb.sqr_u64(x_o)), f.sqr_raw(x_p));
                for &y_p in &samples {
                    let y_o = onb.poly_to_onb(y_p);
                    assert_eq!(onb.onb_to_poly(onb.mul_u64(x_o, y_o)), f.mul_raw(x_p, y_p));
                }
            }
        }
        // Also certify Type-II ONB existence & exact complexity 2*131 - 1 = 261 at ECC2K-130 (n = 131)!
        assert!(OnbType2::exists(131));
        let onb131 = OnbType2::new(131);
        assert_eq!(onb131.mul_pairs.len(), 261);
    }

    #[test]
    fn test_03_koblitz_2e_coset_trace_theorem_and_frobenius_eigenvalue() {
        // Test all ordinary high-MOV Koblitz curves (note: E_0/F_{2^11} has r = 23 | 2^11 - 1,
        // i.e., MOV embedding degree k = 1, so it is properly rejected in test_09!).
        let pairs: &[(usize, u64)] = &[
            (11, 1),
            (13, 0),
            (17, 1),
            (19, 0),
            (19, 1),
            (23, 0),
            (23, 1),
        ];
        for &(n, a) in pairs {
            let curve = KoblitzCurve::new(n, a).unwrap();
            let g = curve.subgroup_generator();
            let mut cost = FieldCost::default();
            // Verify tau(G) == [lambda_tau] G and lambda^2 - mu*lambda + 2 == 0 mod r!
            assert_eq!(
                curve.frobenius(g, 1),
                curve.scalar_mul(g, curve.lambda_tau, &mut cost)
            );
            // Verify exact 2E-coset trace theorem: EVERY point 2Q != O has Tr(x(2Q)) == a!
            let mut cur = g;
            for _ in 0..32 {
                let dbl = curve.add(cur, cur, &mut cost);
                if let KoblitzPoint::Affine { x, .. } = dbl {
                    if x != 0 {
                        assert_eq!(
                            curve.field.trace(x),
                            a,
                            "2E-coset trace theorem failed for n={n}, a={a}"
                        );
                    }
                }
                cur = curve.add(cur, g, &mut cost);
            }
        }
    }

    #[test]
    fn test_04_exact_char2_semaev_s3_s4_sym_and_s5() {
        let curve = KoblitzCurve::new(17, 1).unwrap();
        let g = curve.subgroup_generator();
        let mut cost = FieldCost::default();
        let mut pts = Vec::new();
        let mut cur = g;
        for _ in 0..10 {
            pts.push(cur);
            cur = curve.add(cur, g, &mut cost);
        }
        // Test S_3(x1, x2, x3) == 0 on P1 + P2 + P3 = O!
        let p1 = pts[1];
        let p2 = pts[2];
        let p3 = curve.neg(curve.add(p1, p2, &mut cost));
        let (x1, x2, x3) = match (p1, p2, p3) {
            (
                KoblitzPoint::Affine { x: a, .. },
                KoblitzPoint::Affine { x: b, .. },
                KoblitzPoint::Affine { x: c, .. },
            ) => (a, b, c),
            _ => panic!("unexpected infinity"),
        };
        assert_eq!(curve.semaev_s3(x1, x2, x3), 0);
        // Verify algebraic half-trace solver recovers `x3` with 0 curve ops!
        let (r_a, r_b) = curve.solve_s3_x3_algebraic(x1, x2, &mut cost).unwrap();
        assert!(r_a == x3 || r_b == x3);

        // Test S_4 and our E_2-free 5-term symmetric S_4 identity!
        let p4 = curve.neg(curve.add(curve.add(pts[0], pts[1], &mut cost), pts[3], &mut cost));
        let (y1, y2, y3, y4) = match (pts[0], pts[1], pts[3], p4) {
            (
                KoblitzPoint::Affine { x: a, .. },
                KoblitzPoint::Affine { x: b, .. },
                KoblitzPoint::Affine { x: c, .. },
                KoblitzPoint::Affine { x: d, .. },
            ) => (a, b, c, d),
            _ => panic!("unexpected infinity"),
        };
        assert_eq!(curve.semaev_s4(y1, y2, y3, y4), 0);
        let f = &curve.field;
        let e1 = y1 ^ y2 ^ y3;
        let e2 = f.mul_raw(y1, y2) ^ f.mul_raw(y1, y3) ^ f.mul_raw(y2, y3);
        let e3 = f.mul_raw(f.mul_raw(y1, y2), y3);
        assert_eq!(curve.semaev_s4_from_sym(e1, e2, e3, y4), 0);
        // Verify exact identity S_4_sym == S_4 even on NON-vanishing arbitrary tuples!
        for k in 1..6 {
            let KoblitzPoint::Affine { x: z4, .. } = pts[k] else {
                continue;
            };
            assert_eq!(
                curve.semaev_s4(y1, y2, y3, z4),
                curve.semaev_s4_from_sym(e1, e2, e3, z4)
            );
        }

        // Test exact S_5(x1, x2, x3, x4, x5) == 0 on P1 + P2 + P3 + P4 + P5 = O!
        let sum4 = curve.add(
            curve.add(pts[0], pts[1], &mut cost),
            curve.add(pts[3], pts[4], &mut cost),
            &mut cost,
        );
        let p5 = curve.neg(sum4);
        let (z1, z2, z3, z4, z5) = match (pts[0], pts[1], pts[3], pts[4], p5) {
            (
                KoblitzPoint::Affine { x: a, .. },
                KoblitzPoint::Affine { x: b, .. },
                KoblitzPoint::Affine { x: c, .. },
                KoblitzPoint::Affine { x: d, .. },
                KoblitzPoint::Affine { x: e, .. },
            ) => (a, b, c, d, e),
            _ => panic!("unexpected infinity"),
        };
        assert_eq!(curve.semaev_s5(z1, z2, z3, z4, z5), 0);
    }

    #[test]
    fn test_05_boolean_macaulay_and_target_free_reuse() {
        let curve = KoblitzCurve::new(11, 1).unwrap();
        let f = &curve.field;
        // Use asymmetric subspaces V1 = span{1, z, z^2} and V2 = span{z^3, z^4, z^5} so the
        // planted S_3(x1, x2, x_R) = 0 solution is strictly unique (no (x1, x2) <-> (x2, x1) swap)!
        let basis_v1: Vec<u64> = (0..3).map(|i| 1u64 << i).collect();
        let basis_v2: Vec<u64> = (3..6).map(|i| 1u64 << i).collect();
        let x1_sym = PolyGf2nElem::from_subspace(&basis_v1, 0, f.n);
        let x2_sym = PolyGf2nElem::from_subspace(&basis_v2, 3, f.n);
        let mut cost = FieldCost::default();
        let mut found = None;
        'pick: for x1_mask in 1u64..8 {
            for x2_mask in 1u64..8 {
                let x1_c = x1_mask;
                let x2_c = x2_mask << 3;
                if let Some((xr_c, _)) = curve.solve_s3_x3_algebraic(x1_c, x2_c, &mut cost) {
                    found = Some((x1_c, x2_c, xr_c));
                    break 'pick;
                }
            }
        }
        let (x1_val, x2_val, xr) = found.unwrap();
        let xr_const = PolyGf2nElem::from_const(xr, f.n);
        let eqs = PolyGf2nElem::semaev_s3(&x1_sym, &x2_sym, &xr_const, f, None).coords;
        let rep = solve_boolean_macaulay(&eqs, 6, 4);
        assert_eq!(rep.status, "SOLVED_UNIQUE");
        let sol = rep.solution.unwrap();
        let rec_x1 = sol & 7;
        let rec_x2 = ((sol >> 3) & 7) << 3;
        assert_eq!(rec_x1, x1_val);
        assert_eq!(rec_x2, x2_val);
        assert_eq!(curve.semaev_s3(rec_x1, rec_x2, xr), 0);

        // Verify target-free precomputation reuse on chained S_3!
        let u_sym = PolyGf2nElem::from_subspace(&basis_v1, 6, f.n);
        let free_eqs = PolyGf2nElem::semaev_s3(&x1_sym, &x2_sym, &u_sym, f, None).coords;
        let pre = PrecomputedTargetFreeBasis::build(&free_eqs, 9, 3);
        assert!(!pre.reduced_free_polys.is_empty());
    }

    #[test]
    fn test_06_ecc2k130_onb_vs_poly_density_audit() {
        let rep = audit_ecc2k130_onb_vs_poly_density(33);
        assert_eq!(rep.n, 131);
        assert_eq!(rep.ell, 33);
        assert_eq!(rep.onb_mul_complexity, 261);
        assert!(rep.poly_total_quad_terms > 0);
        assert!(rep.onb_total_quad_terms > 0);
    }

    #[test]
    fn test_07_delayed_csr_sign_split_parity() {
        let r = 1_048_583u64;
        let lambda_pows = [1u64, 12345, 67890, 111111];
        let rows = vec![
            orbit_terms_to_mod_row(&[(0, 0, 1), (1, 0, -1), (2, 1, 1)], &lambda_pows, r),
            orbit_terms_to_mod_row(&[(0, 0, -1), (1, 2, 1), (3, 0, 1)], &lambda_pows, r),
        ];
        let csr = DelayedCsrMod::from_rows(&rows, 4, r);
        let x = [42u64, 999, 123_456, 777_777];
        let mut cost = LaCost::default();
        let got = csr.spmv_delayed(&x, r, &mut cost);
        for (ri, row) in rows.iter().enumerate() {
            let mut exp = 0u128;
            for &(c, w) in &row.entries {
                exp = (exp + (w as u128) * (x[c] as u128)) % (r as u128);
            }
            assert_eq!(got[ri], exp as u64);
        }
    }

    #[test]
    fn test_08_zero_walk_koblitz_pure_ic_known_order_and_order_free() {
        assert_eq!(
            KoblitzCurve::new(11, 0).unwrap_err(),
            EligibilityError::LowMovEmbeddingDegree(1)
        );
        assert_eq!(
            KoblitzCurve::new(13, 1).unwrap_err(),
            EligibilityError::LowMovEmbeddingDegree(3)
        );
        let curve = KoblitzCurve::new(19, 1).unwrap();
        let g = curve.subgroup_generator();
        let mut cost = FieldCost::default();
        let d_secret = 123_457u64 % curve.prime_order;
        let q = curve.scalar_mul(g, d_secret, &mut cost);

        let cfg = KoblitzSolveConfig {
            arm_name: "Test-Trace2E-OrbitFolded-SGE-BW4".to_string(),
            fb_policy: FactorBasePolicy::Trace2ECoset,
            target_orbits: 6,
            fold_frobenius_orbits: true,
            use_sge: true,
            block_size: 4,
            use_1lp: true,
            seed: 42,
        };
        let rec = solve_koblitz_pure_ic(&curve, g, &[q], &cfg);
        assert!(rec.all_verified);
        assert_eq!(rec.descent_walk_steps, 0);
        assert_eq!(rec.recovered_dlogs, vec![d_secret]);

        // Order-Free (`r = None`) CRT test!
        let rec_of = solve_koblitz_order_free_crt(&curve, g, &[q], 6, 99);
        assert!(rec_of.all_verified);
        assert_eq!(rec_of.descent_walk_steps, 0);
        assert_eq!(rec_of.recovered_order_opt, Some(curve.prime_order));
        assert_eq!(rec_of.recovered_dlogs, vec![d_secret]);
    }

    #[test]
    fn test_09_negative_eligibility_controls() {
        assert_eq!(
            KoblitzCurve::new_checked(19, 1, 0).unwrap_err(),
            EligibilityError::SingularZeroB
        );
        assert_eq!(
            KoblitzCurve::assert_ordinary_nonzero_j(0, 1).unwrap_err(),
            EligibilityError::SupersingularZeroJ
        );
        assert_eq!(
            KoblitzCurve::new(11, 0).unwrap_err(),
            EligibilityError::LowMovEmbeddingDegree(1)
        );
        assert_eq!(
            KoblitzCurve::new(13, 1).unwrap_err(),
            EligibilityError::LowMovEmbeddingDegree(3)
        );
        let curve = KoblitzCurve::new(19, 1).unwrap();
        assert!(matches!(
            curve.assert_sub_sqrt_factor_base(1000),
            Err(EligibilityError::OversizedFactorBase { .. })
        ));
    }
}

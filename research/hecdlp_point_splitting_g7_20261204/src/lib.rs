//! Pure-Rust Genus-7 (`g = 7`) hyperelliptic curve divisor splitting and Jacobian index calculus.
//!
//! All solvers take strictly public curve parameters, Mumford coordinates `(d1, d2)`,
//! prime subgroup order `r`, and PRNG `seed`, and verify `[d_hat] d1 == d2` on `Jac(C_7)(F_p)`.

pub mod curve;
pub mod field;
pub mod linalg;
pub mod poly;
pub mod solvers;
pub mod splitting;

#[cfg(test)]
mod tests {
    use crate::curve::{
        general_curve_order_small_p, generate_subgroup_basis, jacobi_sum_order_x15_plus_a,
        sample_random_divisor, select_canonical_rung, Curve7, Divisor7,
    };
    use crate::field::{
        add_mod_u128, fp_batch_inv, fp_inv, fp_pow, mul_mod_u128, FieldTables, OpCounter, Rng64,
        U256,
    };
    use crate::linalg::{
        prune_2core, solve_dense_gaussian_mod_r, solve_implicit_2core_wiedemann,
        solve_tree_eliminated_wiedemann, LpRelation,
    };
    use crate::poly::Poly;
    use crate::solvers::{solve, SolverMethod};
    use crate::splitting::{
        canonicalize_irreducible_quad, split_two_quadratics_frobenius, FactorBase7, Zeta15FoldTable,
    };

    #[test]
    fn test_01_field_batch_inv_and_u256() {
        let p = 271u64;
        let mut ops = OpCounter::new();
        let orig = vec![0u64, 1, 7, 42, 0, 199, 270, 13];
        let mut vals = orig.clone();
        let mut buf = Vec::new();
        fp_batch_inv(p, &mut vals, &mut buf, &mut ops);
        assert_eq!(
            ops.finv, 1,
            "Montgomery batch inversion uses exactly 1 finv"
        );
        let nz = orig.iter().filter(|&&v| v != 0).count() as u64;
        assert_eq!(ops.fmul, 3 * (nz - 1));
        for (&a, &inv) in orig.iter().zip(vals.iter()) {
            if a == 0 {
                assert_eq!(inv, 0);
            } else {
                assert_eq!((a * inv) % p, 1);
            }
        }
        let mut big = U256::from_u128(107_616_802_724_142_871u128);
        assert_eq!(big.to_string(), "107616802724142871");
        big = big.mul_u128(1_000_000_000_000u128);
        assert_eq!(big.to_string(), "107616802724142871000000000000");
        assert!(big.to_u128().is_some());
    }

    #[test]
    fn test_02_poly_pellet_disc_chi2_exact() {
        for &p in &[31u64, 61u64] {
            let mut ops = OpCounter::new();
            let tables = FieldTables::build(p, &mut ops);
            let mut rng = Rng64::new(0x1002 ^ p);
            for _ in 0..150 {
                let mut coeffs = [0u64; 8];
                for c in coeffs.iter_mut().take(7) {
                    *c = rng.gen_range_u64(p);
                }
                coeffs[7] = 1;
                let u = Poly::from_slice(&coeffs, p);
                let pellet = u.pellet_disc_chi2(p, &tables.chi2, &mut ops);
                let sqfree = u.is_squarefree(p, &mut ops);
                if !sqfree {
                    assert_eq!(
                        pellet, 0,
                        "non-squarefree polynomial must have chi2(disc) == 0"
                    );
                    continue;
                }
                // Count exact number of distinct irreducible factors `k` via Frobenius degree steps d = 1..=7.
                let mut rem = u;
                let mut h = Poly::x_poly();
                let xp = u.x_pow_p_mod(p, &mut ops);
                let mut k_factors = 0usize;
                for deg_f in 1..=7usize {
                    if rem.deg() <= 0 {
                        break;
                    }
                    h = if deg_f == 1 {
                        xp.rem(&rem, p, &mut ops)
                    } else {
                        Poly::compose_mod(&h, &xp, &rem, p, &mut ops)
                    };
                    let g = rem.gcd(&h.sub(&Poly::x_poly(), p, &mut ops), p, &mut ops);
                    let gd = g.deg() as usize;
                    if gd > 0 {
                        assert_eq!(gd % deg_f, 0);
                        k_factors += gd / deg_f;
                        rem = rem.div_exact(&g, p, &mut ops);
                    }
                }
                let expected: i8 = if (7 - k_factors).is_multiple_of(2) {
                    1
                } else {
                    -1
                };
                assert_eq!(pellet, expected, "Pellet parity mismatch for k={k_factors}");
            }
        }
    }

    #[test]
    fn test_03_brent_kung_compose_and_frobenius_quad2_split() {
        let p = 61u64;
        let mut ops = OpCounter::new();
        let tables = FieldTables::build(p, &mut ops);
        let inv2 = fp_inv(p, 2, &mut ops);

        // Collect 3 irreducible quadratics for each `q1 in 0..4` to exercise BOTH same-trace and diff-trace branches!
        let mut irreds = Vec::new();
        for q1 in 0..4u64 {
            let mut per_q1 = 0usize;
            for q0 in 1..p {
                let disc = (q1 * q1 + p - (4 * q0) % p) % p;
                if tables.chi2[disc as usize] == -1 {
                    irreds.push(Poly::from_slice(&[q0, q1, 1], p));
                    per_q1 += 1;
                    if per_q1 >= 3 {
                        break;
                    }
                }
            }
        }
        // Test 30 distinct pairs (both same-trace and different-trace).
        let mut tested_same_trace = 0usize;
        let mut tested_diff_trace = 0usize;
        for i in 0..10 {
            for j in (i + 1)..10 {
                let qa = irreds[i];
                let qb = irreds[j];
                let w4 = qa.mul(&qb, p, &mut ops);
                let h1 = w4.x_pow_p_mod(p, &mut ops);
                let h2 = Poly::compose_mod(&h1, &h1, &w4, p, &mut ops);
                assert_eq!(h2, Poly::x_poly(), "x^(p^2) == x mod (Q_a * Q_b)");

                let (s1, s2) = split_two_quadratics_frobenius(&w4, &h1, inv2, p, &tables, &mut ops)
                    .expect("deterministic Frobenius trace/norm split must succeed");
                assert!((s1 == qa && s2 == qb) || (s1 == qb && s2 == qa));
                if qa.c[1] == qb.c[1] {
                    tested_same_trace += 1;
                } else {
                    tested_diff_trace += 1;
                }
            }
        }
        assert!(tested_same_trace > 0 && tested_diff_trace > 0);
    }

    #[test]
    fn test_04_cantor_group_axioms_general_and_kummer() {
        let curves = [
            Curve7::kummer_x15_plus_a(31, 9),
            Curve7::dense_shifted_kummer(31, 9, 5),
        ];
        let mut rng = Rng64::new(0x1004);
        let mut ops = OpCounter::new();
        for curve in &curves {
            let id = Divisor7::identity(curve.p);
            let a = sample_random_divisor(curve, &mut rng, &mut ops);
            let b = sample_random_divisor(curve, &mut rng, &mut ops);
            let c = sample_random_divisor(curve, &mut rng, &mut ops);
            assert!(a.is_valid(curve, &mut ops));
            assert!(b.is_valid(curve, &mut ops));
            assert!(c.is_valid(curve, &mut ops));
            // Commutativity & associativity
            assert_eq!(a.add(&b, curve, &mut ops), b.add(&a, curve, &mut ops));
            let lhs = a.add(&b, curve, &mut ops).add(&c, curve, &mut ops);
            let rhs = a.add(&b.add(&c, curve, &mut ops), curve, &mut ops);
            assert_eq!(lhs, rhs);
            // Inverse & doubling
            assert_eq!(a.add(&a.neg(curve.p, &mut ops), curve, &mut ops), id);
            assert_eq!(a.add(&a, curve, &mut ops), a.double(curve, &mut ops));
            // Scalar distributivity: [19]a == [7]a + [12]a and u128 == U256
            let s19 = a.scalar_mul_u128(19, curve, &mut ops);
            let s19_u256 = a.scalar_mul_u256(&U256::from_u64(19), curve, &mut ops);
            assert_eq!(s19, s19_u256);
            let s7 = a.scalar_mul_u128(7, curve, &mut ops);
            let s12 = a.scalar_mul_u128(12, curve, &mut ops);
            assert_eq!(s19, s7.add(&s12, curve, &mut ops));
        }
    }

    #[test]
    fn test_05_jacobi_sum_exact_order_all_six_rungs() {
        let primes = [31u64, 61, 151, 181, 211, 271];
        let mut rng = Rng64::new(0x1005);
        let mut ops = OpCounter::new();
        for &p in &primes {
            let rung = select_canonical_rung(p);
            assert_eq!(
                rung.order.l3 * rung.order.l5 * rung.order.l15,
                rung.order.jac_order_u128
            );
            // Cross-check `#C(F_p)` against brute-force affine square count.
            let mut brute_pts = 1u64; // point at infinity
            for x in 0..p {
                let fx = (fp_pow(p, x, 15, &mut ops) + rung.a) % p;
                if fx == 0 {
                    brute_pts += 1;
                } else if fp_pow(p, fx, (p - 1) / 2, &mut ops) == 1 {
                    brute_pts += 2;
                }
            }
            assert_eq!(brute_pts, rung.order.curve_points_fp);

            // Verify `[#J(C_7)(F_p)] D == 0` on 4 random degree-7 divisors (both u128 & U256!).
            let id = Divisor7::identity(p);
            for _ in 0..4 {
                let d = sample_random_divisor(&rung.curve, &mut rng, &mut ops);
                let killed = d.scalar_mul_u256(&rung.order.jac_order_u256, &rung.curve, &mut ops);
                assert_eq!(
                    killed, id,
                    "Jacobi-sum order failed to annihilate random divisor at p={p}"
                );
            }
        }
    }

    #[test]
    fn test_06_general_non_diagonal_curve_zeta_order() {
        // Truly non-isotrivial curve `y^2 = x^{15} + x^3 + x + 1` over `F_5` (trivial automorphism group {+-1}).
        let mut coeffs = [0u64; 16];
        coeffs[0] = 1;
        coeffs[1] = 1;
        coeffs[3] = 1;
        coeffs[15] = 1;
        let curve = Curve7::from_coeffs(5, &coeffs).expect("smooth general genus-7 curve over F_5");
        assert!(curve.kummer_a.is_none());
        let order = general_curve_order_small_p(&curve);
        assert!(
            order > 10_000,
            "genus-7 Jacobian over F_5 has order ~5^7 = 78125"
        );

        let mut rng = Rng64::new(0x1006);
        let mut ops = OpCounter::new();
        let id = Divisor7::identity(5);
        for _ in 0..10 {
            let d = sample_random_divisor(&curve, &mut rng, &mut ops);
            assert_eq!(d.scalar_mul_u128(order, &curve, &mut ops), id);
        }
    }

    #[test]
    fn test_07_zeta15_automorphism_homomorphism_and_quad_folding() {
        let rung = select_canonical_rung(61);
        let mut ops = OpCounter::new();
        let tables = FieldTables::build(61, &mut ops);
        let fb = FactorBase7::build(&rung.curve, &tables, &mut ops);
        let d1 = generate_subgroup_basis(&rung.curve, rung.order.jac_order_u128, rung.r, 0x7001);
        let fold = Zeta15FoldTable::build(&rung.curve, &fb, &tables, &d1, rung.r, &mut ops)
            .expect("Kummer curve over p=61 has zeta_15 automorphism");

        // Verify sigma(D_1) == [lambda] D_1 and sigma is a group homomorphism.
        let s_d1 = d1.apply_zeta15(1, &fold.zeta_pows, &fold.zeta_inv_pows, 61, &mut ops);
        assert_eq!(s_d1, d1.scalar_mul_u128(fold.lambda, &rung.curve, &mut ops));
        let d2 = d1.scalar_mul_u128(12345 % rung.r, &rung.curve, &mut ops);
        let lhs = d1.add(&d2, &rung.curve, &mut ops).apply_zeta15(
            4,
            &fold.zeta_pows,
            &fold.zeta_inv_pows,
            61,
            &mut ops,
        );
        let rhs = d1
            .apply_zeta15(4, &fold.zeta_pows, &fold.zeta_inv_pows, 61, &mut ops)
            .add(
                &d2.apply_zeta15(4, &fold.zeta_pows, &fold.zeta_inv_pows, 61, &mut ops),
                &rung.curve,
                &mut ops,
            );
        assert_eq!(lhs, rhs);

        // Verify quadratic folding maps `sigma^k([Q_2, V])` to the exact same orbit key with `lambda^k` ratio!
        let mut rng = Rng64::new(0x1007);
        let mut checked_quad = false;
        let mut walk = d1;
        for _ in 0..1000 {
            walk = walk.add(&d2, &rung.curve, &mut ops);
            if let Some(dec) = crate::splitting::try_split_divisor(
                &walk,
                crate::splitting::SplitMode::Quad1Lp,
                &fb,
                &tables,
                &mut rng,
                &mut ops,
            ) {
                if let Some(qh) = dec.quad_hits.first() {
                    if qh.sign == 0 {
                        continue;
                    }
                    let q2_poly = Poly::from_slice(&[qh.q0, qh.q1, 1], 61);
                    let v_mod = walk.v.rem(&q2_poly, 61, &mut ops);
                    let q_div = Divisor7 {
                        u: q2_poly,
                        v: v_mod,
                    };
                    let (rep0, w0) = fold.fold_quad_hit(qh, &walk.v, &mut ops).unwrap();

                    let img_div =
                        q_div.apply_zeta15(3, &fold.zeta_pows, &fold.zeta_inv_pows, 61, &mut ops);
                    let qh_img = canonicalize_irreducible_quad(
                        &img_div.u, &img_div.v, 61, &tables, &mut ops,
                    )
                    .unwrap();
                    let (rep3, w3) = fold.fold_quad_hit(&qh_img, &img_div.v, &mut ops).unwrap();
                    assert_eq!(
                        rep0, rep3,
                        "sigma^3(Q_2) must land in same orbit representative"
                    );
                    assert_eq!(
                        w3,
                        mul_mod_u128(w0, fold.lambda_pows[3], rung.r),
                        "folded quadratic weight must scale by lambda^3 mod r"
                    );
                    checked_quad = true;
                    break;
                }
            }
        }
        assert!(
            checked_quad,
            "should verify at least one quadratic orbit fold"
        );
    }

    #[test]
    fn test_08_sparse_wiedemann_and_2core_equivalence() {
        let r = 1_000_003u128;
        let num_fb = 8usize;
        let true_fb = [11u128, 29, 47, 83, 101, 211, 509, 991];
        let true_lp = [(100u64, 7001u128), (200u64, 8009u128), (300u64, 9007u128)];
        let mut rng = Rng64::new(0x1008);
        let mut rels = Vec::new();
        // Build 18 synthetic 0LP/1LP/2LP equations + 2 degree-1 leaf equations (should be stripped by 2-core!).
        for row_i in 0..18 {
            let mut fb_terms = Vec::new();
            let mut rhs = 0u128;
            for _ in 0..3 {
                let j = rng.gen_range_usize(num_fb);
                let c = 1 + rng.gen_range_u128(5);
                fb_terms.push((j, c));
                rhs = add_mod_u128(rhs, mul_mod_u128(c, true_fb[j], r), r);
            }
            let mut lp_terms = Vec::new();
            if row_i < 12 {
                let idx1 = row_i % 3;
                let idx2 = (row_i + 1) % 3;
                lp_terms.push((true_lp[idx1].0, 1));
                rhs = add_mod_u128(rhs, true_lp[idx1].1, r);
                if row_i % 2 == 0 {
                    lp_terms.push((true_lp[idx2].0, r - 1));
                    rhs = add_mod_u128(rhs, mul_mod_u128(r - 1, true_lp[idx2].1, r), r);
                }
            }
            rels.push(LpRelation::canonicalize(fb_terms, lp_terms, rhs, r).unwrap());
        }
        // Add a dead-end degree-1 LP leaf (key 999) which 2-core must prune.
        rels.push(
            LpRelation::canonicalize(
                vec![(0, 1)],
                vec![(999, 1)],
                add_mod_u128(true_fb[0], 55555, r),
                r,
            )
            .unwrap(),
        );
        let (kept, lps) = prune_2core(&rels);
        assert_eq!(kept.len(), 18);
        assert_eq!(lps, vec![100, 200, 300]);

        let kz = vec![false; num_fb];
        let mut ops_imp = OpCounter::new();
        let sol_imp =
            solve_implicit_2core_wiedemann(&rels, num_fb, &kz, r, &mut rng, &mut ops_imp).unwrap();
        let mut ops_tree = OpCounter::new();
        let sol_tree =
            solve_tree_eliminated_wiedemann(&rels, num_fb, &kz, r, &mut rng, &mut ops_tree)
                .unwrap();

        assert_eq!(sol_imp.operator_nnz, sol_imp.raw_2core_nnz);
        for j in 0..num_fb {
            assert_eq!(sol_imp.fb_logs[j], Some(true_fb[j]));
            assert_eq!(sol_tree.fb_logs[j], Some(true_fb[j]));
        }
        for &(k, v) in &true_lp {
            assert_eq!(sol_imp.lp_logs.get(&k), Some(&v));
            assert_eq!(sol_tree.lp_logs.get(&k), Some(&v));
        }
        // Dense Gaussian verification on 0LP subset expanded with LP columns.
        let mut dense_rows = Vec::new();
        for row in &kept {
            let mut entries = row.fb_terms.clone();
            for &(k, w) in &row.lp_terms {
                let lp_col = num_fb + lps.iter().position(|&x| x == k).unwrap();
                entries.push((lp_col, w));
            }
            dense_rows.push((entries, row.rhs));
        }
        let mut ops_dense = OpCounter::new();
        let sol_dense =
            solve_dense_gaussian_mod_r(&dense_rows, num_fb + 3, r, &mut ops_dense).unwrap();
        for j in 0..num_fb {
            assert_eq!(sol_dense[j], Some(true_fb[j]));
        }
    }

    #[test]
    fn test_09_coordinate_only_baselines_and_dense_b2_p31() {
        let rung = select_canonical_rung(31);
        let d1 = generate_subgroup_basis(&rung.curve, rung.order.jac_order_u128, rung.r, 0x9001);
        let secret_d = 123_456u128 % rung.r;
        let mut ops = OpCounter::new();
        let d2 = d1.scalar_mul_u128(secret_d, &rung.curve, &mut ops);

        for method in [
            SolverMethod::BaselineRhoNeg,
            SolverMethod::BaselineRhoAuto30,
            SolverMethod::BaselineIcDeg1,
            SolverMethod::BaselineIcDenseB2,
        ] {
            let out = solve(method, &rung.curve, &d1, &d2, rung.r, 0x9009);
            assert!(out.solved, "{} failed: {}", method.name(), out.status);
            assert_eq!(out.witness, Some(secret_d));
            assert!(out.phase_ops.total().fpm() > 0);
        }
    }

    #[test]
    fn test_10_coordinate_only_lead_g7_l1_quad1lp_and_quad2lp() {
        let rung = select_canonical_rung(31);
        let d1 = generate_subgroup_basis(&rung.curve, rung.order.jac_order_u128, rung.r, 0xA001);
        let secret_d = 77_777u128 % rung.r;
        let mut ops = OpCounter::new();
        let d2 = d1.scalar_mul_u128(secret_d, &rung.curve, &mut ops);

        let out1 = solve(
            SolverMethod::LeadG7L1Quad1Lp,
            &rung.curve,
            &d1,
            &d2,
            rung.r,
            0xA010,
        );
        assert!(out1.solved && out1.witness == Some(secret_d));
        assert!(out1.rel_1lp > 0);

        let out2 = solve(
            SolverMethod::LeadG7L1Quad2Lp,
            &rung.curve,
            &d1,
            &d2,
            rung.r,
            0xA020,
        );
        assert!(out2.solved && out2.witness == Some(secret_d));
        assert!(out2.rel_2lp > 0);
    }

    #[test]
    fn test_11_coordinate_only_lead_g7_l2_pencil_sieve() {
        for &p in &[31u64, 61u64] {
            let rung = select_canonical_rung(p);
            let d1 =
                generate_subgroup_basis(&rung.curve, rung.order.jac_order_u128, rung.r, 0xB001 ^ p);
            let secret_d = (314_159u128 + p as u128) % rung.r;
            let mut ops = OpCounter::new();
            let d2 = d1.scalar_mul_u128(secret_d, &rung.curve, &mut ops);

            let out = solve(
                SolverMethod::LeadG7L2PencilSieve,
                &rung.curve,
                &d1,
                &d2,
                rung.r,
                0xB011 ^ p,
            );
            assert!(out.solved, "G7-L2 failed at p={p}: {}", out.status);
            assert_eq!(out.witness, Some(secret_d));
        }
    }

    #[test]
    fn test_12_coordinate_only_lead_g7_l3_tuple8_and_zeta15_fold() {
        let rung = select_canonical_rung(61);
        let d1 = generate_subgroup_basis(&rung.curve, rung.order.jac_order_u128, rung.r, 0xC001);
        let secret_d = 987_654u128 % rung.r;
        let mut ops = OpCounter::new();
        let d2 = d1.scalar_mul_u128(secret_d, &rung.curve, &mut ops);

        let out_fold = solve(
            SolverMethod::LeadG7L3Tuple8Zeta15,
            &rung.curve,
            &d1,
            &d2,
            rung.r,
            0xC012,
        );
        assert!(out_fold.solved, "G7-L3-Zeta15 failed: {}", out_fold.status);
        assert_eq!(out_fold.witness, Some(secret_d));
        assert!(
            out_fold.fb_cols <= 4,
            "15x folding collapses p=61 FB to <= 4 orbits"
        );

        // Also verify general dense shifted curve `y^2 = (x + 5)^{15} + a` (all 16 coeffs non-zero, no kummer_a!).
        let rung31 = select_canonical_rung(31);
        let dense_curve = Curve7::dense_shifted_kummer(31, rung31.a, 5);
        let ord31 = jacobi_sum_order_x15_plus_a(31, rung31.a);
        let r31 = rung31.r;
        assert_eq!(ord31.jac_order_u128 % r31, 0);
        let g_dense = generate_subgroup_basis(&dense_curve, ord31.jac_order_u128, r31, 0xC099);
        let sec_dense = 42_421u128 % r31;
        let t_dense = g_dense.scalar_mul_u128(sec_dense, &dense_curve, &mut ops);
        let out_gen = solve(
            SolverMethod::LeadG7L3Tuple8SingleRed,
            &dense_curve,
            &g_dense,
            &t_dense,
            r31,
            0xC099,
        );
        assert!(
            out_gen.solved,
            "G7-L3-SingleRed general dense failed: {}",
            out_gen.status
        );
        assert_eq!(out_gen.witness, Some(sec_dense));
    }

    #[test]
    fn test_13_coordinate_only_lead_g7_l4_diff_descent_implicit2core() {
        let rung = select_canonical_rung(31);
        let d1 = generate_subgroup_basis(&rung.curve, rung.order.jac_order_u128, rung.r, 0xD001);
        let secret_d = 55_551u128 % rung.r;
        let mut ops = OpCounter::new();
        let d2 = d1.scalar_mul_u128(secret_d, &rung.curve, &mut ops);

        let out = solve(
            SolverMethod::LeadG7L4DiffDescentImplicit2Core,
            &rung.curve,
            &d1,
            &d2,
            rung.r,
            0xD013,
        );
        assert!(out.solved, "G7-L4 failed: {}", out.status);
        assert_eq!(out.witness, Some(secret_d));
        assert_eq!(
            out.operator_nnz, out.raw_2core_nnz,
            "Implicit 2-Core must maintain zero path-fill (operator_nnz == raw_2core_nnz)"
        );
    }

    #[test]
    fn test_14_negative_controls_aa_and_deterministic_replay() {
        let rung = select_canonical_rung(31);
        let d1 = generate_subgroup_basis(&rung.curve, rung.order.jac_order_u128, rung.r, 0xE001);
        let secret_d = 19_993u128 % rung.r;
        let mut ops = OpCounter::new();
        let d2 = d1.scalar_mul_u128(secret_d, &rung.curve, &mut ops);

        // Negative control 1: mutated off-curve divisor (`v[0] += 1 mod p`).
        let mut bad_off_curve = d2;
        bad_off_curve.v.c[0] = (bad_off_curve.v.c[0] + 1) % rung.p;
        bad_off_curve.v.normalize();
        let neg1 = solve(
            SolverMethod::LeadG7L4DiffDescentImplicit2Core,
            &rung.curve,
            &d1,
            &bad_off_curve,
            rung.r,
            0xE011,
        );
        assert!(!neg1.solved && neg1.witness.is_none());
        assert_eq!(neg1.status, "invalid_divisor_coordinates");

        // Negative control 2: valid on-curve divisor NOT in the order-`r` subgroup!
        let mut rng = Rng64::new(0xE022);
        let non_sub = loop {
            let cand = sample_random_divisor(&rung.curve, &mut rng, &mut ops);
            if !cand
                .scalar_mul_u128(rung.r, &rung.curve, &mut ops)
                .is_identity()
            {
                break cand;
            }
        };
        let neg2 = solve(
            SolverMethod::LeadG7L2PencilSieve,
            &rung.curve,
            &d1,
            &non_sub,
            rung.r,
            0xE022,
        );
        assert!(!neg2.solved && neg2.witness.is_none());
        assert_eq!(neg2.status, "d2_not_in_r_subgroup");

        // Negative control 3: identity base `d1`.
        let neg3 = solve(
            SolverMethod::LeadG7L1Quad2Lp,
            &rung.curve,
            &Divisor7::identity(rung.p),
            &d2,
            rung.r,
            0xE033,
        );
        assert!(!neg3.solved && neg3.witness.is_none());

        // Deterministic replay: two independent runs must be bitwise identical.
        let r1 = solve(
            SolverMethod::LeadG7L3Tuple8Zeta15,
            &rung.curve,
            &d1,
            &d2,
            rung.r,
            0xE044,
        );
        let r2 = solve(
            SolverMethod::LeadG7L3Tuple8Zeta15,
            &rung.curve,
            &d1,
            &d2,
            rung.r,
            0xE044,
        );
        assert!(r1.solved && r1.witness == Some(secret_d));
        assert_eq!(r1.witness, r2.witness);
        assert_eq!(r1.phase_ops, r2.phase_ops);
        assert_eq!(r1.candidates_tested, r2.candidates_tested);
        assert_eq!(r1.relations_collected, r2.relations_collected);
    }
}

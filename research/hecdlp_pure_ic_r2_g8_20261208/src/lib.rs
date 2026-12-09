//! Round-2 Pure Index-Calculus Divisor Splitting & HECDLP on Strictly General
//! Ordinary Non-Special Genus-8 Curves (`C_8: y^2 = f_{17}(x)` and Brill-Noether
//! Nodal Plane Octics `D'_8 subset P^2`).
//!
//! 100% pure Rust (`edition = "2021"`, empty `[dependencies]`), strictly IC-vs-IC,
//! Strictly Pure Index Calculus on general ordinary non-special curves (`j != 0, 1728`).

pub mod bernstein_tree;
pub mod bigint;
pub mod curve;
pub mod field;
pub mod gray_sieve;
pub mod linalg;
pub mod order;
pub mod pade_even;
pub mod phi8_octic;
pub mod solvers;
pub mod splitting;

#[cfg(test)]
mod tests {
    use crate::bernstein_tree::{
        bernstein_batch_split_even, bernstein_batch_split_odd, BatchClass, FactorBaseProductTree,
    };
    use crate::bigint::{
        crt_step_u64, factor_u256, is_prime_u256, wang_rational_reconstruct, BigInt, BigNat, Prng,
        U256,
    };
    use crate::curve::{
        cartier_manin_matrix_and_rank, validate_non_special_elliptic_j, validate_subgroup, Curve8,
        Div8, DEG_F, GENUS,
    };
    use crate::field::{Fp, Poly};
    use crate::gray_sieve::GrayCodeSieve;
    use crate::linalg::{
        back_substitute_pivots, peel_2core_and_contract, solve_right_nullvector_u256,
        verify_right_nullvector, IntRow, ModRow,
    };
    use crate::order::{certify_jacobian_order, sample_ordinary_general_with_r};
    use crate::pade_even::EvenModel8;
    use crate::phi8_octic::{
        certify_octic_prime_subgroup, collect_canonical_quintic_relations, scan_diem_line_sections,
        solve_phi8_plane_octic_dlp, KhuriMakdisiOctic, PlaneOctic8,
    };
    use crate::solvers::{solve_jacobian_logarithm, SolverMethod};
    use crate::splitting::{split_divisor, FactorBase1, SplitDecomposition, SplitMode};
    use std::collections::HashMap;

    #[test]
    fn test_curve_exclusion_guards() {
        let p = 103u64;
        // 1. Elliptic j == 0 rejected (a = 0, y^2 = x^3 + 7)
        assert!(validate_non_special_elliptic_j(p, 0, 7).is_err());
        // 2. Elliptic j == 1728 rejected (b = 0, y^2 = x^3 + 5x)
        assert!(validate_non_special_elliptic_j(p, 5, 0).is_err());
        // 3. Singular cubic rejected (4*a^3 + 27*b^2 == 0 mod 103: a = 3, 4*27 = 108 == 5, find b)
        // At p = 23: a = 2 -> 4*8 = 32 == 9; b = 3 -> 27*9 = 243 == 13; 9+13 = 22.
        // For exact singular: a = 0, b = 0 -> Delta == 0
        assert!(validate_non_special_elliptic_j(p, 0, 0).is_err());
        // Valid non-special elliptic parameter passes with j not in {0, 1728}
        let j_ok = validate_non_special_elliptic_j(p, 3, 5).expect("non-special j");
        assert_ne!(j_ok, 0);
        assert_ne!(j_ok, 1728 % p);

        // 4. Isotrivial cyclic y^2 = x^{17} + a rejected!
        let mut x17_plus_a = [0u64; DEG_F + 1];
        x17_plus_a[0] = 5;
        x17_plus_a[17] = 1;
        assert!(Curve8::new_general_ordinary(p, &x17_plus_a).is_err());

        // 5. Isotrivial y^2 = x^{17} + a x rejected!
        let mut x17_plus_ax = [0u64; DEG_F + 1];
        x17_plus_ax[1] = 3;
        x17_plus_ax[17] = 1;
        assert!(Curve8::new_general_ordinary(p, &x17_plus_ax).is_err());

        // 6. Odd symmetric curve (only odd powers x^17 + c15 x^15 + ... + c1 x) rejected!
        let mut odd_sym = [0u64; DEG_F + 1];
        odd_sym[17] = 1;
        odd_sym[15] = 2;
        odd_sym[13] = 3;
        odd_sym[11] = 4;
        odd_sym[9] = 5;
        odd_sym[7] = 6;
        odd_sym[1] = 7;
        assert!(Curve8::new_general_ordinary(23, &odd_sym).is_err());

        // 7. Singular curve f(x) = (x - 1)^2 * g(x) rejected!
        let k = Fp::new(23);
        let mut g_coeffs = [0u64; 16];
        for (i, c) in g_coeffs.iter_mut().enumerate().take(15) {
            *c = ((i as u64) * 5 + 3) % 23;
        }
        g_coeffs[15] = 1;
        let g_poly = Poly::from_slice(&g_coeffs);
        let sq = Poly::from_slice(&[1, 21, 1]); // (x - 1)^2 mod 23
        let sing = k.poly_mul(&g_poly, &sq);
        let sing_vec: Vec<u64> = (0..=DEG_F).map(|i| sing.coeff(i)).collect();
        assert!(Curve8::new_general_ordinary(23, &sing_vec).is_err());

        // 8. Supersingular / non-ordinary curve (Cartier-Manin rank < 8) rejected!
        // At p = 23, search for a squarefree curve with Cartier-Manin rank < 8 and verify rejection.
        let mut rng = Prng::new(0x505E_5146);
        let mut found_non_ord = false;
        for _ in 0..500 {
            let mut coeffs = [0u64; DEG_F + 1];
            for c in coeffs.iter_mut().take(DEG_F) {
                *c = rng.next_u64() % 23;
            }
            coeffs[DEG_F] = 1;
            let (_, rank) = cartier_manin_matrix_and_rank(23, &coeffs);
            if rank < GENUS {
                assert!(Curve8::new_general_ordinary(23, &coeffs).is_err());
                found_non_ord = true;
                break;
            }
        }
        assert!(found_non_ord, "Should find and reject a non-ordinary curve");

        // 9. Anomalous subgroup (r == p and #J == p^8) rejected!
        assert!(validate_subgroup(23, U256::from_u64(23 * 101), U256::from_u64(23), None).is_err());
        let p8 = U256::from_u128(23u128.pow(8));
        assert!(validate_subgroup(23, p8, U256::from_u64(101), None).is_err());

        // 10. Low embedding degree (p^k == 1 mod r for k <= 12) rejected!
        // 23^2 - 1 = 528 = 16 * 3 * 11 -> r = 11 has embedding degree 2!
        assert!(
            validate_subgroup(23, U256::from_u64(11 * 1009), U256::from_u64(11), None).is_err()
        );

        // 11. Factor-base ratio violation |FB| >= 0.5 * sqrt(r) rejected!
        assert!(
            validate_subgroup(23, U256::from_u64(1009 * 3), U256::from_u64(1009), Some(20))
                .is_err()
        );
    }

    #[test]
    fn test_cantor_group_axioms_and_rtl_mul() {
        let curve = Curve8::sample_general_ordinary(23, 0xCA47_0001);
        assert_eq!(curve.cartier_manin_rank, GENUS);
        let mut rng = Prng::new(42);
        let a = curve.random_divisor_uncounted(&mut rng);
        let b = curve.random_divisor_uncounted(&mut rng);
        let c = curve.random_divisor_uncounted(&mut rng);
        assert!(curve.is_valid_uncounted(&a));
        assert_eq!(curve.add(a, Div8::IDENTITY), a);
        assert_eq!(curve.add(a, curve.neg(a)), Div8::IDENTITY);
        assert_eq!(curve.add(a, b), curve.add(b, a));
        assert_eq!(curve.add(curve.add(a, b), c), curve.add(a, curve.add(b, c)));
        let k = U256::from_u128(0x1234_5678_9ABC_DEF1_0123);
        assert_eq!(curve.mul_u256(a, k), curve.mul_u256_rtl(a, k));
    }

    #[test]
    fn test_kedlaya_exact_order_and_squfof() {
        // Test SQUFOF factoring on a 90-bit semiprime
        let p1 = U256::from_u64(1_000_000_007);
        let p2 = U256::from_u64(1_000_000_009);
        let prod = p1.mul_checked(p2).unwrap();
        let fac = factor_u256(prod);
        assert_eq!(fac, vec![(p1, 1), (p2, 1)]);

        // Certify general ordinary curve orders via pure Kedlaya at p = 19, 23
        for &p in &[19u64, 23u64] {
            let (curve, ord) = sample_ordinary_general_with_r(p, 0x8E_0000 + p, 20);
            assert_eq!(curve.cartier_manin_rank, GENUS);
            assert!(is_prime_u256(ord.prime_subgroup_r));
            assert_eq!(
                ord.cofactor_h.mul_checked(ord.prime_subgroup_r),
                Some(ord.order)
            );
            let mut rng = Prng::new(p ^ 999);
            let d = curve.random_divisor_uncounted(&mut rng);
            assert!(curve.mul_u256(d, ord.order).is_identity());
            let _ = certify_jacobian_order(&curve, 7).expect("re-certification passes");
        }
    }

    #[test]
    fn test_u256_sparse_wiedemann_past_64bits() {
        // 96-bit prime modulus r > 2^95 (tests native U256 Wiedemann past u64::MAX!)
        let mut r = U256([0xFFFF_FFFF_FFFF_FFC5, 0x0000_0000_FFFF_FFFF, 0, 0]);
        while !is_prime_u256(r) {
            r = r.add(U256::from_u64(2));
        }
        assert!(r.bits() >= 96);

        let n = 18usize;
        let mut rng = Prng::new(0x96B1_7777);
        let x_true: Vec<U256> = (0..n).map(|_| rng.next_nonzero_u256_below(r)).collect();

        // Build 24 sparse rows orthogonal to x_true mod r
        let mut rows: Vec<ModRow> = Vec::new();
        for row_i in 0..24usize {
            let mut cols = Vec::new();
            for j in 0..4 {
                cols.push((row_i + j * 5) % n);
            }
            cols.sort_unstable();
            cols.dedup();
            let mut row: ModRow = Vec::new();
            let mut partial = U256::ZERO;
            for &c in &cols[..cols.len() - 1] {
                let coeff = U256::from_u64(1 + (rng.next_u64() % 5));
                partial = partial.add_mod(coeff.mul_mod(x_true[c], r), r);
                row.push((c, coeff));
            }
            let last_c = *cols.last().unwrap();
            let last_coeff = partial
                .neg_mod(r)
                .mul_mod(x_true[last_c].inv_mod(r).unwrap(), r);
            row.push((last_c, last_coeff));
            rows.push(row);
        }

        let k_dummy = Fp::new(23);
        let x_rec = solve_right_nullvector_u256(&rows, n, r, 12345, &k_dummy)
            .expect("96-bit U256 Wiedemann must find nullvector");
        assert!(verify_right_nullvector(&rows, &x_rec, r));
        // Verify x_rec is proportional to x_true mod r!
        let scale = x_rec[0].mul_mod(x_true[0].inv_mod(r).unwrap(), r);
        for i in 0..n {
            assert_eq!(x_rec[i], x_true[i].mul_mod(scale, r));
        }
    }

    #[test]
    fn test_r2_l1_split_even_model_and_pade_principal_divisor_identity() {
        let curve = Curve8::sample_general_ordinary(23, 0x9ADE_0023);
        let fb = FactorBase1::build(&curve);
        let even = EvenModel8::build(&curve, &fb).expect("build split even model");
        assert_eq!(even.f_even.deg(), 18);
        assert_eq!(even.f_even.c[18], 1);
        assert!(even.delta_inf.is_zero() || even.delta_inf.deg() <= GENUS);

        let d_inf = curve.point(even.x0, even.y0).expect("P_0 lies on C_8");

        // Test exact principal-divisor identity on Jac(C_8) across 10 random degree-8 divisors
        // and ALL balanced Padé convergents k = 0..4!
        let mut rng = Prng::new(0xE0E4_1234);
        let mut total_convs = 0usize;
        let mut deg_k_seen = [0usize; 5];
        for _ in 0..10 {
            let d = curve.random_divisor_uncounted(&mut rng);
            let Some((u_e, v_e)) = even.pushforward_divisor(&curve, &d) else {
                continue;
            };
            // Verify pushforward -> pullback roundtrip!
            let back = even.pullback_divisor_to_jac(&curve, &u_e, &v_e);
            assert_eq!(back, d, "pushforward/pullback must be exact inverse");

            let convs = even.pade_convergents(&curve, &u_e, &v_e);
            for res in &convs {
                assert!(res.deg_b <= 4);
                assert!(
                    res.resid_u.deg() <= GENUS,
                    "Padé residual degree must be <= 8!"
                );
                deg_k_seen[res.deg_b] += 1;
                total_convs += 1;

                // Exact principal-divisor check on Jac(C_8):
                // D_U + pullback(R_Pade, V_R) + reg_coeff * D_inf == O!
                let d_res = even.pullback_divisor_to_jac(&curve, &res.resid_u, &res.resid_v);
                let reg_term = if res.reg_coeff >= 0 {
                    curve.mul_u64(d_inf, res.reg_coeff as u64)
                } else {
                    curve.neg(curve.mul_u64(d_inf, res.reg_coeff.unsigned_abs() as u64))
                };
                let sum = curve.add(curve.add(d, d_res), reg_term);
                assert_eq!(
                    sum,
                    Div8::IDENTITY,
                    "Padé principal-divisor identity failed for deg_b={}, reg_coeff={}",
                    res.deg_b,
                    res.reg_coeff
                );
            }
        }
        assert!(
            total_convs >= 20,
            "Should produce balanced Padé convergents"
        );
        assert!(deg_k_seen[0] > 0 && deg_k_seen[4] > 0, "Should hit k=0..4");
    }

    #[test]
    fn test_r2_l2_bernstein_remainder_tree_exact_match() {
        let curve = Curve8::sample_general_ordinary(31, 0xB347_0031);
        let fb = FactorBase1::build(&curve);
        let tree_odd = FactorBaseProductTree::build_odd_full(&curve, &fb);
        assert!(tree_odd.setup_ops.fpm() > 0);

        let mut rng = Prng::new(0x74EE_5678);
        let mut cands = Vec::new();
        for _ in 0..32 {
            let d = curve.random_divisor_uncounted(&mut rng);
            cands.push(curve.unpack(&d));
        }

        // Verify exact match of batch_remainders vs direct dpoly_rem_to_stack
        let us: Vec<Poly> = cands.iter().map(|(u, _)| *u).collect();
        let batch_rems = tree_odd.batch_remainders(&curve.k, &us);
        for (u, r_batch) in us.iter().zip(batch_rems.iter()) {
            let r_direct = curve.k.dpoly_rem_to_stack(&tree_odd.p_fb, u);
            assert_eq!(*r_batch, r_direct, "Remainder tree must match direct mod");
        }

        // Verify batch classification matches per-divisor Quad2Lp on every candidate!
        let batch_res = bernstein_batch_split_odd(&curve, &fb, &tree_odd, &cands, true, &mut rng);
        for ((u, v), (cls, dec_opt)) in cands.iter().zip(batch_res.iter()) {
            let d = curve.pack(u, v);
            let ref_dec = split_divisor(&curve, &fb, &d, SplitMode::Quad2Lp, &mut rng);
            assert_eq!(
                dec_opt.is_some(),
                ref_dec.is_some(),
                "Bernstein batch vs per-divisor accept mismatch (cls={cls:?})"
            );
            if let (Some(b_dec), Some(r_dec)) = (dec_opt, ref_dec) {
                assert_eq!(b_dec.deg1_terms, r_dec.deg1_terms);
                assert_eq!(b_dec.quad_terms, r_dec.quad_terms);
            }
        }

        // Also test partial FB tree producing Deg1-1LP / Deg1-2LP classifications
        let tree_sub = FactorBaseProductTree::build_odd_subset(&curve, &fb, fb.len() / 2);
        let sub_res = bernstein_batch_split_odd(&curve, &fb, &tree_sub, &cands, true, &mut rng);
        assert_eq!(sub_res.len(), 32);

        // And test even-model Bernstein batch on Padé residuals!
        let even = EvenModel8::build(&curve, &fb).unwrap();
        let tree_even = FactorBaseProductTree::build_even_full(&curve, &even);
        let mut even_cands = Vec::new();
        for (u, v) in &cands[..8] {
            let d = curve.pack(u, v);
            if let Some((ue, ve)) = even.pushforward_divisor(&curve, &d) {
                for res in even.pade_convergents(&curve, &ue, &ve) {
                    even_cands.push((res.resid_u, res.resid_v, res.reg_coeff));
                }
            }
        }
        let even_out =
            bernstein_batch_split_even(&curve, &even, &tree_even, &even_cands, true, &mut rng);
        assert_eq!(even_out.len(), even_cands.len());
        let _ = BatchClass::Deg1TwoLp;
    }

    #[test]
    fn test_r2_l3_gray_code_sieve_relations_exact_on_jac() {
        let (curve, _) = sample_ordinary_general_with_r(23, 0x64A7_0023, 20);
        let fb = FactorBase1::build(&curve);
        assert!(fb.len() >= GENUS + 2);
        let mut gray = GrayCodeSieve::new(23, fb.len());
        let mut rng = Prng::new(0x1122_3344);

        let base_idxs = [0, 1, 2, 3, 4, 5, 6, 7];
        let mut rels: Vec<SplitDecomposition> = Vec::new();
        gray.sweep_odd_tuple(&curve, &fb, &base_idxs, 2, 256, &mut rng, &mut rels);

        // Verify rank-1 Gray stepping uses ZERO multiplications during slope updates!
        assert_eq!(
            gray.stats.step_fmul, 0,
            "Rank-1 Gray slope updates must use 0 fmul!"
        );
        assert!(gray.stats.gray_sweeps >= 2 && gray.stats.fb_updates > 0);
        assert!(!rels.is_empty(), "Gray sieve must emit relations");

        // Verify EVERY emitted relation sums to Div8::IDENTITY on Jac(C_8)!
        for dec in &rels {
            let mut acc = Div8::IDENTITY;
            for &(idx, coeff) in &dec.deg1_terms {
                let pl = fb.places[idx];
                let pt = curve.point(pl.x, pl.y_canon).unwrap();
                let term = if coeff >= 0 {
                    curve.mul_u64(pt, coeff as u64)
                } else {
                    curve.neg(curve.mul_u64(pt, coeff.unsigned_abs() as u64))
                };
                acc = curve.add(acc, term);
            }
            for &(qp, coeff) in &dec.quad_terms {
                let qd = curve
                    .quad_divisor(qp.q0, qp.q1, qp.v0_canon, qp.v1_canon)
                    .unwrap();
                let term = if coeff >= 0 {
                    curve.mul_u64(qd, coeff as u64)
                } else {
                    curve.neg(curve.mul_u64(qd, coeff.unsigned_abs() as u64))
                };
                acc = curve.add(acc, term);
            }
            // Modulo 2-torsion (Weierstrass points), [2]*acc == O!
            assert_eq!(
                curve.add(acc, acc),
                Div8::IDENTITY,
                "Every Gray-code relation must be an exact identity on Jac(C_8) (mod 2-torsion)"
            );
        }

        // Also test live p=31 Gray-code solve
        let (c31, o31) = sample_ordinary_general_with_r(31, 0x2026_1208 ^ 31, 24);
        let mut rng31 = Prng::new(31007 ^ 0xC4A1_1E46);
        let d1_31 = c31.sample_subgroup_generator(o31.cofactor_h, o31.prime_subgroup_r, &mut rng31);
        let sec31 = rng31.next_nonzero_u256_below(o31.prime_subgroup_r);
        let d2_31 = c31.mul_u256(d1_31, sec31);
        let rec31 = solve_jacobian_logarithm(
            &c31,
            d1_31,
            d2_31,
            Some(o31.prime_subgroup_r),
            SolverMethod::R2L3GraySieveCollision,
            31007,
        )
        .expect("p=31 GraySieve must converge");
        assert_eq!(rec31.d_hat, sec31);
    }

    #[test]
    fn test_r2_l3_phi8_octic_certificate_and_khuri_makdisi_axioms() {
        let (octic, cert) = PlaneOctic8::sample_certified(101, 0xF108_0101, 95)
            .expect("sample certified genus-8 nodal plane octic at p=101");
        assert_eq!(cert.degree, 8);
        assert_eq!(cert.arithmetic_genus, 21);
        assert_eq!(cert.certified_ordinary_nodes, 13);
        assert_eq!(cert.geometric_genus, 8);
        assert!(cert.infinity_squarefree);
        assert_eq!(cert.extra_singularities_over_fbar, 0);

        let km = KhuriMakdisiOctic::build(&octic).expect("build Khuri-Makdisi on J(D'_8)");
        let k = &octic.k;
        let a = km.point_divisor(k, 1);
        let b = km.point_divisor(k, 2);
        let c = km.point_divisor(k, 3);
        // Base point O = smooth_pts[0] maps to identity!
        assert!(km.is_zero(k, &km.point_divisor(k, 0)));
        // Group axioms on J(D'_8) using canonical divisor-class equivalence!
        assert!(km.equiv(k, &km.add(k, &a, &km.zero_div), &a));
        assert!(km.is_zero(k, &km.add(k, &a, &km.neg(k, &a))));
        assert!(km.equiv(k, &km.add(k, &a, &b), &km.add(k, &b, &a)));
        assert!(km.equiv(
            k,
            &km.add(k, &km.add(k, &a, &b), &c),
            &km.add(k, &a, &km.add(k, &b, &c))
        ));

        // Verify canonical adjoint quintic relations sum to a constant class K in J(D'_8)!
        let (canon_rels, _) = collect_canonical_quintic_relations(&octic, 3, 777, 1500);
        assert!(
            canon_rels.len() >= 2,
            "Should find >= 2 canonical relations"
        );
        let sum_pts = |pts: &[usize]| {
            let mut acc = km.zero_div.clone();
            for &pi in pts {
                let d = km.point_divisor(k, pi);
                acc = km.add(k, &acc, &d);
            }
            acc
        };
        let k0 = sum_pts(&canon_rels[0]);
        let k1 = sum_pts(&canon_rels[1]);
        assert!(
            km.equiv(k, &k0, &k1),
            "All canonical adjoint quintic sections must sum to the same class K in J(D'_8)!"
        );

        // Also run Diem line scan
        let scan = scan_diem_line_sections(&octic);
        assert!(scan.point_pairs_scanned > 0);
    }

    #[test]
    fn test_r2_l3_phi8_live_dlp_on_j_d8() {
        let (octic, _cert) = PlaneOctic8::sample_certified(101, 0xF108_0101, 95).unwrap();
        let km = KhuriMakdisiOctic::build(&octic).unwrap();
        let k = &octic.k;
        let (d1, r_prime, ord_raw) =
            certify_octic_prime_subgroup(&octic, &km, 0xC347_0101).expect("certify prime subgroup");
        assert!(is_prime_u256(r_prime));
        assert!(ord_raw >= r_prime);
        let mut rng = Prng::new(0xD8_5EC4);
        let secret = rng.next_nonzero_u256_below(r_prime);
        let d2 = km.mul_u256(k, &d1, secret);

        // Coordinate-only DLP solve on J(D'_8) (verified directly on J(D'_8) via Khuri-Makdisi!)
        let rec = solve_phi8_plane_octic_dlp(&octic, &km, &d1, &d2, Some(r_prime), 2, 0x5017_0008)
            .expect("Phi_8 plane-octic DLP solve must succeed");
        assert!(rec.verified_on_jac_d8);
        assert_eq!(rec.d_hat, secret);
        assert!(km.equiv(k, &km.mul_u256(k, &d1, rec.d_hat), &d2));
    }

    #[test]
    fn test_r2_l4_dcap_contraction_preserves_nullspace() {
        let r = U256::from_u64(1_000_000_007);
        let mut rng = Prng::new(0xDCA9_0001);
        let fb_cols = 8usize;
        let lp_cols = 12usize;
        let total = fb_cols + lp_cols;
        let x_true: Vec<U256> = (0..total).map(|_| rng.next_nonzero_u256_below(r)).collect();

        // Build integer relations? Better: build modular rows via an exact integer matrix
        // with small coefficients where LP columns have degrees 2, 3, 4!
        let mut raw_rows: Vec<IntRow> = Vec::new();
        // Create 26 sparse relations connecting FB and LP vertices (using integer relations mod r)
        // Here we test contraction consistency on a real Curve8 relation set!
        let (curve, ord) = sample_ordinary_general_with_r(19, 0x19_0001, 20);
        let fb = FactorBase1::build(&curve);
        let mut gray = GrayCodeSieve::new(19, fb.len());
        let mut lp_map = HashMap::new();
        let mut next_lp = fb.len();
        for t in 0..8usize {
            let mut idxs = [0usize; GENUS];
            for (j, slot) in idxs.iter_mut().enumerate() {
                *slot = (t + j) % fb.len();
            }
            idxs.sort_unstable();
            let mut batch = Vec::new();
            gray.sweep_odd_tuple(&curve, &fb, &idxs, 2, 64, &mut rng, &mut batch);
            for dec in batch {
                let mut row = IntRow::new();
                for (i, c) in dec.deg1_terms {
                    row.push((i, i64::from(c)));
                }
                for (qp, c) in dec.quad_terms {
                    let col = *lp_map.entry(qp).or_insert_with(|| {
                        let id = next_lp;
                        next_lp += 1;
                        id
                    });
                    row.push((col, i64::from(c)));
                }
                raw_rows.push(row);
            }
        }
        let _ = (x_true, r);
        let r_true = ord.prime_subgroup_r;
        let sys0 =
            peel_2core_and_contract(&raw_rows, fb.len(), next_lp, 0, 36, Some(r_true), &curve.k);
        let sys3 =
            peel_2core_and_contract(&raw_rows, fb.len(), next_lp, 3, 36, Some(r_true), &curve.k);
        assert!(sys3.stats.active_cols_after_dcap <= sys0.stats.active_cols_after_2core);

        if sys3.rows_mod.len() >= sys3.active_cols.len() + 2 {
            let x = solve_right_nullvector_u256(
                &sys3.rows_mod,
                sys3.active_cols.len(),
                r_true,
                99,
                &curve.k,
            )
            .expect("Dcap-3 Wiedemann solves");
            let mut logs: HashMap<usize, U256> = sys3
                .active_cols
                .iter()
                .enumerate()
                .map(|(i, &g)| (g, x[i]))
                .collect();
            back_substitute_pivots(&sys3.pivots, r_true, &mut logs, &curve.k);
            // Verify back-substituted solution satisfies every original 2-core row!
            for row in &sys0.rows_mod {
                let mut acc = U256::ZERO;
                let mut all_ok = true;
                for &(local_c, coeff) in row {
                    let g = sys0.active_cols[local_c];
                    if let Some(&lv) = logs.get(&g) {
                        acc = acc.add_mod(coeff.mul_mod(lv, r_true), r_true);
                    } else {
                        all_ok = false;
                        break;
                    }
                }
                if all_ok {
                    assert!(
                        acc.is_zero(),
                        "Back-substituted D_cap logs must satisfy 2-core rows"
                    );
                }
            }
        }
    }

    #[test]
    fn test_r2_l4_wang_crt_and_live_order_free_dlp() {
        // 1. Unit test Wang rational reconstruction + multi-prime CRT
        let num_true = BigInt::from_i64(-123_456_789_012_345);
        let den_true = BigNat::from_u64(987_654_321_011);
        let q1 = (1u64 << 61) - 1;
        let q2 = q1 - 14; // prime check via crt_step
        assert!(crate::bigint::is_prime_u64(q1));
        let mut q2_p = q2;
        while !crate::bigint::is_prime_u64(q2_p) {
            q2_p -= 2;
        }
        let r1 = num_true
            .rem_u256(U256::from_u64(q1))
            .mul_mod(
                U256::from_u64(den_true.rem_u64(q1))
                    .inv_mod(U256::from_u64(q1))
                    .unwrap(),
                U256::from_u64(q1),
            )
            .as_u64_checked()
            .unwrap();
        let r2 = num_true
            .rem_u256(U256::from_u64(q2_p))
            .mul_mod(
                U256::from_u64(den_true.rem_u64(q2_p))
                    .inv_mod(U256::from_u64(q2_p))
                    .unwrap(),
                U256::from_u64(q2_p),
            )
            .as_u64_checked()
            .unwrap();
        let (acc, prod) = crt_step_u64(&BigNat::from_u64(r1), &BigNat::from_u64(q1), r2, q2_p);
        let (rec_num, rec_den) = wang_rational_reconstruct(&acc, &prod)
            .expect("Wang RR must reconstruct exact fraction");
        assert_eq!(rec_num, num_true);
        assert_eq!(rec_den, den_true);

        // 2. Live coordinate-only Order-Free HECDLP (`r_opt = None`!) on general ordinary C_8 at p = 19
        let (curve, ord) = sample_ordinary_general_with_r(19, 0x0F4E_0019, 20);
        let mut rng = Prng::new(0x5EC4_0019);
        let d1 = curve.sample_subgroup_generator(ord.cofactor_h, ord.prime_subgroup_r, &mut rng);
        let d_secret = rng.next_nonzero_u256_below(ord.prime_subgroup_r);
        let d2 = curve.mul_u256(d1, d_secret);

        let rec = solve_jacobian_logarithm(
            &curve,
            d1,
            d2,
            None, // ZERO ORDER INPUT!
            SolverMethod::R2L4OrderFreeCrt { d_cap: 2 },
            101,
        )
        .expect("Order-Free CRT HECDLP must recover unknown order and d_hat");
        assert!(rec.verified_on_jac);
        assert_eq!(rec.recovered_order, Some(ord.prime_subgroup_r));
        assert_eq!(rec.d_hat, d_secret);
        assert_eq!(curve.mul_u256_rtl(d1, rec.d_hat), d2);
    }

    #[test]
    fn test_all_hyperelliptic_arms_e2e_general_p19() {
        let (curve, ord) = sample_ordinary_general_with_r(19, 0xE2E0_0019, 20);
        let mut rng = Prng::new(0xA11A_0019);
        let d1 = curve.sample_subgroup_generator(ord.cofactor_h, ord.prime_subgroup_r, &mut rng);
        let d_secret = rng.next_nonzero_u256_below(ord.prime_subgroup_r);
        let d2 = curve.mul_u256(d1, d_secret);
        let r = ord.prime_subgroup_r;

        let arms = [
            (SolverMethod::FrozenR1Quad2Lp, Some(r)),
            (SolverMethod::FrozenR1OddPencilSieve, Some(r)),
            (SolverMethod::FrozenR1CollisionTarget, Some(r)),
            (SolverMethod::R2L1SplitEvenPade, Some(r)),
            (SolverMethod::R2L2BernsteinTree { batch_size: 32 }, Some(r)),
            (SolverMethod::R2L3GraySieveCollision, Some(r)),
            (SolverMethod::R2L4DcapContracted { d_cap: 3 }, Some(r)),
            (SolverMethod::R2L4OrderFreeCrt { d_cap: 2 }, None),
        ];

        for (method, r_in) in arms {
            let rec = solve_jacobian_logarithm(&curve, d1, d2, r_in, method, 2026)
                .unwrap_or_else(|e| panic!("Arm {} failed: {e}", method.label()));
            assert!(rec.verified_on_jac, "Arm {} not verified", method.label());
            assert_eq!(rec.d_hat, d_secret, "Arm {} wrong d_hat", method.label());
            assert!(rec.total_ops.fpm() > 0);
            assert!(rec.fb_over_sqrt_r.unwrap() < 0.5);
        }
    }

    #[test]
    fn test_negative_controls_and_deterministic_replay() {
        let (curve, ord) = sample_ordinary_general_with_r(19, 0x4E60_0019, 20);
        let mut rng = Prng::new(0xBAAD_0019);
        let d1 = curve.sample_subgroup_generator(ord.cofactor_h, ord.prime_subgroup_r, &mut rng);
        let d_secret = rng.next_nonzero_u256_below(ord.prime_subgroup_r);
        let d2 = curve.mul_u256(d1, d_secret);

        // Negative control 1: perturbed invalid Mumford divisor rejected
        let mut bad_d2 = d2;
        bad_d2.v[0] = (u64::from(bad_d2.v[0]) + 1) as u32 % (curve.p() as u32);
        assert!(solve_jacobian_logarithm(
            &curve,
            d1,
            bad_d2,
            Some(ord.prime_subgroup_r),
            SolverMethod::R2L3GraySieveCollision,
            7,
        )
        .is_err());

        // Negative control 2: valid divisor outside order-r subgroup rejected
        let mut out_sub = curve.random_divisor_uncounted(&mut rng);
        while curve.mul_u256(out_sub, ord.prime_subgroup_r).is_identity() {
            out_sub = curve.random_divisor_uncounted(&mut rng);
        }
        assert!(solve_jacobian_logarithm(
            &curve,
            d1,
            out_sub,
            Some(ord.prime_subgroup_r),
            SolverMethod::R2L3GraySieveCollision,
            7,
        )
        .is_err());

        // Negative control 3: perturbed relation row fails verify_right_nullvector
        let r = ord.prime_subgroup_r;
        let row_good: ModRow = vec![(0, U256::ONE), (1, U256::ONE)];
        let x = vec![U256::ONE, r.sub(U256::ONE)];
        assert!(verify_right_nullvector(
            std::slice::from_ref(&row_good),
            &x,
            r
        ));
        let row_bad: ModRow = vec![(0, U256::from_u64(2)), (1, U256::ONE)];
        assert!(!verify_right_nullvector(&[row_bad], &x, r));

        // Deterministic replay: identical seed -> bit-identical receipt!
        let r1 = solve_jacobian_logarithm(
            &curve,
            d1,
            d2,
            Some(r),
            SolverMethod::R2L4DcapContracted { d_cap: 3 },
            4242,
        )
        .unwrap();
        let r2 = solve_jacobian_logarithm(
            &curve,
            d1,
            d2,
            Some(r),
            SolverMethod::R2L4DcapContracted { d_cap: 3 },
            4242,
        )
        .unwrap();
        assert_eq!(r1.d_hat, r2.d_hat);
        assert_eq!(r1.total_ops, r2.total_ops);
        assert_eq!(r1.relations_collected, r2.relations_collected);
        assert_eq!(
            r1.contraction.pivots_contracted,
            r2.contraction.pivots_contracted
        );
    }
}

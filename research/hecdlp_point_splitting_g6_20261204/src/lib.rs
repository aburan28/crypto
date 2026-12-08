//! Pure-Rust Genus-6 (`g = 6`) Point Splitting and Hyperelliptic Curve Index Calculus (`Jac(C_6)`).

pub mod curve;
pub mod field;
pub mod jacobi;
pub mod linalg;
pub mod phi6;
pub mod poly;
pub mod solvers;

#[cfg(test)]
mod tests {
    use crate::curve::{Div6, HypCurve6};
    use crate::field::{
        build_legendre_table, fp_batch_invert, fp_inv, fp_mul, fp_neg, r_inv, r_mul, OpCounter,
        Rng64,
    };
    use crate::jacobi::{exact_order_general_g6, factor_u128, jacobi_sum_order_x13_plus_a};
    use crate::linalg::{nullspace_sparse_mod_r, sparse_wiedemann_nullvector, GainGraph2Lp};
    use crate::phi6::{
        build_phi6_family, certify_diem_plane_sextic_lines, interpolate_and_enumerate_sextic,
        solve_lead_g6_l4_phi6,
    };
    use crate::poly::{
        berlekamp_quad_lp_split, pade_approximants_g6, pellet_disc_symbol,
        split_completely_berlekamp_det, split_completely_pellet_cz, Poly, QuadSplit,
    };
    use crate::solvers::{
        benchmark_berlekamp_vs_cz, solve_baseline_ic, solve_baseline_rho, solve_lead_g6_l1,
        solve_lead_g6_l2, solve_lead_g6_l3,
    };

    /// Helper to pick a certified prime subgroup `(curve, ord, r, d1, d2, secret_d)` on `y^2 = x^{13} + a`.
    fn make_cyclic_instance(p: u64, seed: u64) -> (HypCurve6, u128, u128, Div6, Div6, u128) {
        let min_r = (p as u128) * 1500;
        let mut chosen = None;
        for a in 1..p {
            let Some(ord) = jacobi_sum_order_x13_plus_a(p, a) else {
                continue;
            };
            let curve_tmp = HypCurve6::cyclic_x13_plus_a(p, a).unwrap();
            let mut tmp_ops = OpCounter::new();
            if curve_tmp.enumerate_factor_base(&mut tmp_ops).len() < ((p as usize) / 3).max(16) {
                continue;
            }
            let facs = factor_u128(ord);
            for &(q, e) in &facs {
                if e == 1 && q >= min_r && q != 13 && q <= 50_000_000 {
                    chosen = Some((a, ord, q));
                    break;
                }
            }
            if chosen.is_some() {
                break;
            }
        }
        if chosen.is_none() {
            for a in 1..p {
                let Some(ord) = jacobi_sum_order_x13_plus_a(p, a) else {
                    continue;
                };
                for (q, e) in factor_u128(ord) {
                    if e == 1 && q >= min_r && q != 13 {
                        chosen = Some((a, ord, q));
                        break;
                    }
                }
                if chosen.is_some() {
                    break;
                }
            }
        }
        let (a, ord, r) = chosen.expect("suitable cyclic genus-6 subgroup");
        let curve = HypCurve6::cyclic_x13_plus_a(p, a).unwrap();
        let cof = ord / r;
        let mut ops = OpCounter::new();
        let mut rng = Rng64::from_tagged("test_cyclic_inst", p, seed);
        let d1 = loop {
            let cand = curve.scalar_mul(cof, &curve.random_divisor(&mut rng, &mut ops), &mut ops);
            if !curve.is_zero(&cand) && curve.is_zero(&curve.scalar_mul(r, &cand, &mut ops)) {
                break cand;
            }
        };
        let d_secret = (rng.next_u128() % (r - 2)) + 2;
        let d2 = curve.scalar_mul(d_secret, &d1, &mut ops);
        (curve, ord, r, d1, d2, d_secret)
    }

    #[test]
    fn test_cantor_group_laws_and_zeta13_homomorphism() {
        let curve = HypCurve6::cyclic_x13_plus_a(53, 2).unwrap();
        let mut ops = OpCounter::new();
        let mut rng = Rng64::new(42);
        let a = curve.random_divisor(&mut rng, &mut ops);
        let b = curve.random_divisor(&mut rng, &mut ops);
        let c = curve.random_divisor(&mut rng, &mut ops);

        assert!(curve.is_valid_divisor(&a, &mut ops));
        assert!(curve.is_valid_divisor(&b, &mut ops));
        // Commutativity and associativity
        let ab = curve.add(&a, &b, &mut ops);
        let ba = curve.add(&b, &a, &mut ops);
        assert_eq!(ab, ba);
        let ab_c = curve.add(&ab, &c, &mut ops);
        let a_bc = curve.add(&a, &curve.add(&b, &c, &mut ops), &mut ops);
        assert_eq!(ab_c, a_bc);
        // Doubling equals self-addition; negation cancels
        assert_eq!(curve.double(&a, &mut ops), curve.add(&a, &a, &mut ops));
        assert!(curve.is_zero(&curve.add(&a, &curve.neg(&a, &mut ops), &mut ops)));

        // Order-13 automorphism phi_zeta homomorphism check
        let zeta = curve.primitive_zeta13(&mut ops).unwrap();
        let phi_a = curve.apply_zeta13(zeta, &a, &mut ops);
        let phi_b = curve.apply_zeta13(zeta, &b, &mut ops);
        assert!(curve.is_valid_divisor(&phi_a, &mut ops));
        assert_eq!(
            curve.apply_zeta13(zeta, &ab, &mut ops),
            curve.add(&phi_a, &phi_b, &mut ops)
        );
        let mut iter = a.clone();
        for _ in 0..13 {
            iter = curve.apply_zeta13(zeta, &iter, &mut ops);
        }
        assert_eq!(iter, a);
    }

    #[test]
    fn test_jacobi_sum_order_exact_and_u128_above_u64() {
        // 1. Small rung p = 53: verify Jacobi sum annihilates random divisors on Jac(C_6)
        let ord53 = jacobi_sum_order_x13_plus_a(53, 1).unwrap();
        let c53 = HypCurve6::cyclic_x13_plus_a(53, 1).unwrap();
        let mut ops = OpCounter::new();
        let mut rng = Rng64::new(1001);
        for _ in 0..5 {
            let d = c53.random_divisor(&mut rng, &mut ops);
            assert!(c53.is_zero(&c53.scalar_mul(ord53, &d, &mut ops)));
        }

        // 2. Native u128 rung p = 2081 = 80*26 + 1: #J(C_6)(F_2081) > u64::MAX (~8.14e19 > 1.84e19)!
        let ord2081 = jacobi_sum_order_x13_plus_a(2081, 3).unwrap();
        assert!(
            ord2081 > (u64::MAX as u128),
            "Genus-6 Jacobian order at p=2081 must exceed u64::MAX: got {ord2081}"
        );
        let c2081 = HypCurve6::cyclic_x13_plus_a(2081, 3).unwrap();
        let d_big = c2081.random_divisor(&mut rng, &mut ops);
        assert!(c2081.is_zero(&c2081.scalar_mul(ord2081, &d_big, &mut ops)));
    }

    #[test]
    fn test_general_weil_cartier_manin_matches_jacobi_sum() {
        // Cross-check BSGS-free Weil + Cartier-Manin + Rolle order against cyclotomic Jacobi sum!
        let ord_jac = jacobi_sum_order_x13_plus_a(53, 2).unwrap();
        let mut c53 = HypCurve6::cyclic_x13_plus_a(53, 2).unwrap();
        c53.a_cyclic = None; // force general BSGS-free Cartier-Manin path!
        let ord_gen = exact_order_general_g6(&c53).unwrap();
        assert_eq!(ord_jac, ord_gen);
    }

    #[test]
    fn test_montgomery_batch_invert_op_count_and_exactness() {
        let p = 313u64;
        let vals: Vec<u64> = (1..=64).collect();
        let mut ops = OpCounter::new();
        let invs = fp_batch_invert(&vals, p, &mut ops);
        assert_eq!(
            ops.finv, 1,
            "Montgomery batch inversion must use exactly 1 finv"
        );
        let mut chk = OpCounter::new();
        for (&v, &iv) in vals.iter().zip(invs.iter()) {
            assert_eq!(fp_mul(v, iv, p, &mut chk), 1);
            assert_eq!(iv, fp_inv(v, p, &mut chk));
        }
    }

    #[test]
    fn test_pellet_matches_stickelberger_parity_across_cycle_types() {
        let p = 79u64;
        let mut ops = OpCounter::new();
        let leg = build_legendre_table(p, &mut ops);

        // (1^6): 6 linear factors => (-1)^{6-6} = +1
        let mut u16 = Poly::one(p);
        for r in [1u64, 3, 7, 11, 19, 29] {
            u16 = u16.mul(
                &Poly::from_vec(vec![fp_neg(r, p, &mut ops), 1], p),
                &mut ops,
            );
        }
        assert_eq!(pellet_disc_symbol(&u16, &leg, &mut ops), 1);

        // Find two distinct irreducible quadratics mod 79
        let q_a = Poly::from_vec(vec![3, 0, 1], p); // disc = -12; check leg
        let mut irreds = Vec::new();
        for q0 in 1..p {
            let cand = Poly::from_vec(vec![q0, 1, 1], p);
            let disc = (1 + p - (4 * q0) % p) % p;
            if leg[disc as usize] == -1 {
                irreds.push(cand);
                if irreds.len() == 2 {
                    break;
                }
            }
        }
        let _ = q_a;
        assert_eq!(irreds.len(), 2);

        // (1^4, 2): 5 irreducible factors => (-1)^{6-5} = -1 (Pellet rejects 100% of Quad-1LP!)
        let mut u142 = irreds[0].clone();
        for r in [2u64, 5, 9, 14] {
            u142 = u142.mul(
                &Poly::from_vec(vec![fp_neg(r, p, &mut ops), 1], p),
                &mut ops,
            );
        }
        assert_eq!(pellet_disc_symbol(&u142, &leg, &mut ops), -1);

        // (1^2, 2, 2): 4 irreducible factors => (-1)^{6-4} = +1
        let mut u1222 = irreds[0].mul(&irreds[1], &mut ops);
        for r in [4u64, 17] {
            u1222 = u1222.mul(
                &Poly::from_vec(vec![fp_neg(r, p, &mut ops), 1], p),
                &mut ops,
            );
        }
        assert_eq!(pellet_disc_symbol(&u1222, &leg, &mut ops), 1);
    }

    #[test]
    fn test_berlekamp_quad_lp_and_mumford_decomposition_identity() {
        let curve = HypCurve6::cyclic_x13_plus_a(79, 2).unwrap();
        let p = curve.p;
        let mut ops = OpCounter::new();
        let leg = build_legendre_table(p, &mut ops);
        let mut rng = Rng64::new(777);

        let mut seen_0 = 0;
        let mut seen_1 = 0;
        let mut seen_2 = 0;
        for _ in 0..1200 {
            let d = curve.random_divisor(&mut rng, &mut ops);
            if d.u.deg() != 6 {
                continue;
            }
            match berlekamp_quad_lp_split(&d.u, &leg, &mut ops) {
                QuadSplit::Smooth0Lp { roots } => {
                    seen_0 += 1;
                    let mut sum = curve.zero();
                    for rx in roots {
                        let y = d.v.eval(rx, &mut ops);
                        let pt = curve.point_divisor(rx, y, &mut ops);
                        sum = curve.add(&sum, &pt, &mut ops);
                    }
                    assert_eq!(sum, d, "0LP Mumford sum must equal D on Jac(C_6)");
                }
                QuadSplit::Quad1Lp { roots, quad } => {
                    seen_1 += 1;
                    let mut sum = curve.zero();
                    for rx in roots {
                        let y = d.v.eval(rx, &mut ops);
                        let pt = curve.point_divisor(rx, y, &mut ops);
                        sum = curve.add(&sum, &pt, &mut ops);
                    }
                    let q_poly = Poly::from_vec(vec![quad[0], quad[1], 1], p);
                    let v_mod = d.v.rem(&q_poly, &mut ops);
                    let qd = curve.quad_divisor(quad[0], quad[1], v_mod.coeff(0), v_mod.coeff(1));
                    assert!(curve.is_valid_divisor(&qd, &mut ops));
                    sum = curve.add(&sum, &qd, &mut ops);
                    assert_eq!(sum, d, "Quad-1LP Mumford sum must equal D on Jac(C_6)");
                }
                QuadSplit::Quad2Lp { roots, quads } => {
                    seen_2 += 1;
                    let mut sum = curve.zero();
                    for rx in roots {
                        let y = d.v.eval(rx, &mut ops);
                        let pt = curve.point_divisor(rx, y, &mut ops);
                        sum = curve.add(&sum, &pt, &mut ops);
                    }
                    for q in quads {
                        let q_poly = Poly::from_vec(vec![q[0], q[1], 1], p);
                        let v_mod = d.v.rem(&q_poly, &mut ops);
                        let qd = curve.quad_divisor(q[0], q[1], v_mod.coeff(0), v_mod.coeff(1));
                        assert!(curve.is_valid_divisor(&qd, &mut ops));
                        sum = curve.add(&sum, &qd, &mut ops);
                    }
                    assert_eq!(sum, d, "Quad-2LP Mumford sum must equal D on Jac(C_6)");
                }
                QuadSplit::Reject => {}
            }
        }
        assert!(
            seen_1 > 0 && seen_2 > 0,
            "expected Quad-1LP and Quad-2LP hits"
        );
        let _ = seen_0;
    }

    #[test]
    fn test_g6_l2_pade_half_gcd_principal_divisor_identity() {
        let curve = HypCurve6::cyclic_x13_plus_a(53, 1).unwrap();
        let p = curve.p;
        let mut ops = OpCounter::new();
        let leg = build_legendre_table(p, &mut ops);
        let mut rng = Rng64::new(2026);

        let mut pade_checked = 0usize;
        let mut verified_pade = 0;
        for _ in 0..300 {
            let d = curve.random_divisor(&mut rng, &mut ops);
            if d.u.deg() != 6 || d.v.deg() < 4 {
                continue;
            }
            let pades = pade_approximants_g6(&d.u, &d.v, &mut ops);
            if pades.is_empty() {
                continue;
            }
            pade_checked += 1;
            for (a_k, b_k) in pades {
                // Verify A_k == B_k * v (mod u)
                let diff = a_k
                    .sub(&b_k.mul(&d.v, &mut ops), &mut ops)
                    .rem(&d.u, &mut ops);
                assert!(diff.is_zero(), "Padé congruence A == B*v mod u must hold");
                // Verify u divides B_k^2 * f - A_k^2 exactly
                let num = b_k
                    .sqr(&mut ops)
                    .mul(&curve.f, &mut ops)
                    .sub(&a_k.sqr(&mut ops), &mut ops);
                let (r_res, rem) = num.div_rem(&d.u, &mut ops);
                assert!(rem.is_zero());
                if r_res.gcd(&d.u, &mut ops).deg() > 0 || r_res.gcd(&b_k, &mut ops).deg() > 0 {
                    continue;
                }
                if let QuadSplit::Smooth0Lp { roots } =
                    berlekamp_quad_lp_split(&r_res, &leg, &mut ops)
                {
                    let mut sum = d.clone();
                    for rk in roots {
                        let bv = b_k.eval(rk, &mut ops);
                        let yk =
                            fp_mul(a_k.eval(rk, &mut ops), fp_inv(bv, p, &mut ops), p, &mut ops);
                        sum = curve.add(&sum, &curve.point_divisor(rk, yk, &mut ops), &mut ops);
                    }
                    assert!(
                        curve.is_zero(&sum),
                        "div(A - B*y) = D + sum(rk, A(rk)/B(rk)) must equal 0 in Jac(C_6)"
                    );
                    verified_pade += 1;
                }
            }
        }
        assert!(
            pade_checked >= 200,
            "expected >= 200 valid Padé checks, got {pade_checked}"
        );
        let _ = verified_pade;
    }

    #[test]
    fn test_berlekamp_vs_cz_microbenchmark_consistency() {
        let mb = benchmark_berlekamp_vs_cz(53, 500, 99);
        assert_eq!(mb.n_candidates, 500);
        assert!(mb.pellet_false_positive_bps >= 9500);
        assert!(mb.cz_fpm > 0 && mb.berlekamp_det_fpm > 0);
    }

    #[test]
    fn test_gain_graph_odd_and_even_signed_cycles() {
        // Test both balanced (even) and unbalanced (odd) +-1 signed cycles mod prime r!
        let r = 1_000_000_007u128;
        let mut ops = OpCounter::new();
        let mut g = GainGraph2Lp::new(3, r);
        let u = g.alloc_lp_vertex();
        let v = g.alloc_lp_vertex();
        let w = g.alloc_lp_vertex();
        // True logs: X = [10, 20, 30], L_u = 100, L_v = 200, L_w = 300
        // Odd cycle of +1 signs:
        // L_u + L_v - 300 == 0  => L_u + L_v - 10*X_2 == 0
        g.insert_relation(&[(2, r - 10)], &[(u, 1), (v, 1)], &mut ops);
        // L_v + L_w - 500 == 0  => L_v + L_w - 25*X_1 == 0
        g.insert_relation(&[(1, r - 25)], &[(v, 1), (w, 1)], &mut ops);
        // L_w + L_u - 400 == 0  => L_w + L_u - 40*X_0 == 0 (anchors u -> STAR!)
        g.insert_relation(&[(0, r - 40)], &[(w, 1), (u, 1)], &mut ops);
        // Now a 1LP edge L_u - 10*X_0 == 0 produces a FullRow!
        let emitted = g.insert_relation(&[(0, r - 10)], &[(u, 1)], &mut ops);
        assert!(emitted && !g.full_rows.is_empty());
        // Verify row evaluates to 0 on true vector [10, 20, 30]
        let x_true = [10u128, 20, 30];
        for row in &g.full_rows {
            let mut acc = 0u128;
            for &(c, val) in row {
                acc = (acc + r_mul(val, x_true[c], r, &mut ops)) % r;
            }
            assert_eq!(acc, 0);
        }
    }

    #[test]
    fn test_sparse_wiedemann_over_u128_prime_gt_u64() {
        // Prime r > 2^64: 2^65 + 55 (check primality via Miller-Rabin)
        let mut r = (1u128 << 65) + 1;
        while !crate::jacobi::is_prime_u128(r) {
            r += 2;
        }
        assert!(r > u64::MAX as u128);
        let cols = 12usize;
        let mut rng = Rng64::new(12345);
        let mut ops = OpCounter::new();
        let x_true: Vec<u128> = (0..cols).map(|_| rng.nonzero_mod_r(r)).collect();
        let mut rows = Vec::new();
        for _ in 0..(cols + 6) {
            let mut row = Vec::new();
            let mut sum = 0u128;
            for (j, &xj) in x_true.iter().enumerate().take(cols - 1) {
                if rng.next_u64().is_multiple_of(3) {
                    let v = rng.nonzero_mod_r(r);
                    sum = (sum + r_mul(v, xj, r, &mut ops)) % r;
                    row.push((j, v));
                }
            }
            let last_c = r_mul(
                r - sum % r,
                r_inv(x_true[cols - 1], r, &mut ops),
                r,
                &mut ops,
            );
            row.push((cols - 1, last_c));
            rows.push(row);
        }
        let w = sparse_wiedemann_nullvector(&rows, cols, r, &mut rng, &mut ops)
            .expect("Wiedemann nullvector over u128 prime");
        let ns = nullspace_sparse_mod_r(&rows, cols, r, &mut ops);
        assert_eq!(ns.len(), 1);
        // Check w is a nonzero scalar multiple of x_true
        let ratio = r_mul(w[0], r_inv(x_true[0], r, &mut ops), r, &mut ops);
        for j in 0..cols {
            assert_eq!(w[j], r_mul(ratio, x_true[j], r, &mut ops));
        }
    }

    #[test]
    fn test_all_cyclic_solvers_coordinate_only_e2e_p53() {
        let (curve, _ord, r, d1, d2, d_secret) = make_cyclic_instance(53, 1);

        let res_base = solve_baseline_ic(&curve, &d1, &d2, r, 10).expect("Baseline-IC");
        assert!(res_base.verified && res_base.d_hat == d_secret);

        let res_rho = solve_baseline_rho(&curve, &d1, &d2, r, 10).expect("Baseline-Rho");
        assert!(res_rho.verified && res_rho.d_hat == d_secret);

        let res_l1 = solve_lead_g6_l1(&curve, &d1, &d2, r, 10).expect("Lead-G6-L1");
        assert!(res_l1.verified && res_l1.d_hat == d_secret);

        let res_l2 = solve_lead_g6_l2(&curve, &d1, &d2, r, 10).expect("Lead-G6-L2");
        assert!(res_l2.verified && res_l2.d_hat == d_secret);

        let res_l3 = solve_lead_g6_l3(&curve, &d1, &d2, r, 10).expect("Lead-G6-L3");
        assert!(res_l3.verified && res_l3.d_hat == d_secret);
    }

    #[test]
    fn test_lead_g6_l4_phi6_sextic_certification_and_e2e_recovery() {
        // Construct a smooth genus-6 Phi_6 curve over F_37 with ample affine points (#D_6 >= 50)
        // and run end-to-end homomorphic recovery verified by [d_hat] D_1 == D_2 on Jac(C_6)!
        let p = 37u64;
        let mut rng = Rng64::new(314159);
        let mut found = None;
        for _ in 0..2000 {
            let w1 = (rng.range_u64(p - 2)) + 1;
            let w6 = [
                rng.range_u64(p),
                rng.range_u64(p),
                rng.range_u64(p),
                rng.range_u64(p),
                rng.range_u64(p),
                rng.range_u64(p),
            ];
            let Some(fam) = build_phi6_family(p, 2, 5, w1, &w6) else {
                continue;
            };
            let mut ops = OpCounter::new();
            let Some((model, smooth_pts, canon_pts)) =
                interpolate_and_enumerate_sextic(&fam, &mut ops)
            else {
                continue;
            };
            if model.deg5_null_dim == 0
                && model.deg6_null_dim == 1
                && smooth_pts.len() >= 44
                && canon_pts.len() >= 48
            {
                let curve = HypCurve6::new(fam.f13.clone()).unwrap();
                let Some(ord) = exact_order_general_g6(&curve) else {
                    continue;
                };
                let facs = factor_u128(ord);
                if let Some(&(r, _)) = facs.iter().rev().find(|&&(q, e)| e == 1 && q > 50_000) {
                    found = Some((fam, curve, ord, r, model, smooth_pts.len()));
                    break;
                }
            }
        }
        let (fam, curve, ord, r, model, n_smooth) = found.expect("smooth Phi_6 curve over F_37");
        assert_eq!(model.deg5_null_dim, 0);
        assert_eq!(model.deg6_null_dim, 1);
        assert!(n_smooth >= 44);

        let cof = ord / r;
        let mut ops = OpCounter::new();
        let d1 = loop {
            let cand = curve.scalar_mul(cof, &curve.random_divisor(&mut rng, &mut ops), &mut ops);
            if !curve.is_zero(&cand) && curve.is_zero(&curve.scalar_mul(r, &cand, &mut ops)) {
                break cand;
            }
        };
        let d_secret = (rng.next_u128() % (r - 2)) + 2;
        let d2 = curve.scalar_mul(d_secret, &d1, &mut ops);

        let out = solve_lead_g6_l4_phi6(&fam, &curve, &d1, &d2, r, 7)
            .expect("Lead-G6-L4 Phi_6 plane-sextic solve");
        assert!(out.verified);
        assert_eq!(out.d_hat, d_secret);
        assert_eq!(curve.scalar_mul(out.d_hat, &d1, &mut ops), d2);
    }

    #[test]
    fn test_negative_controls_off_curve_and_non_subgroup() {
        let (curve, ord, r, d1, d2, _secret) = make_cyclic_instance(53, 2);
        let mut ops = OpCounter::new();

        // 1. Off-curve mutated v polynomial failing u | (f - v^2)
        let mut bad_v = d2.v.clone();
        if bad_v.c.is_empty() {
            bad_v.c.push(1);
        } else {
            bad_v.c[0] = (bad_v.c[0] + 1) % curve.p;
        }
        let d2_off_curve = Div6 {
            u: d2.u.clone(),
            v: bad_v,
        };
        assert!(!curve.is_valid_divisor(&d2_off_curve, &mut ops));
        assert!(solve_baseline_ic(&curve, &d1, &d2_off_curve, r, 1).is_none());
        assert!(solve_baseline_rho(&curve, &d1, &d2_off_curve, r, 1).is_none());
        assert!(solve_lead_g6_l1(&curve, &d1, &d2_off_curve, r, 1).is_none());
        assert!(solve_lead_g6_l2(&curve, &d1, &d2_off_curve, r, 1).is_none());
        assert!(solve_lead_g6_l3(&curve, &d1, &d2_off_curve, r, 1).is_none());

        // 2. Valid Jacobian divisor OUTSIDE <d1> (nonzero cofactor torsion component, [r] d2_out != 0)
        assert!(ord / r > 1);
        let mut rng = Rng64::new(555);
        let d2_non_sub = loop {
            let cand = curve.random_divisor(&mut rng, &mut ops);
            if !curve.is_zero(&curve.scalar_mul(r, &cand, &mut ops)) {
                break cand;
            }
        };
        assert!(curve.is_valid_divisor(&d2_non_sub, &mut ops));
        assert!(solve_baseline_ic(&curve, &d1, &d2_non_sub, r, 1).is_none());
        assert!(solve_baseline_rho(&curve, &d1, &d2_non_sub, r, 1).is_none());
        assert!(solve_lead_g6_l1(&curve, &d1, &d2_non_sub, r, 1).is_none());
        assert!(solve_lead_g6_l2(&curve, &d1, &d2_non_sub, r, 1).is_none());
        assert!(solve_lead_g6_l3(&curve, &d1, &d2_non_sub, r, 1).is_none());
    }

    #[test]
    fn test_deterministic_bitwise_replay_across_all_arms() {
        let (curve, _ord, r, d1, d2, _) = make_cyclic_instance(53, 3);
        let a1 = solve_baseline_ic(&curve, &d1, &d2, r, 77).unwrap();
        let a2 = solve_baseline_ic(&curve, &d1, &d2, r, 77).unwrap();
        assert_eq!((a1.d_hat, a1.ops, a1.trials), (a2.d_hat, a2.ops, a2.trials));

        let b1 = solve_lead_g6_l1(&curve, &d1, &d2, r, 77).unwrap();
        let b2 = solve_lead_g6_l1(&curve, &d1, &d2, r, 77).unwrap();
        assert_eq!((b1.d_hat, b1.ops, b1.trials), (b2.d_hat, b2.ops, b2.trials));

        let c1 = solve_lead_g6_l2(&curve, &d1, &d2, r, 77).unwrap();
        let c2 = solve_lead_g6_l2(&curve, &d1, &d2, r, 77).unwrap();
        assert_eq!((c1.d_hat, c1.ops, c1.trials), (c2.d_hat, c2.ops, c2.trials));

        let e1 = solve_lead_g6_l3(&curve, &d1, &d2, r, 77).unwrap();
        let e2 = solve_lead_g6_l3(&curve, &d1, &d2, r, 77).unwrap();
        assert_eq!((e1.d_hat, e1.ops, e1.trials), (e2.d_hat, e2.ops, e2.trials));

        let f1 = solve_baseline_rho(&curve, &d1, &d2, r, 77).unwrap();
        let f2 = solve_baseline_rho(&curve, &d1, &d2, r, 77).unwrap();
        assert_eq!((f1.d_hat, f1.ops, f1.trials), (f2.d_hat, f2.ops, f2.trials));
    }

    #[test]
    fn test_aa_control_baseline_ic_zero_bias() {
        let (curve, _ord, r, d1, d2, d_secret) = make_cyclic_instance(53, 4);
        let run_a = solve_baseline_ic(&curve, &d1, &d2, r, 100).unwrap();
        let run_b = solve_baseline_ic(&curve, &d1, &d2, r, 200).unwrap();
        assert_eq!(run_a.d_hat, d_secret);
        assert_eq!(run_b.d_hat, d_secret);
        let ratio = (run_a.ops.fpm() as f64) / (run_b.ops.fpm() as f64);
        assert!(
            ratio > 0.3 && ratio < 3.0,
            "A/A ratio out of expected variance: {ratio}"
        );
    }

    #[test]
    fn test_split_pellet_cz_matches_berlekamp_det() {
        let p = 79u64;
        let mut ops_setup = OpCounter::new();
        let leg = build_legendre_table(p, &mut ops_setup);
        let mut u = Poly::one(p);
        for rt in [2u64, 11, 23, 37, 51, 71] {
            u = u.mul(
                &Poly::from_vec(vec![fp_neg(rt, p, &mut ops_setup), 1], p),
                &mut ops_setup,
            );
        }
        let mut ops_cz = OpCounter::new();
        let mut ops_bk = OpCounter::new();
        let mut rng_cz = Rng64::new(999);
        let r_cz = split_completely_pellet_cz(&u, &leg, &mut rng_cz, &mut ops_cz).unwrap();
        let r_bk = split_completely_berlekamp_det(&u, &mut ops_bk).unwrap();
        assert_eq!(r_cz, vec![2, 11, 23, 37, 51, 71]);
        assert_eq!(r_bk, vec![2, 11, 23, 37, 51, 71]);
    }

    #[test]
    fn test_diem_plane_sextic_lines_p853() {
        let cert = certify_diem_plane_sextic_lines(853, 1).expect("Diem sextic lines at p=853");
        assert_eq!(cert.deg5_null_dim, 0);
        assert_eq!(cert.deg6_null_dim, 1);
        assert!(cert.split_lines_deg4 >= 600);
        assert!(cert.full_rows_2lp > cert.fb_size);
    }
}

//! Pure-Rust Round-2 Genus-6 (`g = 6`) Pure Index-Calculus & Point-Splitting Crate.
//!
//! Strictly general ordinary asymmetric curves (`Aut = {+-1}`, ordinary Cartier-Manin rank 6,
//! non-anomalous, high embedding degree, `j != 0, 1728` on covers) and strictly pure index
//! calculus (zero generic walk or collision routines anywhere).

pub mod curve;
pub mod field;
pub mod kedlaya;
pub mod linalg;
pub mod phi6;
pub mod poly;
pub mod solvers;

/// Select a validated general ordinary asymmetric genus-6 curve `C_6 : y^2 = f_{13}(x)` over `F_p`
/// with exact Kedlaya Jacobian order `#J(C_6)(F_p)` and prime subgroup order `r` satisfying
/// `v_r(#J) == 1`, `r >= min_r`, `|FB| < 0.5 * sqrt(r)`, non-anomalous, and high embedding degree.
pub fn select_general_ordinary_curve(p: u64, seed: u64) -> (curve::HypCurve6, u128, u128) {
    let mut rng = field::Rng64::from_tagged("select_gen_ord_g6", p, seed);
    let min_r = ((p as u128) * 1800).max(50_000);
    for _ in 0..5000 {
        let mut c = vec![0u64; 14];
        c[13] = 1;
        c[12] = 0; // depressed monic
        for slot in c.iter_mut().take(12) {
            *slot = rng.range_u64(p);
        }
        // Ensure multiple nonzero even and odd interior coefficients
        if c[2] == 0 {
            c[2] = 1;
        }
        if c[3] == 0 {
            c[3] = 2 % p;
        }
        if c[5] == 0 {
            c[5] = 3 % p;
        }
        if c[8] == 0 {
            c[8] = 5 % p;
        }
        let f = poly::Poly::from_vec(c, p);
        let Ok(crv) = curve::HypCurve6::new_general_ordinary(f) else {
            continue;
        };
        let mut ops_fb = field::OpCounter::new();
        let (fb, _) = crv.enumerate_points(&mut ops_fb);
        // Require at least median point density (#C_6(F_p) >= p + 5, i.e. |FB| >= p/2 + 2)
        if fb.len() < ((p as usize) / 2 + 2).max(16) {
            continue;
        }
        let Some(ord) = kedlaya::kedlaya_order_g6(&crv) else {
            continue;
        };
        let facs = field::factor_u128(ord);
        for &(r, e) in facs.iter().rev() {
            if e == 1
                && r >= min_r
                && ((fb.len() + 2) as f64) < 0.5 * (r as f64).sqrt()
                && curve::assert_ordinary_general_g6(&crv, Some(ord), Some(r)).is_ok()
            {
                return (crv, ord, r);
            }
        }
    }
    panic!("failed to select general ordinary genus-6 curve for p={p}");
}

/// Select a validated general asymmetric ordinary `Phi_6` polynomial-cubic curve over `p > 720`
/// (with `j(h) != 0, 1728`), certified degree-6 plane sextic `d5 = 0, d6 = 1`, exact Kedlaya
/// `u128` order `#J(C_6)(F_p)`, and prime subgroup order `r` with `v_r(#J) == 1`.
pub fn select_above_threshold_phi6_curve(
    p: u64,
    seed: u64,
) -> (phi6::Phi6Family, curve::HypCurve6, u128, u128) {
    let mut rng = field::Rng64::from_tagged("select_phi6_gt720", p, seed);
    let min_r = (p as u128) * 10_000;
    for _iter in 0..500 {
        let a = rng.range_u64(p - 1) + 1;
        let b = rng.range_u64(p - 1) + 1;
        let w1 = rng.range_u64(p - 2) + 1;
        let w6 = [
            rng.range_u64(p),
            rng.range_u64(p),
            rng.range_u64(p),
            rng.range_u64(p),
            rng.range_u64(p),
            rng.range_u64(p),
        ];
        let Some(fam) = phi6::build_phi6_family(p, a, b, w1, &w6) else {
            continue;
        };
        let mut ops = field::OpCounter::new();
        let Some((model, smooth, _)) = phi6::interpolate_and_enumerate_sextic(&fam, &mut ops)
        else {
            continue;
        };
        // Plane-sextic split-line density scales as (|D'_6| / p)^6 * (p^2 / 720).
        // Selecting |D'_6| >= p + 60 at p = 733 (~1170 lines >> 790 pts), >= p + 25 at p = 853,
        // and >= p at p = 997 ensures ample 2LP line-section excess in ~50k..90k trials!
        let min_smooth = if p < 800 {
            (p as usize) + 60
        } else if p < 900 {
            (p as usize) + 25
        } else {
            p as usize
        };
        if model.deg5_null_dim != 0 || model.deg6_null_dim != 1 || smooth.len() < min_smooth {
            continue;
        }
        let Ok(crv) = curve::HypCurve6::new_general_ordinary(fam.f13.clone()) else {
            continue;
        };
        let Some(ord) = kedlaya::kedlaya_order_g6(&crv) else {
            continue;
        };
        let facs = field::factor_u128(ord);
        for &(r, e) in facs.iter().rev() {
            if e == 1
                && r >= min_r
                && (smooth.len() as f64) < 0.5 * (r as f64).sqrt()
                && curve::assert_ordinary_general_g6(&crv, Some(ord), Some(r)).is_ok()
            {
                return (fam, crv, ord, r);
            }
        }
    }
    panic!("failed to select above-threshold Phi_6 curve for p={p}");
}

/// Sample a coordinate-only target pair `(D_1, D_2 = [d_secret] D_1)` in the prime-`r` subgroup.
pub fn sample_target_pair(
    curve: &curve::HypCurve6,
    ord: u128,
    r: u128,
    seed: u64,
    tag: &str,
) -> (curve::Div6, curve::Div6, u128) {
    let cof = ord / r;
    let mut ops = field::OpCounter::new();
    let mut rng = field::Rng64::from_tagged(tag, curve.p, seed);
    let d1 = loop {
        let cand = curve.scalar_mul(cof, &curve.random_divisor(&mut rng, &mut ops), &mut ops);
        if !curve.is_zero(&cand) && curve.is_zero(&curve.scalar_mul(r, &cand, &mut ops)) {
            break cand;
        }
    };
    let d_secret = (rng.next_u128() % (r - 2)) + 2;
    let d2 = curve.scalar_mul(d_secret, &d1, &mut ops);
    (d1, d2, d_secret)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::{
        assert_nonspecial_elliptic, assert_ordinary_general_g6, CurveRejectReason, Div6, HypCurve6,
        SplitEvenModel6,
    };
    use crate::field::{
        crt_combine_u64, fp_batch_invert, fp_mul, is_prime_u128, r_mul, rational_reconstruct,
        BigInt, BigUint, OpCounter, Rng64,
    };
    use crate::kedlaya::{
        cartier_manin_lpoly_mod_p, count_curve_points_fp, kedlaya_lpoly_and_order_g6,
    };
    use crate::linalg::{
        backsubstitute_contracted_logs, contract_2core_dcap, sparse_wiedemann_nullvector,
    };
    use crate::phi6::solve_r2_l3_phi6_plane_sextic_diem;
    use crate::poly::{build_factor_base_product, Poly, SubproductTree};
    use crate::solvers::{
        benchmark_r2_l2_batch_crossover, benchmark_r2_l4_dcap_contraction,
        solve_frozen_r1_cantor_ic, solve_frozen_r1_odd_pencil_sieve_ic, solve_frozen_r1_quad2lp_ic,
        solve_r2_l1_split_even_pade, solve_r2_l2_remainder_tree_ic, solve_r2_l3_gray_sieve,
        solve_r2_l4_order_free,
    };

    #[test]
    fn test_nonspecial_ordinary_curve_rejections() {
        let p = 53u64;
        // 1. j = 0 elliptic / cubic parameter rejected
        assert_eq!(
            assert_nonspecial_elliptic(p, 0, 7),
            Err(CurveRejectReason::SpecialEllipticJZero)
        );
        // 2. j = 1728 elliptic / cubic parameter rejected
        assert_eq!(
            assert_nonspecial_elliptic(p, 5, 0),
            Err(CurveRejectReason::SpecialEllipticJ1728)
        );
        // 3. Singular elliptic / cubic discriminant rejected (4*(-3)^3 + 27*2^2 = 0)
        assert_eq!(
            assert_nonspecial_elliptic(p, p - 3, 2),
            Err(CurveRejectReason::SingularDiscriminant)
        );
        // 4. Valid non-special elliptic parameter accepted
        assert!(assert_nonspecial_elliptic(p, 2, 5).is_ok());

        // 5. Isotrivial cyclic y^2 = x^{13} + 5 rejected
        let mut c_cyc = vec![0u64; 14];
        c_cyc[13] = 1;
        c_cyc[0] = 5;
        assert_eq!(
            HypCurve6::new_general_ordinary(Poly::from_vec(c_cyc, p)).unwrap_err(),
            CurveRejectReason::IsotrivialOrExtraAutomorphism
        );

        // 6. Isotrivial y^2 = x^{13} + 5*x rejected
        let mut c_ax = vec![0u64; 14];
        c_ax[13] = 1;
        c_ax[1] = 5;
        assert_eq!(
            HypCurve6::new_general_ordinary(Poly::from_vec(c_ax, p)).unwrap_err(),
            CurveRejectReason::IsotrivialOrExtraAutomorphism
        );

        // 7. Singular curve (double root at x = 0) rejected
        let mut c_sing = vec![0u64; 14];
        c_sing[13] = 1;
        c_sing[7] = 3;
        c_sing[4] = 2;
        c_sing[2] = 1; // divisible by x^2!
        assert_eq!(
            HypCurve6::new_general_ordinary(Poly::from_vec(c_sing, p)).unwrap_err(),
            CurveRejectReason::SingularDiscriminant
        );

        // 8. Anomalous subgroup r == p and low embedding degree rejected on an ordinary curve
        let (crv, ord, _r) = select_general_ordinary_curve(31, 1);
        assert_eq!(
            assert_ordinary_general_g6(&crv, Some(ord), Some(31)),
            Err(CurveRejectReason::AnomalousOrder)
        );
        // Anomalous #J == p^6 rejected
        let p6 = 31u128.pow(6);
        assert_eq!(
            assert_ordinary_general_g6(&crv, Some(p6), None),
            Err(CurveRejectReason::AnomalousOrder)
        );
        // Low embedding degree: r = 3 divides 31^1 - 1 = 30
        assert_eq!(
            assert_ordinary_general_g6(&crv, Some(ord), Some(3)),
            Err(CurveRejectReason::LowEmbeddingDegree)
        );
    }

    #[test]
    fn test_montgomery_batch_invert_and_crt_rational_reconstruct() {
        let p = 101u64;
        let mut ops = OpCounter::new();
        let vals: Vec<u64> = (1..40).collect();
        let invs = fp_batch_invert(&vals, p, &mut ops);
        assert_eq!(ops.finv, 1);
        for (&v, &iv) in vals.iter().zip(invs.iter()) {
            assert_eq!(fp_mul(v, iv, p, &mut ops), 1);
        }

        // Exact multi-prime CRT + Wang rational reconstruction of -123456789 / 987654321
        let q1 = 2_305_843_009_213_693_951u64; // 2^61 - 1 (prime)
        let q2 = 2_305_843_009_213_693_907u64;
        assert!(is_prime_u128(q1 as u128));
        assert!(is_prime_u128(q2 as u128));
        let num_true = -123_456_789i64;
        let den_true = 987_654_323u64; // coprime to num_true
        let mut pairs = Vec::new();
        for &q in &[q1, q2] {
            let num_m = (q as u128) - (num_true.unsigned_abs() as u128);
            let inv_d = crate::field::mod_u128_inv_raw(den_true as u128, q as u128).unwrap();
            let res = ((num_m * inv_d) % (q as u128)) as u64;
            pairs.push((res, q));
        }
        let (x_crt, m_crt) = crt_combine_u64(&pairs);
        let (rec_n, rec_d) = rational_reconstruct(&x_crt, &m_crt).expect("rational recon");
        assert_eq!(rec_n, BigInt::from_i64(num_true));
        assert_eq!(rec_d, BigUint::from_u64(den_true));
    }

    #[test]
    fn test_kedlaya_matches_cartier_manin_and_point_count() {
        let (crv, ord, _r) = select_general_ordinary_curve(31, 7);
        let (l_coeffs, ord_k) = kedlaya_lpoly_and_order_g6(&crv).expect("kedlaya");
        assert_eq!(ord, ord_k);
        // Cross-check a_1 against direct #C_6(F_p)
        let n1 = count_curve_points_fp(&crv.f);
        assert_eq!(l_coeffs[1], n1 - (crv.p as i128 + 1));
        // Cross-check a_1..a_6 mod p against Cartier-Manin det(I_6 - T*M) mod p
        let mut ops = OpCounter::new();
        let cm = cartier_manin_lpoly_mod_p(&crv.f, &mut ops);
        let pf = crv.p as i128;
        for k in 1..=6usize {
            let ak_mod_p = l_coeffs[k].rem_euclid(pf) as u64;
            assert_eq!(ak_mod_p, cm[k], "L-poly coeff a_{k} mod p mismatch");
        }
        // Check annihilator on 3 random divisors
        let mut rng = Rng64::new(999);
        for _ in 0..3 {
            let d = crv.random_divisor(&mut rng, &mut ops);
            assert!(crv.is_zero(&crv.scalar_mul(ord, &d, &mut ops)));
        }
    }

    #[test]
    fn test_r2_l1_split_even_pade_principal_divisor_identity() {
        let (crv, _ord, _r) = select_general_ordinary_curve(41, 3);
        let mut ops = OpCounter::new();
        let model = SplitEvenModel6::from_curve(&crv, &mut ops).expect("even model");
        assert_eq!(model.f14.deg(), 14);
        assert!(model.h_rem.deg() <= 6);
        let p0_div = Div6::from_point(model.x0, model.y0, crv.p, &mut ops);
        let leg = crate::field::build_legendre_table(crv.p, &mut ops);
        let mut rng = Rng64::new(42);
        let mut rng_cz = Rng64::new(43);

        let mut verified_pade_relations = 0usize;
        for _ in 0..2000 {
            let d = crv.random_divisor(&mut rng, &mut ops);
            let Some((cu, cv)) = model.push_divisor_to_even(&d, &mut ops) else {
                continue;
            };
            // Verify V^2 == F_{14} (mod U)
            assert!(model
                .f14
                .sub(&cv.sqr(&mut ops), &mut ops)
                .rem(&cu, &mut ops)
                .is_zero());
            let cands = model.pade_degree6_norms(&cu, &cv, &mut ops);
            assert!(!cands.is_empty());
            for c in cands {
                // Every Padé norm MUST have degree <= 6 (strictly reversing R1's odd-model deg 9/11!)
                assert!(c.r_poly.deg() <= 6);
                if c.k_deg_b > 0 && c.b_poly.gcd(&c.r_poly, &mut ops).deg() > 0 {
                    continue;
                }
                if let Some(roots) =
                    crate::poly::split_completely_pellet_cz(&c.r_poly, &leg, &mut rng_cz, &mut ops)
                {
                    let v_res = if c.k_deg_b == 0 {
                        c.a_poly.rem(&c.r_poly, &mut ops)
                    } else {
                        let (_, s_inv, _) = c.b_poly.xgcd(&c.r_poly, &mut ops);
                        c.a_poly.mul(&s_inv, &mut ops).rem(&c.r_poly, &mut ops)
                    };
                    // Check exact principal divisor identity on Jac(C_6):
                    // D + sum (Q_j - infty) + (2k + 8 - deg R) * (P_0 - infty) == O!
                    let mut acc = d.clone();
                    for &rx in &roots {
                        let ry = v_res.eval(rx, &mut ops);
                        if let Some((ox, oy)) = model.map_point_to_odd(rx, ry, &mut ops) {
                            let q_div = Div6::from_point(ox, oy, crv.p, &mut ops);
                            acc = crv.add(&acc, &q_div, &mut ops);
                        }
                    }
                    let reg_m = (2 * c.k_deg_b + 8 - (c.r_poly.deg() as usize)) as u128;
                    let reg_div = crv.scalar_mul(reg_m, &p0_div, &mut ops);
                    acc = crv.add(&acc, &reg_div, &mut ops);
                    assert!(
                        crv.is_zero(&acc),
                        "R2-L1 principal divisor identity failed for k={}, deg={}",
                        c.k_deg_b,
                        c.r_poly.deg()
                    );
                    verified_pade_relations += 1;
                    if verified_pade_relations >= 5 {
                        return;
                    }
                }
            }
        }
        assert!(verified_pade_relations >= 3);
    }

    #[test]
    fn test_r2_l2_bernstein_remainder_tree_exactness() {
        let (crv, _ord, _r) = select_general_ordinary_curve(53, 5);
        let mut ops = OpCounter::new();
        let (fb, _) = crv.enumerate_points(&mut ops);
        let xs: Vec<u64> = fb.iter().map(|&(x, _)| x).collect();
        let p_fb = build_factor_base_product(&xs, crv.p, &mut ops);
        let mut rng = Rng64::new(777);
        let mut batch = Vec::new();
        while batch.len() < 32 {
            let d = crv.random_divisor(&mut rng, &mut ops);
            if d.u.deg() == 6 {
                batch.push(d.u);
            }
        }
        let tree = SubproductTree::build(&batch, &mut ops);
        let rems = tree.remainders(&p_fb, &mut ops);
        assert_eq!(rems.len(), batch.len());
        for (u, r_tree) in batch.iter().zip(rems.iter()) {
            let r_direct = p_fb.rem(u, &mut ops);
            assert_eq!(r_tree, &r_direct, "remainder tree mismatch");
        }
        let bench = benchmark_r2_l2_batch_crossover(&crv, &[8, 32], 128, 1);
        assert_eq!(bench.len(), 2);
        assert!(bench[0].total_fpm > 0 && bench[1].total_fpm > 0);
    }

    #[test]
    fn test_r2_l3_gray_sieve_fmul_amortization_and_e2e() {
        let (crv, ord, r) = select_general_ordinary_curve(53, 2);
        let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, 1, "test_gray");
        let out = solve_r2_l3_gray_sieve(&crv, &d1, &d2, r, 1).expect("R2-L3 GraySieve");
        assert!(out.verified);
        assert_eq!(out.d_hat, d_secret);
        // Verify rank-1 Gray-code sliding-window amortization <= 2.5 fmul per FB step!
        assert!(
            out.fmul_per_fb_step > 0.0 && out.fmul_per_fb_step <= 2.5,
            "expected <= 2.5 fmul/FB step, got {}",
            out.fmul_per_fb_step
        );
    }

    #[test]
    fn test_r2_l4_dcap_2core_contraction_and_backsub_exactness() {
        let r = 1_000_003u128;
        let n_fb = 8usize;
        let n_lp = 6usize;
        let tot = n_fb + n_lp;
        let mut rng = Rng64::new(2026);
        let mut ops = OpCounter::new();
        let x_true: Vec<u128> = (0..tot).map(|_| rng.nonzero_mod_r(r)).collect();

        // Generate 22 sparse rows with 0..2 LP columns satisfied by x_true
        let mut rows = Vec::new();
        for i in 0..22usize {
            let mut rw = Vec::new();
            let mut sum = 0u128;
            for (j, &xj) in x_true.iter().enumerate().take(n_fb - 1) {
                if (i + j) % 2 == 0 {
                    let v = rng.nonzero_mod_r(r);
                    sum = (sum + r_mul(v, xj, r, &mut ops)) % r;
                    rw.push((j, v));
                }
            }
            if i >= 6 {
                let lp1 = n_fb + (i % n_lp);
                let v1 = 1u128;
                sum = (sum + r_mul(v1, x_true[lp1], r, &mut ops)) % r;
                rw.push((lp1, v1));
            }
            if i >= 12 {
                let lp2 = n_fb + ((i + 1) % n_lp);
                let v2 = r - 1;
                sum = (sum + r_mul(v2, x_true[lp2], r, &mut ops)) % r;
                rw.push((lp2, v2));
            }
            let last_c = r_mul(
                (r - sum % r) % r,
                crate::field::r_inv(x_true[n_fb - 1], r, &mut ops),
                r,
                &mut ops,
            );
            if last_c != 0 {
                rw.push((n_fb - 1, last_c));
            }
            rows.push(rw);
        }

        let res = contract_2core_dcap(&rows, n_fb, tot, 3, 20, r, &mut ops);
        assert!(res.remaining_lp_cols <= res.initial_lp_cols);
        let core_sol =
            sparse_wiedemann_nullvector(&res.active_rows, res.active_cols.len(), r, 99, &mut ops)
                .expect("wiedemann core");
        let full = backsubstitute_contracted_logs(&res, &core_sol, r, &mut ops);
        // Verify full solution is proportional to x_true across all recovered columns!
        let scale = r_mul(
            full[0].unwrap(),
            crate::field::r_inv(x_true[0], r, &mut ops),
            r,
            &mut ops,
        );
        for (j, opt) in full.iter().enumerate() {
            if let Some(val) = opt {
                assert_eq!(*val, r_mul(scale, x_true[j], r, &mut ops));
            }
        }
    }

    #[test]
    fn test_all_ic_arms_e2e_general_ordinary_p53() {
        let (crv, ord, r) = select_general_ordinary_curve(53, 1);
        let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, 1, "test_all_p53");

        let o_cantor = solve_frozen_r1_cantor_ic(&crv, &d1, &d2, r, 1).expect("R1-Cantor");
        let o_quad = solve_frozen_r1_quad2lp_ic(&crv, &d1, &d2, r, 1).expect("R1-Quad2LP");
        let o_odd = solve_frozen_r1_odd_pencil_sieve_ic(&crv, &d1, &d2, r, 1).expect("R1-OddSieve");
        let o_l1 = solve_r2_l1_split_even_pade(&crv, &d1, &d2, r, 1).expect("R2-L1");
        let o_l2 = solve_r2_l2_remainder_tree_ic(&crv, &d1, &d2, r, 32, 1).expect("R2-L2");
        let o_l3 = solve_r2_l3_gray_sieve(&crv, &d1, &d2, r, 1).expect("R2-L3");

        for o in [&o_cantor, &o_quad, &o_odd, &o_l1, &o_l2, &o_l3] {
            assert!(o.verified, "{} failed verification", o.arm);
            assert_eq!(o.d_hat, d_secret, "{} wrong scalar", o.arm);
            assert!(
                o.fb_over_sqrt_r < 0.5,
                "{} violated |FB|<0.5*sqrt(r)",
                o.arm
            );
        }

        // Also test D_cap contraction benchmark helper
        let (dcap_rows, tree_nnz, _, _) =
            benchmark_r2_l4_dcap_contraction(&crv, r, 1).expect("dcap bench");
        assert_eq!(dcap_rows.len(), 3);
        assert!(tree_nnz > 0);
    }

    #[test]
    fn test_r2_l4_order_free_crt_wiedemann_e2e() {
        let (crv, ord, r) = select_general_ordinary_curve(31, 1);
        let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, 2, "test_ord_free");
        // Solver receives ZERO order information!
        let (out, crt_primes_used) =
            solve_r2_l4_order_free(&crv, &d1, &d2, 2).expect("order-free solve");
        assert!(out.verified);
        assert_eq!(out.recovered_order, r);
        assert_eq!(out.d_hat, d_secret);
        assert!(crt_primes_used >= 2);
    }

    #[test]
    fn test_r2_l3_above_threshold_phi6_plane_sextic_diem_e2e_p733() {
        let (fam, crv, ord, r) = select_above_threshold_phi6_curve(733, 1);
        let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, 1, "test_phi6_733");
        let res =
            solve_r2_l3_phi6_plane_sextic_diem(&fam, &crv, &d1, &d2, r, 1).expect("Phi6 p=733 E2E");
        assert!(res.outcome.verified);
        assert_eq!(res.outcome.d_hat, d_secret);
        assert_eq!(res.deg5_null_dim, 0);
        assert_eq!(res.deg6_null_dim, 1);
        assert!(res.split_lines_deg4 >= res.outcome.fb_size as u64);
    }

    #[test]
    fn test_negative_controls_and_bitwise_replay() {
        let (crv, ord, r) = select_general_ordinary_curve(53, 1);
        let (d1, d2, _) = sample_target_pair(&crv, ord, r, 3, "test_neg");

        // 1. Off-curve mutated divisor rejected by all arms
        let mut bad_d2 = d2.clone();
        bad_d2.v = Poly::from_vec(vec![(d2.v.coeff(0) + 1) % crv.p], crv.p);
        assert!(solve_frozen_r1_cantor_ic(&crv, &d1, &bad_d2, r, 1).is_none());
        assert!(solve_frozen_r1_quad2lp_ic(&crv, &d1, &bad_d2, r, 1).is_none());
        assert!(solve_frozen_r1_odd_pencil_sieve_ic(&crv, &d1, &bad_d2, r, 1).is_none());
        assert!(solve_r2_l1_split_even_pade(&crv, &d1, &bad_d2, r, 1).is_none());
        assert!(solve_r2_l2_remainder_tree_ic(&crv, &d1, &bad_d2, r, 32, 1).is_none());
        assert!(solve_r2_l3_gray_sieve(&crv, &d1, &bad_d2, r, 1).is_none());
        assert!(solve_r2_l4_order_free(&crv, &d1, &bad_d2, 1).is_none());

        // 2. Out-of-subgroup divisor (not killed by r) rejected by all arms
        let mut ops = OpCounter::new();
        let mut rng = Rng64::new(555);
        let non_sub = loop {
            let cand = crv.random_divisor(&mut rng, &mut ops);
            if !crv.is_zero(&crv.scalar_mul(r, &cand, &mut ops)) {
                break cand;
            }
        };
        assert!(solve_r2_l1_split_even_pade(&crv, &d1, &non_sub, r, 1).is_none());
        assert!(solve_r2_l2_remainder_tree_ic(&crv, &d1, &non_sub, r, 32, 1).is_none());
        assert!(solve_r2_l3_gray_sieve(&crv, &d1, &non_sub, r, 1).is_none());

        // 3. Deterministic bitwise replay on R2-L3 GraySieve
        let r_a = solve_r2_l3_gray_sieve(&crv, &d1, &d2, r, 9).expect("replay A");
        let r_b = solve_r2_l3_gray_sieve(&crv, &d1, &d2, r, 9).expect("replay B");
        assert_eq!(r_a.d_hat, r_b.d_hat);
        assert_eq!(r_a.ops, r_b.ops);
        assert_eq!(r_a.trials, r_b.trials);
    }

    #[test]
    fn test_pellet_sign_parity_and_karatsuba_exactness() {
        use crate::field::build_legendre_table;
        use crate::poly::{pellet_disc_symbol, split_completely_pellet_cz};
        for &p in &[41u64, 53, 59, 67] {
            let mut ops = OpCounter::new();
            let leg = build_legendre_table(p, &mut ops);
            let mut rng = Rng64::new(p * 17 + 3);
            // Build split degree-6 polynomial and confirm Pellet symbol == 1 on BOTH p=1,3 mod 4!
            let mut u = Poly::one(p);
            for r_val in 1..=6u64 {
                u = u.mul(&Poly::from_vec(vec![p - r_val, 1], p), &mut ops);
            }
            assert_eq!(pellet_disc_symbol(&u, &leg, &mut ops), 1);
            let roots = split_completely_pellet_cz(&u, &leg, &mut rng, &mut ops).expect("split");
            assert_eq!(roots, vec![1, 2, 3, 4, 5, 6]);

            // Karatsuba vs schoolbook parity on degree-40 polynomials
            let c1: Vec<u64> = (0..41).map(|_| rng.next_u64() % p).collect();
            let c2: Vec<u64> = (0..41).map(|_| rng.next_u64() % p).collect();
            let p1 = Poly::from_vec(c1, p);
            let p2 = Poly::from_vec(c2, p);
            let prod_fast = p1.mul(&p2, &mut ops);
            let mut expected = vec![0u64; 81];
            for (i, &a) in p1.c.iter().enumerate() {
                for (j, &b) in p2.c.iter().enumerate() {
                    expected[i + j] = (expected[i + j] + (a * b) % p) % p;
                }
            }
            assert_eq!(prod_fast, Poly::from_vec(expected, p));
        }
    }

    #[test]
    fn test_r2_l4_order_free_multi_prime_p29_p37() {
        for &p in &[29u64, 31, 37] {
            let (crv, ord, r) = select_general_ordinary_curve(p, 1);
            for s in 1..=3u64 {
                let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, s, "r2_suite4_ordfree");
                let (out, crt_primes) = solve_r2_l4_order_free(&crv, &d1, &d2, s)
                    .unwrap_or_else(|| panic!("order-free failed p={} s={}", p, s));
                assert!(out.verified);
                assert_eq!(out.recovered_order, r);
                assert_eq!(out.d_hat, d_secret);
                assert!(crt_primes >= 2);
            }
        }
    }
}

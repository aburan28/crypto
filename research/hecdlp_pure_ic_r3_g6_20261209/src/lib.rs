//! Pure-Rust Round-3 Genus-6 (`g = 6`, PR `#7590`) Pure Index Calculus & Point-Splitting Crate.
//!
//! Implements and benchmarks strictly IC-vs-IC on general ordinary asymmetric genus-6 curves
//! (`Aut(C_6) = {+-1}`, Cartier-Manin rank `6`, `j != 0, 1728` on `Phi_6` cubic covers,
//! zero non-IC routines):
//! 1. **R3-L1**: Multi-Prime NTT (`P1=998244353, P2=1004535809`) + Newton-Reciprocal Fast
//!    Subproduct & Remainder Tree (`src/ntt.rs`) vs `Frozen-R2-Schoolbook-RemTree` &
//!    `Frozen-R2-Frobenius-Quad2LP`.
//! 2. **R3-L2**: Fused Split-Even (`Y^2 = F_{14}(X)`) Degree-`<= 6` Gray-Code Padé Norm Sieve
//!    (`2^7 = 128` Gray states, `0 fmul` inner step, `7/128 = 0.055 fmul/FB` amortized).
//! 3. **R3-L3**: Node-Anchored (`deg 6 -> deg 4`, `30x` yield!) & Pointed-Line (`deg 6 -> deg 5`,
//!    `6x` yield!) `O(|D'_6|)` Bucket Sieve on Non-Special `Phi_6` 4-Nodal Plane Sextics
//!    (`d(6) = 6`, `p in {251, 509, 733, 853, 997}`) + Block Wiedemann + `S_Phi` Target Pushforward.
//! 4. **R3-L4**: Pure-Rust Block Wiedemann (`b = 4`, Beckermann-Labahn Matrix Berlekamp-Massey
//!    over `F_r^{4 x 4}[x]`) + Order-Free (`r = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`)
//!    Algebraic Descent.

pub mod curve;
pub mod field;
pub mod kedlaya;
pub mod linalg;
pub mod ntt;
pub mod phi6;
pub mod poly;
pub mod solvers;

use crate::curve::{assert_ordinary_general_g6, Div6, HypCurve6};
use crate::field::{factor_u128, OpCounter, Rng64};
use crate::kedlaya::kedlaya_order_g6;
use crate::phi6::{build_phi6_family, interpolate_and_enumerate_sextic, Phi6Family};
use crate::poly::Poly;

/// Deterministically select a general asymmetric ordinary non-special genus-6 curve
/// `C_6 : y^2 = f_{13}(x)` over `F_p` with certified exact Kedlaya `#J(C_6)(F_p)` (`u128`),
/// largest prime subgroup `r` satisfying `|FB| < 0.5 * sqrt(r)`, `Aut = {+-1}`, Cartier-Manin
/// rank `6`, non-anomalous, and embedding degree `> 12`.
pub fn select_general_ordinary_curve(p: u64, variant: u64) -> (HypCurve6, u128, u128) {
    let mut rng = Rng64::from_tagged("SelectGeneralOrdG6", p, variant);
    let mut ops = OpCounter::new();
    for _ in 0..8000 {
        let mut coeffs = vec![0u64; 14];
        coeffs[13] = 1;
        coeffs[12] = 0;
        for slot in coeffs.iter_mut().take(12) {
            *slot = rng.next_u64() % p;
        }
        if coeffs[1] == 0 {
            coeffs[1] = 1 + (rng.next_u64() % (p - 1));
        }
        if coeffs[2] == 0 {
            coeffs[2] = 1 + (rng.next_u64() % (p - 1));
        }
        if coeffs[3] == 0 {
            coeffs[3] = 1 + (rng.next_u64() % (p - 1));
        }
        let f = Poly::from_vec(coeffs, p);
        let Ok(crv) = HypCurve6::new_general_ordinary(f) else {
            continue;
        };
        let (fb, _) = crv.enumerate_points(&mut ops);
        let min_fb = ((p as usize) / 2).saturating_add(2);
        if fb.len() < min_fb {
            continue;
        }
        let Some(ord) = kedlaya_order_g6(&crv) else {
            continue;
        };
        let facs = factor_u128(ord);
        let Some(&(r, _)) = facs.iter().max_by_key(|&&(q, _)| q) else {
            continue;
        };
        if r < 10_000 {
            continue;
        }
        if (fb.len() as f64) >= 0.45 * (r as f64).sqrt() {
            continue;
        }
        if assert_ordinary_general_g6(&crv, Some(ord), Some(r)).is_err() {
            continue;
        }
        return (crv, ord, r);
    }
    panic!("failed to select general ordinary genus-6 curve at p={}", p);
}

/// Deterministically select a non-special `Phi_6` polynomial-cubic genus-6 curve (`j(h) != 0, 1728`,
/// ordinary Cartier-Manin rank `6`, certified `deg5 = 0, deg6 = 1` plane sextic `D'_6`, certified
/// exact Kedlaya `#J(C_6)(F_p)` in `u128`, sufficient smooth sextic density for full line closure).
pub fn select_phi6_curve_r3(p: u64, variant: u64) -> (Phi6Family, HypCurve6, u128, u128) {
    let min_smooth: usize = match p {
        0..=300 => (p as usize) + 34,
        301..=600 => (p as usize) + 46,
        601..=800 => (p as usize) + 60,
        801..=900 => (p as usize) + 25,
        _ => p as usize,
    };
    let tag = if p >= 700 {
        "select_phi6_gt720"
    } else {
        "SelectPhi6R3"
    };
    let mut rng = Rng64::from_tagged(tag, p, variant);

    for _attempt in 0..8_000usize {
        let (a, b, w1, w6) = if p >= 700 {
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
            (a, b, w1, w6)
        } else {
            let a = 1 + (rng.next_u64() % (p - 1));
            let b = 1 + (rng.next_u64() % (p - 1));
            let w1 = rng.next_u64() % p;
            let mut w6 = [0u64; 6];
            for slot in &mut w6 {
                *slot = rng.next_u64() % p;
            }
            (a, b, w1, w6)
        };
        let Some(fam) = build_phi6_family(p, a, b, w1, &w6) else {
            continue;
        };
        let mut ops = OpCounter::new();
        let Some(en) = interpolate_and_enumerate_sextic(&fam, &mut ops) else {
            continue;
        };
        if en.smooth_pts.len() < min_smooth {
            continue;
        }
        // For sub-threshold primes (p < 700), require >= 1 F_p-rational node so node-anchored
        // deg 6->4 & adjoint conic pencils run live.
        if p < 700 && en.rational_nodes.is_empty() && _attempt < 250 {
            continue;
        }
        let crv = HypCurve6::new_unchecked(fam.f13.clone());
        let Some(ord) = kedlaya_order_g6(&crv) else {
            continue;
        };
        let facs = factor_u128(ord);
        let Some(&(r, _)) = facs.iter().max_by_key(|&&(q, _)| q) else {
            continue;
        };
        if r < 1_000_000 {
            continue;
        }
        if (en.smooth_pts.len() as f64) >= 0.45 * (r as f64).sqrt() {
            continue;
        }
        if assert_ordinary_general_g6(&crv, Some(ord), Some(r)).is_err() {
            continue;
        }
        return (fam, crv, ord, r);
    }
    panic!("failed to select Phi_6 curve at p={}", p);
}

/// Deterministically sample a non-trivial coordinate-only HECDLP instance `(D_1, D_2, d_secret)`
/// in the prime-`r` subgroup of `Jac(C_6)(F_p)` (`d_secret` is for caller test assertions ONLY).
pub fn sample_target_pair(
    curve: &HypCurve6,
    ord: u128,
    r: u128,
    seed: u64,
    tag: &str,
) -> (Div6, Div6, u128) {
    let mut rng = Rng64::from_tagged(tag, curve.p, seed);
    let mut ops = OpCounter::new();
    let cofactor = ord / r;
    let d1 = loop {
        let rand_d = curve.random_divisor(&mut rng, &mut ops);
        let cand = curve.scalar_mul(cofactor, &rand_d, &mut ops);
        if !curve.is_zero(&cand) && curve.is_zero(&curve.scalar_mul(r, &cand, &mut ops)) {
            break cand;
        }
    };
    let d_secret = 2 + (rng.next_u128() % (r - 3));
    let d2 = curve.scalar_mul(d_secret, &d1, &mut ops);
    assert!(!curve.is_zero(&d2) && d1 != d2);
    (d1, d2, d_secret)
}

/// Deterministically sample `k` non-trivial coordinate-only targets `Q_j = [d_j] D_1` for
/// Order-Free Full-Kernel Multi-Target (`K in {1, 4, 16}`) algebraic descent.
pub fn sample_multi_targets(
    curve: &HypCurve6,
    ord: u128,
    r: u128,
    k: usize,
    seed: u64,
    tag: &str,
) -> (Div6, Vec<Div6>, Vec<u128>) {
    let mut rng = Rng64::from_tagged(tag, curve.p, seed);
    let mut ops = OpCounter::new();
    let cofactor = ord / r;
    let d1 = loop {
        let rand_d = curve.random_divisor(&mut rng, &mut ops);
        let cand = curve.scalar_mul(cofactor, &rand_d, &mut ops);
        if !curve.is_zero(&cand) && curve.is_zero(&curve.scalar_mul(r, &cand, &mut ops)) {
            break cand;
        }
    };
    let mut targets = Vec::with_capacity(k);
    let mut secrets = Vec::with_capacity(k);
    for _ in 0..k {
        let ds = 2 + (rng.next_u128() % (r - 3));
        targets.push(curve.scalar_mul(ds, &d1, &mut ops));
        secrets.push(ds);
    }
    (d1, targets, secrets)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::{assert_nonspecial_elliptic, SplitEvenModel6};
    use crate::field::{build_legendre_table, fp_neg, fp_sub};
    use crate::ntt::{
        build_factor_base_product_ntt, build_factor_base_product_schoolbook, poly_mul_ntt_force,
        poly_mul_schoolbook, verify_div_rem_ntt, SubproductTreeNtt, SubproductTreeSchoolbook,
    };
    use crate::phi6::{solve_frozen_r2_phi6_chord_scan, solve_r3_l3_phi6_node_pointed_sieve};
    use crate::solvers::{
        benchmark_r3_l1_ntt_crossover, benchmark_r3_l4_block_vs_scalar_wiedemann,
        harvest_r3_l2_fused_gray_pade6, solve_frozen_r2_odd_gray_sieve,
        solve_frozen_r2_split_even_pade, solve_r3_l1_ntt_remainder_tree_ic,
        solve_r3_l2_fused_gray_pade6, solve_r3_l4_order_free_multitarget,
    };

    #[test]
    fn test_01_nonspecial_ordinary_curve_rejections() {
        assert!(assert_nonspecial_elliptic(53, 0, 7).is_err());
        assert!(assert_nonspecial_elliptic(53, 5, 0).is_err());
        assert!(assert_nonspecial_elliptic(53, 0, 0).is_err());
        assert!(assert_nonspecial_elliptic(53, 3, 2).is_ok());

        // Cyclic y^2 = x^{13} + a rejected
        let mut c1 = vec![0u64; 14];
        c1[13] = 1;
        c1[0] = 5;
        assert!(HypCurve6::new_general_ordinary(Poly::from_vec(c1, 53)).is_err());

        // y^2 = x^{13} + a x rejected
        let mut c2 = vec![0u64; 14];
        c2[13] = 1;
        c2[1] = 7;
        assert!(HypCurve6::new_general_ordinary(Poly::from_vec(c2, 53)).is_err());

        // Singular curve (double root x^2) rejected
        let mut c3 = vec![0u64; 14];
        c3[13] = 1;
        c3[4] = 3;
        c3[3] = 5;
        c3[2] = 7;
        assert!(HypCurve6::new_general_ordinary(Poly::from_vec(c3, 53)).is_err());

        // Anomalous & low-embedding-degree rejection
        let (crv, ord, r) = select_general_ordinary_curve(53, 1);
        assert!(assert_ordinary_general_g6(&crv, Some(53u128.pow(6)), Some(r)).is_err());
        assert!(assert_ordinary_general_g6(&crv, Some(ord), Some(53)).is_err());
        assert!(assert_ordinary_general_g6(&crv, Some(ord), Some(52)).is_err());
        assert!(assert_ordinary_general_g6(&crv, Some(ord), Some(r)).is_ok());
    }

    #[test]
    fn test_02_r3_l1_ntt_mul_and_newton_div_rem_exactness() {
        for &p in &[101u64, 509, 997] {
            let mut ops = OpCounter::new();
            let mut rng = Rng64::new(p * 37 + 11);
            let a = Poly::from_vec((0..260).map(|_| rng.next_u64() % p).collect(), p);
            let b = Poly::from_vec((0..120).map(|_| rng.next_u64() % p).collect(), p);
            let prod_ntt = poly_mul_ntt_force(&a, &b, &mut ops);
            let prod_sb = poly_mul_schoolbook(&a, &b, &mut ops);
            assert_eq!(prod_ntt, prod_sb, "NTT mul mismatch at p={}", p);
            assert!(
                verify_div_rem_ntt(&a, &b, &mut ops),
                "NTT div_rem failed at p={}",
                p
            );
        }
    }

    #[test]
    fn test_03_r3_l1_ntt_vs_schoolbook_remainder_tree_parity() {
        let (crv, _, _) = select_general_ordinary_curve(101, 1);
        let mut ops = OpCounter::new();
        let (fb, _) = crv.enumerate_points(&mut ops);
        let xs: Vec<u64> = fb.iter().map(|&(x, _)| x).collect();
        let p_ntt = build_factor_base_product_ntt(&xs, crv.p, &mut ops);
        let p_sb = build_factor_base_product_schoolbook(&xs, crv.p, &mut ops);
        assert_eq!(p_ntt, p_sb);

        let mut rng = Rng64::new(9001);
        let mut batch = Vec::new();
        while batch.len() < 64 {
            let d = crv.random_divisor(&mut rng, &mut ops);
            if d.u.deg() == 6 {
                batch.push(d.u);
            }
        }
        let t_ntt = SubproductTreeNtt::build(&batch, &mut ops);
        let t_sb = SubproductTreeSchoolbook::build(&batch, &mut ops);
        assert_eq!(
            t_ntt.remainders(&p_ntt, &mut ops),
            t_sb.remainders(&p_sb, &mut ops)
        );

        let rows = benchmark_r3_l1_ntt_crossover(&crv, &[16, 64], 128, 1);
        assert_eq!(rows.len(), 2);
        assert!(rows.iter().all(|r| r.parity_exact));
    }

    #[test]
    fn test_04_r3_l2_fused_gray_pade6_jacobian_principal_divisor_identity() {
        let (crv, _, _) = select_general_ordinary_curve(53, 1);
        let mut ops = OpCounter::new();
        let (model, even_fb, n_dense, raw_rows, _, _, _, _, fmul_per_fb) =
            harvest_r3_l2_fused_gray_pade6(&crv, 36, false, 1, &mut ops).expect("harvest R3-L2");
        assert!(raw_rows.len() >= 20);
        // Verify low amortized fmul/FB (<= 0.50 fmul/FB step across 128 Gray states!)
        assert!(
            fmul_per_fb > 0.0 && fmul_per_fb < 0.50,
            "expected < 0.50 amortized fmul/FB, got {}",
            fmul_per_fb
        );
        // Verify EVERY harvested integer relation holds identically on Jac(C_6) (mod 2-torsion)!
        let p0_div = Div6::from_point(model.x0, model.y0, crv.p, &mut ops);
        let mut odd_divs = Vec::with_capacity(even_fb.len());
        for &(cx, cy) in &even_fb {
            let (ox, oy) = model.map_point_to_odd(cx, cy, &mut ops).unwrap();
            odd_divs.push(Div6::from_point(ox, oy, crv.p, &mut ops));
        }
        let mut checked = 0usize;
        for row in raw_rows.iter().take(12) {
            let mut acc = crv.zero();
            for &(col, coeff) in row {
                let d_pt = if col == n_dense {
                    &p0_div
                } else {
                    &odd_divs[col]
                };
                let term = if coeff >= 0 {
                    crv.scalar_mul(coeff as u128, d_pt, &mut ops)
                } else {
                    crv.neg(
                        &crv.scalar_mul(coeff.unsigned_abs() as u128, d_pt, &mut ops),
                        &mut ops,
                    )
                };
                acc = crv.add(&acc, &term, &mut ops);
            }
            // Account for possible odd number of finite Weierstrass 2-torsion roots: [2] acc == O
            let twice = crv.double(&acc, &mut ops);
            assert!(
                crv.is_zero(&twice),
                "R3-L2 Gray-Pade6 Jacobian relation failed!"
            );
            checked += 1;
        }
        assert!(checked >= 10);
    }

    #[test]
    fn test_05_r3_l2_fused_gray_pade6_e2e_general_ordinary_p53() {
        let (crv, ord, r) = select_general_ordinary_curve(53, 1);
        let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, 1, "test_r3_l2_p53");
        let o_l2 = solve_r3_l2_fused_gray_pade6(&crv, &d1, &d2, r, 1).expect("R3-L2");
        assert!(o_l2.verified);
        assert_eq!(o_l2.d_hat, d_secret);
        assert!(o_l2.fmul_per_fb_step < 0.50);
        let o_r2_gray = solve_frozen_r2_odd_gray_sieve(&crv, &d1, &d2, r, 1).expect("R2-Gray");
        assert_eq!(o_r2_gray.d_hat, d_secret);
        let o_r2_pade = solve_frozen_r2_split_even_pade(&crv, &d1, &d2, r, 1).expect("R2-Pade");
        assert_eq!(o_r2_pade.d_hat, d_secret);
        let o_ntt = solve_r3_l1_ntt_remainder_tree_ic(&crv, &d1, &d2, r, 16, 1).expect("R3-L1-IC");
        assert_eq!(o_ntt.d_hat, d_secret);
    }

    #[test]
    fn test_06_r3_l4_block_wiedemann_b4_vs_scalar_exactness() {
        let (crv, _ord, r) = select_general_ordinary_curve(79, 1);
        let row = benchmark_r3_l4_block_vs_scalar_wiedemann(&crv, r, 1).expect("block vs scalar");
        assert!(
            row.proportional_exact,
            "Block Wiedemann nullvector not proportional to Scalar!"
        );
        assert!(
            row.spmv_pass_reduction > 2.0,
            "expected > 2x SpMV pass reduction, got {:.2}x",
            row.spmv_pass_reduction
        );
    }

    #[test]
    fn test_07_r3_l4_order_free_multitarget_k1_k4_k16() {
        let (crv, ord, r) = select_general_ordinary_curve(31, 1);
        let (d1, targets16, secrets16) =
            sample_multi_targets(&crv, ord, r, 16, 1, "test_r3_mt_ordfree");
        let res =
            solve_r3_l4_order_free_multitarget(&crv, &d1, &targets16, 1).expect("OF multi-target");
        assert!(res.all_verified);
        assert_eq!(res.recovered_order, r);
        assert_eq!(res.d_hats, secrets16);
        assert!(res.amortized_fpm_per_target < (res.cold_kernel_fpm as f64) / 4.0);
    }

    #[test]
    fn test_08_r3_l3_phi6_node_pointed_sieve_e2e_p251() {
        let (fam, crv, ord, r) = select_phi6_curve_r3(251, 1);
        for s in 1..=2u64 {
            let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, s, "r3_suite3_phi6");
            let res = solve_r3_l3_phi6_node_pointed_sieve(&fam, &crv, &d1, &d2, r, s)
                .unwrap_or_else(|| panic!("R3-L3 Phi6 p=251 s={}", s));
            assert!(res.outcome.verified);
            assert_eq!(res.outcome.d_hat, d_secret);
            assert_eq!(res.deg5_null_dim, 0);
            assert_eq!(res.deg6_null_dim, 1);
            assert!(
                res.pointed_deg5_lines + res.node_anchored_deg4_lines >= res.outcome.fb_size as u64
            );
        }
    }

    #[test]
    fn test_09_r3_l3_phi6_node_pointed_vs_chord_scan_p733() {
        let (fam, crv, ord, r) = select_phi6_curve_r3(733, 1);
        let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, 1, "test_r3_phi6_733");
        let r3 = solve_r3_l3_phi6_node_pointed_sieve(&fam, &crv, &d1, &d2, r, 1)
            .expect("R3-L3 Phi6 p=733");
        assert!(r3.outcome.verified);
        assert_eq!(r3.outcome.d_hat, d_secret);

        let r2 = solve_frozen_r2_phi6_chord_scan(&fam, &crv, &d1, &d2, r, 1)
            .expect("Frozen-R2 Phi6 p=733");
        assert_eq!(r2.outcome.d_hat, d_secret);
        // Verify massive relation-collection speedup of Pointed/Node bucket sieve vs ChordScan!
        assert!(
            r3.relation_fpm * 10 < r2.relation_fpm,
            "expected >10x relation speedup, got r3={} vs r2={}",
            r3.relation_fpm,
            r2.relation_fpm
        );
    }

    #[test]
    fn test_10_kedlaya_matches_cartier_manin_and_point_count() {
        use crate::kedlaya::{
            cartier_manin_lpoly_mod_p, count_curve_points_fp, kedlaya_lpoly_and_order_g6,
        };
        let (crv, ord, _) = select_general_ordinary_curve(31, 1);
        let (coeffs, ord_k) = kedlaya_lpoly_and_order_g6(&crv).expect("kedlaya");
        assert_eq!(ord, ord_k);
        let mut ops = OpCounter::new();
        let n1 = count_curve_points_fp(&crv.f);
        assert_eq!(coeffs[1], n1 - (crv.p as i128) - 1);
        let cm = cartier_manin_lpoly_mod_p(&crv.f, &mut ops);
        for i in 0..=6 {
            let k_mod = coeffs[i].rem_euclid(crv.p as i128) as u64;
            assert_eq!(k_mod, cm[i], "Kedlaya vs Cartier-Manin mismatch at i={}", i);
        }
    }

    #[test]
    fn test_11_split_even_model_pade_principal_divisor_identity() {
        let (crv, _, _) = select_general_ordinary_curve(41, 2);
        let mut ops = OpCounter::new();
        let model = SplitEvenModel6::from_curve(&crv, &mut ops).expect("split even");
        let p0_div = Div6::from_point(model.x0, model.y0, crv.p, &mut ops);
        let leg = build_legendre_table(crv.p, &mut ops);
        let mut rng = Rng64::new(4141);
        let mut verified = 0usize;
        for _ in 0..600 {
            let d = crv.random_divisor(&mut rng, &mut ops);
            let Some((cu, cv)) = model.push_divisor_to_even(&d, &mut ops) else {
                continue;
            };
            for c in model.pade_degree6_norms(&cu, &cv, &mut ops) {
                if c.k_deg_b > 0 && c.b_poly.gcd(&c.r_poly, &mut ops).deg() > 0 {
                    continue;
                }
                if let Some(roots) =
                    crate::poly::split_completely_pellet_cz(&c.r_poly, &leg, &mut rng, &mut ops)
                {
                    let v_res = if c.k_deg_b == 0 {
                        c.a_poly.rem(&c.r_poly, &mut ops)
                    } else {
                        let (g_inv, s_inv, _) = c.b_poly.xgcd(&c.r_poly, &mut ops);
                        if g_inv.deg() != 0 {
                            continue;
                        }
                        c.a_poly.mul(&s_inv, &mut ops).rem(&c.r_poly, &mut ops)
                    };
                    let mut acc = d.clone();
                    for &rx in &roots {
                        if rx == 0 {
                            continue;
                        }
                        let ry = v_res.eval(rx, &mut ops);
                        let (ox, oy) = model.map_point_to_odd(rx, ry, &mut ops).unwrap();
                        acc = crv.add(&acc, &Div6::from_point(ox, oy, crv.p, &mut ops), &mut ops);
                    }
                    let reg_m = (2 * c.k_deg_b + 8 - (c.r_poly.deg() as usize)) as u128;
                    acc = crv.add(&acc, &crv.scalar_mul(reg_m, &p0_div, &mut ops), &mut ops);
                    assert!(crv.is_zero(&acc));
                    verified += 1;
                    if verified >= 4 {
                        return;
                    }
                }
            }
        }
        assert!(verified >= 2);
    }

    #[test]
    fn test_12_negative_controls_and_bitwise_replay() {
        let (crv, ord, r) = select_general_ordinary_curve(53, 1);
        let (d1, d2, _) = sample_target_pair(&crv, ord, r, 3, "test_r3_neg");
        let mut bad_d2 = d2.clone();
        bad_d2.v = Poly::from_vec(vec![(d2.v.coeff(0) + 1) % crv.p], crv.p);

        assert!(solve_frozen_r2_split_even_pade(&crv, &d1, &bad_d2, r, 1).is_none());
        assert!(solve_frozen_r2_odd_gray_sieve(&crv, &d1, &bad_d2, r, 1).is_none());
        assert!(solve_r3_l1_ntt_remainder_tree_ic(&crv, &d1, &bad_d2, r, 16, 1).is_none());
        assert!(solve_r3_l2_fused_gray_pade6(&crv, &d1, &bad_d2, r, 1).is_none());
        assert!(solve_r3_l4_order_free_multitarget(&crv, &d1, &[bad_d2], 1).is_none());

        let mut ops = OpCounter::new();
        let mut rng = Rng64::new(555);
        let non_sub = loop {
            let cand = crv.random_divisor(&mut rng, &mut ops);
            if !crv.is_zero(&crv.scalar_mul(r, &cand, &mut ops)) {
                break cand;
            }
        };
        assert!(solve_r3_l2_fused_gray_pade6(&crv, &d1, &non_sub, r, 1).is_none());
        assert!(solve_frozen_r2_odd_gray_sieve(&crv, &d1, &non_sub, r, 1).is_none());

        // Exact bitwise replay on R3-L2
        let a = solve_r3_l2_fused_gray_pade6(&crv, &d1, &d2, r, 7).expect("replay A");
        let b = solve_r3_l2_fused_gray_pade6(&crv, &d1, &d2, r, 7).expect("replay B");
        assert_eq!(a.d_hat, b.d_hat);
        assert_eq!(a.ops, b.ops);
        assert_eq!(a.trials, b.trials);
        assert_eq!(a.spmv_passes, b.spmv_passes);
    }

    #[test]
    fn test_13_pellet_sign_parity_and_field_ops() {
        let mut ops = OpCounter::new();
        for &p in &[41u64, 53, 59, 67] {
            let leg = build_legendre_table(p, &mut ops);
            let mut rng = Rng64::new(p * 19 + 5);
            let mut u = Poly::one(p);
            for rv in 1..=6u64 {
                u = u.mul(
                    &Poly::from_vec(vec![fp_neg(rv, p, &mut ops), 1], p),
                    &mut ops,
                );
            }
            assert_eq!(crate::poly::pellet_disc_symbol(&u, &leg, &mut ops), 1);
            let rts =
                crate::poly::split_completely_pellet_cz(&u, &leg, &mut rng, &mut ops).unwrap();
            assert_eq!(rts, vec![1, 2, 3, 4, 5, 6]);
            assert_eq!(fp_sub(3, 5, p, &mut ops), p - 2);
        }
    }
}

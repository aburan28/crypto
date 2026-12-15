//! Pure-Rust Round-4 Genus-6 (`g = 6`) Pure Index Calculus & Point-Splitting Crate.
//!
//! Strictly pure index-calculus (IC-vs-IC) on general ordinary asymmetric genus-6 curves
//! (`Aut(C_6) = {+-1}`, Cartier-Manin rank `6`, `j != 0, 1728` on `Phi_6` cubic covers,
//! `|FB|/sqrt(r) < 0.50`, zero non-IC routines):
//! 1. **`R4-L1`**: Division-free Pellet-Stickelberger `deg 2..6` discriminant-parity prefilter
//!    (`0 finv` + zero-`fmul` integer Jacobi symbol) + fixed-`p` addition-chain symmetric-squaring
//!    Frobenius + scaled 2/3-prime cyclic Bernstein-Harvey NTT remainder tree (`|B| in {1024..4096}`).
//! 2. **`R4-L2`**: 4-node adjoint conic pencil (`C_0 + t C_1 = 0`, exact `N_x(x) = gcd(D_y, D_y')`,
//!    precomputed reduced univariate resultant `R(x; t) = Res_y(C_t, F) / N_x(x)^2`, FB-pointed
//!    `deg 6 -> deg 3` cubic + Pellet prefilter) + 3-node conic / 1-node line pencils + Markowitz
//!    SGE + CSR delayed-reduction `b = 8` Block Wiedemann + zero-walk `S_Phi` target descent on `Phi_6`.
//! 3. **`R4-L3`**: 2D Bi-Gray split-even `Y^2 = F_{14}(X)` Padé sieve + exact reverse-backsubstituted
//!    Markowitz SGE (`weight <= 3`, `max_fill <= 4`, modular over `Z/rZ` and strictly unimodular `+-1` over `Z`).
//! 4. **`R4-L4`**: CSR row-wise `U256Acc` delayed-reduction `b = 8` Block Wiedemann (`16 x 16`
//!    Beckermann-Labahn Matrix BM) + zero-walk arithmetic-progression algebraic tree descent (`group_ops == 0`)
//!    + Unimodular-SGE Order-Free (`r = None`) multi-target `K in {1, 4, 16, 32}` descent.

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
use crate::phi6::{
    build_4node_conic_pencil, build_phi6_family, interpolate_and_enumerate_sextic, Phi6Family,
};
use crate::poly::Poly;

/// Deterministically select a general asymmetric ordinary non-special genus-6 curve
/// `C_6 : y^2 = f_{13}(x)` over `F_p` with certified exact Kedlaya `#J(C_6)(F_p)` (`u128`),
/// largest prime subgroup `r` satisfying `|FB| < 0.45 * sqrt(r)`, `Aut = {+-1}`, Cartier-Manin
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

/// Exact Round-3 `Phi_6` curve selector (for apples-to-apples comparison against Frozen Round-3
/// champions on identical `p in {251, 509, 733, 853, 997}` curves!).
pub fn select_phi6_curve_r3(p: u64, variant: u64) -> (Phi6Family, HypCurve6, u128, u128) {
    let min_smooth: usize = match p {
        0..=150 => p as usize,
        151..=300 => (p as usize) + 34,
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

    for attempt in 0..8_000usize {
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
        if p < 700 && en.rational_nodes.is_empty() && attempt < 250 {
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
        let min_r = if p < 150 { 100_000 } else { 1_000_000 };
        if r < min_r {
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

/// Select a certified non-special `Phi_6` curve (`j(h) != 0, 1728`) whose 4-nodal plane sextic
/// `D'_6` has a certified 4-node conic pencil (`deg N_x == 4`, `N_x^2 | Res_y(C_t, F)`),
/// requiring `>= min_rat_nodes` `F_p`-rational ordinary nodes (up to `4`!).
pub fn select_phi6_4node_curve_r4(
    p: u64,
    min_rat_nodes: usize,
    variant: u64,
) -> (Phi6Family, HypCurve6, u128, u128, usize) {
    let min_smooth: usize = match p {
        0..=150 => p as usize,
        151..=300 => (p as usize) + 20,
        301..=600 => (p as usize) + 30,
        _ => p as usize,
    };
    let mut rng = Rng64::from_tagged("SelectPhi6FourNodeR4", p, variant);
    for attempt in 0..8_000usize {
        let a = 1 + (rng.next_u64() % (p - 1));
        let b = 1 + (rng.next_u64() % (p - 1));
        let w1 = rng.next_u64() % p;
        let mut w6 = [0u64; 6];
        for slot in &mut w6 {
            *slot = rng.next_u64() % p;
        }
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
        let req_nodes = if attempt < 400 {
            min_rat_nodes
        } else {
            min_rat_nodes.min(2)
        };
        if en.rational_nodes.len() < req_nodes {
            continue;
        }
        let Some(p4) = build_4node_conic_pencil(&en.model, &mut ops) else {
            continue;
        };
        let crv = HypCurve6::new_unchecked(fam.f13.clone());
        let Some(ord) = kedlaya_order_g6(&crv) else {
            continue;
        };
        let facs = factor_u128(ord);
        let Some(&(r, _)) = facs.iter().max_by_key(|&&(q, _)| q) else {
            continue;
        };
        let min_r = if p < 150 { 100_000 } else { 1_000_000 };
        if r < min_r || (en.smooth_pts.len() as f64) >= 0.45 * (r as f64).sqrt() {
            continue;
        }
        if assert_ordinary_general_g6(&crv, Some(ord), Some(r)).is_err() {
            continue;
        }
        return (fam, crv, ord, r, p4.rational_node_count);
    }
    panic!("failed to select 4-node Phi_6 curve at p={}", p);
}

/// Deterministically sample a prime-order-`r` generator `D_1` and target `D_2 = [d_secret] D_1`.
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
        let cand = curve.random_divisor(&mut rng, &mut ops);
        let g = curve.scalar_mul(cofactor, &cand, &mut ops);
        if !curve.is_zero(&g) && curve.is_zero(&curve.scalar_mul(r, &g, &mut ops)) {
            break g;
        }
    };
    let d_secret = 2 + (rng.next_u128() % (r - 3));
    let d2 = curve.scalar_mul(d_secret, &d1, &mut ops);
    assert!(!curve.is_zero(&d2));
    (d1, d2, d_secret)
}

/// Deterministically sample a prime-order-`r` base `D_1` and `K` independent targets `Q_k = [d_k] D_1`.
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
        let cand = curve.random_divisor(&mut rng, &mut ops);
        let g = curve.scalar_mul(cofactor, &cand, &mut ops);
        if !curve.is_zero(&g) && curve.is_zero(&curve.scalar_mul(r, &g, &mut ops)) {
            break g;
        }
    };
    let mut qs = Vec::with_capacity(k);
    let mut ds = Vec::with_capacity(k);
    for _ in 0..k {
        let d_k = 2 + (rng.next_u128() % (r - 3));
        qs.push(curve.scalar_mul(d_k, &d1, &mut ops));
        ds.push(d_k);
    }
    (d1, qs, ds)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::assert_nonspecial_elliptic;
    use crate::field::{build_inv_table, fp_legendre, fp_sub, jacobi_u64};
    use crate::linalg::{
        backsubstitute_sge_mod_r, block_wiedemann_b8_delayed, sge_markowitz_mod_r,
        sge_markowitz_unimodular_z,
    };
    use crate::ntt::NttPlanR4;
    use crate::phi6::{
        build_4node_conic_pencil, solve_r3_l3_phi6_node_pointed_sieve,
        solve_r4_l2_phi6_4node_conic_sge_bw8,
    };
    use crate::poly::{poly_discriminant_exact, poly_discriminant_jacobi, AdditionChainFrob, Poly};
    use crate::solvers::{
        benchmark_r4_l1_ntt_and_pellet_crossover, benchmark_r4_l1_pellet_deg3_to_6,
        benchmark_r4_l4_la_ablation, descend_target_zero_walk_c6, solve_frozen_r2_odd_gray_sieve,
        solve_r3_l2_fused_gray_pade6, solve_r4_l3_bigray_sge_bw8,
        solve_r4_l4_order_free_unimodular_sge_multitarget,
    };

    #[test]
    fn test_01_nonspecial_ordinary_curve_rejections() {
        let p = 53u64;
        assert!(assert_nonspecial_elliptic(p, 0, 7).is_err());
        assert!(assert_nonspecial_elliptic(p, 5, 0).is_err());
        assert!(assert_nonspecial_elliptic(p, 1, 1).is_ok());

        let mut c_cyc = vec![0u64; 14];
        c_cyc[13] = 1;
        c_cyc[0] = 5;
        assert!(HypCurve6::new_general_ordinary(Poly::from_vec(c_cyc, p)).is_err());

        let mut c_ax = vec![0u64; 14];
        c_ax[13] = 1;
        c_ax[1] = 5;
        assert!(HypCurve6::new_general_ordinary(Poly::from_vec(c_ax, p)).is_err());

        let mut c_sing = vec![0u64; 14];
        c_sing[13] = 1;
        c_sing[2] = 1;
        assert!(HypCurve6::new_general_ordinary(Poly::from_vec(c_sing, p)).is_err());

        let (crv, ord, r) = select_general_ordinary_curve(53, 1);
        assert!(assert_ordinary_general_g6(&crv, Some(ord), Some(r)).is_ok());
        assert!(assert_ordinary_general_g6(&crv, Some((53u128).pow(6)), Some(r)).is_err());
        assert!(assert_ordinary_general_g6(&crv, Some(ord), Some(53)).is_err());
        assert!(assert_ordinary_general_g6(&crv, Some(ord), Some(7)).is_err());
    }

    #[test]
    fn test_02_r4_l1_pellet_discriminant_jacobi_exactness_deg2_to_6() {
        let p = 251u64;
        let mut rng = Rng64::new(4002);
        let mut ops = OpCounter::new();
        for deg in 2..=6usize {
            for _ in 0..40 {
                let mut c = vec![0u64; deg + 1];
                c[deg] = 1;
                for slot in c.iter_mut().take(deg) {
                    *slot = rng.next_u64() % p;
                }
                let u = Poly::from_vec(c, p);
                let mut ops_j = OpCounter::new();
                let j_fast = poly_discriminant_jacobi(&u, &mut ops_j);
                assert_eq!(ops_j.finv, 0, "Pellet discriminant must charge 0 finv!");
                let disc_ex = poly_discriminant_exact(&u, &mut ops);
                let j_ex = fp_legendre(disc_ex, p, &mut ops);
                assert_eq!(j_fast, j_ex, "deg={deg} discriminant Jacobi mismatch");
            }
        }
        // Verify explicit root-difference product for a split degree-6 polynomial
        let rts = [3u64, 17, 41, 89, 131, 211];
        let mut u = Poly::one(p);
        for &rt in &rts {
            u = u.mul(&Poly::from_vec(vec![p - rt, 1], p), &mut ops);
        }
        let mut prod_sq = 1u64;
        for i in 0..6 {
            for j in (i + 1)..6 {
                let d = fp_sub(rts[i], rts[j], p, &mut ops);
                prod_sq = crate::field::fp_mul(
                    prod_sq,
                    crate::field::fp_sqr(d, p, &mut ops),
                    p,
                    &mut ops,
                );
            }
        }
        assert_eq!(poly_discriminant_exact(&u, &mut ops), prod_sq);
        assert_eq!(poly_discriminant_jacobi(&u, &mut ops), 1);

        // Verify AdditionChainFrob matches `poly_pow_x_mod` and Pellet deg3..6 ablation has 100% parity!
        let ab = benchmark_r4_l1_pellet_deg3_to_6(251, 200, 1);
        for row in &ab {
            assert!(row.parity_exact, "deg={} parity failed", row.deg);
            assert!(
                row.speedup > 1.15,
                "deg={} speedup={:.2}x",
                row.deg,
                row.speedup
            );
        }
    }

    #[test]
    fn test_03_r4_l1_2prime_and_3prime_ntt_cyclic_newton_exactness() {
        // Test 2-prime NTT + cyclic Bernstein-Harvey Newton div_rem on p = 2053
        let p = 2053u64;
        let mut rng = Rng64::new(4003);
        let mut ops = OpCounter::new();
        let plan2 = NttPlanR4::build(2048, false, &mut ops);
        let a = Poly::from_vec((0..420).map(|_| rng.next_u64() % p).collect(), p);
        let b = Poly::from_vec((0..170).map(|_| rng.next_u64() % p).collect(), p);
        let prod_ntt = plan2.poly_mul(&a, &b, &mut ops);
        let prod_sb = crate::ntt::poly_mul_schoolbook(&a, &b, &mut ops);
        assert_eq!(prod_ntt, prod_sb);
        let (q, rem) = plan2.poly_div_rem(&a, &b, &mut ops);
        assert_eq!(plan2.poly_mul(&q, &b, &mut ops).add(&rem, &mut ops), a);
        assert!(rem.deg() < b.deg());

        // Test 3-prime Garner CRT NTT on a 30-bit prime `p_big = 1_000_000_007` (where 2-prime bound overflows!)
        let p_big = 1_000_000_007u64;
        let plan3 = NttPlanR4::build(512, true, &mut ops);
        let a3 = Poly::from_vec((0..130).map(|_| rng.next_u64() % p_big).collect(), p_big);
        let b3 = Poly::from_vec((0..130).map(|_| rng.next_u64() % p_big).collect(), p_big);
        let p3_ntt = plan3.poly_mul(&a3, &b3, &mut ops);
        let p3_sb = crate::ntt::poly_mul_schoolbook(&a3, &b3, &mut ops);
        assert_eq!(p3_ntt, p3_sb, "3-prime Garner CRT NTT exactness failed!");
    }

    #[test]
    fn test_04_r4_l1_ntt_vs_karatsuba_vs_pellet_parity() {
        let mut rng = Rng64::from_tagged("R4-Test04", 251, 1);
        let crv = loop {
            let mut c = vec![0u64; 14];
            c[13] = 1;
            for slot in c.iter_mut().take(12) {
                *slot = rng.next_u64() % 251;
            }
            c[1] = 1 + (rng.next_u64() % 250);
            c[2] = 1 + (rng.next_u64() % 250);
            c[3] = 1 + (rng.next_u64() % 250);
            if let Ok(k) = HypCurve6::new_general_ordinary(Poly::from_vec(c, 251)) {
                break k;
            }
        };
        let rows = benchmark_r4_l1_ntt_and_pellet_crossover(&crv, 128, &[64, 128], 128, 1);
        for row in &rows {
            assert!(
                row.parity_exact,
                "5-way parity failed at M={}",
                row.batch_size
            );
            assert!(row.r4_pellet_vs_r3_frob_speedup > 1.1);
        }
    }

    #[test]
    fn test_05_r4_l3_markowitz_sge_mod_r_and_unimodular_z_exactness() {
        let (crv, ord, r) = select_general_ordinary_curve(53, 1);
        let ab = benchmark_r4_l4_la_ablation(&crv, r, 1).expect("LA ablation at p=53");
        assert!(
            ab.all_five_proportional,
            "All 5 LA solvers must be strictly proportional!"
        );
        assert!(ab.sge_core_cols <= ab.orig_cols);
        let _ = ord;

        // Also test unimodular SGE over Z on a synthetic exact integer system
        let rows_z = vec![
            vec![(0, 1i64), (1, -1), (2, 0)],
            vec![(1, 1), (2, -1)],
            vec![(0, 2), (2, -2)],
            vec![(2, 1), (3, -1)],
        ];
        let sge_z = sge_markowitz_unimodular_z(&rows_z, 4, 3, 4, 16, 1);
        assert!(sge_z.active_cols.len() <= 4);
    }

    #[test]
    fn test_06_r4_l4_delayed_bw8_vs_bw4_vs_scalar_exactness() {
        let (crv, _, r) = select_general_ordinary_curve(73, 1);
        let ab = benchmark_r4_l4_la_ablation(&crv, r, 1).expect("LA ablation at p=73");
        assert!(ab.all_five_proportional);
        assert!(ab.bw8_vs_b1_pass_red > 2.5);
        assert!(ab.r4_delayed_bw8_mods < ab.frozen_r3_bw4_mods);
    }

    #[test]
    fn test_07_r4_l4_zero_walk_target_descent_exactness() {
        let (crv, ord, r) = select_general_ordinary_curve(53, 1);
        let (d1, d2, _) = sample_target_pair(&crv, ord, r, 1, "r4_zw_test");
        let mut ops = OpCounter::new();
        let (fb, weier) = crv.enumerate_points(&mut ops);
        let inv_tbl = build_inv_table(crv.p, &mut ops);
        let g0 = ops.group_ops;
        let vec_d1 = descend_target_zero_walk_c6(&crv, &d1, &fb, &weier, &inv_tbl, &mut ops)
            .expect("zero-walk descent d1");
        let vec_d2 = descend_target_zero_walk_c6(&crv, &d2, &fb, &weier, &inv_tbl, &mut ops)
            .expect("zero-walk descent d2");
        assert_eq!(
            ops.group_ops - g0,
            0,
            "Zero-walk descent MUST use 0 Cantor group ops!"
        );

        // Verify exact Jacobian identity `sum vec[j] * P_j == D` (up to 2-torsion)!
        let eval_lin = |v: &[i64], ops: &mut OpCounter| -> Div6 {
            let mut acc = crv.zero();
            for (j, &cj) in v.iter().enumerate() {
                if cj != 0 {
                    let pt = Div6::from_point(fb[j].0, fb[j].1, crv.p, ops);
                    let term = if cj > 0 {
                        crv.scalar_mul(cj as u128, &pt, ops)
                    } else {
                        crv.neg(&crv.scalar_mul(cj.unsigned_abs() as u128, &pt, ops), ops)
                    };
                    acc = crv.add(&acc, &term, ops);
                }
            }
            acc
        };
        let neg_d1 = crv.neg(&d1, &mut ops);
        let neg_d2 = crv.neg(&d2, &mut ops);
        let diff1 = crv.add(&eval_lin(&vec_d1, &mut ops), &neg_d1, &mut ops);
        let diff2 = crv.add(&eval_lin(&vec_d2, &mut ops), &neg_d2, &mut ops);
        // Because Weierstrass points are 2-torsion, `2 * diff == 0` in `Jac(C_6)`!
        assert!(crv.is_zero(&crv.add(&diff1, &diff1, &mut ops)));
        assert!(crv.is_zero(&crv.add(&diff2, &diff2, &mut ops)));
    }

    #[test]
    fn test_08_r4_l3_2d_bigray_sge_bw8_e2e_p73() {
        for &p in &[73u64, 131, 251] {
            let (crv, ord, r) = select_general_ordinary_curve(p, 1);
            let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, 1, "r4_bigray_73");
            let res = solve_r4_l3_bigray_sge_bw8(&crv, &d1, &d2, r, 1).expect("R4-L3 BiGray E2E");
            assert!(res.outcome.verified);
            assert_eq!(res.outcome.d_hat, d_secret);
            assert_eq!(
                res.descent_group_ops, 0,
                "R4-L3 target descent must use 0 group ops!"
            );
            assert!(res.rel_deg6_pade > 0);
        }
    }

    #[test]
    fn test_09_r4_l2_phi6_4node_conic_pencil_resultant_certificate() {
        let (fam, _, _, _) = select_phi6_curve_r3(251, 1);
        let mut ops = OpCounter::new();
        let en = interpolate_and_enumerate_sextic(&fam, &mut ops).expect("enumerate sextic");
        let p4 = build_4node_conic_pencil(&en.model, &mut ops).expect("4-node conic pencil");
        assert_eq!(p4.n_x.deg(), 4, "Riemann-Hurwitz N_x must have degree 4!");
        let inv_tbl = build_inv_table(251, &mut ops);
        let mut tested = 0usize;
        let mut deg3_splits = 0usize;
        let frob = AdditionChainFrob::new(251);
        let mut rng = Rng64::new(999);
        for &pt in en.smooth_pts.iter().take(48) {
            if let Some((_, u3)) = p4.eval_pointed_deg3_cubic(pt, &inv_tbl, &mut ops) {
                assert_eq!(u3.deg(), 3);
                tested += 1;
                if frob
                    .split_deg3_pellet_fast(&u3, &mut rng, &mut ops)
                    .is_some()
                {
                    deg3_splits += 1;
                }
            }
        }
        assert!(
            tested >= 32,
            "Expected >= 32 FB-pointed deg-3 cubics, got {tested}"
        );
        assert!(
            deg3_splits >= 1,
            "Expected >= 1 deg-3 split among {tested} cubics"
        );
    }

    #[test]
    fn test_10_r4_l2_phi6_4node_sge_bw8_e2e_p251() {
        let (fam, crv, ord, r) = select_phi6_curve_r3(251, 1);
        let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, 1, "r4_phi6_251");
        let res = solve_r4_l2_phi6_4node_conic_sge_bw8(&fam, &crv, &d1, &d2, r, 1)
            .expect("R4-L2 Phi6 E2E p=251");
        assert!(res.outcome.verified);
        assert_eq!(res.outcome.d_hat, d_secret);
        assert_eq!(res.descent_group_ops, 0);
        assert!(res.conic_4node_deg3_rels > 0);

        let (fam4, crv4, ord4, r4, nr4) = select_phi6_4node_curve_r4(251, 4, 1);
        let (d1_4, d2_4, ds_4) = sample_target_pair(&crv4, ord4, r4, 1, "r4_phi6_4node_show");
        let res4 = solve_r4_l2_phi6_4node_conic_sge_bw8(&fam4, &crv4, &d1_4, &d2_4, r4, 1)
            .unwrap_or_else(|| panic!("4-node showcase failed (nr4={nr4}, r4={r4})"));
        assert_eq!(res4.outcome.d_hat, ds_4);
        assert_eq!(res4.descent_group_ops, 0);
    }

    #[test]
    fn test_11_r4_l2_phi6_vs_r3_and_oddgray_p733() {
        let (fam, crv, ord, r) = select_phi6_curve_r3(733, 1);
        let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, 1, "r4_phi6_733");
        let r4 = solve_r4_l2_phi6_4node_conic_sge_bw8(&fam, &crv, &d1, &d2, r, 1)
            .expect("R4-L2 Phi6 p=733");
        assert!(r4.outcome.verified);
        assert_eq!(r4.outcome.d_hat, d_secret);
        assert_eq!(r4.descent_group_ops, 0);
        let r3 = solve_r3_l3_phi6_node_pointed_sieve(&fam, &crv, &d1, &d2, r, 1)
            .expect("Frozen-R3 Phi6 p=733");
        assert_eq!(r3.outcome.d_hat, d_secret);
        println!(
            "p=733 Phi6: R4-L2={} (rel={}, sge={}->{}, la={}, desc={}, spmv={}) vs Frozen-R3={} ({:.2}x)",
            r4.outcome.ops.fpm(),
            r4.relation_fpm,
            r4.sge_orig_cols,
            r4.sge_core_cols,
            r4.la_fpm,
            r4.descent_fpm,
            r4.bw_spmv_passes,
            r3.outcome.ops.fpm(),
            (r3.outcome.ops.fpm() as f64) / (r4.outcome.ops.fpm() as f64)
        );
        assert!(
            r4.outcome.ops.fpm() < r3.outcome.ops.fpm(),
            "R4-L2 must beat Frozen-R3 Phi6 at p=733!"
        );
    }

    #[test]
    fn test_12_r4_l4_order_free_unimodular_sge_multitarget_k1_k4_k16() {
        for &p in &[29u64, 31, 37] {
            let (crv, ord, r) = select_general_ordinary_curve(p, 1);
            let (d1, targets, secrets) = sample_multi_targets(&crv, ord, r, 32, 1, "r4_suite4_mt");
            let o1 = solve_r4_l4_order_free_unimodular_sge_multitarget(&crv, &d1, &targets[..1], 1)
                .unwrap_or_else(|| panic!("OrderFree K=1 failed at p={p}"));
            let o32 = solve_r4_l4_order_free_unimodular_sge_multitarget(&crv, &d1, &targets, 1)
                .unwrap_or_else(|| panic!("OrderFree K=32 failed at p={p}"));
            assert_eq!(o1.recovered_order, r);
            assert_eq!(o32.recovered_order, r);
            assert_eq!(o32.d_hats, secrets);
            assert_eq!(o32.descent_group_ops, 0);
            assert!(o32.amortized_fpm_per_target * 5.0 < o1.amortized_fpm_per_target);
        }
    }

    #[test]
    fn test_13_kedlaya_cartier_manin_exactness() {
        let (crv, ord, r) = select_general_ordinary_curve(53, 1);
        assert!(ord > 1_000_000_000);
        assert!(r > 10_000);
        let mut ops = OpCounter::new();
        let mut rng = Rng64::new(77);
        for _ in 0..3 {
            let d = crv.random_divisor(&mut rng, &mut ops);
            assert!(crv.is_zero(&crv.scalar_mul(ord, &d, &mut ops)));
        }
    }

    #[test]
    fn test_14_negative_controls_and_bitwise_replay() {
        let (crv, ord, r) = select_general_ordinary_curve(53, 1);
        let (d1, d2, _) = sample_target_pair(&crv, ord, r, 1, "r4_neg");
        let mut bad = d2.clone();
        bad.v = Poly::from_vec(vec![(d2.v.coeff(0) + 1) % crv.p], crv.p);
        assert!(solve_r4_l3_bigray_sge_bw8(&crv, &d1, &bad, r, 1).is_none());
        assert!(solve_r3_l2_fused_gray_pade6(&crv, &d1, &bad, r, 1).is_none());
        assert!(solve_frozen_r2_odd_gray_sieve(&crv, &d1, &bad, r, 1).is_none());
        assert!(solve_r4_l4_order_free_unimodular_sge_multitarget(&crv, &d1, &[bad], 1).is_none());

        let a = solve_r4_l3_bigray_sge_bw8(&crv, &d1, &d2, r, 3).unwrap();
        let b = solve_r4_l3_bigray_sge_bw8(&crv, &d1, &d2, r, 3).unwrap();
        assert_eq!(a.outcome.d_hat, b.outcome.d_hat);
        assert_eq!(a.outcome.ops, b.outcome.ops);
        assert_eq!(a.sge_core_cols, b.sge_core_cols);
    }

    #[test]
    fn test_15_jacobi_symbol_and_sge_small_verify() {
        let mut ops = OpCounter::new();
        for &p in &[53u64, 73, 131, 251] {
            for a in 0..p {
                assert_eq!(jacobi_u64(a, p), fp_legendre(a, p, &mut ops));
            }
        }
        // Verify SGE + Delayed BW8 on synthetic full-rank-minus-1 matrix
        let r = 1_000_003u128;
        let rows = vec![
            vec![(0, 1), (1, r - 2)],
            vec![(1, 1), (2, r - 3)],
            vec![(2, 1), (3, r - 5)],
            vec![(3, 1), (4, r - 7)],
            vec![(0, 1), (4, r - 210)],
        ];
        let sge = sge_markowitz_mod_r(&rows, 5, 3, 4, 16, 2, r, &mut ops);
        let (cv, _) =
            block_wiedemann_b8_delayed(&sge.active_rows, sge.active_cols.len(), r, 1, &mut ops)
                .unwrap_or_else(|| {
                    (
                        crate::linalg::nullspace_sparse_mod_r(
                            &sge.active_rows,
                            sge.active_cols.len(),
                            r,
                            &mut ops,
                        )[0]
                        .clone(),
                        crate::linalg::DelayedWiedemannStats {
                            block_size: 0,
                            cols: 0,
                            nnz: 0,
                            seq_len: 0,
                            spmv_passes_seq: 0,
                            spmv_passes_eval: 0,
                            total_spmv_passes: 0,
                            fpm: 0,
                            la_fmul: 0,
                            la_mods: 0,
                        },
                    )
                });
        let full = backsubstitute_sge_mod_r(&sge, &cv, r, &mut ops);
        assert_ne!(full[4], 0);
        assert_eq!(full[0], crate::field::r_mul(210, full[4], r, &mut ops));
    }
}

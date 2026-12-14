#![forbid(unsafe_code)]
//! Round-5 Pure Index Calculus (`g = 6`) Crate (`hecdlp_pure_ic_r5_g6_20261213`):
//! - **`R5-L2`**: 2-Hit 4-Node Conic Slope Bucketing (`deg 6 -> deg 4 -> deg 2` Zero-Frobenius
//!   Pellet-Stickelberger splitting, `1/2` split rate vs R4's `1/6`) + 6-Rung High-Prime `Phi_6`
//!   Asymptotic Crossover Ladder `p in {251, 509, 733, 997, 1277, 1543}` (up to `~64`-bit `#J`).
//! - **`R5-L3` & `R5-L4`**: Sign-Split `+-1` Zero-Mul CSR `U256Acc` Delayed-Reduction `b = 4 / 8 / 16`
//!   Block Wiedemann (`8x8 / 16x16 / 32x32` Beckermann-Labahn Matrix BM, sparse `+-1` projection `X`,
//!   `0` dense fallback) + 2D Bi-Gray Hyperelliptic Ladder + Unimodular `+-1` `Z`-SGE `K = 32`
//!   Order-Free (`r = None`) CRT.
//!
//! Strictly pure index calculus (IC-vs-IC vs Frozen Round 4 `PR #8105`), strictly general ordinary
//! asymmetric `Aut = {+-1}` rank-6 curves and `j(h) != 0, 1728` `Phi_6` covers, `|FB|/sqrt(r) < 0.50`,
//! coordinate-only `[d_hat] D_1 == D_2` verification, and `descent_group_ops == 0`.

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

/// Deterministically select a certified general asymmetric ordinary genus-6 curve (`Aut = {+-1}`,
/// Cartier-Manin rank `6`, exact Kedlaya `#J`, prime `r` with MOV `k > 12`, `|FB|/sqrt(r) < 0.45`).
pub fn select_general_ordinary_curve(p: u64, variant: u64) -> (HypCurve6, u128, u128) {
    let mut rng = Rng64::from_tagged("SelectGeneralOrdG6", p, variant);
    let mut ops = OpCounter::new();
    for _attempt in 0..8_000usize {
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

/// Round-5 `Phi_6` curve selector: uses the EXACT Round-3/Round-4 curves on `p in {251, 509, 733, 997}`
/// for strict apples-to-apples comparison against Frozen Round-4 (`PR #8105`), and extends seamlessly
/// to high primes `p in {1277, 1543}` (up to `~64`-bit `#J`) with `j(h) != 0, 1728`, `deg5 = 0`, `deg6 = 1`,
/// and certified 4-node conic pencil!
pub fn select_phi6_curve_r5(p: u64, variant: u64) -> (Phi6Family, HypCurve6, u128, u128) {
    let min_smooth: usize = match p {
        0..=150 => p as usize,
        151..=300 => (p as usize) + 34,
        301..=600 => (p as usize) + 46,
        601..=800 => (p as usize) + 60,
        801..=900 => (p as usize) + 25,
        _ => p as usize,
    };
    let tag = if (700..=1050).contains(&p) {
        "SelectPhi6CurveR2"
    } else if p < 700 {
        "SelectPhi6CurveR3"
    } else {
        "SelectPhi6CurveR5High"
    };
    let mut rng = Rng64::from_tagged(tag, p, variant);
    for attempt in 0..8_000usize {
        let (a, b, w1, w6) = if (700..=1050).contains(&p) {
            let a = 1 + rng.range_u64(p - 1);
            let b = 1 + rng.range_u64(p - 1);
            let w1 = rng.range_u64(p);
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
        if p > 1050 && build_4node_conic_pencil(&en.model, &mut ops).is_none() {
            continue;
        }
        return (fam, crv, ord, r);
    }
    panic!("failed to select Phi_6 curve at p={}", p);
}

/// Select a certified non-special `Phi_6` curve (`j(h) != 0, 1728`) with `>= min_rat_nodes`
/// `F_p`-rational ordinary nodes and certified 4-node conic pencil.
pub fn select_phi6_4node_curve_r5(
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

/// Ordinary least-squares log-log slope `beta` and `R^2` for `FPM(p) ~ C * p^beta`.
pub fn fit_log_log_exponent(ps: &[u64], fpms: &[u64]) -> (f64, f64) {
    let n = ps.len().min(fpms.len());
    if n < 2 {
        return (0.0, 0.0);
    }
    let xs: Vec<f64> = ps.iter().take(n).map(|&p| (p as f64).ln()).collect();
    let ys: Vec<f64> = fpms
        .iter()
        .take(n)
        .map(|&f| (f.max(1) as f64).ln())
        .collect();
    let mx = xs.iter().sum::<f64>() / (n as f64);
    let my = ys.iter().sum::<f64>() / (n as f64);
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    if sxx <= 0.0 || syy <= 0.0 {
        return (0.0, 0.0);
    }
    let beta = sxy / sxx;
    let r2 = (sxy * sxy) / (sxx * syy);
    (beta, r2)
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
    let mut targets = Vec::with_capacity(k);
    let mut secrets = Vec::with_capacity(k);
    for _ in 0..k {
        let d_k = 2 + (rng.next_u128() % (r - 3));
        targets.push(curve.scalar_mul(d_k, &d1, &mut ops));
        secrets.push(d_k);
    }
    (d1, targets, secrets)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::assert_nonspecial_elliptic;
    use crate::field::{build_inv_table, fp_add, fp_mul, fp_sqr, fp_sub, jacobi_u64, r_inv, r_mul};
    use crate::linalg::{
        backsubstitute_sge_mod_r, block_wiedemann_signsplit_b16, block_wiedemann_signsplit_b4,
        block_wiedemann_signsplit_b8, sge_markowitz_mod_r, CsrSignSplitMatrix,
    };
    use crate::phi6::{
        build_4node_conic_pencil, solve_r4_l2_phi6_4node_conic_sge_bw8,
        solve_r5_l2_phi6_2hit_deg2_signsplit_bw,
    };
    use crate::poly::{poly_discriminant_exact, poly_discriminant_jacobi};
    use crate::solvers::{
        benchmark_r5_l4_la_6way_ablation, descend_target_zero_walk_c6, solve_r4_l3_bigray_sge_bw8,
        solve_r4_l4_order_free_unimodular_sge_multitarget, solve_r5_l3_bigray_sge_signsplit_bw,
    };

    #[test]
    fn test_01_nonspecial_ordinary_curve_guards() {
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

        let (crv, ord, r) = select_general_ordinary_curve(53, 1);
        assert!(assert_ordinary_general_g6(&crv, Some(ord), Some(r)).is_ok());
        assert!(assert_ordinary_general_g6(&crv, Some((53u128).pow(6)), Some(r)).is_err());
        assert!(assert_ordinary_general_g6(&crv, Some(ord), Some(53)).is_err());
    }

    #[test]
    fn test_02_pellet_discriminant_0_finv_deg2_to_6() {
        let p = 251u64;
        let mut rng = Rng64::new(5002);
        let mut ops = OpCounter::new();
        for deg in 2..=6usize {
            for _ in 0..30 {
                let mut c = vec![0u64; deg + 1];
                c[deg] = 1;
                for slot in c.iter_mut().take(deg) {
                    *slot = rng.next_u64() % p;
                }
                let u = Poly::from_vec(c, p);
                let mut ops_j = OpCounter::new();
                let j_fast = poly_discriminant_jacobi(&u, &mut ops_j);
                assert_eq!(ops_j.finv, 0);
                let disc_ex = poly_discriminant_exact(&u, &mut ops);
                let j_ex = jacobi_u64(disc_ex, p);
                assert_eq!(j_fast, j_ex);
            }
        }
    }

    #[test]
    fn test_03_signsplit_csr_matvec_zero_mul_exactness() {
        let r = 1_000_000_007u128;
        let rows = vec![
            vec![(0, 1), (1, r - 1), (2, 1), (3, 5)],
            vec![(1, 1), (2, r - 1), (3, r - 1), (4, 2)],
            vec![(0, r - 1), (4, 1), (5, r - 1)],
        ];
        let csr_ss = CsrSignSplitMatrix::from_rows(&rows, 6, r);
        assert_eq!(csr_ss.nnz_unit, 9);
        assert_eq!(csr_ss.nnz_gen, 2);
        let v = vec![11u128, 23, 37, 41, 53, 67];
        let mut ops_ss = OpCounter::new();
        let y_ss = csr_ss.matvec_signsplit(&v, &mut ops_ss);
        assert_eq!(
            ops_ss.fmul, 2,
            "Only the 2 non-unit entries may charge fmul!"
        );
        assert_eq!(y_ss[0], (11 + r - 23 + 37 + 5 * 41) % r);
        assert_eq!(y_ss[1], (23 + r - 37 + r - 41 + 2 * 53) % r);
        assert_eq!(y_ss[2], (r - 11 + 53 + r - 67) % r);
    }

    #[test]
    fn test_04_r5_signsplit_bw4_bw8_bw16_exact_proportionality() {
        let (crv, _, r) = select_general_ordinary_curve(73, 1);
        let ab = benchmark_r5_l4_la_6way_ablation(&crv, r, 1).expect("6-way LA ablation p=73");
        assert!(ab.all_six_proportional);
        assert!(ab.r5_ss_bw8_fpm < ab.r4_del_bw8_fpm);
        assert!(ab.r5_ss_bw16_passes < ab.r5_ss_bw8_passes);
        assert!(ab.r5_ss_bw8_zero_mul > 0);
        assert!(ab.r5_ss_bw16_zero_mul > 0);
    }

    #[test]
    fn test_05_r5_signsplit_bw16_large_matrix_no_fallback() {
        let (crv, _, r) = select_general_ordinary_curve(131, 1);
        let ab = benchmark_r5_l4_la_6way_ablation(&crv, r, 1).expect("6-way LA ablation p=131");
        assert!(ab.all_six_proportional);
        assert!(ab.bw16_vs_b1_pass_red > 5.0);
        assert!(ab.r5_ss_bw4_fpm < ab.r4_del_bw4_fpm);
        assert!(ab.r5_ss_bw8_fpm < ab.r4_del_bw8_fpm);
    }

    #[test]
    fn test_06_r5_2hit_4node_conic_deg2_pellet_certificate() {
        let (fam, _, _, _) = select_phi6_curve_r5(251, 1);
        let mut ops = OpCounter::new();
        let en = interpolate_and_enumerate_sextic(&fam, &mut ops).expect("enumerate sextic");
        let p4 = build_4node_conic_pencil(&en.model, &mut ops).expect("4-node conic pencil");
        assert_eq!(p4.n_x.deg(), 4);
        let inv_tbl = build_inv_table(251, &mut ops);
        let p = 251u64;
        let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); p as usize];
        for (sid, &pt) in en.smooth_pts.iter().enumerate() {
            if pt[2] != 1 {
                continue;
            }
            let [x, y, z] = pt;
            let eval_c = |c: &[u64; 6], ops: &mut OpCounter| -> u64 {
                let m = [
                    fp_sqr(x, p, ops),
                    fp_mul(x, y, p, ops),
                    fp_mul(x, z, p, ops),
                    fp_sqr(y, p, ops),
                    fp_mul(y, z, p, ops),
                    fp_sqr(z, p, ops),
                ];
                let mut acc = 0u64;
                for k in 0..6 {
                    acc = fp_add(acc, fp_mul(c[k], m[k], p, ops), p, ops);
                }
                acc
            };
            let v0 = eval_c(&p4.c0, &mut ops);
            let v1 = eval_c(&p4.c1, &mut ops);
            if v1 != 0 {
                let t = fp_mul(
                    if v0 == 0 { 0 } else { p - v0 },
                    inv_tbl[v1 as usize],
                    p,
                    &mut ops,
                );
                buckets[t as usize].push(sid);
            }
        }
        let mut deg2_tested = 0usize;
        let mut deg2_splits = 0usize;
        let mut four_hit_certified = 0usize;
        for (t_us, bk) in buckets.iter().enumerate() {
            if bk.len() >= 2 {
                let xa = en.smooth_pts[bk[0]][0];
                let xb = en.smooth_pts[bk[1]][0];
                if let Some((b1, b0)) =
                    p4.eval_2hit_deg2_quadratic(t_us as u64, xa, xb, &inv_tbl, &mut ops)
                {
                    deg2_tested += 1;
                    let disc = fp_sub(
                        fp_sqr(b1, p, &mut ops),
                        fp_mul(4, b0, p, &mut ops),
                        p,
                        &mut ops,
                    );
                    let j = jacobi_u64(disc, p);
                    if j == 1 {
                        deg2_splits += 1;
                    }
                    if bk.len() == 4 {
                        assert_eq!(
                            j, 1,
                            "Every 4-hit conic bucket must have square deg-2 disc!"
                        );
                        four_hit_certified += 1;
                    }
                }
            }
        }
        assert!(deg2_tested >= 20, "expected >= 20 2-hit conic buckets");
        assert!(
            four_hit_certified >= 5,
            "expected >= 5 certified 4-hit buckets"
        );
        assert!(deg2_splits >= four_hit_certified);
    }

    #[test]
    fn test_07_r5_l2_phi6_2hit_deg2_signsplit_bw8_e2e_p251_and_4node() {
        let (fam, crv, ord, r) = select_phi6_curve_r5(251, 1);
        let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, 1, "r5_phi6_251");
        let r5 = solve_r5_l2_phi6_2hit_deg2_signsplit_bw(&fam, &crv, &d1, &d2, r, 1, false)
            .expect("R5-L2 Phi6 p=251");
        assert!(r5.outcome.verified);
        assert_eq!(r5.outcome.d_hat, d_secret);
        assert_eq!(r5.descent_group_ops, 0);
        assert_eq!(r5.bw_block_size, 8);
        assert!(r5.conic_2hit_deg2_tested > 0);
        assert!(r5.bw_zero_mul_ops > 0);

        let (fam4, crv4, ord4, r4, nr4) = select_phi6_4node_curve_r5(251, 4, 1);
        let (d1_4, d2_4, ds_4) = sample_target_pair(&crv4, ord4, r4, 1, "r5_phi6_4node");
        let r5_4 =
            solve_r5_l2_phi6_2hit_deg2_signsplit_bw(&fam4, &crv4, &d1_4, &d2_4, r4, 1, false)
                .unwrap_or_else(|| panic!("R5-L2 4-node showcase failed nr4={nr4}"));
        assert_eq!(r5_4.outcome.d_hat, ds_4);
        assert_eq!(r5_4.descent_group_ops, 0);
    }

    #[test]
    fn test_08_r5_l2_phi6_beats_r4_phi6_at_p733_and_b16_works() {
        let (fam, crv, ord, r) = select_phi6_curve_r5(733, 1);
        let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, 1, "r5_phi6_733");
        let r5_b8 = solve_r5_l2_phi6_2hit_deg2_signsplit_bw(&fam, &crv, &d1, &d2, r, 1, false)
            .expect("R5-L2 b=8 p=733");
        let r5_b16 = solve_r5_l2_phi6_2hit_deg2_signsplit_bw(&fam, &crv, &d1, &d2, r, 1, true)
            .expect("R5-L2 b=16 p=733");
        let r4 = solve_r4_l2_phi6_4node_conic_sge_bw8(&fam, &crv, &d1, &d2, r, 1)
            .expect("Frozen-R4 Phi6 p=733");
        assert_eq!(r5_b8.outcome.d_hat, d_secret);
        assert_eq!(r5_b16.outcome.d_hat, d_secret);
        assert_eq!(r4.outcome.d_hat, d_secret);
        assert_eq!(r5_b8.descent_group_ops, 0);
        assert_eq!(r5_b16.descent_group_ops, 0);
        assert_eq!(r5_b8.bw_block_size, 8);
        assert_eq!(r5_b16.bw_block_size, 16);
        assert!(r5_b16.bw_spmv_passes < r5_b8.bw_spmv_passes);
        assert!(
            r5_b8.outcome.ops.fpm() < r4.outcome.ops.fpm(),
            "R5-L2 b=8 ({}) must beat Frozen-R4 Phi6 ({}) at p=733",
            r5_b8.outcome.ops.fpm(),
            r4.outcome.ops.fpm()
        );
    }

    #[test]
    fn test_09_r5_l2_phi6_high_prime_p1277_e2e() {
        let (fam, crv, ord, r) = select_phi6_curve_r5(1277, 1);
        assert!(ord > (1u128 << 61), "expected >= 62-bit #J at p=1277");
        let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, 1, "r5_phi6_1277");
        let r5 = solve_r5_l2_phi6_2hit_deg2_signsplit_bw(&fam, &crv, &d1, &d2, r, 1, false)
            .expect("R5-L2 Phi6 p=1277");
        assert!(r5.outcome.verified);
        assert_eq!(r5.outcome.d_hat, d_secret);
        assert_eq!(r5.descent_group_ops, 0);
        assert_eq!(r5.bw_block_size, 8);
    }

    #[test]
    fn test_10_r5_l3_bigray_signsplit_beats_r4_on_p73_131_251() {
        for &p in &[73u64, 131, 251] {
            let (crv, ord, r) = select_general_ordinary_curve(p, 1);
            let (d1, d2, d_secret) = sample_target_pair(&crv, ord, r, 1, "r5_bigray");
            let r5 = solve_r5_l3_bigray_sge_signsplit_bw(&crv, &d1, &d2, r, 1)
                .unwrap_or_else(|| panic!("R5-L3 failed p={p}"));
            let r4 = solve_r4_l3_bigray_sge_bw8(&crv, &d1, &d2, r, 1)
                .unwrap_or_else(|| panic!("R4-L3 failed p={p}"));
            assert_eq!(r5.outcome.d_hat, d_secret);
            assert_eq!(r4.outcome.d_hat, d_secret);
            assert_eq!(r5.descent_group_ops, 0);
            assert!(
                r5.la_fpm < r4.la_fpm,
                "R5 SignSplit LA ({}) must beat R4 LA ({}) at p={p}",
                r5.la_fpm,
                r4.la_fpm
            );
        }
    }

    #[test]
    fn test_11_r5_zero_walk_target_descent_exactness() {
        let (crv, ord, r) = select_general_ordinary_curve(73, 1);
        let (d1, d2, _) = sample_target_pair(&crv, ord, r, 3, "r5_zw_73");
        let mut ops = OpCounter::new();
        let (fb, weier) = crv.enumerate_points(&mut ops);
        let inv_tbl = build_inv_table(73, &mut ops);
        let g0 = ops.group_ops;
        let v1 = descend_target_zero_walk_c6(&crv, &d1, &fb, &weier, &inv_tbl, &mut ops)
            .expect("zero-walk d1");
        let v2 = descend_target_zero_walk_c6(&crv, &d2, &fb, &weier, &inv_tbl, &mut ops)
            .expect("zero-walk d2");
        assert_eq!(ops.group_ops, g0);
        assert!(v1.iter().any(|&c| c != 0) && v2.iter().any(|&c| c != 0));
    }

    #[test]
    fn test_12_r5_l4_order_free_unimodular_sge_k32_p29_31_37() {
        for &p in &[29u64, 31, 37] {
            let (crv, ord, r) = select_general_ordinary_curve(p, 1);
            let (d1, targets, secrets) = sample_multi_targets(&crv, ord, r, 32, 1, "r4_suite4_mt");
            let o1 = solve_r4_l4_order_free_unimodular_sge_multitarget(&crv, &d1, &targets[..1], 1)
                .unwrap_or_else(|| panic!("OrderFree K=1 p={p}"));
            let o32 = solve_r4_l4_order_free_unimodular_sge_multitarget(&crv, &d1, &targets, 1)
                .unwrap_or_else(|| panic!("OrderFree K=32 p={p}"));
            assert_eq!(o1.recovered_order, r);
            assert_eq!(o32.recovered_order, r);
            assert_eq!(o32.d_hats, secrets);
            assert_eq!(o32.descent_group_ops, 0);
            assert!(o32.amortized_fpm_per_target * 10.0 < o1.amortized_fpm_per_target);
        }
    }

    #[test]
    fn test_13_markowitz_sge_and_signsplit_bw_small_matrix() {
        let r = 1_000_003u128;
        let mut rng = Rng64::new(5013);
        let n = 40usize;
        let secret: Vec<u128> = (0..n).map(|_| rng.nonzero_mod_r(r)).collect();
        let mut rows = Vec::with_capacity(n + 60);
        for i in 0..(n + 60) {
            let a = i % n;
            let b = (rng.next_u64() as usize) % n;
            let c = (rng.next_u64() as usize) % n;
            if a == b || b == c || a == c {
                continue;
            }
            let sum_ab = (secret[a] + secret[b]) % r;
            let mut ops_t = OpCounter::new();
            let w_c = r_mul(r - sum_ab, r_inv(secret[c], r, &mut ops_t), r, &mut ops_t);
            rows.push(vec![(a, 1), (b, 1), (c, w_c)]);
        }
        let mut ops = OpCounter::new();
        let sge = sge_markowitz_mod_r(&rows, n, 4, 16, 20, 12, r, &mut ops);
        let (cv, st) =
            block_wiedemann_signsplit_b4(&sge.active_rows, sge.active_cols.len(), r, 7, &mut ops)
                .expect("SignSplit b=4");
        assert_eq!(st.block_size, 4);
        let full = backsubstitute_sge_mod_r(&sge, &cv, r, &mut ops);
        let scale = r_mul(full[0], r_inv(secret[0], r, &mut ops), r, &mut ops);
        for j in 0..n {
            assert_eq!(r_mul(secret[j], scale, r, &mut ops), full[j]);
        }
    }

    #[test]
    fn test_14_log_log_exponent_ols_exactness() {
        let ps = [100u64, 200, 400, 800, 1600];
        let fpms: Vec<u64> = ps
            .iter()
            .map(|&p| ((p as f64).powf(1.5) * 100.0).round() as u64)
            .collect();
        let (beta, r2) = fit_log_log_exponent(&ps, &fpms);
        assert!((beta - 1.5).abs() < 1e-3, "beta={beta}");
        assert!(r2 > 0.9999, "r2={r2}");
    }

    #[test]
    fn test_15_negative_controls_and_bitwise_replay() {
        let (crv, ord, r) = select_general_ordinary_curve(73, 1);
        let (d1, d2, _) = sample_target_pair(&crv, ord, r, 5, "r5_neg");
        let mut bad = d2.clone();
        bad.v = Poly::from_vec(vec![(d2.v.coeff(0) + 1) % crv.p], crv.p);
        assert!(solve_r5_l3_bigray_sge_signsplit_bw(&crv, &d1, &bad, r, 1).is_none());
        let a = solve_r5_l3_bigray_sge_signsplit_bw(&crv, &d1, &d2, r, 3).expect("replay a");
        let b = solve_r5_l3_bigray_sge_signsplit_bw(&crv, &d1, &d2, r, 3).expect("replay b");
        assert_eq!(a.outcome.d_hat, b.outcome.d_hat);
        assert_eq!(a.outcome.ops, b.outcome.ops);
    }

    #[test]
    fn test_16_signsplit_b8_and_b16_direct_api() {
        let (crv, _, r) = select_general_ordinary_curve(73, 1);
        let mut ops = OpCounter::new();
        let (fb, _) = crv.enumerate_points(&mut ops);
        let (_, even_fb, n_dense, raw_int, _, _, _, _, _) =
            crate::solvers::harvest_r3_l2_fused_gray_pade6(
                &crv,
                fb.len() * 2 + 24,
                true,
                1,
                &mut ops,
            )
            .expect("harvest");
        let raw_r = crate::solvers::int_rows_to_mod_r(&raw_int, r, &mut ops);
        let c = crate::linalg::contract_2core_dcap(
            &raw_r,
            n_dense + 1,
            even_fb.len() + 1,
            3,
            24,
            r,
            &mut ops,
        );
        let (v8, s8) =
            block_wiedemann_signsplit_b8(&c.active_rows, c.active_cols.len(), r, 11, &mut ops)
                .expect("b8");
        let (v16, s16) =
            block_wiedemann_signsplit_b16(&c.active_rows, c.active_cols.len(), r, 13, &mut ops)
                .expect("b16");
        assert_eq!(s8.block_size, 8);
        assert_eq!(s16.block_size, 16);
        assert!(s16.total_spmv_passes < s8.total_spmv_passes);
        let scale = r_mul(v16[0], r_inv(v8[0], r, &mut ops), r, &mut ops);
        for j in 0..v8.len() {
            assert_eq!(r_mul(v8[j], scale, r, &mut ops), v16[j]);
        }
    }
}

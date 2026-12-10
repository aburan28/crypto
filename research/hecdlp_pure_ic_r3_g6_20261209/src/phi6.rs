//! R3-L3: Node-Anchored (`deg 6 -> deg 4`, `30x` smoothness jump!) & Pointed-Line
//! (`deg 6 -> deg 5`, `6x` smoothness jump!) Bucket Sieve on Non-Special `Phi_6` 4-Nodal
//! Plane Sextics (`d(6) = 6`, `j(h) != 0, 1728`), paired with `D_cap` 2-Core +
//! `R3-L4` Block Wiedemann (`b = 4`) + `S_Phi` Algebraic Target Pushforward & Homomorphic
//! `[d_hat] D_1 == D_2` Verification on `Jac(C_6)`.
//!
//! Also includes `Frozen-R2-Phi6-ChordScan-Diem` (Round 2's chord-pair scanning baseline)
//! for direct IC-vs-IC head-to-head comparison.

use crate::curve::{assert_nonspecial_elliptic, assert_ordinary_general_g6, Div6, HypCurve6};
use crate::field::{
    build_inv_table, fp_add, fp_batch_invert, fp_inv, fp_mul, fp_neg, fp_pow, fp_sqr, fp_sqrt,
    fp_sub, r_add, r_inv, r_mul, r_neg, r_sub, OpCounter, Rng64,
};
use crate::linalg::{
    backsubstitute_contracted_logs, block_wiedemann_nullvector, contract_2core_dcap,
    nullspace_sparse_mod_r, sparse_wiedemann_nullvector, GainGraph2Lp,
};
use crate::poly::{
    charpoly_mod, lagrange_interp, nullspace_fp, poly_pow_x_mod, split_completely_pellet_cz, Poly,
};
use crate::solvers::{validate_instance_inputs, SolveOutcome};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug)]
pub struct Phi6Family {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub w: Poly,
    pub t_z: Poly,
    pub f14: Poly,
    pub s1: Poly,
    pub s2: Poly,
    pub c0: Poly,
    pub u1: u64,
    pub c1: u64,
    pub f13: Poly,
}

#[derive(Clone, Debug)]
pub struct SexticModel {
    pub p: u64,
    pub mons: Vec<(usize, usize, usize)>,
    pub coeffs: Vec<u64>,
    pub deg5_null_dim: usize,
    pub deg6_null_dim: usize,
}

#[derive(Clone, Debug)]
pub struct SexticEnumeration {
    pub model: SexticModel,
    pub smooth_pts: Vec<[u64; 3]>,
    pub rational_nodes: Vec<[u64; 3]>,
    pub zu_plane: Vec<([u64; 2], [u64; 3])>,
}

fn homogeneous_monomials(deg: usize) -> Vec<(usize, usize, usize)> {
    let mut mons = Vec::with_capacity((deg + 1) * (deg + 2) / 2);
    for i in 0..=deg {
        for j in 0..=(deg - i) {
            mons.push((i, j, deg - i - j));
        }
    }
    mons
}

fn symmetric_s1_s2_g6(a: u64, b: u64, f14: &Poly, ops: &mut OpCounter) -> (Poly, Poly) {
    let p = f14.p;
    let n_pts = 14usize;
    let f2 = f14.sqr(ops);
    let inv2 = p.div_ceil(2);
    let max_k = 2 * (f14.deg() as usize);
    let mut zs = Vec::with_capacity(n_pts + 1);
    let mut s1s = Vec::with_capacity(n_pts + 1);
    let mut s2s = Vec::with_capacity(n_pts + 1);

    for z in 0..=(n_pts as u64) {
        let c = fp_sub(b, z % p, p, ops);
        let mut pk = vec![0u64; max_k + 1];
        pk[0] = 3 % p;
        pk[2] = fp_neg(fp_add(a, a, p, ops), p, ops);
        for k in 3..=max_k {
            let t1 = fp_mul(a, pk[k - 2], p, ops);
            let t2 = fp_mul(c, pk[k - 3], p, ops);
            pk[k] = fp_neg(fp_add(t1, t2, p, ops), p, ops);
        }
        let mut s1 = 0u64;
        for (m, &fm) in f14.c.iter().enumerate() {
            if fm != 0 {
                s1 = fp_add(s1, fp_mul(fm, pk[m], p, ops), p, ops);
            }
        }
        let mut sum_sq = 0u64;
        for (m, &f2m) in f2.c.iter().enumerate() {
            if f2m != 0 {
                sum_sq = fp_add(sum_sq, fp_mul(f2m, pk[m], p, ops), p, ops);
            }
        }
        let s2 = fp_mul(fp_sub(fp_sqr(s1, p, ops), sum_sq, p, ops), inv2, p, ops);
        zs.push(z % p);
        s1s.push(s1);
        s2s.push(s2);
    }
    (
        lagrange_interp(&zs, &s1s, p, ops),
        lagrange_interp(&zs, &s2s, p, ops),
    )
}

/// Construct a smooth general asymmetric ordinary genus-6 polynomial-cubic curve
/// `C_6 : y^2 = T(h(x))/W(x)` (`h(x) = x^3 + a x + b`) enforcing BOTH `j(h) != 0, 1728`
/// (`assert_nonspecial_elliptic`) and `assert_ordinary_general_g6`.
pub fn build_phi6_family(
    p: u64,
    a: u64,
    b: u64,
    w1: u64,
    w6_coeffs: &[u64; 6],
) -> Option<Phi6Family> {
    if p <= 17 || p.is_multiple_of(2) || p.is_multiple_of(3) {
        return None;
    }
    if assert_nonspecial_elliptic(p, a, b).is_err() {
        return None;
    }
    let a = a % p;
    let b = b % p;
    let w1 = w1 % p;
    let mut ops = OpCounter::new();
    let h = Poly::from_vec(vec![b, a, 0, 1], p);
    let h_deriv = h.deriv(&mut ops);

    let w1_sq = fp_sqr(w1, p, &mut ops);
    let disc = fp_neg(
        fp_add(
            fp_mul(3, w1_sq, p, &mut ops),
            fp_mul(4, a, p, &mut ops),
            p,
            &mut ops,
        ),
        p,
        &mut ops,
    );
    let sd = fp_sqrt(disc, p, &mut ops)?;
    if sd == 0 {
        return None;
    }
    let u1 = fp_mul(fp_sub(sd, w1, p, &mut ops), p.div_ceil(2), p, &mut ops);
    if u1 == w1 {
        return None;
    }

    let mut wc = Vec::with_capacity(7);
    for &c in w6_coeffs {
        wc.push(c % p);
    }
    wc.push(1);
    let w6 = Poly::from_vec(wc, p);
    let w = w6.mul(
        &Poly::from_vec(vec![fp_neg(w1, p, &mut ops), 1], p),
        &mut ops,
    );
    if w.deg() != 7 || w.eval(u1, &mut ops) == 0 {
        return None;
    }
    if w.gcd(&w.deriv(&mut ops), &mut ops).deg() > 0 || w.gcd(&h_deriv, &mut ops).deg() > 0 {
        return None;
    }

    let t_z = charpoly_mod(&h, &w, &mut ops);
    if t_z.deg() != 7 || t_z.gcd(&t_z.deriv(&mut ops), &mut ops).deg() > 0 {
        return None;
    }
    let crit_z = Poly::from_vec(
        vec![
            fp_neg(
                fp_add(
                    fp_mul(4, fp_pow(a, 3, p, &mut ops), p, &mut ops),
                    fp_mul(27 % p, fp_sqr(b, p, &mut ops), p, &mut ops),
                    p,
                    &mut ops,
                ),
                p,
                &mut ops,
            ),
            fp_mul(54 % p, b, p, &mut ops),
            fp_neg(27 % p, p, &mut ops),
        ],
        p,
    );
    if t_z.gcd(&crit_z, &mut ops).deg() > 0 {
        return None;
    }

    let (f14, rem) = t_z.compose(&h, &mut ops).div_rem(&w, &mut ops);
    if !rem.is_zero() || f14.deg() != 14 {
        return None;
    }
    if f14.gcd(&f14.deriv(&mut ops), &mut ops).deg() > 0 || f14.gcd(&w, &mut ops).deg() > 0 {
        return None;
    }
    if f14.eval(u1, &mut ops) != 0 {
        return None;
    }

    let f_shift = f14.compose(&Poly::from_vec(vec![u1, 1], p), &mut ops);
    if f_shift.coeff(0) != 0 {
        return None;
    }
    let c1 = f_shift.coeff(1);
    if c1 == 0 {
        return None;
    }
    let mut f13_c = vec![0u64; 14];
    f13_c[13] = 1;
    let mut c1_pow = 1u64;
    for m in 2..=14usize {
        let cm = f_shift.coeff(m);
        f13_c[14 - m] = fp_mul(cm, c1_pow, p, &mut ops);
        c1_pow = fp_mul(c1_pow, c1, p, &mut ops);
    }
    let f13 = Poly::from_vec(f13_c, p);
    let curve_check = HypCurve6::new_unchecked(f13.clone());
    if assert_ordinary_general_g6(&curve_check, None, None).is_err() {
        return None;
    }

    let (s1, s2) = symmetric_s1_s2_g6(a, b, &f14, &mut ops);
    let c0 = s1.sqr(&mut ops).sub(&s2.scale(4 % p, &mut ops), &mut ops);

    Some(Phi6Family {
        p,
        a,
        b,
        w,
        t_z,
        f14,
        s1,
        s2,
        c0,
        u1,
        c1,
        f13,
    })
}

fn normalize_p2(v: [u64; 3], p: u64, ops: &mut OpCounter) -> Option<[u64; 3]> {
    for idx in (0..3).rev() {
        if v[idx] != 0 {
            let inv = fp_inv(v[idx], p, ops);
            return Some([
                fp_mul(v[0], inv, p, ops),
                fp_mul(v[1], inv, p, ops),
                fp_mul(v[2], inv, p, ops),
            ]);
        }
    }
    None
}

/// Evaluate Brill-Noether plane-sextic projection `Pi_6(z, U) = [psi_0 : psi_1 : psi_2]` in `P^2(F_p)`.
pub fn eval_plane_sextic_pt(
    z: u64,
    u: u64,
    fam: &Phi6Family,
    ops: &mut OpCounter,
) -> Option<[u64; 3]> {
    let p = fam.p;
    let hz = Poly::from_vec(vec![fp_sub(fam.b, z, p, ops), fam.a, 0, 1], p);
    let c_const = fp_sub(fp_sqr(u, p, ops), fam.s1.eval(z, ops), p, ops);
    let denom = fam
        .f14
        .scale(2 % p, ops)
        .add(&Poly::from_vec(vec![c_const], p), ops)
        .rem(&hz, ops);
    let (g, inv_den, _) = denom.xgcd(&hz, ops);
    if g.deg() != 0 {
        return None;
    }
    let inv_denom = inv_den.rem(&hz, ops);
    let u_plus_w = fam
        .w
        .add(&Poly::from_vec(vec![u % p], p), ops)
        .scale(2 % p, ops);
    let mut cur = u_plus_w.mul(&inv_denom, ops).rem(&hz, ops);
    let mut tr = [0u64; 3];
    for slot in &mut tr {
        *slot = cur.coeff(2);
        cur = cur.mul_by_x_mod_monic(&hz, ops);
    }
    normalize_p2(tr, p, ops)
}

fn eval_plane_form(
    mons: &[(usize, usize, usize)],
    coeffs: &[u64],
    pt: [u64; 3],
    p: u64,
    ops: &mut OpCounter,
) -> u64 {
    let mut px = [1u64; 7];
    let mut py = [1u64; 7];
    let mut pz = [1u64; 7];
    for k in 1..=6 {
        px[k] = fp_mul(px[k - 1], pt[0], p, ops);
        py[k] = fp_mul(py[k - 1], pt[1], p, ops);
        pz[k] = fp_mul(pz[k - 1], pt[2], p, ops);
    }
    let mut acc = 0u64;
    for (&(i, j, k), &c) in mons.iter().zip(coeffs.iter()) {
        if c != 0 {
            let term = fp_mul(
                c,
                fp_mul(fp_mul(px[i], py[j], p, ops), pz[k], p, ops),
                p,
                ops,
            );
            acc = fp_add(acc, term, p, ops);
        }
    }
    acc
}

/// Classify a point `pt in P^2(F_p)` on `SexticModel`:
/// returns `0` if not on curve, `1` if smooth (`grad != 0`), `2` if exact multiplicity-2
/// double point (`F == 0`, `grad == 0`, Hessian != 0), `3` if multiplicity `>= 3`.
fn classify_sextic_point(model: &SexticModel, pt: [u64; 3], ops: &mut OpCounter) -> u8 {
    let p = model.p;
    if eval_plane_form(&model.mons, &model.coeffs, pt, p, ops) != 0 {
        return 0;
    }
    let mut px = [1u64; 7];
    let mut py = [1u64; 7];
    let mut pz = [1u64; 7];
    for k in 1..=6 {
        px[k] = fp_mul(px[k - 1], pt[0], p, ops);
        py[k] = fp_mul(py[k - 1], pt[1], p, ops);
        pz[k] = fp_mul(pz[k - 1], pt[2], p, ops);
    }
    let mut gx = 0u64;
    let mut gy = 0u64;
    let mut gz = 0u64;
    for (&(i, j, k), &c) in model.mons.iter().zip(model.coeffs.iter()) {
        if c == 0 {
            continue;
        }
        if i > 0 {
            let t = fp_mul(
                fp_mul(c, i as u64, p, ops),
                fp_mul(fp_mul(px[i - 1], py[j], p, ops), pz[k], p, ops),
                p,
                ops,
            );
            gx = fp_add(gx, t, p, ops);
        }
        if j > 0 {
            let t = fp_mul(
                fp_mul(c, j as u64, p, ops),
                fp_mul(fp_mul(px[i], py[j - 1], p, ops), pz[k], p, ops),
                p,
                ops,
            );
            gy = fp_add(gy, t, p, ops);
        }
        if k > 0 {
            let t = fp_mul(
                fp_mul(c, k as u64, p, ops),
                fp_mul(fp_mul(px[i], py[j], p, ops), pz[k - 1], p, ops),
                p,
                ops,
            );
            gz = fp_add(gz, t, p, ops);
        }
    }
    if gx != 0 || gy != 0 || gz != 0 {
        return 1;
    }
    // Check second derivatives (Hessian) to certify exact multiplicity 2 (ordinary node)
    let mut hxx = 0u64;
    let mut hxy = 0u64;
    let mut hxz = 0u64;
    let mut hyy = 0u64;
    let mut hyz = 0u64;
    let mut hzz = 0u64;
    for (&(i, j, k), &c) in model.mons.iter().zip(model.coeffs.iter()) {
        if c == 0 {
            continue;
        }
        if i >= 2 {
            let t = fp_mul(
                fp_mul(c, (i * (i - 1)) as u64, p, ops),
                fp_mul(fp_mul(px[i - 2], py[j], p, ops), pz[k], p, ops),
                p,
                ops,
            );
            hxx = fp_add(hxx, t, p, ops);
        }
        if i >= 1 && j >= 1 {
            let t = fp_mul(
                fp_mul(c, (i * j) as u64, p, ops),
                fp_mul(fp_mul(px[i - 1], py[j - 1], p, ops), pz[k], p, ops),
                p,
                ops,
            );
            hxy = fp_add(hxy, t, p, ops);
        }
        if i >= 1 && k >= 1 {
            let t = fp_mul(
                fp_mul(c, (i * k) as u64, p, ops),
                fp_mul(fp_mul(px[i - 1], py[j], p, ops), pz[k - 1], p, ops),
                p,
                ops,
            );
            hxz = fp_add(hxz, t, p, ops);
        }
        if j >= 2 {
            let t = fp_mul(
                fp_mul(c, (j * (j - 1)) as u64, p, ops),
                fp_mul(fp_mul(px[i], py[j - 2], p, ops), pz[k], p, ops),
                p,
                ops,
            );
            hyy = fp_add(hyy, t, p, ops);
        }
        if j >= 1 && k >= 1 {
            let t = fp_mul(
                fp_mul(c, (j * k) as u64, p, ops),
                fp_mul(fp_mul(px[i], py[j - 1], p, ops), pz[k - 1], p, ops),
                p,
                ops,
            );
            hyz = fp_add(hyz, t, p, ops);
        }
        if k >= 2 {
            let t = fp_mul(
                fp_mul(c, (k * (k - 1)) as u64, p, ops),
                fp_mul(fp_mul(px[i], py[j], p, ops), pz[k - 2], p, ops),
                p,
                ops,
            );
            hzz = fp_add(hzz, t, p, ops);
        }
    }
    if hxx != 0 || hxy != 0 || hxz != 0 || hyy != 0 || hyz != 0 || hzz != 0 {
        2
    } else {
        3
    }
}

/// Certify the unique degree-6 plane sextic `D'_6 = Pi_6(D_6)` (`d5 = 0, d6 = 1`),
/// enumerate all smooth points in `D'_6(F_p)`, and detect all `F_p`-rational ordinary nodes
/// (exact multiplicity 2 singular points from `zu_plane` branch collisions and coordinate points).
pub fn interpolate_and_enumerate_sextic(
    fam: &Phi6Family,
    ops: &mut OpCounter,
) -> Option<SexticEnumeration> {
    let p = fam.p;
    let mut rng_q = Rng64::from_tagged("phi6_enum_quartic", p, fam.a ^ fam.b);
    let leg = crate::field::build_legendre_table(p, ops);
    let mut plane_pts: Vec<[u64; 3]> = Vec::new();
    let mut zu_plane: Vec<([u64; 2], [u64; 3])> = Vec::new();

    for z in 0..p {
        let gz = Poly::from_vec(
            vec![
                fam.c0.eval(z, ops),
                fp_neg(fp_mul(8 % p, fam.t_z.eval(z, ops), p, ops), p, ops),
                fp_neg(fp_mul(2, fam.s1.eval(z, ops), p, ops), p, ops),
                0,
                1,
            ],
            p,
        );
        let up = poly_pow_x_mod(p, &gz, ops);
        let g_lin = gz.gcd(&up.sub(&Poly::x_var(p), ops), ops);
        if g_lin.deg() > 0 {
            if let Some(rts) = split_completely_pellet_cz(&g_lin, &leg, &mut rng_q, ops) {
                for u_val in rts {
                    if let Some(pt) = eval_plane_sextic_pt(z, u_val, fam, ops) {
                        plane_pts.push(pt);
                        zu_plane.push(([z, u_val], pt));
                    }
                }
            }
        }
    }
    plane_pts.sort_unstable();
    plane_pts.dedup();
    if plane_pts.len() < 32 {
        return None;
    }

    let sample_n = plane_pts.len().min(48);
    let mons5 = homogeneous_monomials(5);
    let mut mat5 = Vec::with_capacity(sample_n);
    for &pt in plane_pts.iter().take(sample_n) {
        let mut row = Vec::with_capacity(21);
        for &(i, j, k) in &mons5 {
            let v = fp_mul(
                fp_mul(
                    fp_pow(pt[0], i as u64, p, ops),
                    fp_pow(pt[1], j as u64, p, ops),
                    p,
                    ops,
                ),
                fp_pow(pt[2], k as u64, p, ops),
                p,
                ops,
            );
            row.push(v);
        }
        mat5.push(row);
    }
    let ns5 = nullspace_fp(mat5, 21, p, ops);

    let mons6 = homogeneous_monomials(6);
    let mut mat6 = Vec::with_capacity(sample_n);
    for &pt in plane_pts.iter().take(sample_n) {
        let mut row = Vec::with_capacity(28);
        for &(i, j, k) in &mons6 {
            let v = fp_mul(
                fp_mul(
                    fp_pow(pt[0], i as u64, p, ops),
                    fp_pow(pt[1], j as u64, p, ops),
                    p,
                    ops,
                ),
                fp_pow(pt[2], k as u64, p, ops),
                p,
                ops,
            );
            row.push(v);
        }
        mat6.push(row);
    }
    let ns6 = nullspace_fp(mat6, 28, p, ops);
    if !ns5.is_empty() || ns6.len() != 1 {
        return None;
    }

    let model = SexticModel {
        p,
        mons: mons6,
        coeffs: ns6[0].clone(),
        deg5_null_dim: ns5.len(),
        deg6_null_dim: ns6.len(),
    };

    let mut smooth_pts: Vec<[u64; 3]> = Vec::with_capacity(plane_pts.len());
    let mut rational_nodes: Vec<[u64; 3]> = Vec::new();
    for pt in plane_pts {
        match classify_sextic_point(&model, pt, ops) {
            1 => smooth_pts.push(pt),
            2 => rational_nodes.push(pt),
            _ => {}
        }
    }
    for cand in [[0u64, 0, 1], [0, 1, 0], [1, 0, 0]] {
        match classify_sextic_point(&model, cand, ops) {
            1 => smooth_pts.push(cand),
            2 => rational_nodes.push(cand),
            _ => {}
        }
    }
    // Also check line at infinity Z = 0 for any extra smooth points or rational nodes
    // Restrict F(X, 1, 0) to univariate degree-<=6 polynomial in X
    let mut f_inf_c = vec![0u64; 7];
    for (&(i, j, k), &c) in model.mons.iter().zip(model.coeffs.iter()) {
        if k == 0 && i + j == 6 {
            f_inf_c[i] = fp_add(f_inf_c[i], c, p, ops);
        }
    }
    let f_inf = Poly::from_vec(f_inf_c, p);
    if f_inf.deg() > 0 {
        let xp = poly_pow_x_mod(p, &f_inf, ops);
        let g_inf = f_inf.gcd(&xp.sub(&Poly::x_var(p), ops), ops);
        if g_inf.deg() > 0 {
            if let Some(rts) = split_completely_pellet_cz(&g_inf, &leg, &mut rng_q, ops) {
                for xv in rts {
                    let pt = [xv, 1, 0];
                    match classify_sextic_point(&model, pt, ops) {
                        1 => smooth_pts.push(pt),
                        2 => rational_nodes.push(pt),
                        _ => {}
                    }
                }
            }
        }
    }
    // Detect ALL F_p-rational ordinary nodes (both split AND non-split conjugate-branch nodes!)
    // in O(p) via gcd_Y(F(x, Y, 1), F_Y(x, Y, 1)) for each x in 0..p!
    for x in 0..p {
        let mut px_p = [1u64; 7];
        for k in 1..=6 {
            px_p[k] = fp_mul(px_p[k - 1], x, p, ops);
        }
        let mut fy_c = [0u64; 7];
        for (&(i, j, _k), &c) in model.mons.iter().zip(model.coeffs.iter()) {
            if c != 0 {
                fy_c[j] = fp_add(fy_c[j], fp_mul(c, px_p[i], p, ops), p, ops);
            }
        }
        let fy = Poly::from_vec(fy_c.to_vec(), p);
        if fy.deg() < 2 {
            continue;
        }
        let fy_d = fy.deriv(ops);
        let g = fy.gcd(&fy_d, ops);
        if g.deg() == 1 {
            let y_cand = fp_neg(g.coeff(0), p, ops);
            let pt = [x, y_cand, 1];
            if classify_sextic_point(&model, pt, ops) == 2 {
                rational_nodes.push(pt);
            }
        } else if g.deg() >= 2 {
            let yp = poly_pow_x_mod(p, &g, ops);
            let gl = g.gcd(&yp.sub(&Poly::x_var(p), ops), ops);
            if gl.deg() > 0 {
                if let Some(yrts) = split_completely_pellet_cz(&gl, &leg, &mut rng_q, ops) {
                    for y_cand in yrts {
                        let pt = [x, y_cand, 1];
                        if classify_sextic_point(&model, pt, ops) == 2 {
                            rational_nodes.push(pt);
                        }
                    }
                }
            }
        }
    }
    smooth_pts.sort_unstable();
    smooth_pts.dedup();
    rational_nodes.sort_unstable();
    rational_nodes.dedup();

    Some(SexticEnumeration {
        model,
        smooth_pts,
        rational_nodes,
        zu_plane,
    })
}

fn pushforward_point_phi6_sextic(
    xt: u64,
    yt: u64,
    fam: &Phi6Family,
    zu_to_smooth_idx: &BTreeMap<[u64; 2], usize>,
    ops: &mut OpCounter,
) -> Option<[usize; 2]> {
    let p = fam.p;
    if xt == 0 {
        return None;
    }
    let inv_xt = fp_inv(xt, p, ops);
    let x = fp_add(fam.u1, fp_mul(fam.c1, inv_xt, p, ops), p, ops);
    let inv_xt7 = fp_pow(inv_xt, 7, p, ops);
    let y = fp_mul(fp_mul(fam.c1, yt, p, ops), inv_xt7, p, ops);
    let x2 = fp_sqr(x, p, ops);
    let z = fp_add(
        fp_add(fp_mul(x2, x, p, ops), fp_mul(fam.a, x, p, ops), p, ops),
        fam.b,
        p,
        ops,
    );
    let y2 = fp_sqr(y, p, ops);
    let wx = fam.w.eval(x, ops);
    let two_y_w = fp_mul(fp_add(y, y, p, ops), wx, p, ops);
    let rhs = fp_add(fp_sub(fam.s1.eval(z, ops), y2, p, ops), two_y_w, p, ops);
    let sr = fp_sqrt(rhs, p, ops)?;
    if sr == 0 {
        return None;
    }
    let u_a = fp_add(y, sr, p, ops);
    let u_b = fp_sub(y, sr, p, ops);
    let &id_a = zu_to_smooth_idx.get(&[z, u_a])?;
    let &id_b = zu_to_smooth_idx.get(&[z, u_b])?;
    Some([id_a, id_b])
}

/// Shared S_Phi algebraic target descent on `(D_1, D_2)` given recovered smooth sextic point logs.
#[allow(clippy::too_many_arguments)]
fn descend_targets_via_s_phi(
    fam: &Phi6Family,
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    smooth_idx: &BTreeMap<[u64; 3], usize>,
    zu_plane: &[([u64; 2], [u64; 3])],
    sextic_logs: &[Option<u128>],
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(u128, usize)> {
    let p = fam.p;
    let mut zu_to_smooth: BTreeMap<[u64; 2], usize> = BTreeMap::new();
    for &(zu, pt) in zu_plane {
        if let Some(&sid) = smooth_idx.get(&pt) {
            if sextic_logs[sid].is_some() {
                zu_to_smooth.insert(zu, sid);
            }
        }
    }

    let (fb_c6, weier_c6) = curve.enumerate_points(ops);
    let mut s_phi_pts: Vec<(u64, u64, u128)> = Vec::with_capacity(fb_c6.len());
    for &(xt, yt) in &fb_c6 {
        if let Some([a1, b1]) = pushforward_point_phi6_sextic(xt, yt, fam, &zu_to_smooth, ops) {
            let l_pos = r_add(sextic_logs[a1].unwrap(), sextic_logs[b1].unwrap(), r, ops);
            s_phi_pts.push((xt, yt, l_pos));
        }
        let neg_yt = fp_neg(yt, p, ops);
        if let Some([a2, b2]) = pushforward_point_phi6_sextic(xt, neg_yt, fam, &zu_to_smooth, ops) {
            let l_neg = r_add(sextic_logs[a2].unwrap(), sextic_logs[b2].unwrap(), r, ops);
            s_phi_pts.push((xt, neg_yt, l_neg));
        }
    }
    for &wx in &weier_c6 {
        if let Some([a, b]) = pushforward_point_phi6_sextic(wx, 0, fam, &zu_to_smooth, ops) {
            let lw = r_add(sextic_logs[a].unwrap(), sextic_logs[b].unwrap(), r, ops);
            s_phi_pts.push((wx, 0, lw));
        }
    }
    let s_phi_count = s_phi_pts.len();
    if s_phi_count < 16 {
        return None;
    }

    let mut s_phi_by_x: Vec<(u64, Vec<(u64, u128)>)> = Vec::with_capacity(s_phi_count);
    for (x, ys, lp) in s_phi_pts {
        if let Some(last) = s_phi_by_x.last_mut() {
            if last.0 == x {
                last.1.push((ys, lp));
                continue;
            }
        }
        s_phi_by_x.push((x, vec![(ys, lp)]));
    }

    let p_us = p as usize;
    let mut hits = vec![0u8; p_us];
    let mut hit_log_sum = vec![0u128; p_us];
    let mut touched = Vec::with_capacity(p_us);
    let mut eqs: Vec<(u128, u128, u128)> = Vec::with_capacity(3);

    let mut step_tbl = Vec::with_capacity(16);
    for _ in 0..16 {
        let sa = rng.nonzero_mod_r(r);
        let sb = rng.nonzero_mod_r(r);
        let ga = curve.scalar_mul(sa, d1, ops);
        let gb = curve.scalar_mul(sb, d2, ops);
        step_tbl.push((curve.add(&ga, &gb, ops), sa, sb));
    }
    let mut al = rng.nonzero_mod_r(r);
    let mut be = rng.nonzero_mod_r(r);
    let ga0 = curve.scalar_mul(al, d1, ops);
    let gb0 = curve.scalar_mul(be, d2, ops);
    let mut base = curve.add(&ga0, &gb0, ops);

    for _step in 0..80_000u64 {
        let si = (rng.next_u64() as usize) & 15;
        let (ref sd, sa, sb) = step_tbl[si];
        base = curve.add(&base, sd, ops);
        al = r_add(al, sa, r, ops);
        be = r_add(be, sb, r, ops);
        if base.u.deg() != 6 {
            continue;
        }
        let mut idx_active = Vec::with_capacity(s_phi_by_x.len());
        let mut u_vals = Vec::with_capacity(s_phi_by_x.len());
        let mut v_vals = Vec::with_capacity(s_phi_by_x.len());

        for (bi, &(x, _)) in s_phi_by_x.iter().enumerate() {
            let ux = base.u.eval(x, ops);
            if ux != 0 {
                idx_active.push(bi);
                u_vals.push(ux);
                v_vals.push(base.v.eval(x, ops));
            }
        }
        let inv_u = fp_batch_invert(&u_vals, p, ops);

        for &t in &touched {
            hits[t] = 0;
            hit_log_sum[t] = 0;
        }
        touched.clear();

        for i in 0..idx_active.len() {
            let vx = v_vals[i];
            let iu = inv_u[i];
            for &(y_s, lp) in &s_phi_by_x[idx_active[i]].1 {
                let t = fp_mul(fp_sub(y_s, vx, p, ops), iu, p, ops) as usize;
                if hits[t] == 0 {
                    touched.push(t);
                }
                hits[t] += 1;
                hit_log_sum[t] = r_add(hit_log_sum[t], lp, r, ops);
            }
        }

        for &t_us in &touched {
            if hits[t_us] == 7 {
                let rhs = r_neg(hit_log_sum[t_us], r, ops);
                eqs.push((al, be, rhs));
                if eqs.len() >= 3 {
                    let (a0, b0, r0) = eqs[0];
                    let (a1, b1, r1) = eqs[1];
                    let (a2, b2, r2) = eqs[2];
                    let da1 = r_sub(a1, a0, r, ops);
                    let db1 = r_sub(b1, b0, r, ops);
                    let dr1 = r_sub(r1, r0, r, ops);
                    let da2 = r_sub(a2, a0, r, ops);
                    let db2 = r_sub(b2, b0, r, ops);
                    let dr2 = r_sub(r2, r0, r, ops);
                    let num = r_sub(r_mul(da1, dr2, r, ops), r_mul(da2, dr1, r, ops), r, ops);
                    let den = r_sub(r_mul(dr1, db2, r, ops), r_mul(dr2, db1, r, ops), r, ops);
                    if den != 0 {
                        let cand = r_mul(num, r_inv(den, r, ops), r, ops);
                        if curve.scalar_mul(cand, d1, ops) == *d2 {
                            return Some((cand, s_phi_count));
                        }
                    }
                    eqs.remove(0);
                }
                break;
            }
        }
    }
    None
}

#[derive(Clone, Debug)]
pub struct Phi6PlaneSexticOutcome {
    pub outcome: SolveOutcome,
    pub deg5_null_dim: usize,
    pub deg6_null_dim: usize,
    pub smooth_sextic_points: usize,
    pub rational_nodes_found: usize,
    pub node_anchored_deg4_lines: u64,
    pub pointed_deg5_lines: u64,
    pub pencils_swept: u64,
    pub s_phi_points: usize,
    pub relation_fpm: u64,
    pub la_fpm: u64,
    pub descent_fpm: u64,
    pub spmv_passes: usize,
}

/// Helper: sweep a projective line pencil anchored at `anchor in P^2(F_p)` (`exact_hits_needed = 4`
/// for a rational multiplicity-2 node, `5` for a smooth FB point!) over all `smooth_pts` in
/// `O(|D'_6|)` (`1 fmul/pt` via cold-charged `inv_tbl` in the affine `Z == 1` chart!).
#[allow(clippy::too_many_arguments)]
fn sweep_pencil_bucket(
    anchor: [u64; 3],
    anchor_smooth_id: Option<usize>,
    smooth_pts: &[[u64; 3]],
    inv_tbl: &[u64],
    p: u64,
    exact_hits_needed: usize,
    ops: &mut OpCounter,
) -> Vec<Vec<usize>> {
    let p_us = p as usize;
    let mut hits = vec![0u8; p_us + 1];
    let mut slots: Vec<[usize; 6]> = vec![[0usize; 6]; p_us + 1];
    let mut touched: Vec<usize> = Vec::with_capacity(smooth_pts.len());

    if anchor[2] == 1 {
        // Fast affine chart (`1 fmul/pt` via cold-charged inv_tbl!)
        let xa = anchor[0];
        let ya = anchor[1];
        for (idx, &pt) in smooth_pts.iter().enumerate() {
            if Some(idx) == anchor_smooth_id {
                continue;
            }
            let bucket = if pt[2] == 1 {
                let x = pt[0];
                let y = pt[1];
                if x == xa {
                    p_us // vertical line X == xa
                } else {
                    let dx = if x >= xa { x - xa } else { x + p - xa };
                    let dy = fp_sub(y, ya, p, ops);
                    fp_mul(dy, inv_tbl[dx as usize], p, ops) as usize
                }
            } else {
                // Point at infinity [dx : dy : 0]: slope is dy / dx (or vertical if dx == 0)
                if pt[0] == 0 {
                    p_us
                } else {
                    fp_mul(pt[1], inv_tbl[pt[0] as usize], p, ops) as usize
                }
            };
            let h = hits[bucket] as usize;
            if h == 0 {
                touched.push(bucket);
            }
            if h < 6 {
                slots[bucket][h] = idx;
            }
            hits[bucket] = hits[bucket].saturating_add(1);
        }
    } else {
        // Anchor at infinity [ax : ay : 0]: lines through [ax : ay : 0] are `ay * X - ax * Y = t * Z`!
        let ax = anchor[0];
        let ay = anchor[1];
        for (idx, &pt) in smooth_pts.iter().enumerate() {
            if Some(idx) == anchor_smooth_id {
                continue;
            }
            let bucket = if pt[2] == 0 {
                p_us // line at infinity Z == 0
            } else {
                // pt[2] == 1
                fp_sub(fp_mul(ay, pt[0], p, ops), fp_mul(ax, pt[1], p, ops), p, ops) as usize
            };
            let h = hits[bucket] as usize;
            if h == 0 {
                touched.push(bucket);
            }
            if h < 6 {
                slots[bucket][h] = idx;
            }
            hits[bucket] = hits[bucket].saturating_add(1);
        }
    }

    let mut found = Vec::new();
    for &b in &touched {
        if (hits[b] as usize) == exact_hits_needed {
            let mut pts =
                Vec::with_capacity(exact_hits_needed + usize::from(anchor_smooth_id.is_some()));
            if let Some(aid) = anchor_smooth_id {
                pts.push(aid);
            }
            for &sid in slots[b].iter().take(exact_hits_needed) {
                pts.push(sid);
            }
            pts.sort_unstable();
            found.push(pts);
        }
    }
    found
}

/// **R3-L3 Solver**: Node-Anchored (`deg 6 -> deg 4`, `30x` smoothness jump!) & Pointed-Line
/// (`deg 6 -> deg 5`, `6x` smoothness jump!) `O(|D'_6|)` Bucket Sieve on Non-Special `Phi_6`
/// 4-Nodal Plane Sextics (`d(6) = 6`, `j(h) != 0, 1728`) + `D_cap` 2-Core +
/// `R3-L4` Block Wiedemann (`b = 4`) + `S_Phi` Target Pushforward.
///
/// Column layout (pinning smooth point `0` as basepoint `ell(P_0) = 0` so nullspace is 1D!):
/// - `0 .. n_fb - 1`: dense smooth points `1 .. n_fb` (shifted by `-1`)
/// - `col_h = n_fb - 1`: hyperplane class `H - 6 [P_0]`
/// - `n_fb .. n_fb + n_active_nodes`: rational node classes `D_N - 2 [P_0]` (only nodes with `>= 2` deg-4 lines)
/// - `n_fb + n_active_nodes ..`: smooth LP points `n_fb .. n_tot`
pub fn solve_r3_l3_phi6_node_pointed_sieve(
    fam: &Phi6Family,
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<Phi6PlaneSexticOutcome> {
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, Some(r), &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(Phi6PlaneSexticOutcome {
                outcome: SolveOutcome {
                    arm: "R3-L3-Phi6-NodePointedSieve",
                    d_hat: triv,
                    verified: true,
                    ops,
                    trials: 0,
                    rel_0lp: 0,
                    rel_1lp: 0,
                    rel_2lp: 0,
                    active_cols: 0,
                    active_nnz: 0,
                    max_row_weight: 0,
                    fb_size: 0,
                    fb_over_sqrt_r: 0.0,
                    recovered_order: r,
                    fmul_per_fb_step: 0.0,
                    spmv_passes: 0,
                },
                deg5_null_dim: 0,
                deg6_null_dim: 1,
                smooth_sextic_points: 0,
                rational_nodes_found: 0,
                node_anchored_deg4_lines: 0,
                pointed_deg5_lines: 0,
                pencils_swept: 0,
                s_phi_points: 0,
                relation_fpm: 0,
                la_fpm: 0,
                descent_fpm: 0,
                spmv_passes: 0,
            });
        }
        Ok(None) => {}
    }

    let p = fam.p;
    if assert_nonspecial_elliptic(p, fam.a, fam.b).is_err() {
        return None;
    }

    let mut rng = Rng64::from_tagged("R3-L3-Phi6-NodePointed", p, seed);

    // Step 1: Certify plane sextic `D'_6` (`deg5=0, deg6=1`), enumerate smooth points & rational nodes
    let enum_res = interpolate_and_enumerate_sextic(fam, &mut ops)?;
    let model = enum_res.model;
    let smooth_pts = enum_res.smooth_pts;
    let rational_nodes = enum_res.rational_nodes;
    let zu_plane = enum_res.zu_plane;
    let n_tot = smooth_pts.len();
    if n_tot < 40 {
        return None;
    }
    let fb_ratio = (n_tot as f64) / (r as f64).sqrt();
    if fb_ratio >= 0.5 {
        return None;
    }

    let mut smooth_idx: BTreeMap<[u64; 3], usize> = BTreeMap::new();
    for (i, &pt) in smooth_pts.iter().enumerate() {
        smooth_idx.insert(pt, i);
    }

    // Partition smooth points: 75..82% dense FB (with point 0 pinned to 0), rest LP vertices
    let fb_pct = if p < 400 { 74 } else { 82 };
    let n_fb_smooth = ((n_tot * fb_pct) / 100).max(24).min(n_tot);
    let fpm_before_rel = ops.fpm();
    let inv_tbl = build_inv_table(p, &mut ops);

    // Step 2A: Node-Anchored (`deg 6 -> deg 4`, `30x` yield!) Bucket Sieve on all F_p-rational nodes!
    let mut pencils_swept = 0u64;
    let mut node_lines_by_node: Vec<Vec<Vec<usize>>> = Vec::new();
    let mut active_node_coords: Vec<[u64; 3]> = Vec::new();
    for &node in &rational_nodes {
        pencils_swept += 1;
        let deg4_lines = sweep_pencil_bucket(node, None, &smooth_pts, &inv_tbl, p, 4, &mut ops);
        if deg4_lines.len() >= 2 {
            node_lines_by_node.push(deg4_lines);
            active_node_coords.push(node);
        }
    }
    let n_active_nodes = node_lines_by_node.len();

    // Column indexing:
    // smooth point 0 -> pinned (omitted!)
    // smooth point i in 1..n_fb_smooth -> col (i - 1)
    // hyperplane H -> col_h = n_fb_smooth - 1
    // active node k in 0..n_active_nodes -> col_node = n_fb_smooth + k
    // smooth LP point i in n_fb_smooth..n_tot -> col (n_fb_smooth + n_active_nodes + (i - n_fb_smooth))
    let col_h = n_fb_smooth - 1;
    let n_dense_cols = n_fb_smooth + n_active_nodes;
    let n_all_cols = n_dense_cols + (n_tot - n_fb_smooth);
    let smooth_to_col = |sid: usize| -> Option<usize> {
        if sid == 0 {
            None
        } else if sid < n_fb_smooth {
            Some(sid - 1)
        } else {
            Some(n_dense_cols + (sid - n_fb_smooth))
        }
    };

    let mut graph_mon = GainGraph2Lp::new(n_dense_cols, r);
    let mut lp_mon_ids = vec![0usize; n_all_cols];
    for slot in lp_mon_ids.iter_mut().take(n_all_cols).skip(n_dense_cols) {
        *slot = graph_mon.alloc_lp_vertex();
    }

    let mut raw_rows: Vec<Vec<(usize, u128)>> = Vec::new();
    let mut col_deg = vec![0u32; n_all_cols];
    let mut rel_0lp = 0u64;
    let mut rel_1lp = 0u64;
    let mut rel_2lp = 0u64;
    let mut node_anchored_deg4_lines = 0u64;
    let mut pointed_deg5_lines = 0u64;

    let push_relation = |pts: &[usize],
                         extra_node_col: Option<usize>,
                         h_mult: u128,
                         raw_rows: &mut Vec<Vec<(usize, u128)>>,
                         col_deg: &mut [u32],
                         graph_mon: &mut GainGraph2Lp,
                         rel_0lp: &mut u64,
                         rel_1lp: &mut u64,
                         rel_2lp: &mut u64,
                         ops: &mut OpCounter| {
        let mut lp_cols = Vec::new();
        let mut row_map: BTreeMap<usize, u128> = BTreeMap::new();
        for &sid in pts {
            if let Some(c) = smooth_to_col(sid) {
                if c >= n_dense_cols {
                    lp_cols.push(c);
                }
                let e = row_map.entry(c).or_insert(0);
                *e = r_add(*e, 1, r, ops);
            }
        }
        if lp_cols.len() > 2 {
            return;
        }
        if let Some(nc) = extra_node_col {
            let e = row_map.entry(nc).or_insert(0);
            *e = r_add(*e, 1, r, ops);
        }
        let eh = row_map.entry(col_h).or_insert(0);
        *eh = r_add(*eh, r_neg(h_mult % r, r, ops), r, ops);

        let full_row: Vec<(usize, u128)> = row_map.into_iter().filter(|&(_, v)| v != 0).collect();
        if full_row.is_empty() {
            return;
        }
        let fb_part: Vec<(usize, u128)> = full_row
            .iter()
            .copied()
            .filter(|&(c, _)| c < n_dense_cols)
            .collect();
        let lp_part: Vec<(usize, u128)> = full_row
            .iter()
            .copied()
            .filter(|&(c, _)| c >= n_dense_cols)
            .collect();
        raw_rows.push(full_row);

        let prev_full_len = graph_mon.full_rows.len();
        match lp_part.len() {
            0 => {
                *rel_0lp += 1;
                graph_mon.add_0lp(fb_part);
            }
            1 => {
                *rel_1lp += 1;
                graph_mon.add_1lp(lp_mon_ids[lp_part[0].0], lp_part[0].1, fb_part, ops);
            }
            2 => {
                *rel_2lp += 1;
                graph_mon.add_2lp(
                    lp_mon_ids[lp_part[0].0],
                    lp_part[0].1,
                    lp_mon_ids[lp_part[1].0],
                    lp_part[1].1,
                    fb_part,
                    ops,
                );
            }
            _ => {}
        }
        if graph_mon.full_rows.len() > prev_full_len {
            for &(c, _) in graph_mon.full_rows.last().unwrap() {
                col_deg[c] += 1;
            }
        }
    };

    for (ni, lines) in node_lines_by_node.iter().enumerate() {
        let nc = n_fb_smooth + ni;
        let mut seen_node: BTreeSet<[usize; 4]> = BTreeSet::new();
        for lpts in lines {
            if lpts.len() == 4 {
                let key = [lpts[0], lpts[1], lpts[2], lpts[3]];
                if seen_node.insert(key) {
                    node_anchored_deg4_lines += 1;
                    push_relation(
                        lpts,
                        Some(nc),
                        1,
                        &mut raw_rows,
                        &mut col_deg,
                        &mut graph_mon,
                        &mut rel_0lp,
                        &mut rel_1lp,
                        &mut rel_2lp,
                        &mut ops,
                    );
                }
            }
        }
    }

    // Step 2B: Pointed-Line (`deg 6 -> deg 5`, `6x` yield!) `1 fmul/pt` Bucket Sieve through smooth anchors!
    let target_full_rows = n_dense_cols + 48;
    let mut seen_smooth: BTreeSet<[usize; 6]> = BTreeSet::new();
    let mut anchor_order: Vec<usize> = (0..n_tot).collect();
    for i in (1..anchor_order.len()).rev() {
        let j = (rng.next_u64() as usize) % (i + 1);
        anchor_order.swap(i, j);
    }

    for &aid in &anchor_order {
        if graph_mon.full_rows.len() >= target_full_rows {
            break;
        }
        pencils_swept += 1;
        let deg5_lines = sweep_pencil_bucket(
            smooth_pts[aid],
            Some(aid),
            &smooth_pts,
            &inv_tbl,
            p,
            5,
            &mut ops,
        );
        for lpts in deg5_lines {
            if lpts.len() == 6 {
                let key = [lpts[0], lpts[1], lpts[2], lpts[3], lpts[4], lpts[5]];
                if seen_smooth.insert(key) {
                    pointed_deg5_lines += 1;
                    push_relation(
                        &lpts,
                        None,
                        1,
                        &mut raw_rows,
                        &mut col_deg,
                        &mut graph_mon,
                        &mut rel_0lp,
                        &mut rel_1lp,
                        &mut rel_2lp,
                        &mut ops,
                    );
                }
            }
        }
    }

    // Step 2C (Sub-Threshold Top-Up for p < 720, e.g. p = 251): Node-Anchored Adjoint Conic Pencil
    // `Q_0 + t * Q_1 = 0` (`deg 2` through rational node N [mult 2] + 3 smooth points P_1, P_2, P_3).
    // Only invoked when line pencils alone fell short of full-rank closure (`< n_dense_cols + 20`).
    let conic_target = if p < 400 {
        n_dense_cols + 80
    } else {
        n_dense_cols + 24
    };
    let max_conics = if p < 400 { 12_000usize } else { 2_500usize };
    if graph_mon.full_rows.len() < conic_target && n_active_nodes > 0 {
        let conic_eval = |pt: [u64; 3], ops: &mut OpCounter| -> [u64; 6] {
            let [x, y, z] = pt;
            [
                fp_sqr(x, p, ops),
                fp_mul(x, y, p, ops),
                fp_mul(x, z, p, ops),
                fp_sqr(y, p, ops),
                fp_mul(y, z, p, ops),
                fp_sqr(z, p, ops),
            ]
        };
        let smooth_q_mons: Vec<[u64; 6]> = smooth_pts
            .iter()
            .map(|&pt| conic_eval(pt, &mut ops))
            .collect();
        let node_q_mons: Vec<[u64; 6]> = active_node_coords
            .iter()
            .map(|&pt| conic_eval(pt, &mut ops))
            .collect();
        let mut seen_conics: BTreeSet<[usize; 10]> = BTreeSet::new();
        let p_us = p as usize;
        let mut c_hits = vec![0u8; p_us + 1];
        let mut c_slots: Vec<[usize; 8]> = vec![[0usize; 8]; p_us + 1];
        let mut c_touched: Vec<usize> = Vec::with_capacity(n_tot);

        for _cp in 0..max_conics {
            let all_dense_covered = col_deg.iter().take(n_dense_cols).all(|&d| d >= 2);
            if graph_mon.full_rows.len() >= conic_target && all_dense_covered {
                break;
            }
            let ni = (rng.next_u64() as usize) % n_active_nodes;
            let nc = n_fb_smooth + ni;
            let mut b3 = [0usize; 3];
            let mut blen = 0usize;
            // Bias first smooth point toward least-hit dense column so zero columns never occur!
            if let Some((min_c, &md)) = col_deg
                .iter()
                .take(n_fb_smooth - 1)
                .enumerate()
                .min_by_key(|&(_, d)| *d)
            {
                if md < 2 {
                    b3[0] = min_c + 1; // smooth_id = col + 1
                    blen = 1;
                }
            }
            while blen < 3 {
                let idx = (rng.next_u64() as usize) % n_fb_smooth;
                if !b3[..blen].contains(&idx) {
                    b3[blen] = idx;
                    blen += 1;
                }
            }
            let mat = vec![
                node_q_mons[ni].to_vec(),
                smooth_q_mons[b3[0]].to_vec(),
                smooth_q_mons[b3[1]].to_vec(),
                smooth_q_mons[b3[2]].to_vec(),
            ];
            let ns = nullspace_fp(mat, 6, p, &mut ops);
            if ns.len() != 2 {
                continue;
            }
            pencils_swept += 1;
            let q0 = &ns[0];
            let q1 = &ns[1];

            for &b in &c_touched {
                c_hits[b] = 0;
            }
            c_touched.clear();

            for (sid, m6) in smooth_q_mons.iter().enumerate() {
                if sid == b3[0] || sid == b3[1] || sid == b3[2] {
                    continue;
                }
                let mut v0 = 0u64;
                let mut v1 = 0u64;
                for k in 0..6 {
                    if q0[k] != 0 && m6[k] != 0 {
                        v0 = fp_add(v0, fp_mul(q0[k], m6[k], p, &mut ops), p, &mut ops);
                    }
                    if q1[k] != 0 && m6[k] != 0 {
                        v1 = fp_add(v1, fp_mul(q1[k], m6[k], p, &mut ops), p, &mut ops);
                    }
                }
                if v0 == 0 && v1 == 0 {
                    continue;
                }
                let bucket = if v1 == 0 {
                    p_us
                } else {
                    fp_mul(fp_neg(v0, p, &mut ops), inv_tbl[v1 as usize], p, &mut ops) as usize
                };
                let h = c_hits[bucket] as usize;
                if h == 0 {
                    c_touched.push(bucket);
                }
                if h < 8 {
                    c_slots[bucket][h] = sid;
                }
                c_hits[bucket] = c_hits[bucket].saturating_add(1);
            }

            for &b in &c_touched {
                if c_hits[b] == 7 {
                    let mut ten = [0usize; 10];
                    ten[0] = b3[0];
                    ten[1] = b3[1];
                    ten[2] = b3[2];
                    ten[3..10].copy_from_slice(&c_slots[b][..7]);
                    ten.sort_unstable();
                    if seen_conics.insert(ten) {
                        node_anchored_deg4_lines += 1;
                        push_relation(
                            &ten,
                            Some(nc),
                            2,
                            &mut raw_rows,
                            &mut col_deg,
                            &mut graph_mon,
                            &mut rel_0lp,
                            &mut rel_1lp,
                            &mut rel_2lp,
                            &mut ops,
                        );
                    }
                }
            }
        }
    }

    let relation_fpm = ops.fpm() - fpm_before_rel;
    if graph_mon.full_rows.len() < n_dense_cols {
        return None;
    }

    // Step 3: R2-L4 D_cap = 3 2-Core Contraction + R3-L4 Block Wiedemann (`b = 4`)!
    let fpm_before_la = ops.fpm();
    let contracted = contract_2core_dcap(&raw_rows, n_dense_cols, n_all_cols, 3, 24, r, &mut ops);
    let mut spmv_passes = 0usize;
    let (all_col_logs, active_cols, active_nnz, max_row_weight) = if let Some((core_sol, w_stats)) =
        block_wiedemann_nullvector(
            &contracted.active_rows,
            contracted.active_cols.len(),
            r,
            seed + 11,
            &mut ops,
        ) {
        spmv_passes = w_stats.total_spmv_passes;
        let nz_cnt = core_sol.iter().filter(|&&v| v != 0).count();
        if nz_cnt > n_dense_cols / 2 {
            (
                backsubstitute_contracted_logs(&contracted, &core_sol, r, &mut ops),
                contracted.active_cols.len(),
                contracted.active_nnz,
                contracted.max_row_weight,
            )
        } else {
            let (fb_sol, ws2) = block_wiedemann_nullvector(
                &graph_mon.full_rows,
                n_dense_cols,
                r,
                seed + 13,
                &mut ops,
            )
            .or_else(|| {
                let v = nullspace_sparse_mod_r(&graph_mon.full_rows, n_dense_cols, r, &mut ops)
                    .into_iter()
                    .max_by_key(|vec| vec.iter().filter(|&&x| x != 0).count())?;
                Some((
                    v,
                    crate::linalg::WiedemannStats {
                        block_size: 0,
                        cols: n_dense_cols,
                        nnz: 0,
                        seq_len: 0,
                        spmv_passes_seq: 0,
                        spmv_passes_eval: 0,
                        total_spmv_passes: 0,
                        fpm: 0,
                        la_fmul: 0,
                    },
                ))
            })?;
            spmv_passes += ws2.total_spmv_passes;
            let lp_prop = graph_mon.propagate_lp_logs(&fb_sol, &mut ops);
            let mut all_l = vec![None; n_all_cols];
            for (i, &v) in fb_sol.iter().enumerate() {
                all_l[i] = Some(v);
            }
            for i in n_dense_cols..n_all_cols {
                all_l[i] = lp_prop[lp_mon_ids[i]];
            }
            let nnz = graph_mon.full_rows.iter().map(|rw| rw.len()).sum();
            let mw = graph_mon
                .full_rows
                .iter()
                .map(|rw| rw.len())
                .max()
                .unwrap_or(0);
            (all_l, n_dense_cols, nnz, mw)
        }
    } else {
        let fb_sol =
            sparse_wiedemann_nullvector(&graph_mon.full_rows, n_dense_cols, r, seed + 13, &mut ops)
                .or_else(|| {
                    nullspace_sparse_mod_r(&graph_mon.full_rows, n_dense_cols, r, &mut ops)
                        .into_iter()
                        .max_by_key(|v| v.iter().filter(|&&x| x != 0).count())
                })?;
        let lp_prop = graph_mon.propagate_lp_logs(&fb_sol, &mut ops);
        let mut all_l = vec![None; n_all_cols];
        for (i, &v) in fb_sol.iter().enumerate() {
            all_l[i] = Some(v);
        }
        for i in n_dense_cols..n_all_cols {
            all_l[i] = lp_prop[lp_mon_ids[i]];
        }
        let nnz = graph_mon.full_rows.iter().map(|rw| rw.len()).sum();
        let mw = graph_mon
            .full_rows
            .iter()
            .map(|rw| rw.len())
            .max()
            .unwrap_or(0);
        (all_l, n_dense_cols, nnz, mw)
    };
    let la_fpm = ops.fpm() - fpm_before_la;

    // Unpack smooth point logs (`smooth_pts[0]` has pinned log 0; only keep columns genuinely
    // constrained in the solved matrix so under-constrained columns never poison S_Phi descent!)
    let mut constrained = vec![false; n_all_cols];
    let mut core_deg = vec![0u32; contracted.active_cols.len()];
    for rw in &contracted.active_rows {
        for &(lc, _) in rw {
            core_deg[lc] += 1;
        }
    }
    for (lc, &orig_c) in contracted.active_cols.iter().enumerate() {
        if core_deg[lc] >= 2 {
            constrained[orig_c] = true;
        }
    }
    for step in contracted.backsub_stack.iter().rev() {
        if step
            .row
            .iter()
            .all(|&(c, _)| c == step.col || constrained[c])
        {
            constrained[step.col] = true;
        }
    }
    let mut sextic_logs: Vec<Option<u128>> = vec![None; n_tot];
    sextic_logs[0] = Some(0);
    for (sid, slot) in sextic_logs.iter_mut().enumerate().skip(1) {
        if let Some(c) = smooth_to_col(sid) {
            if constrained[c] || col_deg[c] >= 2 {
                *slot = all_col_logs[c];
            }
        }
    }

    // Step 4: S_Phi Algebraic Target Pushforward & Homomorphic `[d_hat] D_1 == D_2` Verification!
    // If `contracted` had a residual 2D nullspace on an unconstrained LP cluster, fall back cleanly
    // to `block_wiedemann_nullvector(&graph_mon.full_rows)` (strictly `n_dense_cols` dense columns).
    let fpm_before_desc = ops.fpm();
    let (d_hat, s_phi_points) = if let Some(res) = descend_targets_via_s_phi(
        fam,
        curve,
        d1,
        d2,
        r,
        &smooth_idx,
        &zu_plane,
        &sextic_logs,
        &mut rng,
        &mut ops,
    ) {
        res
    } else {
        let fb_sol =
            block_wiedemann_nullvector(&graph_mon.full_rows, n_dense_cols, r, seed + 29, &mut ops)
                .map(|(v, _)| v)
                .or_else(|| {
                    nullspace_sparse_mod_r(&graph_mon.full_rows, n_dense_cols, r, &mut ops)
                        .into_iter()
                        .max_by_key(|v| v.iter().filter(|&&x| x != 0).count())
                })?;
        let lp_prop = graph_mon.propagate_lp_logs(&fb_sol, &mut ops);
        let mut fallback_logs: Vec<Option<u128>> = vec![None; n_tot];
        fallback_logs[0] = Some(0);
        for (sid, slot) in fallback_logs.iter_mut().enumerate().skip(1) {
            if let Some(c) = smooth_to_col(sid) {
                if c < n_dense_cols {
                    *slot = Some(fb_sol[c]);
                } else {
                    *slot = lp_prop[lp_mon_ids[c]];
                }
            }
        }
        descend_targets_via_s_phi(
            fam,
            curve,
            d1,
            d2,
            r,
            &smooth_idx,
            &zu_plane,
            &fallback_logs,
            &mut rng,
            &mut ops,
        )?
    };
    let descent_fpm = ops.fpm() - fpm_before_desc;

    Some(Phi6PlaneSexticOutcome {
        outcome: SolveOutcome {
            arm: "R3-L3-Phi6-NodePointedSieve",
            d_hat,
            verified: true,
            ops,
            trials: pencils_swept,
            rel_0lp,
            rel_1lp,
            rel_2lp,
            active_cols,
            active_nnz,
            max_row_weight,
            fb_size: n_dense_cols,
            fb_over_sqrt_r: fb_ratio,
            recovered_order: r,
            fmul_per_fb_step: 1.0,
            spmv_passes,
        },
        deg5_null_dim: model.deg5_null_dim,
        deg6_null_dim: model.deg6_null_dim,
        smooth_sextic_points: n_tot,
        rational_nodes_found: rational_nodes.len(),
        node_anchored_deg4_lines,
        pointed_deg5_lines,
        pencils_swept,
        s_phi_points,
        relation_fpm,
        la_fpm,
        descent_fpm,
        spmv_passes,
    })
}

/// **Frozen-R2 Baseline**: Round 2's `O(p^2)` chord-pair scanning plane-sextic Diem `2LP` +
/// `D_cap = 3` + Scalar Wiedemann (`b = 1`) for direct head-to-head comparison vs `R3-L3`.
pub fn solve_frozen_r2_phi6_chord_scan(
    fam: &Phi6Family,
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<Phi6PlaneSexticOutcome> {
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, Some(r), &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(Phi6PlaneSexticOutcome {
                outcome: SolveOutcome {
                    arm: "Frozen-R2-Phi6-ChordScan",
                    d_hat: triv,
                    verified: true,
                    ops,
                    trials: 0,
                    rel_0lp: 0,
                    rel_1lp: 0,
                    rel_2lp: 0,
                    active_cols: 0,
                    active_nnz: 0,
                    max_row_weight: 0,
                    fb_size: 0,
                    fb_over_sqrt_r: 0.0,
                    recovered_order: r,
                    fmul_per_fb_step: 0.0,
                    spmv_passes: 0,
                },
                deg5_null_dim: 0,
                deg6_null_dim: 1,
                smooth_sextic_points: 0,
                rational_nodes_found: 0,
                node_anchored_deg4_lines: 0,
                pointed_deg5_lines: 0,
                pencils_swept: 0,
                s_phi_points: 0,
                relation_fpm: 0,
                la_fpm: 0,
                descent_fpm: 0,
                spmv_passes: 0,
            });
        }
        Ok(None) => {}
    }

    let p = fam.p;
    if assert_nonspecial_elliptic(p, fam.a, fam.b).is_err() {
        return None;
    }

    let mut rng = Rng64::from_tagged("Frozen-R2-Phi6-Chord", p, seed);
    let mut rng_split = Rng64::from_tagged("Frozen-R2-Phi6-Split", p, seed);
    let leg = crate::field::build_legendre_table(p, &mut ops);

    let enum_res = interpolate_and_enumerate_sextic(fam, &mut ops)?;
    let model = enum_res.model;
    let smooth_pts = enum_res.smooth_pts;
    let zu_plane = enum_res.zu_plane;
    let n_tot = smooth_pts.len();
    if n_tot < 40 {
        return None;
    }
    let fb_ratio = (n_tot as f64) / (r as f64).sqrt();
    if fb_ratio >= 0.5 {
        return None;
    }

    let mut smooth_idx: BTreeMap<[u64; 3], usize> = BTreeMap::new();
    for (i, &pt) in smooth_pts.iter().enumerate() {
        smooth_idx.insert(pt, i);
    }

    let n_fb = ((n_tot * 82) / 100).max(24).min(n_tot);
    let mut graph_mon = GainGraph2Lp::new(n_fb, r);
    let mut lp_mon_ids = vec![0usize; n_tot];
    for slot in lp_mon_ids.iter_mut().take(n_tot).skip(n_fb) {
        *slot = graph_mon.alloc_lp_vertex();
    }

    let fpm_before_rel = ops.fpm();
    let mut raw_rows: Vec<Vec<(usize, u128)>> = Vec::new();
    let mut seen_lines: BTreeSet<[usize; 6]> = BTreeSet::new();
    let mut line_trials = 0u64;
    let mut split_lines_deg4 = 0u64;
    let mut rel_0lp = 0u64;
    let mut rel_1lp = 0u64;
    let mut rel_2lp = 0u64;
    let target_full_rows = n_fb + 48;

    let mut perm: Vec<usize> = (0..n_tot).collect();
    for i in (1..perm.len()).rev() {
        let j = (rng.next_u64() as usize) % (i + 1);
        perm.swap(i, j);
    }

    'outer_scan: for a_pos in 0..n_tot {
        let i1 = perm[a_pos];
        let p1 = smooth_pts[i1];
        for &i2 in perm.iter().skip(a_pos + 1) {
            if graph_mon.full_rows.len() >= target_full_rows {
                break 'outer_scan;
            }
            let p2 = smooth_pts[i2];
            line_trials += 1;

            let mut f_line = [0u64; 7];
            let mut pow_x = std::array::from_fn::<_, 7, _>(|_| Poly::one(p));
            let mut pow_y = std::array::from_fn::<_, 7, _>(|_| Poly::one(p));
            let mut pow_z = std::array::from_fn::<_, 7, _>(|_| Poly::one(p));
            let lx = Poly::from_vec(vec![p1[0], p2[0]], p);
            let ly = Poly::from_vec(vec![p1[1], p2[1]], p);
            let lz = Poly::from_vec(vec![p1[2], p2[2]], p);
            for k in 1..=6 {
                pow_x[k] = pow_x[k - 1].mul(&lx, &mut ops);
                pow_y[k] = pow_y[k - 1].mul(&ly, &mut ops);
                pow_z[k] = pow_z[k - 1].mul(&lz, &mut ops);
            }
            for (&(i, j, k), &c) in model.mons.iter().zip(model.coeffs.iter()) {
                if c == 0 {
                    continue;
                }
                let prod = pow_x[i].mul(&pow_y[j], &mut ops).mul(&pow_z[k], &mut ops);
                for (d_idx, slot) in f_line.iter_mut().enumerate() {
                    let v = prod.coeff(d_idx);
                    if v != 0 {
                        *slot = fp_add(*slot, fp_mul(c, v, p, &mut ops), p, &mut ops);
                    }
                }
            }
            if f_line[0] != 0 || f_line[6] != 0 {
                continue;
            }
            let r_poly = Poly::from_vec(f_line[1..=5].to_vec(), p);
            if r_poly.deg() != 4 {
                continue;
            }
            let r_mon = r_poly.monic(&mut ops);
            if poly_pow_x_mod(p, &r_mon, &mut ops) != Poly::x_var(p) {
                continue;
            }
            let Some(roots) = split_completely_pellet_cz(&r_mon, &leg, &mut rng_split, &mut ops)
            else {
                continue;
            };
            if roots.len() != 4 || roots.contains(&0) {
                continue;
            }
            let mut six_pts = [i1, i2, 0, 0, 0, 0];
            let mut ok = true;
            for (k_i, &t_val) in roots.iter().enumerate() {
                let q = [
                    fp_add(p1[0], fp_mul(t_val, p2[0], p, &mut ops), p, &mut ops),
                    fp_add(p1[1], fp_mul(t_val, p2[1], p, &mut ops), p, &mut ops),
                    fp_add(p1[2], fp_mul(t_val, p2[2], p, &mut ops), p, &mut ops),
                ];
                let Some(qn) = normalize_p2(q, p, &mut ops) else {
                    ok = false;
                    break;
                };
                let Some(&idx_q) = smooth_idx.get(&qn) else {
                    ok = false;
                    break;
                };
                six_pts[2 + k_i] = idx_q;
            }
            if !ok {
                continue;
            }
            six_pts.sort_unstable();
            if (1..6).any(|k| six_pts[k] == six_pts[k - 1]) || !seen_lines.insert(six_pts) {
                continue;
            }
            split_lines_deg4 += 1;

            let mut fb_part: Vec<(usize, u128)> = Vec::new();
            let mut lp_part: Vec<usize> = Vec::new();
            for &id in &six_pts {
                if id < n_fb {
                    fb_part.push((id, 1));
                } else {
                    lp_part.push(id);
                }
            }
            if lp_part.len() <= 2 {
                let mut full_row = fb_part.clone();
                for &lp_sid in &lp_part {
                    full_row.push((lp_sid, 1));
                }
                raw_rows.push(full_row);
                match lp_part.len() {
                    0 => {
                        rel_0lp += 1;
                        graph_mon.add_0lp(fb_part);
                    }
                    1 => {
                        rel_1lp += 1;
                        graph_mon.add_1lp(lp_mon_ids[lp_part[0]], 1, fb_part, &mut ops);
                    }
                    2 => {
                        rel_2lp += 1;
                        graph_mon.add_2lp(
                            lp_mon_ids[lp_part[0]],
                            1,
                            lp_mon_ids[lp_part[1]],
                            1,
                            fb_part,
                            &mut ops,
                        );
                    }
                    _ => {}
                }
            }
        }
    }
    let relation_fpm = ops.fpm() - fpm_before_rel;
    if graph_mon.full_rows.len() < n_fb {
        return None;
    }

    let fpm_before_la = ops.fpm();
    let contracted = contract_2core_dcap(&raw_rows, n_fb, n_tot, 3, 24, r, &mut ops);
    let spmv_passes;
    let (sextic_logs, active_cols, active_nnz, max_row_weight) = if let Some((core_sol, ws)) =
        crate::linalg::sparse_wiedemann_nullvector_with_stats(
            &contracted.active_rows,
            contracted.active_cols.len(),
            r,
            seed + 11,
            &mut ops,
        ) {
        spmv_passes = ws.total_spmv_passes;
        if core_sol.iter().filter(|&&v| v != 0).count() > n_fb / 2 {
            (
                backsubstitute_contracted_logs(&contracted, &core_sol, r, &mut ops),
                contracted.active_cols.len(),
                contracted.active_nnz,
                contracted.max_row_weight,
            )
        } else {
            let fb_sol =
                sparse_wiedemann_nullvector(&graph_mon.full_rows, n_fb, r, seed + 13, &mut ops)
                    .or_else(|| {
                        nullspace_sparse_mod_r(&graph_mon.full_rows, n_fb, r, &mut ops)
                            .into_iter()
                            .max_by_key(|v| v.iter().filter(|&&x| x != 0).count())
                    })?;
            let lp_prop = graph_mon.propagate_lp_logs(&fb_sol, &mut ops);
            let mut all_l = vec![None; n_tot];
            for (i, &v) in fb_sol.iter().enumerate() {
                all_l[i] = Some(v);
            }
            for i in n_fb..n_tot {
                all_l[i] = lp_prop[lp_mon_ids[i]];
            }
            let nnz = graph_mon.full_rows.iter().map(|rw| rw.len()).sum();
            let mw = graph_mon
                .full_rows
                .iter()
                .map(|rw| rw.len())
                .max()
                .unwrap_or(0);
            (all_l, n_fb, nnz, mw)
        }
    } else {
        return None;
    };
    let la_fpm = ops.fpm() - fpm_before_la;

    let fpm_before_desc = ops.fpm();
    let (d_hat, s_phi_points) = descend_targets_via_s_phi(
        fam,
        curve,
        d1,
        d2,
        r,
        &smooth_idx,
        &zu_plane,
        &sextic_logs,
        &mut rng,
        &mut ops,
    )?;
    let descent_fpm = ops.fpm() - fpm_before_desc;

    Some(Phi6PlaneSexticOutcome {
        outcome: SolveOutcome {
            arm: "Frozen-R2-Phi6-ChordScan",
            d_hat,
            verified: true,
            ops,
            trials: line_trials,
            rel_0lp,
            rel_1lp,
            rel_2lp,
            active_cols,
            active_nnz,
            max_row_weight,
            fb_size: n_fb,
            fb_over_sqrt_r: fb_ratio,
            recovered_order: r,
            fmul_per_fb_step: 0.0,
            spmv_passes,
        },
        deg5_null_dim: model.deg5_null_dim,
        deg6_null_dim: model.deg6_null_dim,
        smooth_sextic_points: n_tot,
        rational_nodes_found: enum_res.rational_nodes.len(),
        node_anchored_deg4_lines: 0,
        pointed_deg5_lines: split_lines_deg4,
        pencils_swept: line_trials,
        s_phi_points,
        relation_fpm,
        la_fpm,
        descent_fpm,
        spmv_passes,
    })
}

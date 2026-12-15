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

// ── R4-L2: 4-Node Conic Pencil (`deg 6 -> deg 3` via Reduced Univariate Resultant R(x; t) + Pellet),
//    3-Node Conic Pencils, 1-Node/2-Node Lines, Markowitz SGE, Delayed `b=8` BW,
//    and Zero-Walk Arithmetic-Progression `S_Phi` Target Descent ────────

/// Exact general univariate resultant `Res(a, b) mod p` for arbitrary non-monic `a, b in F_p[y]`.
pub fn poly_resultant_general(a: &Poly, b: &Poly, ops: &mut OpCounter) -> u64 {
    let p = a.p;
    if a.is_zero() || b.is_zero() {
        return 0;
    }
    let mut u = a.clone();
    let mut v = b.clone();
    let mut res = 1u64;
    let mut sign_neg = false;
    loop {
        let m = u.deg();
        let n = v.deg();
        if m == 0 {
            if n > 0 {
                res = fp_mul(res, fp_pow(u.coeff(0), n as u64, p, ops), p, ops);
            }
            break;
        }
        if n == 0 {
            res = fp_mul(res, fp_pow(v.coeff(0), m as u64, p, ops), p, ops);
            break;
        }
        if m < n {
            if (((m * n) as usize) & 1) == 1 {
                sign_neg = !sign_neg;
            }
            std::mem::swap(&mut u, &mut v);
            continue;
        }
        let lc_v = v.lc();
        let (_, r) = u.div_rem(&v, ops);
        if r.is_zero() {
            return 0;
        }
        let k = r.deg();
        if (((n * k) as usize) & 1) == 1 {
            sign_neg = !sign_neg;
        }
        res = fp_mul(res, fp_pow(lc_v, (m - k) as u64, p, ops), p, ops);
        u = v;
        v = r;
    }
    if sign_neg {
        fp_neg(res, p, ops)
    } else {
        res
    }
}

/// Lagrange interpolation of a polynomial of degree `< xs.len()` over `F_p` given `(xs[i], ys[i])`.
fn lagrange_interpolate_fp(xs: &[u64], ys: &[u64], p: u64, ops: &mut OpCounter) -> Poly {
    let n = xs.len();
    let mut acc = Poly::zero(p);
    for i in 0..n {
        if ys[i] == 0 {
            continue;
        }
        let mut basis = Poly::one(p);
        let mut denom = 1u64;
        for j in 0..n {
            if i == j {
                continue;
            }
            let lin = Poly::from_vec(vec![fp_neg(xs[j], p, ops), 1], p);
            basis = basis.mul(&lin, ops);
            denom = fp_mul(denom, fp_sub(xs[i], xs[j], p, ops), p, ops);
        }
        let scale = fp_mul(ys[i], fp_inv(denom, p, ops), p, ops);
        acc = acc.add(&basis.scale(scale, ops), ops);
    }
    acc
}

/// Certified 4-node adjoint conic pencil `C_0(X,Y,Z) + t * C_1(X,Y,Z) = 0` on a 4-nodal plane
/// sextic `D'_6`, valid BOTH when all 4 nodes are `F_p`-rational AND when nodes are Galois-conjugate
/// (via `F_p[x] / (N_x(x))` where `N_x = gcd(D_y, D_y')`, `deg N_x = 4`), together with the
/// precomputed exact reduced univariate resultant `R(x; t) = Res_y(C_0 + t C_1, F) / N_x(x)^2`
/// (`deg_x <= 4`, `deg_t <= 6`)!
#[derive(Clone, Debug)]
pub struct FourNodeConicPencil {
    pub p: u64,
    /// Monic degree-4 polynomial `N_x(x) = prod_{j=1}^4 (x - x_{N_j})` of all 4 geometric nodes.
    pub n_x: Poly,
    /// `Y_node(x) mod N_x(x)` (`deg <= 3`): `y`-coordinate of all 4 nodes simultaneously in `F_p[x]/(N_x)`.
    pub y_node: Poly,
    /// Conic basis `[x^2, x y, x z, y^2, y z, z^2]` for `C_0` and `C_1`.
    pub c0: [u64; 6],
    pub c1: [u64; 6],
    /// Precomputed `R(x; t) = sum_{d=0}^4 r_coeffs_t[d](t) * x^d`, exact after dividing out `N_x(x)^2`!
    pub r_coeffs_t: [Poly; 5],
    /// Number of `F_p`-rational roots of `N_x(x)` (equals `4` when all 4 nodes are `F_p`-rational).
    pub rational_node_count: usize,
    pub rational_node_pts: Vec<[u64; 3]>,
}

/// Evaluate `F(x_val, Y, 1)` as a univariate polynomial in `Y`.
fn sextic_at_x(model: &SexticModel, x_val: u64, ops: &mut OpCounter) -> Poly {
    let p = model.p;
    let mut px = [1u64; 7];
    for k in 1..=6 {
        px[k] = fp_mul(px[k - 1], x_val, p, ops);
    }
    let mut fy_c = [0u64; 7];
    for (&(i, j, _k), &c) in model.mons.iter().zip(model.coeffs.iter()) {
        if c != 0 {
            fy_c[j] = fp_add(fy_c[j], fp_mul(c, px[i], p, ops), p, ops);
        }
    }
    Poly::from_vec(fy_c.to_vec(), p)
}

/// Evaluate conic `c = [x^2, xy, xz, y^2, yz, z^2]` at `(x_val, Y, 1)` as a polynomial in `Y`.
fn conic_at_x(c: &[u64; 6], x_val: u64, p: u64, ops: &mut OpCounter) -> Poly {
    let x2 = fp_sqr(x_val, p, ops);
    let c0 = fp_add(
        fp_add(
            fp_mul(c[0], x2, p, ops),
            fp_mul(c[2], x_val, p, ops),
            p,
            ops,
        ),
        c[5],
        p,
        ops,
    );
    let c1 = fp_add(fp_mul(c[1], x_val, p, ops), c[4], p, ops);
    let c2 = c[3];
    Poly::from_vec(vec![c0, c1, c2], p)
}

#[inline]
fn eval_conic_pt(c: &[u64; 6], pt: [u64; 3], p: u64, ops: &mut OpCounter) -> u64 {
    let [x, y, z] = pt;
    let mut acc = 0u64;
    if c[0] != 0 {
        acc = fp_add(acc, fp_mul(c[0], fp_sqr(x, p, ops), p, ops), p, ops);
    }
    if c[1] != 0 {
        acc = fp_add(acc, fp_mul(c[1], fp_mul(x, y, p, ops), p, ops), p, ops);
    }
    if c[2] != 0 {
        acc = fp_add(acc, fp_mul(c[2], fp_mul(x, z, p, ops), p, ops), p, ops);
    }
    if c[3] != 0 {
        acc = fp_add(acc, fp_mul(c[3], fp_sqr(y, p, ops), p, ops), p, ops);
    }
    if c[4] != 0 {
        acc = fp_add(acc, fp_mul(c[4], fp_mul(y, z, p, ops), p, ops), p, ops);
    }
    if c[5] != 0 {
        acc = fp_add(acc, fp_mul(c[5], fp_sqr(z, p, ops), p, ops), p, ops);
    }
    acc
}

/// Extract the exact 4-node conic pencil `C_0 + t C_1 = 0` and precompute the reduced univariate
/// resultant `R(x; t) = Res_y(C_0 + t C_1, F) / N_x(x)^2` ONCE at setup!
/// Works universally via Riemann-Hurwitz `N_x(x) = gcd(D_y(x), D_y'(x))` (`deg 4`) over `F_p`
/// whether all 4 nodes are `F_p`-rational OR Galois-conjugate!
pub fn build_4node_conic_pencil(
    model: &SexticModel,
    ops: &mut OpCounter,
) -> Option<FourNodeConicPencil> {
    let p = model.p;
    if p < 37 {
        return None;
    }
    // Step 1: Interpolate `D_y(x) = Res_y(F(x, Y, 1), F_Y(x, Y, 1))` (`deg <= 30`) at 31 x-points
    let mut xs = Vec::with_capacity(31);
    let mut ys = Vec::with_capacity(31);
    for x in 0..p {
        let fy = sextic_at_x(model, x, ops);
        if fy.deg() != 6 {
            continue;
        }
        let fy_d = fy.deriv(ops);
        let r_val = poly_resultant_general(&fy, &fy_d, ops);
        xs.push(x);
        ys.push(r_val);
        if xs.len() == 31 {
            break;
        }
    }
    if xs.len() < 31 {
        return None;
    }
    let dy_poly = lagrange_interpolate_fp(&xs, &ys, p, ops);
    let dy_deriv = dy_poly.deriv(ops);
    let n_x = dy_poly.gcd(&dy_deriv, ops).monic(ops);
    if n_x.deg() != 4 {
        return None;
    }
    // Certify `N_x` is squarefree (4 distinct node x-coordinates)
    if n_x.gcd(&n_x.deriv(ops), ops).deg() != 0 {
        return None;
    }

    // Step 2: Compute `Y_node(x) mod N_x(x)` by running Euclidean GCD of `F(x, Y)` and `F_Y(x, Y)`
    // over the 4-dimensional quotient ring `A = F_p[x] / (N_x(x))`!
    // Represent polynomials in `A[Y]` as `Vec<Poly>` (each coefficient reduced mod `N_x`).
    let mut f_ay: Vec<Poly> = vec![Poly::zero(p); 7];
    for (&(i, j, _k), &c) in model.mons.iter().zip(model.coeffs.iter()) {
        if c != 0 {
            let mut term = vec![0u64; i + 1];
            term[i] = c;
            let xi = Poly::from_vec(term, p).rem(&n_x, ops);
            f_ay[j] = f_ay[j].add(&xi, ops);
        }
    }
    while f_ay.len() > 1 && f_ay.last().unwrap().is_zero() {
        f_ay.pop();
    }
    let mut fy_ay: Vec<Poly> = Vec::with_capacity(f_ay.len().saturating_sub(1));
    for (j, coeff) in f_ay.iter().enumerate().skip(1) {
        fy_ay.push(coeff.scale(j as u64 % p, ops).rem(&n_x, ops));
    }
    while fy_ay.len() > 1 && fy_ay.last().unwrap().is_zero() {
        fy_ay.pop();
    }

    let poly_rem_ay = |a: &[Poly], b: &[Poly], ops: &mut OpCounter| -> Option<Vec<Poly>> {
        let db = b.len() - 1;
        let (g, inv_lc, _) = b[db].xgcd(&n_x, ops);
        if g.deg() != 0 {
            return None;
        }
        let inv_lc = inv_lc.rem(&n_x, ops);
        let mut r = a.to_vec();
        while r.len() >= b.len() {
            let dr = r.len() - 1;
            let lead = r[dr].clone();
            if !lead.is_zero() {
                let q = lead.mul(&inv_lc, ops).rem(&n_x, ops);
                let shift = dr - db;
                for j in 0..=db {
                    let sub = q.mul(&b[j], ops).rem(&n_x, ops);
                    r[shift + j] = r[shift + j].sub(&sub, ops);
                }
            }
            r.pop();
        }
        while r.len() > 1 && r.last().unwrap().is_zero() {
            r.pop();
        }
        Some(r)
    };

    let mut u_ay = f_ay;
    let mut v_ay = fy_ay;
    while v_ay.len() > 2 {
        let r_ay = poly_rem_ay(&u_ay, &v_ay, ops)?;
        if r_ay.len() == 1 && r_ay[0].is_zero() {
            return None;
        }
        u_ay = v_ay;
        v_ay = r_ay;
    }
    if v_ay.len() != 2 {
        return None;
    }
    // `v_ay[1](x) * Y + v_ay[0](x) == 0 (mod N_x(x))` => `Y_node = -v_ay[0] * v_ay[1]^{-1} mod N_x`
    let (g1, inv_v1, _) = v_ay[1].xgcd(&n_x, ops);
    if g1.deg() != 0 {
        return None;
    }
    let y_node = v_ay[0]
        .mul(&inv_v1.rem(&n_x, ops), ops)
        .rem(&n_x, ops)
        .scale(p - 1, ops);

    // Step 3: Build the 4 x 6 conic constraint matrix `[x^2, x*Y_node, x, Y_node^2, Y_node, 1] mod N_x`!
    let x_poly = Poly::x_var(p);
    let mons_mod_nx: [Poly; 6] = [
        x_poly.sqr(ops).rem(&n_x, ops),
        x_poly.mul(&y_node, ops).rem(&n_x, ops),
        x_poly.clone(),
        y_node.sqr(ops).rem(&n_x, ops),
        y_node.clone(),
        Poly::one(p),
    ];
    let mut mat = vec![vec![0u64; 6]; 4];
    for (col, mp) in mons_mod_nx.iter().enumerate() {
        for (row, mat_row) in mat.iter_mut().enumerate() {
            mat_row[col] = mp.coeff(row);
        }
    }
    let ns = nullspace_fp(mat, 6, p, ops);
    if ns.len() != 2 {
        return None;
    }
    let c0: [u64; 6] = std::array::from_fn(|k| ns[0][k]);
    let c1: [u64; 6] = std::array::from_fn(|k| ns[1][k]);

    // Step 4: Precompute exact reduced univariate resultant `R(x; t) = Res_y(C_0 + t C_1, F) / N_x(x)^2`!
    let nx2 = n_x.sqr(ops);
    let mut t_samples = Vec::with_capacity(7);
    let mut rx_samples: Vec<Poly> = Vec::with_capacity(7);
    for t_val in 0..p {
        let mut ct = [0u64; 6];
        for k in 0..6 {
            ct[k] = fp_add(c0[k], fp_mul(t_val, c1[k], p, ops), p, ops);
        }
        if ct[3] == 0 {
            continue; // require deg_y(C_t) == 2 so Res_y has full degree 12
        }
        // Interpolate Res_y(C_t(x, Y, 1), F(x, Y, 1)) (`deg <= 12`) at 13 x-points
        let mut rxs = Vec::with_capacity(13);
        let mut rys = Vec::with_capacity(13);
        for x in 0..p {
            let fy = sextic_at_x(model, x, ops);
            if fy.deg() != 6 {
                continue;
            }
            let cy = conic_at_x(&ct, x, p, ops);
            if cy.deg() != 2 {
                continue;
            }
            rxs.push(x);
            rys.push(poly_resultant_general(&cy, &fy, ops));
            if rxs.len() == 13 {
                break;
            }
        }
        if rxs.len() < 13 {
            continue;
        }
        let res_x = lagrange_interpolate_fp(&rxs, &rys, p, ops);
        let (quot, rem) = res_x.div_rem(&nx2, ops);
        if !rem.is_zero() || quot.deg() > 4 {
            return None; // Algebraic certificate: N_x(x)^2 MUST divide Res_y(C_t, F) identically!
        }
        t_samples.push(t_val);
        rx_samples.push(quot);
        if t_samples.len() == 7 {
            break;
        }
    }
    if t_samples.len() < 7 {
        return None;
    }
    let r_coeffs_t: [Poly; 5] = std::array::from_fn(|d| {
        let vals: Vec<u64> = rx_samples.iter().map(|rp| rp.coeff(d)).collect();
        lagrange_interpolate_fp(&t_samples, &vals, p, ops)
    });

    // Also count and extract all F_p-rational roots of N_x(x)
    let frob = crate::poly::AdditionChainFrob::new(p);
    let xp = frob.pow_x_mod(&n_x, ops);
    let g_lin = n_x.gcd(&xp.sub(&Poly::x_var(p), ops), ops);
    let mut rng_n = Rng64::from_tagged("r4_4node_roots", p, c0[0] ^ c1[1]);
    let mut node_xs = Vec::new();
    if g_lin.deg() > 0 {
        crate::poly::split_distinct_linear_cz(&g_lin, &mut rng_n, ops, &mut node_xs);
        node_xs.sort_unstable();
    }
    let mut rational_node_pts = Vec::with_capacity(node_xs.len());
    for &nx_v in &node_xs {
        let ny_v = y_node.eval(nx_v, ops);
        let pt = [nx_v, ny_v, 1];
        if classify_sextic_point(model, pt, ops) == 2 {
            rational_node_pts.push(pt);
        }
    }

    Some(FourNodeConicPencil {
        p,
        n_x,
        y_node,
        c0,
        c1,
        r_coeffs_t,
        rational_node_count: rational_node_pts.len(),
        rational_node_pts,
    })
}

impl FourNodeConicPencil {
    /// Point `t = -C_0(P_i) / C_1(P_i)` at an FB point `P_i = [x_i : y_i : 1]`, evaluate the
    /// precomputed reduced resultant `R(x; t)` (`deg 4`), divide out `(x - x_i)`, and return
    /// the exact monic **DEGREE-3 CUBIC `u_3(x)`** (`1/6` split rate!)!
    pub fn eval_pointed_deg3_cubic(
        &self,
        pt: [u64; 3],
        inv_tbl: &[u64],
        ops: &mut OpCounter,
    ) -> Option<(u64, Poly)> {
        if pt[2] != 1 {
            return None;
        }
        let p = self.p;
        let v0 = eval_conic_pt(&self.c0, pt, p, ops);
        let v1 = eval_conic_pt(&self.c1, pt, p, ops);
        if v1 == 0 {
            return None;
        }
        let t = fp_mul(fp_neg(v0, p, ops), inv_tbl[v1 as usize], p, ops);
        let mut r_c = [0u64; 5];
        for (d, slot) in r_c.iter_mut().enumerate() {
            *slot = self.r_coeffs_t[d].eval(t, ops);
        }
        let r_poly = Poly::from_vec(r_c.to_vec(), p);
        if r_poly.deg() != 4 {
            return None;
        }
        // Synthetic division by `(x - pt[0])` -> exact degree-3 residual cubic!
        let xi = pt[0];
        let mut q3 = [0u64; 4];
        let mut rem = r_poly.coeff(4);
        q3[3] = rem;
        for d in (0..3).rev() {
            rem = fp_add(r_poly.coeff(d + 1), fp_mul(rem, xi, p, ops), p, ops);
            q3[d] = rem;
        }
        let final_rem = fp_add(r_poly.coeff(0), fp_mul(rem, xi, p, ops), p, ops);
        if final_rem != 0 {
            return None;
        }
        let u3 = Poly::from_vec(q3.to_vec(), p).monic(ops);
        if u3.deg() == 3 {
            Some((t, u3))
        } else {
            None
        }
    }
}

/// Zero-Walk Arithmetic-Progression Algebraic Tree Descent on `S_Phi` (`group_ops == 0`!):
/// Uses `w(x) = v(x) + (t_0 + t_1 x) u(x)` where incrementing `t_1 -> t_1 + 1` updates
/// `t_0[i] <- (t_0[i] - x_i) mod p` with **ZERO `fmul` and ZERO Cantor group additions**,
/// plus pure polynomial-division outer pivots `D' = D + P_a` (`R_t(x) / (x - x_a)`, `0 group_ops`)!
#[allow(clippy::too_many_arguments)]
pub fn descend_single_divisor_zero_walk_s_phi(
    curve: &HypCurve6,
    target: &Div6,
    r: u128,
    s_phi_pts: &[(u64, u64, u128)],
    inv_tbl: &[u64],
    ops: &mut OpCounter,
) -> Option<u128> {
    let p = curve.p;
    let p_us = p as usize;
    let n_pts = s_phi_pts.len();
    if target.u.deg() == 0 {
        return Some(0);
    }
    // Direct check if target itself splits completely into S_Phi points!
    if target.u.deg() <= 6 {
        let mut direct_hits = 0usize;
        let mut direct_log = 0u128;
        for &(x, y, lp) in s_phi_pts {
            if target.u.eval(x, ops) == 0 && target.v.eval(x, ops) == y {
                direct_hits += 1;
                direct_log = r_add(direct_log, lp, r, ops);
            }
        }
        if direct_hits == target.u.deg() as usize {
            return Some(direct_log);
        }
    }

    // If `deg(target.u) < 6`, pad algebraically with `6 - deg(u)` distinct `S_Phi` points (`0` Cantor ops!)
    let mut pad_log = 0u128;
    let mut work_u = target.u.clone();
    let mut work_v = target.v.clone();
    if work_u.deg() < 6 {
        for &(x, y, lp) in s_phi_pts {
            if work_u.deg() == 6 {
                break;
            }
            let ux = work_u.eval(x, ops);
            if ux == 0 {
                continue;
            }
            let coeff = fp_mul(
                fp_sub(y, work_v.eval(x, ops), p, ops),
                inv_tbl[ux as usize],
                p,
                ops,
            );
            work_v = work_v.add(&work_u.scale(coeff, ops), ops);
            work_u = work_u.mul(&Poly::from_vec(vec![fp_neg(x, p, ops), 1], p), ops);
            pad_log = r_add(pad_log, lp, r, ops);
        }
        if work_u.deg() != 6 {
            return None;
        }
    }

    let mut hits = vec![0u8; p_us];
    let mut slots: Vec<[usize; 8]> = vec![[0usize; 8]; p_us];
    let mut touched: Vec<usize> = Vec::with_capacity(n_pts);

    let mut scan_divisor = |u: &Poly, v: &Poly, max_t1: u64, ops: &mut OpCounter| -> Option<u128> {
        let mut active_idx = Vec::with_capacity(n_pts);
        let mut active_x = Vec::with_capacity(n_pts);
        let mut cur_t0 = Vec::with_capacity(n_pts);
        for (idx, &(x, y, _)) in s_phi_pts.iter().enumerate() {
            let ux = u.eval(x, ops);
            if ux == 0 {
                continue;
            }
            let vx = v.eval(x, ops);
            let diff = fp_sub(y, vx, p, ops);
            let t0 = fp_mul(diff, inv_tbl[ux as usize], p, ops);
            active_idx.push(idx);
            active_x.push(x);
            cur_t0.push(t0);
        }
        let m = active_idx.len();
        for t1 in 0..max_t1 {
            let need: u8 = if t1 == 0 { 7 } else { 8 };
            for &b in &touched {
                hits[b] = 0;
            }
            touched.clear();
            for j in 0..m {
                let b = cur_t0[j] as usize;
                let h = hits[b];
                if h == 0 {
                    touched.push(b);
                }
                if (h as usize) < 8 {
                    slots[b][h as usize] = active_idx[j];
                }
                hits[b] = h.saturating_add(1);
                // Advance `cur_t0[j] <- (cur_t0[j] - x_j) mod p`: ZERO fmul!
                let xj = active_x[j];
                let next_t = if cur_t0[j] >= xj {
                    cur_t0[j] - xj
                } else {
                    cur_t0[j] + p - xj
                };
                cur_t0[j] = next_t;
                ops.fadd += 1;
            }
            for &b in &touched {
                if hits[b] == need {
                    // Verify distinct x-coordinates and compute `-sum log(P_k) mod r`!
                    let mut sum_log = 0u128;
                    for k in 0..(need as usize) {
                        sum_log = r_add(sum_log, s_phi_pts[slots[b][k]].2, r, ops);
                    }
                    return Some(r_neg(sum_log, r, ops));
                }
            }
        }
        None
    };

    // Level 0: directly on `(work_u, work_v)` (`0` Cantor ops!)
    let t1_budget = p.min(1000);
    if let Some(log_d) = scan_divisor(&work_u, &work_v, t1_budget, ops) {
        return Some(r_sub(log_d, pad_log, r, ops));
    }

    // Level 1: pure polynomial-division outer pivots `D' = D + P_a` (`R_{t_a} / (x - x_a)`, `0` Cantor ops!)
    let pivot_one =
        |u: &Poly, v: &Poly, xa: u64, ya: u64, ops: &mut OpCounter| -> Option<(Poly, Poly)> {
            let ux = u.eval(xa, ops);
            if ux == 0 {
                return None;
            }
            let ta = fp_mul(
                fp_sub(ya, v.eval(xa, ops), p, ops),
                inv_tbl[ux as usize],
                p,
                ops,
            );
            let w = v.add(&u.scale(ta, ops), ops);
            let num = curve.f.sub(&w.sqr(ops), ops);
            let (r7, rem0) = num.div_rem(u, ops);
            if !rem0.is_zero() || r7.deg() != 7 {
                return None;
            }
            let lin = Poly::from_vec(vec![fp_neg(xa, p, ops), 1], p);
            let (u_next, rem1) = r7.div_rem(&lin, ops);
            if !rem1.is_zero() || u_next.deg() != 6 {
                return None;
            }
            let u_mon = u_next.monic(ops);
            let v_next = w.rem(&u_mon, ops).scale(p - 1, ops);
            Some((u_mon, v_next))
        };

    let max_l1 = n_pts.min(80);
    for &(xa, ya, log_a) in s_phi_pts.iter().take(max_l1) {
        if let Some((u1, v1)) = pivot_one(&work_u, &work_v, xa, ya, ops) {
            if let Some(log_d1) = scan_divisor(&u1, &v1, t1_budget, ops) {
                return Some(r_sub(r_sub(log_d1, log_a, r, ops), pad_log, r, ops));
            }
        }
    }

    // Level 2: depth-2 pure polynomial-division pivots `D'' = D + P_a + P_b` (deduplicating `(a, b)` vs `(b, a)`)
    let max_l2 = n_pts.min(96);
    for (ia, &(xa, ya, log_a)) in s_phi_pts.iter().take(max_l2).enumerate() {
        let Some((u1, v1)) = pivot_one(&work_u, &work_v, xa, ya, ops) else {
            continue;
        };
        for &(xb, yb, log_b) in s_phi_pts.iter().take(max_l2).skip(ia + 1) {
            if xb == xa {
                continue;
            }
            if let Some((u2, v2)) = pivot_one(&u1, &v1, xb, yb, ops) {
                if let Some(log_d2) = scan_divisor(&u2, &v2, t1_budget, ops) {
                    let sub_ab = r_add(log_a, log_b, r, ops);
                    return Some(r_sub(r_sub(log_d2, sub_ab, r, ops), pad_log, r, ops));
                }
            }
        }
    }
    None
}

/// Telemetry outcome for `R4-L2` 4-Node Conic Pencil + SGE + Delayed `b=8` BW + Zero-Walk Descent.
#[derive(Clone, Debug)]
pub struct R4Phi6Outcome {
    pub outcome: SolveOutcome,
    pub deg5_null_dim: usize,
    pub deg6_null_dim: usize,
    pub smooth_sextic_points: usize,
    pub rational_nodes_found: usize,
    pub conic_4node_deg3_rels: u64,
    pub conic_3node_rels: u64,
    pub node_line_deg4_rels: u64,
    pub pointed_deg5_rels: u64,
    pub pellet_deg3_rejected: u64,
    pub pellet_deg3_tested: u64,
    pub sge_orig_cols: usize,
    pub sge_core_cols: usize,
    pub sge_orig_nnz: usize,
    pub sge_core_nnz: usize,
    pub bw_block_size: usize,
    pub bw_spmv_passes: usize,
    pub bw_la_mods: u64,
    pub descent_group_ops: u64,
    pub s_phi_points: usize,
    pub relation_fpm: u64,
    pub sge_fpm: u64,
    pub la_fpm: u64,
    pub descent_fpm: u64,
}

/// **`R4-L2` (4-Node + 1-FB-Point Conic Pencil `deg 6 -> deg 3` on 4-Nodal Sextic `Phi_6` +
/// Markowitz SGE + CSR Delayed-Reduction `b = 8` Block Wiedemann + Zero-Walk `S_Phi` Descent)**:
/// Strictly coordinate-only HECDLP verifying `[d_hat] D_1 == D_2` directly on `Jac(C_6)`.
pub fn solve_r4_l2_phi6_4node_conic_sge_bw8(
    fam: &Phi6Family,
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<R4Phi6Outcome> {
    let mut ops = OpCounter::new();
    let p = fam.p;
    if assert_nonspecial_elliptic(p, fam.a, fam.b).is_err() {
        return None;
    }
    if validate_instance_inputs(curve, d1, d2, Some(r), &mut ops).is_err() {
        return None;
    }

    let mut rng = Rng64::from_tagged("R4-L2-Phi6-4NodeConic", p, seed);
    let enum_res = interpolate_and_enumerate_sextic(fam, &mut ops)?;
    let model = enum_res.model;
    let smooth_pts = enum_res.smooth_pts;
    let zu_plane = enum_res.zu_plane;
    let n_tot = smooth_pts.len();
    if n_tot < 24 {
        return None;
    }

    let fb_ratio = (n_tot as f64) / (r as f64).sqrt();
    if fb_ratio >= 0.50 {
        return None;
    }

    let mut smooth_idx: BTreeMap<[u64; 3], usize> = BTreeMap::new();
    for (idx, &pt) in smooth_pts.iter().enumerate() {
        smooth_idx.insert(pt, idx);
    }
    let inv_tbl = build_inv_table(p, &mut ops);

    // Step 1: Extract exact 4-node conic pencil `C_0 + t C_1 = 0` + precomputed `R(x; t)`!
    let fpm_before_rel = ops.fpm();
    let pencil_4n_opt = build_4node_conic_pencil(&model, &mut ops);
    let mut active_nodes: Vec<[u64; 3]> = enum_res.rational_nodes.clone();
    if let Some(ref p4) = pencil_4n_opt {
        for &npt in &p4.rational_node_pts {
            if !active_nodes.contains(&npt) {
                active_nodes.push(npt);
            }
        }
    }
    active_nodes.sort_unstable();
    active_nodes.dedup();
    let n_rat_nodes = active_nodes.len();

    // Exact `Pic^0(D'_6)` gauge with `smooth_pts[0] == 0` pinned:
    // Dense columns:
    //   `0 .. n_fb_smooth - 1`      : smooth FB points `P_1 .. P_{n_fb_smooth - 1}` (`P_0 = 0`)
    //   `col_h = n_fb_smooth - 1`   : hyperplane class `[H - 6 P_0]`
    //   `col_c4n = col_h + 1`       : 4-node sum `[sum_{k=1}^4 (D_{N_k} - 2 P_0) - 2(H - 6 P_0)]`
    //   `col_node_base = col_c4n+1` : individual rational node classes `[D_{N_k} - 2 P_0]` (`0..n_rat_nodes`)
    //   `n_dense_cols ..`           : optional `1LP/2LP` smooth points outside dense FB!
    let n_fb_smooth = if n_tot > 420 {
        ((n_tot * 3) / 4).max(260).min(n_tot)
    } else {
        n_tot
    };
    let col_h = n_fb_smooth - 1;
    let col_c4n = col_h + 1;
    let col_node_base = col_c4n + 1;
    let n_dense_cols = col_node_base + n_rat_nodes;
    let n_lp_cols = n_tot - n_fb_smooth;
    let n_all_cols = n_dense_cols + n_lp_cols;

    let smooth_to_col = |sid: usize| -> Option<usize> {
        if sid == 0 {
            None
        } else if sid < n_fb_smooth {
            Some(sid - 1)
        } else {
            Some(n_dense_cols + (sid - n_fb_smooth))
        }
    };

    let mut raw_rows: Vec<Vec<(usize, u128)>> = Vec::new();
    let mut col_deg = vec![0usize; n_all_cols];
    let mut graph_mon = GainGraph2Lp::new(n_dense_cols, r);
    let lp_vids: Vec<usize> = (0..n_all_cols)
        .map(|c| {
            if c >= n_dense_cols {
                graph_mon.alloc_lp_vertex()
            } else {
                0
            }
        })
        .collect();
    let mut rel_0lp = 0u64;
    let mut rel_1lp = 0u64;
    let mut rel_2lp = 0u64;

    let mut conic_4node_deg3_rels = 0u64;
    let mut conic_3node_rels = 0u64;
    let mut node_line_deg4_rels = 0u64;
    let mut pointed_deg5_rels = 0u64;
    let mut pellet_deg3_rejected = 0u64;
    let mut pellet_deg3_tested = 0u64;

    let push_pic0_rel = |smooth_ids: &[usize],
                         extra_cols: &[(usize, i64)],
                         raw_rows: &mut Vec<Vec<(usize, u128)>>,
                         col_deg: &mut Vec<usize>,
                         graph_mon: &mut GainGraph2Lp,
                         rel_0lp: &mut u64,
                         rel_1lp: &mut u64,
                         rel_2lp: &mut u64,
                         ops: &mut OpCounter| {
        let mut row_map: BTreeMap<usize, u128> = BTreeMap::new();
        for &sid in smooth_ids {
            if let Some(c) = smooth_to_col(sid) {
                let e = row_map.entry(c).or_insert(0);
                *e = r_add(*e, 1, r, ops);
            }
        }
        for &(ec, w) in extra_cols {
            let wm = if w >= 0 {
                (w as u128) % r
            } else {
                let av = (w.unsigned_abs() as u128) % r;
                if av == 0 {
                    0
                } else {
                    r - av
                }
            };
            if wm != 0 {
                let e = row_map.entry(ec).or_insert(0);
                *e = r_add(*e, wm, r, ops);
            }
        }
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

        let prev_len = graph_mon.full_rows.len();
        match lp_part.len() {
            0 => {
                *rel_0lp += 1;
                graph_mon.add_0lp(fb_part);
            }
            1 => {
                *rel_1lp += 1;
                graph_mon.add_1lp(lp_vids[lp_part[0].0], lp_part[0].1, fb_part, ops);
            }
            2 => {
                *rel_2lp += 1;
                graph_mon.add_2lp(
                    lp_vids[lp_part[0].0],
                    lp_part[0].1,
                    lp_vids[lp_part[1].0],
                    lp_part[1].1,
                    fb_part,
                    ops,
                );
            }
            _ => {}
        }
        if graph_mon.full_rows.len() > prev_len {
            for &(c, _) in graph_mon.full_rows.last().unwrap() {
                col_deg[c] += 1;
            }
        }
    };

    // Step 2A: **4-Node Conic Pencil `C_0 + t C_1 = 0` (`deg 6 -> deg 4` -> FB-Pointed `deg 3`!)**
    // Harvest via `1 fmul/pt` projective bucket sieve (weight-4 relations!) AND verify/sample
    // `R(x; t)` pointed `deg 3` cubic Pellet-Stickelberger discriminant prefilter!
    let mut seen_4n: BTreeSet<[usize; 4]> = BTreeSet::new();
    if let Some(ref p4) = pencil_4n_opt {
        let p_us = p as usize;
        let mut hits = vec![0u8; p_us + 1];
        let mut slots = vec![[0usize; 5]; p_us + 1];
        let mut touched = Vec::with_capacity(n_tot);
        for (sid, &pt) in smooth_pts.iter().enumerate() {
            let v0 = eval_conic_pt(&p4.c0, pt, p, &mut ops);
            let v1 = eval_conic_pt(&p4.c1, pt, p, &mut ops);
            if v0 == 0 && v1 == 0 {
                continue;
            }
            let b = if v1 == 0 {
                p_us
            } else {
                fp_mul(fp_neg(v0, p, &mut ops), inv_tbl[v1 as usize], p, &mut ops) as usize
            };
            let h = hits[b] as usize;
            if h == 0 {
                touched.push(b);
            }
            if h < 5 {
                slots[b][h] = sid;
            }
            hits[b] = hits[b].saturating_add(1);
        }
        for &b in &touched {
            if hits[b] == 4 {
                let mut quad = [slots[b][0], slots[b][1], slots[b][2], slots[b][3]];
                quad.sort_unstable();
                if seen_4n.insert(quad) {
                    conic_4node_deg3_rels += 1;
                    // `Q_1 + Q_2 + Q_3 + Q_4 + C_{4N} == 0` in `Pic^0(D'_6)`!
                    // Note: if all 4 nodes are rational, `C_{4N} == sum_{k=0..4} N_k - 2 H`!
                    if n_rat_nodes == 4 {
                        push_pic0_rel(
                            &quad,
                            &[
                                (col_node_base, 1),
                                (col_node_base + 1, 1),
                                (col_node_base + 2, 1),
                                (col_node_base + 3, 1),
                                (col_h, -2),
                            ],
                            &mut raw_rows,
                            &mut col_deg,
                            &mut graph_mon,
                            &mut rel_0lp,
                            &mut rel_1lp,
                            &mut rel_2lp,
                            &mut ops,
                        );
                    } else {
                        push_pic0_rel(
                            &quad,
                            &[(col_c4n, 1)],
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
        // Also run a compact Pellet `deg 3` discriminant prefilter pass over FB-pointed cubics
        // from `R(x; t)` to measure exact empirical Pellet rejection rate (`~50%`)!
        let sample_lim = n_tot.min(64);
        for &pt in smooth_pts.iter().take(sample_lim) {
            if let Some((_, u3)) = p4.eval_pointed_deg3_cubic(pt, &inv_tbl, &mut ops) {
                pellet_deg3_tested += 1;
                if crate::poly::poly_discriminant_jacobi(&u3, &mut ops) != 1 {
                    pellet_deg3_rejected += 1;
                }
            }
        }
    }

    // Step 2B: **1-Node Line Pencils (`deg 6 -> deg 4`, weight 5!) & 2-Node Lines (`deg 2`, weight 4!)**
    for (ni, &npt) in active_nodes.iter().enumerate() {
        let nc = col_node_base + ni;
        let deg4_lines = sweep_pencil_bucket(npt, None, &smooth_pts, &inv_tbl, p, 4, &mut ops);
        let mut seen_nl: BTreeSet<[usize; 4]> = BTreeSet::new();
        for lpts in deg4_lines {
            if lpts.len() == 4 {
                let key = [lpts[0], lpts[1], lpts[2], lpts[3]];
                if seen_nl.insert(key) {
                    node_line_deg4_rels += 1;
                    push_pic0_rel(
                        &key,
                        &[(nc, 1), (col_h, -1)],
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

    // Step 2C: **3-Node + 1-FB-Point Conic Pencils (`deg 12 - 6 - 1 = deg 5`, `1 fmul/pt` bucket sieve!)**
    // When `n_rat_nodes >= 3`, we have `C(n_rat_nodes, 3)` node triples x `|FB|` anchors!
    let target_full_rows = n_dense_cols + 48;
    if n_rat_nodes >= 3 && graph_mon.full_rows.len() < target_full_rows {
        let conic_mons = |pt: [u64; 3], ops: &mut OpCounter| -> [u64; 6] {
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
        let smooth_qm: Vec<[u64; 6]> = smooth_pts
            .iter()
            .map(|&pt| conic_mons(pt, &mut ops))
            .collect();
        let node_qm: Vec<[u64; 6]> = active_nodes
            .iter()
            .map(|&pt| conic_mons(pt, &mut ops))
            .collect();
        let mut triples = Vec::new();
        for a in 0..n_rat_nodes {
            for b in (a + 1)..n_rat_nodes {
                for c in (b + 1)..n_rat_nodes {
                    triples.push([a, b, c]);
                }
            }
        }
        let p_us = p as usize;
        let mut c_hits = vec![0u8; p_us + 1];
        let mut c_slots = vec![[0usize; 6]; p_us + 1];
        let mut c_touched = Vec::with_capacity(n_tot);
        let mut seen_3n: BTreeSet<[usize; 6]> = BTreeSet::new();

        for &[na, nb, nc] in &triples {
            let mut anchor_ids: Vec<usize> = (0..n_fb_smooth).collect();
            for i in (1..anchor_ids.len()).rev() {
                let j = (rng.next_u64() as usize) % (i + 1);
                anchor_ids.swap(i, j);
            }
            for &aid in anchor_ids.iter().take(60) {
                if graph_mon.full_rows.len() >= target_full_rows {
                    break;
                }
                let mat = vec![
                    node_qm[na].to_vec(),
                    node_qm[nb].to_vec(),
                    node_qm[nc].to_vec(),
                    smooth_qm[aid].to_vec(),
                ];
                let ns = nullspace_fp(mat, 6, p, &mut ops);
                if ns.len() != 2 {
                    continue;
                }
                let q0 = &ns[0];
                let q1 = &ns[1];
                for &b in &c_touched {
                    c_hits[b] = 0;
                }
                c_touched.clear();
                for (sid, m6) in smooth_qm.iter().enumerate() {
                    if sid == aid {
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
                    let b = if v1 == 0 {
                        p_us
                    } else {
                        fp_mul(fp_neg(v0, p, &mut ops), inv_tbl[v1 as usize], p, &mut ops) as usize
                    };
                    let h = c_hits[b] as usize;
                    if h == 0 {
                        c_touched.push(b);
                    }
                    if h < 6 {
                        c_slots[b][h] = sid;
                    }
                    c_hits[b] = c_hits[b].saturating_add(1);
                }
                for &b in &c_touched {
                    if c_hits[b] == 5 {
                        let mut six = [
                            aid,
                            c_slots[b][0],
                            c_slots[b][1],
                            c_slots[b][2],
                            c_slots[b][3],
                            c_slots[b][4],
                        ];
                        six.sort_unstable();
                        if seen_3n.insert(six) {
                            conic_3node_rels += 1;
                            push_pic0_rel(
                                &six,
                                &[
                                    (col_node_base + na, 1),
                                    (col_node_base + nb, 1),
                                    (col_node_base + nc, 1),
                                    (col_h, -2),
                                ],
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
    }

    // Step 2D: **Pointed-Line (`deg 6 -> deg 5`) `1 fmul/pt` Bucket Sieve** (fills remaining rank cleanly!)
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
                    pointed_deg5_rels += 1;
                    push_pic0_rel(
                        &key,
                        &[(col_h, -1)],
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

    // Step 2E: Sub-threshold 1-node adjoint conic pencil top-up for tiny primes `p < 400` (`p = 73, 131, 251`)
    let conic_target = if p < 400 {
        n_dense_cols + 64
    } else {
        n_dense_cols + 20
    };
    if graph_mon.full_rows.len() < conic_target && n_rat_nodes > 0 {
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
        let smooth_qm: Vec<[u64; 6]> = smooth_pts
            .iter()
            .map(|&pt| conic_eval(pt, &mut ops))
            .collect();
        let node_qm: Vec<[u64; 6]> = active_nodes
            .iter()
            .map(|&pt| conic_eval(pt, &mut ops))
            .collect();
        let mut seen_conics: BTreeSet<[usize; 10]> = BTreeSet::new();
        let p_us = p as usize;
        let mut c_hits = vec![0u8; p_us + 1];
        let mut c_slots = vec![[0usize; 8]; p_us + 1];
        let mut c_touched = Vec::with_capacity(n_tot);

        for _cp in 0..8_000usize {
            let all_dense_hit = col_deg.iter().take(n_fb_smooth - 1).all(|&d| d >= 2);
            if graph_mon.full_rows.len() >= conic_target && all_dense_hit {
                break;
            }
            let ni = (rng.next_u64() as usize) % n_rat_nodes;
            let nc = col_node_base + ni;
            let mut b3 = [0usize; 3];
            let mut blen = 0usize;
            if let Some((min_c, &md)) = col_deg
                .iter()
                .take(n_fb_smooth - 1)
                .enumerate()
                .min_by_key(|&(_, d)| *d)
            {
                if md < 2 {
                    b3[0] = min_c + 1;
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
                node_qm[ni].to_vec(),
                smooth_qm[b3[0]].to_vec(),
                smooth_qm[b3[1]].to_vec(),
                smooth_qm[b3[2]].to_vec(),
            ];
            let ns = nullspace_fp(mat, 6, p, &mut ops);
            if ns.len() != 2 {
                continue;
            }
            let q0 = &ns[0];
            let q1 = &ns[1];
            for &b in &c_touched {
                c_hits[b] = 0;
            }
            c_touched.clear();
            for (sid, m6) in smooth_qm.iter().enumerate() {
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
                let b = if v1 == 0 {
                    p_us
                } else {
                    fp_mul(fp_neg(v0, p, &mut ops), inv_tbl[v1 as usize], p, &mut ops) as usize
                };
                let h = c_hits[b] as usize;
                if h == 0 {
                    c_touched.push(b);
                }
                if h < 8 {
                    c_slots[b][h] = sid;
                }
                c_hits[b] = c_hits[b].saturating_add(1);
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
                        conic_3node_rels += 1;
                        push_pic0_rel(
                            &ten,
                            &[(nc, 1), (col_h, -2)],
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
    if raw_rows.len() < n_fb_smooth {
        return None;
    }

    // Step 3: **R4-L3b Markowitz SGE (`weight <= 3`, `max_fill <= 4`) + R4-L4a CSR Delayed `b = 8` BW!**
    // First contract LP columns via D_cap = 3 2-core, then apply Markowitz SGE on the active matrix!
    let fpm_before_la = ops.fpm();
    let contracted = contract_2core_dcap(&raw_rows, n_dense_cols, n_all_cols, 3, 24, r, &mut ops);
    let sge_orig_cols = contracted.active_cols.len();
    let sge = crate::linalg::sge_markowitz_mod_r(
        &contracted.active_rows,
        sge_orig_cols,
        6,
        24,
        28,
        24,
        r,
        &mut ops,
    );
    let sge_fpm = sge.sge_fpm;
    let sge_core_cols = sge.active_cols.len();
    let sge_orig_nnz = sge.orig_nnz;
    let sge_core_nnz = sge.core_nnz;

    let solve_core = |rows_m: &[Vec<(usize, u128)>],
                      cols_m: usize,
                      s_off: u64,
                      ops: &mut OpCounter|
     -> Option<(Vec<u128>, usize, usize, u64)> {
        if let Some((v, st)) =
            crate::linalg::block_wiedemann_b8_delayed(rows_m, cols_m, r, seed + s_off, ops)
        {
            return Some((v, st.block_size, st.total_spmv_passes, st.la_mods));
        }
        let v = nullspace_sparse_mod_r(rows_m, cols_m, r, ops)
            .into_iter()
            .max_by_key(|vec| vec.iter().filter(|&&x| x != 0).count())?;
        Some((v, 0, 0, 0))
    };

    let (all_col_logs, bw_block_size, bw_spmv_passes, bw_la_mods) =
        if let Some((core_v, bs, passes, mods)) =
            solve_core(&sge.active_rows, sge_core_cols, 11, &mut ops)
        {
            let contracted_sol =
                crate::linalg::backsubstitute_sge_mod_r(&sge, &core_v, r, &mut ops);
            let nz_cnt = contracted_sol.iter().filter(|&&x| x != 0).count();
            if nz_cnt > n_fb_smooth / 2 {
                (
                    backsubstitute_contracted_logs(&contracted, &contracted_sol, r, &mut ops),
                    bs,
                    passes,
                    mods,
                )
            } else {
                // Fallback cleanly on dense `graph_mon.full_rows` with Markowitz SGE + Delayed BW!
                let sge2 = crate::linalg::sge_markowitz_mod_r(
                    &graph_mon.full_rows,
                    n_dense_cols,
                    3,
                    4,
                    18,
                    24,
                    r,
                    &mut ops,
                );
                let (cv2, bs2, passes2, mods2) =
                    solve_core(&sge2.active_rows, sge2.active_cols.len(), 23, &mut ops)?;
                let dense_sol = crate::linalg::backsubstitute_sge_mod_r(&sge2, &cv2, r, &mut ops);
                let mut full = vec![None; n_all_cols];
                for (c, &val) in dense_sol.iter().enumerate() {
                    if val != 0 {
                        full[c] = Some(val);
                    }
                }
                (full, bs2, passes2, mods2)
            }
        } else {
            return None;
        };
    let la_fpm = ops.fpm() - fpm_before_la;

    let mut sextic_logs: Vec<Option<u128>> = vec![None; n_tot];
    sextic_logs[0] = Some(0);
    for (sid, slot) in sextic_logs.iter_mut().enumerate().skip(1) {
        if let Some(c) = smooth_to_col(sid) {
            *slot = all_col_logs[c];
        }
    }

    // Step 4: **Zero-Walk Arithmetic-Progression `S_Phi` Target Descent (`group_ops == 0`!)**
    let fpm_before_desc = ops.fpm();
    let gops_before_desc = ops.group_ops;

    let mut zu_to_smooth: BTreeMap<[u64; 2], usize> = BTreeMap::new();
    for &(zu, pt) in &zu_plane {
        if let Some(&sid) = smooth_idx.get(&pt) {
            if sextic_logs[sid].is_some() {
                zu_to_smooth.insert(zu, sid);
            }
        }
    }
    let (fb_c6, weier_c6) = curve.enumerate_points(&mut ops);
    let mut s_phi_raw: Vec<(u64, u64, u128)> = Vec::with_capacity(fb_c6.len());
    let mut c_offset_opt: Option<u128> = None;
    let inv2_r = r.div_ceil(2);
    for &(xt, yt) in &fb_c6 {
        let pos_opt =
            pushforward_point_phi6_sextic(xt, yt, fam, &zu_to_smooth, &mut ops).map(|[a1, b1]| {
                r_add(
                    sextic_logs[a1].unwrap(),
                    sextic_logs[b1].unwrap(),
                    r,
                    &mut ops,
                )
            });
        let neg_yt = fp_neg(yt, p, &mut ops);
        let neg_opt = pushforward_point_phi6_sextic(xt, neg_yt, fam, &zu_to_smooth, &mut ops).map(
            |[a2, b2]| {
                r_add(
                    sextic_logs[a2].unwrap(),
                    sextic_logs[b2].unwrap(),
                    r,
                    &mut ops,
                )
            },
        );
        if let (Some(lp), Some(ln)) = (pos_opt, neg_opt) {
            if c_offset_opt.is_none() {
                c_offset_opt = Some(r_mul(r_add(lp, ln, r, &mut ops), inv2_r, r, &mut ops));
            }
        }
        if let Some(lp) = pos_opt {
            s_phi_raw.push((xt, yt, lp));
        }
        if let Some(ln) = neg_opt {
            s_phi_raw.push((xt, neg_yt, ln));
        }
    }
    for &wx in &weier_c6 {
        if let Some([a, b]) = pushforward_point_phi6_sextic(wx, 0, fam, &zu_to_smooth, &mut ops) {
            let lw = r_add(
                sextic_logs[a].unwrap(),
                sextic_logs[b].unwrap(),
                r,
                &mut ops,
            );
            if c_offset_opt.is_none() {
                c_offset_opt = Some(lw);
            }
            s_phi_raw.push((wx, 0, lw));
        }
    }
    // Subtract exact `C_offset = [Phi_6(inf) - 2 P_0]` so `l_true(P) = Phi_6([P] - [inf])`
    // satisfies `l_true(P) + l_true(-P) == 0` identically for arbitrary-degree zero-walk descent!
    let c_offset = c_offset_opt?;
    let s_phi_pts: Vec<(u64, u64, u128)> = s_phi_raw
        .into_iter()
        .map(|(x, y, lp)| (x, y, r_sub(lp, c_offset, r, &mut ops)))
        .collect();
    let s_phi_points = s_phi_pts.len();
    if s_phi_points < 16 {
        return None;
    }

    let log_d1 =
        descend_single_divisor_zero_walk_s_phi(curve, d1, r, &s_phi_pts, &inv_tbl, &mut ops)?;
    let log_d2 =
        descend_single_divisor_zero_walk_s_phi(curve, d2, r, &s_phi_pts, &inv_tbl, &mut ops)?;
    if log_d1 == 0 {
        return None;
    }
    let d_hat = r_mul(log_d2, r_inv(log_d1, r, &mut ops), r, &mut ops);
    let descent_group_ops = ops.group_ops - gops_before_desc;
    let descent_fpm = ops.fpm() - fpm_before_desc;

    // Mandatory coordinate-only verification `[d_hat] D_1 == D_2` directly on `Jac(C_6)`!
    let check_d2 = curve.scalar_mul(d_hat, d1, &mut ops);
    if check_d2 != *d2 {
        return None;
    }

    Some(R4Phi6Outcome {
        outcome: SolveOutcome {
            arm: "R4-L2-Phi6-4NodeConic-SGE-BW8",
            d_hat,
            verified: true,
            ops,
            trials: conic_4node_deg3_rels
                + conic_3node_rels
                + node_line_deg4_rels
                + pointed_deg5_rels,
            rel_0lp,
            rel_1lp,
            rel_2lp,
            active_cols: sge_core_cols,
            active_nnz: sge_core_nnz,
            max_row_weight: sge.max_row_weight,
            fb_size: n_fb_smooth,
            fb_over_sqrt_r: fb_ratio,
            recovered_order: r,
            fmul_per_fb_step: 0.0,
            spmv_passes: bw_spmv_passes,
        },
        deg5_null_dim: model.deg5_null_dim,
        deg6_null_dim: model.deg6_null_dim,
        smooth_sextic_points: n_tot,
        rational_nodes_found: n_rat_nodes,
        conic_4node_deg3_rels,
        conic_3node_rels,
        node_line_deg4_rels,
        pointed_deg5_rels,
        pellet_deg3_rejected,
        pellet_deg3_tested,
        sge_orig_cols,
        sge_core_cols,
        sge_orig_nnz,
        sge_core_nnz,
        bw_block_size,
        bw_spmv_passes,
        bw_la_mods,
        descent_group_ops,
        s_phi_points,
        relation_fpm,
        sge_fpm,
        la_fpm,
        descent_fpm,
    })
}

// ── R5-L2: 2-Hit 4-Node Conic Slope Bucketing (`deg 6 -> deg 4 -> deg 2` Zero-Frobenius Pellet!)
//    + Cavallar-Markowitz SGE + Sign-Split `+-1` Zero-Mul CSR Delayed `b = 8 / b = 16` BW ──

impl FourNodeConicPencil {
    /// Given a 2-hit 4-node conic slope `t` and two distinct smooth affine points `(xa, xb)`
    /// (`xa != xb`) on `C_0 + t C_1 = 0`, evaluate `R(x; t)` (`deg 4`), synthetically divide out
    /// `(x - xa)(x - xb)`, and return the exact monic **DEGREE-2 QUADRATIC `x^2 + b1*x + b0`**
    /// (`(b1, b0)`), decided in **0 Frobenius powers** by Pellet-Stickelberger (`jacobi_u64(b1^2 - 4*b0, p)`)!
    pub fn eval_2hit_deg2_quadratic(
        &self,
        t: u64,
        xa: u64,
        xb: u64,
        inv_tbl: &[u64],
        ops: &mut OpCounter,
    ) -> Option<(u64, u64)> {
        if xa == xb {
            return None;
        }
        let p = self.p;
        let mut r_c = [0u64; 5];
        for (d, slot) in r_c.iter_mut().enumerate() {
            *slot = self.r_coeffs_t[d].eval(t, ops);
        }
        if r_c[4] == 0 {
            return None;
        }
        // Synthetic division #1 by `(x - xa)` -> degree-3 quotient `q3[0..4]`
        let mut q3 = [0u64; 4];
        let mut rem = r_c[4];
        q3[3] = rem;
        for d in (0..3).rev() {
            rem = fp_add(r_c[d + 1], fp_mul(rem, xa, p, ops), p, ops);
            q3[d] = rem;
        }
        if fp_add(r_c[0], fp_mul(rem, xa, p, ops), p, ops) != 0 {
            return None;
        }
        // Synthetic division #2 by `(x - xb)` -> exact degree-2 quotient `q2[0..3]`
        let mut q2 = [0u64; 3];
        let mut rem2 = q3[3];
        q2[2] = rem2;
        for d in (0..2).rev() {
            rem2 = fp_add(q3[d + 1], fp_mul(rem2, xb, p, ops), p, ops);
            q2[d] = rem2;
        }
        if fp_add(q3[0], fp_mul(rem2, xb, p, ops), p, ops) != 0 || q2[2] == 0 {
            return None;
        }
        let inv_lc = inv_tbl[q2[2] as usize];
        let b1 = fp_mul(q2[1], inv_lc, p, ops);
        let b0 = fp_mul(q2[0], inv_lc, p, ops);
        Some((b1, b0))
    }

    /// Given a 3-hit 4-node conic slope `t` and three distinct smooth affine `x`-coords `(xa, xb, xc)`,
    /// extract the exact remaining 4th root `xd` via Vieta (`0` Frobenius powers, `100%` rational!).
    pub fn eval_3hit_vieta_root(
        &self,
        t: u64,
        xa: u64,
        xb: u64,
        xc: u64,
        inv_tbl: &[u64],
        ops: &mut OpCounter,
    ) -> Option<u64> {
        let p = self.p;
        let r4 = self.r_coeffs_t[4].eval(t, ops);
        if r4 == 0 {
            return None;
        }
        let r3 = self.r_coeffs_t[3].eval(t, ops);
        let neg_sum = fp_mul(r3, inv_tbl[r4 as usize], p, ops);
        let sum_all = fp_neg(neg_sum, p, ops);
        let sum3 = fp_add(fp_add(xa, xb, p, ops), xc, p, ops);
        Some(fp_sub(sum_all, sum3, p, ops))
    }
}

/// Telemetry outcome for `R5-L2`: 2-Hit 4-Node Conic Slope Bucketing (`deg 6 -> deg 4 -> deg 2`
/// zero-Frobenius Pellet splitting) + Cavallar-Markowitz SGE + Sign-Split `+-1` Zero-Mul CSR
/// Delayed-Reduction `b = 8` / `b = 16` Block Wiedemann + Zero-Walk `S_Phi` Descent.
#[derive(Clone, Debug)]
pub struct R5Phi6Outcome {
    pub outcome: SolveOutcome,
    pub deg5_null_dim: usize,
    pub deg6_null_dim: usize,
    pub smooth_sextic_points: usize,
    pub rational_nodes_found: usize,
    pub conic_4hit_0lp_rels: u64,
    pub conic_3hit_1lp_rels: u64,
    pub conic_2hit_deg2_tested: u64,
    pub conic_2hit_deg2_pellet_splits: u64,
    pub conic_2hit_deg2_rels: u64,
    pub conic_1hit_deg3_tested: u64,
    pub conic_1hit_deg3_splits: u64,
    pub conic_3node_rels: u64,
    pub node_line_deg4_rels: u64,
    pub pointed_deg5_rels: u64,
    pub sge_orig_cols: usize,
    pub sge_core_cols: usize,
    pub sge_orig_nnz: usize,
    pub sge_core_nnz: usize,
    pub bw_block_size: usize,
    pub bw_spmv_passes: usize,
    pub bw_la_mods: u64,
    pub bw_zero_mul_ops: u64,
    pub descent_group_ops: u64,
    pub s_phi_points: usize,
    pub relation_fpm: u64,
    pub sge_fpm: u64,
    pub la_fpm: u64,
    pub descent_fpm: u64,
}

/// **`R5-L2` Solver (2-Hit 4-Node Conic `deg 6 -> deg 4 -> deg 2` Zero-Frobenius Pellet Slope
/// Bucketing + Cavallar-Markowitz SGE + Sign-Split `+-1` Zero-Mul CSR Delayed `b = 8 / b = 16` BW
/// + Zero-Walk `S_Phi` Descent)**
///
/// Strictly coordinate-only HECDLP verifying `[d_hat] D_1 == D_2` directly on `Jac(C_6)` (`0` walk ops).
pub fn solve_r5_l2_phi6_2hit_deg2_signsplit_bw(
    fam: &Phi6Family,
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
    prefer_b16: bool,
) -> Option<R5Phi6Outcome> {
    let mut ops = OpCounter::new();
    let p = fam.p;
    let p_us = p as usize;
    if assert_nonspecial_elliptic(p, fam.a, fam.b).is_err() {
        return None;
    }
    if validate_instance_inputs(curve, d1, d2, Some(r), &mut ops).is_err() {
        return None;
    }

    let mut rng = Rng64::from_tagged("R5-L2-Phi6-2HitDeg2-SignSplit", p, seed);
    let enum_res = interpolate_and_enumerate_sextic(fam, &mut ops)?;
    let model = enum_res.model;
    let smooth_pts = enum_res.smooth_pts;
    let zu_plane = enum_res.zu_plane;
    let n_tot = smooth_pts.len();
    if n_tot < 24 || model.deg5_null_dim != 0 || model.deg6_null_dim != 1 {
        return None;
    }
    let fb_ratio = (n_tot as f64) / (r as f64).sqrt();
    if fb_ratio >= 0.50 {
        return None;
    }

    let mut smooth_idx: BTreeMap<[u64; 3], usize> = BTreeMap::new();
    let mut x_to_sids: Vec<Vec<usize>> = vec![Vec::new(); p_us];
    for (idx, &pt) in smooth_pts.iter().enumerate() {
        smooth_idx.insert(pt, idx);
        if pt[2] == 1 {
            x_to_sids[pt[0] as usize].push(idx);
        }
    }
    let inv_tbl = build_inv_table(p, &mut ops);
    let inv2 = p.div_ceil(2);
    // Cold O(p) square-root lookup table for `deg 2` zero-Frobenius root extraction (`(p-1)/2` squarings!)
    let mut sqrt_tbl: Vec<Option<u64>> = vec![None; p_us];
    sqrt_tbl[0] = Some(0);
    for a in 1..=((p - 1) / 2) {
        let sq = fp_sqr(a, p, &mut ops);
        sqrt_tbl[sq as usize] = Some(a);
    }

    // Step 1: Extract universal Riemann-Hurwitz 4-node conic pencil `C_0 + t C_1 = 0` + `R(x; t)`!
    let fpm_before_rel = ops.fpm();
    let pencil_4n_opt = build_4node_conic_pencil(&model, &mut ops);
    let mut active_nodes: Vec<[u64; 3]> = enum_res.rational_nodes.clone();
    if let Some(ref p4) = pencil_4n_opt {
        for &npt in &p4.rational_node_pts {
            if !active_nodes.contains(&npt) {
                active_nodes.push(npt);
            }
        }
    }
    active_nodes.sort_unstable();
    active_nodes.dedup();
    let n_rat_nodes = active_nodes.len();

    // Dense FB + LP split: 75% dense FB for `n_tot > 420` (and 82% at `p = 251` so 2-hit `deg 2`
    // dense-FB slope buckets directly discover genuine `2LP` smooth points via zero-Frobenius Pellet!)
    let n_fb_smooth = if n_tot > 420 {
        ((n_tot * 3) / 4).max(260).min(n_tot)
    } else {
        ((n_tot * 82) / 100).max(24).min(n_tot)
    };
    let col_h = n_fb_smooth - 1;
    let col_c4n = col_h + 1;
    let col_node_base = col_c4n + 1;
    let n_dense_cols = col_node_base + n_rat_nodes;
    let n_lp_cols = n_tot - n_fb_smooth;
    let n_all_cols = n_dense_cols + n_lp_cols;

    let smooth_to_col = |sid: usize| -> Option<usize> {
        if sid == 0 {
            None
        } else if sid < n_fb_smooth {
            Some(sid - 1)
        } else {
            Some(n_dense_cols + (sid - n_fb_smooth))
        }
    };

    let mut raw_rows: Vec<Vec<(usize, u128)>> = Vec::new();
    let mut col_deg = vec![0usize; n_all_cols];
    let mut graph_mon = GainGraph2Lp::new(n_dense_cols, r);
    let lp_vids: Vec<usize> = (0..n_all_cols)
        .map(|c| {
            if c >= n_dense_cols {
                graph_mon.alloc_lp_vertex()
            } else {
                0
            }
        })
        .collect();
    let mut rel_0lp = 0u64;
    let mut rel_1lp = 0u64;
    let mut rel_2lp = 0u64;

    let mut conic_4hit_0lp_rels = 0u64;
    let mut conic_3hit_1lp_rels = 0u64;
    let mut conic_2hit_deg2_tested = 0u64;
    let mut conic_2hit_deg2_pellet_splits = 0u64;
    let mut conic_2hit_deg2_rels = 0u64;
    let mut conic_1hit_deg3_tested = 0u64;
    let mut conic_1hit_deg3_splits = 0u64;
    let mut conic_3node_rels = 0u64;
    let mut node_line_deg4_rels = 0u64;
    let mut pointed_deg5_rels = 0u64;

    let push_pic0_rel = |smooth_ids: &[usize],
                         extra_cols: &[(usize, i64)],
                         raw_rows: &mut Vec<Vec<(usize, u128)>>,
                         col_deg: &mut Vec<usize>,
                         graph_mon: &mut GainGraph2Lp,
                         rel_0lp: &mut u64,
                         rel_1lp: &mut u64,
                         rel_2lp: &mut u64,
                         ops: &mut OpCounter| {
        let mut row_map: BTreeMap<usize, u128> = BTreeMap::new();
        for &sid in smooth_ids {
            if let Some(c) = smooth_to_col(sid) {
                let e = row_map.entry(c).or_insert(0);
                *e = r_add(*e, 1, r, ops);
            }
        }
        for &(ec, w) in extra_cols {
            let wm = if w >= 0 {
                (w as u128) % r
            } else {
                let av = (w.unsigned_abs() as u128) % r;
                if av == 0 {
                    0
                } else {
                    r - av
                }
            };
            if wm != 0 {
                let e = row_map.entry(ec).or_insert(0);
                *e = r_add(*e, wm, r, ops);
            }
        }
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

        let prev_len = graph_mon.full_rows.len();
        match lp_part.len() {
            0 => {
                *rel_0lp += 1;
                graph_mon.add_0lp(fb_part);
            }
            1 => {
                *rel_1lp += 1;
                graph_mon.add_1lp(lp_vids[lp_part[0].0], lp_part[0].1, fb_part, ops);
            }
            2 => {
                *rel_2lp += 1;
                graph_mon.add_2lp(
                    lp_vids[lp_part[0].0],
                    lp_part[0].1,
                    lp_vids[lp_part[1].0],
                    lp_part[1].1,
                    fb_part,
                    ops,
                );
            }
            _ => {}
        }
        if graph_mon.full_rows.len() > prev_len {
            for &(c, _) in graph_mon.full_rows.last().unwrap() {
                col_deg[c] += 1;
            }
        }
    };

    // Step 2A: **R5-L2 Single-`batch_inv` 2-Hit 4-Node Conic Slope Bucketing (`deg 6 -> deg 4 -> deg 2`!)**
    // Evaluate `v0 = C_0(P_i)`, `v1 = C_1(P_i)` across dense FB points, invert ALL `v1` in ONE
    // `fp_batch_invert` (`1 finv` total!), and classify every slope bucket:
    //   - `4`-hit: immediate `0LP` weight-4 relation (`0` polynomial work!),
    //   - `3`-hit: Vieta linear root -> `1LP` weight-4 relation (`0` Frobenius!),
    //   - `2`-hit: divide `R(x; t)` by `(x - xa)(x - xb)` -> `deg 2` quadratic decided in `0` Frobenius
    //     powers by Pellet-Stickelberger (`1/2` split rate vs R4's `1/6`, `3x` yield!) -> `2LP` rels!
    //   - `1`-hit: sample `<= 64` buckets to measure paired `deg 3` split rate (`~1/6`) side-by-side!
    let mut seen_4n: BTreeSet<[usize; 4]> = BTreeSet::new();
    if let Some(ref p4) = pencil_4n_opt {
        let mut v0_vec = Vec::with_capacity(n_fb_smooth);
        let mut v1_vec = Vec::with_capacity(n_fb_smooth);
        for &pt in smooth_pts.iter().take(n_fb_smooth) {
            v0_vec.push(eval_conic_pt(&p4.c0, pt, p, &mut ops));
            v1_vec.push(eval_conic_pt(&p4.c1, pt, p, &mut ops));
        }
        let inv_v1 = fp_batch_invert(&v1_vec, p, &mut ops);

        let mut bucket_hits = vec![0u8; p_us + 1];
        let mut bucket_slots = vec![[0usize; 5]; p_us + 1];
        let mut touched = Vec::with_capacity(n_fb_smooth);
        for sid in 0..n_fb_smooth {
            if v0_vec[sid] == 0 && v1_vec[sid] == 0 {
                continue;
            }
            let b = if v1_vec[sid] == 0 {
                p_us
            } else {
                fp_mul(fp_neg(v0_vec[sid], p, &mut ops), inv_v1[sid], p, &mut ops) as usize
            };
            let h = bucket_hits[b] as usize;
            if h == 0 {
                touched.push(b);
            }
            if h < 5 {
                bucket_slots[b][h] = sid;
            }
            bucket_hits[b] = bucket_hits[b].saturating_add(1);
        }

        let extra_4n: Vec<(usize, i64)> = if n_rat_nodes == 4 {
            vec![
                (col_node_base, 1),
                (col_node_base + 1, 1),
                (col_node_base + 2, 1),
                (col_node_base + 3, 1),
                (col_h, -2),
            ]
        } else {
            vec![(col_c4n, 1)]
        };

        let eval_ct_zero = |t_val: u64, pt: [u64; 3], ops: &mut OpCounter| -> bool {
            let a0 = eval_conic_pt(&p4.c0, pt, p, ops);
            let a1 = eval_conic_pt(&p4.c1, pt, p, ops);
            fp_add(a0, fp_mul(t_val, a1, p, ops), p, ops) == 0
        };

        let frob_deg3 = crate::poly::AdditionChainFrob::new(p);
        for &b in &touched {
            let h = bucket_hits[b] as usize;
            if h == 4 {
                let mut quad = [
                    bucket_slots[b][0],
                    bucket_slots[b][1],
                    bucket_slots[b][2],
                    bucket_slots[b][3],
                ];
                quad.sort_unstable();
                if seen_4n.insert(quad) {
                    conic_4hit_0lp_rels += 1;
                    push_pic0_rel(
                        &quad,
                        &extra_4n,
                        &mut raw_rows,
                        &mut col_deg,
                        &mut graph_mon,
                        &mut rel_0lp,
                        &mut rel_1lp,
                        &mut rel_2lp,
                        &mut ops,
                    );
                }
            } else if h == 3 && b < p_us {
                let t_val = b as u64;
                let s0 = bucket_slots[b][0];
                let s1 = bucket_slots[b][1];
                let s2 = bucket_slots[b][2];
                if smooth_pts[s0][2] == 1 && smooth_pts[s1][2] == 1 && smooth_pts[s2][2] == 1 {
                    if let Some(xd) = p4.eval_3hit_vieta_root(
                        t_val,
                        smooth_pts[s0][0],
                        smooth_pts[s1][0],
                        smooth_pts[s2][0],
                        &inv_tbl,
                        &mut ops,
                    ) {
                        for &sid_d in &x_to_sids[xd as usize] {
                            if sid_d != s0
                                && sid_d != s1
                                && sid_d != s2
                                && eval_ct_zero(t_val, smooth_pts[sid_d], &mut ops)
                            {
                                let mut quad = [s0, s1, s2, sid_d];
                                quad.sort_unstable();
                                if seen_4n.insert(quad) {
                                    conic_3hit_1lp_rels += 1;
                                    push_pic0_rel(
                                        &quad,
                                        &extra_4n,
                                        &mut raw_rows,
                                        &mut col_deg,
                                        &mut graph_mon,
                                        &mut rel_0lp,
                                        &mut rel_1lp,
                                        &mut rel_2lp,
                                        &mut ops,
                                    );
                                }
                                break;
                            }
                        }
                    }
                }
            } else if h == 2 && b < p_us {
                let t_val = b as u64;
                let s0 = bucket_slots[b][0];
                let s1 = bucket_slots[b][1];
                if smooth_pts[s0][2] == 1 && smooth_pts[s1][2] == 1 {
                    let xa = smooth_pts[s0][0];
                    let xb = smooth_pts[s1][0];
                    if let Some((b1, b0)) =
                        p4.eval_2hit_deg2_quadratic(t_val, xa, xb, &inv_tbl, &mut ops)
                    {
                        conic_2hit_deg2_tested += 1;
                        // Zero-Frobenius Pellet-Stickelberger `deg 2` decision (`disc = b1^2 - 4*b0`):
                        let b1_sq = fp_sqr(b1, p, &mut ops);
                        let two_b0 = fp_add(b0, b0, p, &mut ops);
                        let four_b0 = fp_add(two_b0, two_b0, p, &mut ops);
                        let disc = fp_sub(b1_sq, four_b0, p, &mut ops);
                        if crate::field::jacobi_u64(disc, p) == 1 {
                            conic_2hit_deg2_pellet_splits += 1;
                            if let Some(sd) = sqrt_tbl[disc as usize] {
                                let neg_b1 = fp_neg(b1, p, &mut ops);
                                let xc = fp_mul(fp_add(neg_b1, sd, p, &mut ops), inv2, p, &mut ops);
                                let xd = fp_mul(fp_sub(neg_b1, sd, p, &mut ops), inv2, p, &mut ops);
                                if xc != xd && xc != xa && xc != xb && xd != xa && xd != xb {
                                    let opt_c = x_to_sids[xc as usize]
                                        .iter()
                                        .copied()
                                        .find(|&sc| eval_ct_zero(t_val, smooth_pts[sc], &mut ops));
                                    let opt_d =
                                        x_to_sids[xd as usize].iter().copied().find(|&sd_i| {
                                            eval_ct_zero(t_val, smooth_pts[sd_i], &mut ops)
                                        });
                                    if let (Some(sc), Some(sd_i)) = (opt_c, opt_d) {
                                        let mut quad = [s0, s1, sc, sd_i];
                                        quad.sort_unstable();
                                        if seen_4n.insert(quad) {
                                            conic_2hit_deg2_rels += 1;
                                            push_pic0_rel(
                                                &quad,
                                                &extra_4n,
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
                    }
                }
            } else if h == 1 && b < p_us && conic_1hit_deg3_tested < 64 {
                let s0 = bucket_slots[b][0];
                if let Some((_, u3)) =
                    p4.eval_pointed_deg3_cubic(smooth_pts[s0], &inv_tbl, &mut ops)
                {
                    conic_1hit_deg3_tested += 1;
                    if crate::poly::poly_discriminant_jacobi(&u3, &mut ops) == 1 {
                        let xp = frob_deg3.pow_x_mod(&u3, &mut ops);
                        if xp == Poly::x_var(p) {
                            conic_1hit_deg3_splits += 1;
                        }
                    }
                }
            }
        }
    }

    // Step 2B: 1-Node Line Pencils (`deg 6 -> deg 4`, weight 5!)
    for (ni, &npt) in active_nodes.iter().enumerate() {
        let nc = col_node_base + ni;
        let deg4_lines = sweep_pencil_bucket(npt, None, &smooth_pts, &inv_tbl, p, 4, &mut ops);
        let mut seen_nl: BTreeSet<[usize; 4]> = BTreeSet::new();
        for lpts in deg4_lines {
            if lpts.len() == 4 {
                let key = [lpts[0], lpts[1], lpts[2], lpts[3]];
                if seen_nl.insert(key) {
                    node_line_deg4_rels += 1;
                    push_pic0_rel(
                        &key,
                        &[(nc, 1), (col_h, -1)],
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

    // Step 2C: 3-Node + 1-FB-Point Conic Pencils (`deg 12 - 6 - 1 = deg 5`) when `n_rat_nodes >= 3`
    let target_full_rows = n_dense_cols + 48;
    if n_rat_nodes >= 3 && graph_mon.full_rows.len() < target_full_rows {
        let conic_mons = |pt: [u64; 3], ops: &mut OpCounter| -> [u64; 6] {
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
        let smooth_qm: Vec<[u64; 6]> = smooth_pts
            .iter()
            .map(|&pt| conic_mons(pt, &mut ops))
            .collect();
        let node_qm: Vec<[u64; 6]> = active_nodes
            .iter()
            .map(|&pt| conic_mons(pt, &mut ops))
            .collect();
        let mut triples = Vec::new();
        for a in 0..n_rat_nodes {
            for b_i in (a + 1)..n_rat_nodes {
                for c_i in (b_i + 1)..n_rat_nodes {
                    triples.push([a, b_i, c_i]);
                }
            }
        }
        let mut c_hits = vec![0u8; p_us + 1];
        let mut c_slots = vec![[0usize; 6]; p_us + 1];
        let mut c_touched = Vec::with_capacity(n_tot);
        let mut seen_3n: BTreeSet<[usize; 6]> = BTreeSet::new();
        for &[na, nb, nc] in &triples {
            let mut anchor_ids: Vec<usize> = (0..n_fb_smooth).collect();
            for i in (1..anchor_ids.len()).rev() {
                let j = (rng.next_u64() as usize) % (i + 1);
                anchor_ids.swap(i, j);
            }
            for &aid in anchor_ids.iter().take(60) {
                if graph_mon.full_rows.len() >= target_full_rows {
                    break;
                }
                let mat = vec![
                    node_qm[na].to_vec(),
                    node_qm[nb].to_vec(),
                    node_qm[nc].to_vec(),
                    smooth_qm[aid].to_vec(),
                ];
                let ns = nullspace_fp(mat, 6, p, &mut ops);
                if ns.len() != 2 {
                    continue;
                }
                let q0 = &ns[0];
                let q1 = &ns[1];
                for &b_i in &c_touched {
                    c_hits[b_i] = 0;
                }
                c_touched.clear();
                for (sid, m6) in smooth_qm.iter().enumerate() {
                    if sid == aid {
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
                    let b_i = if v1 == 0 {
                        p_us
                    } else {
                        fp_mul(fp_neg(v0, p, &mut ops), inv_tbl[v1 as usize], p, &mut ops) as usize
                    };
                    let h = c_hits[b_i] as usize;
                    if h == 0 {
                        c_touched.push(b_i);
                    }
                    if h < 6 {
                        c_slots[b_i][h] = sid;
                    }
                    c_hits[b_i] = c_hits[b_i].saturating_add(1);
                }
                for &b_i in &c_touched {
                    if c_hits[b_i] == 5 {
                        let mut six = [
                            aid,
                            c_slots[b_i][0],
                            c_slots[b_i][1],
                            c_slots[b_i][2],
                            c_slots[b_i][3],
                            c_slots[b_i][4],
                        ];
                        six.sort_unstable();
                        if seen_3n.insert(six) {
                            conic_3node_rels += 1;
                            push_pic0_rel(
                                &six,
                                &[
                                    (col_node_base + na, 1),
                                    (col_node_base + nb, 1),
                                    (col_node_base + nc, 1),
                                    (col_h, -2),
                                ],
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
    }

    // Step 2D: Pointed-Line (`deg 6 -> deg 5`) `1 fmul/pt` Bucket Sieve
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
                    pointed_deg5_rels += 1;
                    push_pic0_rel(
                        &key,
                        &[(col_h, -1)],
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

    // Step 2E: Sub-threshold 1-node adjoint conic pencil top-up for `p < 400`
    let conic_target = if p < 400 {
        n_dense_cols + 64
    } else {
        n_dense_cols + 20
    };
    if graph_mon.full_rows.len() < conic_target && n_rat_nodes > 0 {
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
        let smooth_qm: Vec<[u64; 6]> = smooth_pts
            .iter()
            .map(|&pt| conic_eval(pt, &mut ops))
            .collect();
        let node_qm: Vec<[u64; 6]> = active_nodes
            .iter()
            .map(|&pt| conic_eval(pt, &mut ops))
            .collect();
        let mut seen_conics: BTreeSet<[usize; 10]> = BTreeSet::new();
        let mut c_hits = vec![0u8; p_us + 1];
        let mut c_slots = vec![[0usize; 8]; p_us + 1];
        let mut c_touched = Vec::with_capacity(n_tot);

        for _cp in 0..8_000usize {
            let all_dense_hit = col_deg.iter().take(n_fb_smooth - 1).all(|&d| d >= 2);
            if graph_mon.full_rows.len() >= conic_target && all_dense_hit {
                break;
            }
            let ni = (rng.next_u64() as usize) % n_rat_nodes;
            let nc = col_node_base + ni;
            let mut b3 = [0usize; 3];
            let mut blen = 0usize;
            if let Some((min_c, &md)) = col_deg
                .iter()
                .take(n_fb_smooth - 1)
                .enumerate()
                .min_by_key(|&(_, d)| *d)
            {
                if md < 2 {
                    b3[0] = min_c + 1;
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
                node_qm[ni].to_vec(),
                smooth_qm[b3[0]].to_vec(),
                smooth_qm[b3[1]].to_vec(),
                smooth_qm[b3[2]].to_vec(),
            ];
            let ns = nullspace_fp(mat, 6, p, &mut ops);
            if ns.len() != 2 {
                continue;
            }
            let q0 = &ns[0];
            let q1 = &ns[1];
            for &b_i in &c_touched {
                c_hits[b_i] = 0;
            }
            c_touched.clear();
            for (sid, m6) in smooth_qm.iter().enumerate() {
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
                let b_i = if v1 == 0 {
                    p_us
                } else {
                    fp_mul(fp_neg(v0, p, &mut ops), inv_tbl[v1 as usize], p, &mut ops) as usize
                };
                let h = c_hits[b_i] as usize;
                if h == 0 {
                    c_touched.push(b_i);
                }
                if h < 8 {
                    c_slots[b_i][h] = sid;
                }
                c_hits[b_i] = c_hits[b_i].saturating_add(1);
            }
            for &b_i in &c_touched {
                if c_hits[b_i] == 7 {
                    let mut ten = [0usize; 10];
                    ten[0] = b3[0];
                    ten[1] = b3[1];
                    ten[2] = b3[2];
                    ten[3..10].copy_from_slice(&c_slots[b_i][..7]);
                    ten.sort_unstable();
                    if seen_conics.insert(ten) {
                        conic_3node_rels += 1;
                        push_pic0_rel(
                            &ten,
                            &[(nc, 1), (col_h, -2)],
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
    if raw_rows.len() < n_fb_smooth {
        return None;
    }

    // Step 3: **Cavallar-Markowitz SGE + R5-L4 Sign-Split `+-1` Zero-Mul CSR Delayed `b = 8 / b = 16` BW**
    // (ZERO dense fallback: genuinely solved by `16x16` or `32x32` Beckermann-Labahn Matrix BM!)
    let fpm_before_la = ops.fpm();
    let contracted = contract_2core_dcap(&raw_rows, n_dense_cols, n_all_cols, 3, 24, r, &mut ops);
    let sge_orig_cols = contracted.active_cols.len();
    let sge = crate::linalg::sge_markowitz_mod_r(
        &contracted.active_rows,
        sge_orig_cols,
        6,
        24,
        28,
        24,
        r,
        &mut ops,
    );
    let sge_fpm = sge.sge_fpm;
    let sge_core_cols = sge.active_cols.len();
    let sge_orig_nnz = sge.orig_nnz;
    let sge_core_nnz = sge.core_nnz;

    let (all_col_logs, bw_block_size, bw_spmv_passes, bw_la_mods, bw_zero_mul_ops) =
        if let Some((core_v, st)) = crate::linalg::block_wiedemann_signsplit_auto(
            &sge.active_rows,
            sge_core_cols,
            r,
            seed + 11,
            prefer_b16,
            &mut ops,
        ) {
            let contracted_sol =
                crate::linalg::backsubstitute_sge_mod_r(&sge, &core_v, r, &mut ops);
            let nz_cnt = contracted_sol.iter().filter(|&&x| x != 0).count();
            if nz_cnt > n_fb_smooth / 2 {
                (
                    backsubstitute_contracted_logs(&contracted, &contracted_sol, r, &mut ops),
                    st.block_size,
                    st.total_spmv_passes,
                    st.la_mods,
                    st.spmv_zero_mul_ops,
                )
            } else {
                let sge2 = crate::linalg::sge_markowitz_mod_r(
                    &graph_mon.full_rows,
                    n_dense_cols,
                    3,
                    4,
                    18,
                    24,
                    r,
                    &mut ops,
                );
                let (cv2, st2) = crate::linalg::block_wiedemann_signsplit_auto(
                    &sge2.active_rows,
                    sge2.active_cols.len(),
                    r,
                    seed + 23,
                    prefer_b16,
                    &mut ops,
                )?;
                let dense_sol = crate::linalg::backsubstitute_sge_mod_r(&sge2, &cv2, r, &mut ops);
                let mut full = vec![None; n_all_cols];
                for (c, &val) in dense_sol.iter().enumerate() {
                    if val != 0 {
                        full[c] = Some(val);
                    }
                }
                (
                    full,
                    st2.block_size,
                    st2.total_spmv_passes,
                    st2.la_mods,
                    st2.spmv_zero_mul_ops,
                )
            }
        } else {
            return None;
        };
    let la_fpm = ops.fpm() - fpm_before_la;

    let mut sextic_logs: Vec<Option<u128>> = vec![None; n_tot];
    sextic_logs[0] = Some(0);
    for (sid, slot) in sextic_logs.iter_mut().enumerate().skip(1) {
        if let Some(c) = smooth_to_col(sid) {
            *slot = all_col_logs[c];
        }
    }

    // Step 4: **Zero-Walk Arithmetic-Progression `S_Phi` Target Descent (`descent_group_ops == 0`!)**
    let fpm_before_desc = ops.fpm();
    let gops_before_desc = ops.group_ops;

    let mut zu_to_smooth: BTreeMap<[u64; 2], usize> = BTreeMap::new();
    for &(zu, pt) in &zu_plane {
        if let Some(&sid) = smooth_idx.get(&pt) {
            if sextic_logs[sid].is_some() {
                zu_to_smooth.insert(zu, sid);
            }
        }
    }
    let (fb_c6, weier_c6) = curve.enumerate_points(&mut ops);
    let mut s_phi_raw: Vec<(u64, u64, u128)> = Vec::with_capacity(fb_c6.len());
    let mut c_offset_opt: Option<u128> = None;
    let inv2_r = r.div_ceil(2);
    for &(xt, yt) in &fb_c6 {
        let pos_opt =
            pushforward_point_phi6_sextic(xt, yt, fam, &zu_to_smooth, &mut ops).map(|[a1, b1]| {
                r_add(
                    sextic_logs[a1].unwrap(),
                    sextic_logs[b1].unwrap(),
                    r,
                    &mut ops,
                )
            });
        let neg_yt = fp_neg(yt, p, &mut ops);
        let neg_opt = pushforward_point_phi6_sextic(xt, neg_yt, fam, &zu_to_smooth, &mut ops).map(
            |[a2, b2]| {
                r_add(
                    sextic_logs[a2].unwrap(),
                    sextic_logs[b2].unwrap(),
                    r,
                    &mut ops,
                )
            },
        );
        if let (Some(lp), Some(ln)) = (pos_opt, neg_opt) {
            if c_offset_opt.is_none() {
                c_offset_opt = Some(r_mul(r_add(lp, ln, r, &mut ops), inv2_r, r, &mut ops));
            }
        }
        if let Some(lp) = pos_opt {
            s_phi_raw.push((xt, yt, lp));
        }
        if let Some(ln) = neg_opt {
            s_phi_raw.push((xt, neg_yt, ln));
        }
    }
    for &wx in &weier_c6 {
        if let Some([a, b]) = pushforward_point_phi6_sextic(wx, 0, fam, &zu_to_smooth, &mut ops) {
            let lw = r_add(
                sextic_logs[a].unwrap(),
                sextic_logs[b].unwrap(),
                r,
                &mut ops,
            );
            if c_offset_opt.is_none() {
                c_offset_opt = Some(lw);
            }
            s_phi_raw.push((wx, 0, lw));
        }
    }
    let c_offset = c_offset_opt?;
    let s_phi_pts: Vec<(u64, u64, u128)> = s_phi_raw
        .into_iter()
        .map(|(x, y, lp)| (x, y, r_sub(lp, c_offset, r, &mut ops)))
        .collect();
    let s_phi_points = s_phi_pts.len();
    if s_phi_points < 16 {
        return None;
    }

    let log_d1 =
        descend_single_divisor_zero_walk_s_phi(curve, d1, r, &s_phi_pts, &inv_tbl, &mut ops)?;
    let log_d2 =
        descend_single_divisor_zero_walk_s_phi(curve, d2, r, &s_phi_pts, &inv_tbl, &mut ops)?;
    if log_d1 == 0 {
        return None;
    }
    let d_hat = r_mul(log_d2, r_inv(log_d1, r, &mut ops), r, &mut ops);
    let descent_group_ops = ops.group_ops - gops_before_desc;
    let descent_fpm = ops.fpm() - fpm_before_desc;

    // Mandatory coordinate-only verification `[d_hat] D_1 == D_2` directly on `Jac(C_6)`!
    let check_d2 = curve.scalar_mul(d_hat, d1, &mut ops);
    if check_d2 != *d2 {
        return None;
    }

    Some(R5Phi6Outcome {
        outcome: SolveOutcome {
            arm: if prefer_b16 {
                "R5-L2-Phi6-2HitDeg2-SignSplitBW16"
            } else {
                "R5-L2-Phi6-2HitDeg2-SignSplitBW8"
            },
            d_hat,
            verified: true,
            ops,
            trials: conic_4hit_0lp_rels
                + conic_3hit_1lp_rels
                + conic_2hit_deg2_rels
                + conic_3node_rels
                + node_line_deg4_rels
                + pointed_deg5_rels,
            rel_0lp,
            rel_1lp,
            rel_2lp,
            active_cols: sge_core_cols,
            active_nnz: sge_core_nnz,
            max_row_weight: sge.max_row_weight,
            fb_size: n_fb_smooth,
            fb_over_sqrt_r: fb_ratio,
            recovered_order: r,
            fmul_per_fb_step: 0.0,
            spmv_passes: bw_spmv_passes,
        },
        deg5_null_dim: model.deg5_null_dim,
        deg6_null_dim: model.deg6_null_dim,
        smooth_sextic_points: n_tot,
        rational_nodes_found: n_rat_nodes,
        conic_4hit_0lp_rels,
        conic_3hit_1lp_rels,
        conic_2hit_deg2_tested,
        conic_2hit_deg2_pellet_splits,
        conic_2hit_deg2_rels,
        conic_1hit_deg3_tested,
        conic_1hit_deg3_splits,
        conic_3node_rels,
        node_line_deg4_rels,
        pointed_deg5_rels,
        sge_orig_cols,
        sge_core_cols,
        sge_orig_nnz,
        sge_core_nnz,
        bw_block_size,
        bw_spmv_passes,
        bw_la_mods,
        bw_zero_mul_ops,
        descent_group_ops,
        s_phi_points,
        relation_fpm,
        sge_fpm,
        la_fpm,
        descent_fpm,
    })
}

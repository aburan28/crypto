//! **Lead R2-L3b**: Genus-4 General Asymmetric Non-Isotrivial Recillas-Smith `Phi_4`
//! Trigonal-Tetragonal `(2^4)`-Correspondence `Jac(C_4) -> Jac(D'_4)` onto a Plane Quintic
//! (`d(4) = 5`, `G_5(X_0, X_1, X_2) = 0`) + Diem `0LP / 1LP / 2LP` Point-Pencil Line-Section
//! Pure-IC HECDLP Solver.
//!
//! ### Mandatory Non-Special Guards Enforced
//! 1. Depressed cubic `h(x) = x^3 + a x + b` MUST pass `validate_nonspecial_depressed_cubic(p, a, b)`:
//!    `a != 0`, `b != 0`, `4 a^3 + 27 b^2 != 0 (mod p)`, and `j(h) != 0, 1728 (mod p)`.
//! 2. Resulting odd Genus-4 curve `C_4 : y^2 = f_9(x)` MUST pass `Curve4::new_general_ordinary`:
//!    monic, squarefree, asymmetric non-isotrivial (`Aut(C_4) = {+-1}`), and strictly ordinary
//!    Hasse-Witt rank `4` (`det(M_p) != 0 mod p`).
//! 3. Brill-Noether Vandermonde certification asserts `quartic_rank == 15` (no plane quartic vanishes
//!    on `D'_4`) and `quintic_rank == 20` (`21 - 1`, unique plane quintic `G_5 = 0`, `d(4) = 5`).

use std::collections::HashMap;

use crate::curve::{validate_nonspecial_depressed_cubic, Curve4, Div4, GENUS};
use crate::field::{FieldTables, Fp, ModR, OpCounter, Rng64};
use crate::linalg::{
    build_bounded_2core, wiedemann_target_ratio, Bounded2CoreSystem, LpGraphDsu, Relation,
};
use crate::poly::{
    interpolate_lagrange, split_ferrari_zero_cz, split_monic_quadratic, Poly, SplitOutcome,
};

/// Homogeneous degree-4 monomial count (`(4+1)(4+2)/2 = 15`).
pub const QUARTIC_MONOMIALS: usize = 15;
/// Homogeneous degree-5 monomial count (`(5+1)(5+2)/2 = 21`).
pub const QUINTIC_MONOMIALS: usize = 21;

#[derive(Clone, Debug)]
pub struct Phi4QuinticModel {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub cubic_j_invariant: u64,
    pub w: Poly,
    pub t_z: Poly,
    pub f10: Poly,
    pub s1: Poly,
    pub u1: u64,
    pub c1: u64,
    pub odd_curve: Curve4,
    pub quintic_coeffs: [u64; QUINTIC_MONOMIALS],
    pub quartic_rank: usize,
    pub quintic_rank: usize,
    pub sampled_pts_verified: usize,
}

fn degree_d_exponents(d: usize) -> Vec<(usize, usize, usize)> {
    let mut out = Vec::with_capacity((d + 1) * (d + 2) / 2);
    for i in 0..=d {
        for j in 0..=(d - i) {
            out.push((i, j, d - i - j));
        }
    }
    out
}

fn det_5x5_mod_p(mut a: [[u64; 5]; 5], fp: &Fp, ops: &mut OpCounter) -> u64 {
    let mut det = 1u64;
    for col in 0..5 {
        let Some(piv) = (col..5).find(|&r| a[r][col] != 0) else {
            return 0;
        };
        if piv != col {
            a.swap(col, piv);
            det = fp.neg(det, ops);
        }
        let pv = a[col][col];
        det = fp.mul(det, pv, ops);
        let inv_pv = fp.inv(pv, ops);
        for r in (col + 1)..5 {
            let fac = a[r][col];
            if fac != 0 {
                let mult = fp.mul(fac, inv_pv, ops);
                for c in col..5 {
                    let sub = fp.mul(mult, a[col][c], ops);
                    a[r][c] = fp.sub(a[r][c], sub, ops);
                }
            }
        }
    }
    det
}

/// Compute `T(z) = det(z I_5 - M_h)` (`deg W = 5`) via exact `5x5` determinants at `z = 0..=5`
/// and Lagrange interpolation over `F_p`.
fn charpoly_deg5_mod_w(h: &Poly, w: &Poly, fp: &Fp, ops: &mut OpCounter) -> Option<Poly> {
    debug_assert_eq!(w.deg(), 5);
    let mut cols = [[0u64; 5]; 5];
    let x_poly = Poly::from_slice(&[0, 1]);
    let mut basis = Poly::constant(1);
    for col_arr in &mut cols {
        let prod = basis.mul(h, fp, ops).rem(w, fp, ops);
        for (row, slot) in col_arr.iter_mut().enumerate() {
            *slot = if row < prod.n { prod.c[row] } else { 0 };
        }
        basis = basis.mul(&x_poly, fp, ops).rem(w, fp, ops);
    }

    let mut zs = [0u64; 6];
    let mut dets = [0u64; 6];
    for z in 0..6u64 {
        zs[z as usize] = z % fp.p;
        let mut mat = [[0u64; 5]; 5];
        for r in 0..5 {
            for c in 0..5 {
                let neg_m = fp.neg(cols[c][r], ops);
                mat[r][c] = if r == c {
                    fp.add(zs[z as usize], neg_m, ops)
                } else {
                    neg_m
                };
            }
        }
        dets[z as usize] = det_5x5_mod_p(mat, fp, ops);
    }
    let (_, interp) = interpolate_lagrange(&zs, &dets, fp, ops);
    if interp.deg() == 5 && interp.lead() == 1 {
        Some(interp)
    } else {
        None
    }
}

/// Compute `S_1(z) = sum_{h(x_i) = z} F_{10}(x_i)` (`deg S_1 <= 3`) via Newton power sums of
/// `x^3 + a x + (b - z) = 0`.
fn compute_s1_poly(f10: &Poly, a: u64, b: u64, fp: &Fp, ops: &mut OpCounter) -> Poly {
    let n_pts = 5usize;
    let mut zs = [0u64; 5];
    let mut s1_vals = [0u64; 5];
    let neg_2a = fp.neg(fp.dbl(a, ops), ops);

    for z in 0..(n_pts as u64) {
        let c0 = fp.sub(b, z, ops);
        let mut pk = [0u64; 11];
        pk[0] = 3 % fp.p;
        pk[1] = 0;
        pk[2] = neg_2a;
        for k in 3..=10 {
            let t1 = fp.mul(a, pk[k - 2], ops);
            let t2 = fp.mul(c0, pk[k - 3], ops);
            pk[k] = fp.neg(fp.add(t1, t2, ops), ops);
        }
        let mut s1 = 0u64;
        for m in 0..f10.n {
            if f10.c[m] != 0 {
                s1 = fp.add(s1, fp.mul(f10.c[m], pk[m], ops), ops);
            }
        }
        zs[z as usize] = z;
        s1_vals[z as usize] = s1;
    }
    let (_, s1_poly) = interpolate_lagrange(&zs, &s1_vals, fp, ops);
    s1_poly
}

#[derive(Clone, Copy)]
pub struct Pi4FiberCtx<'a> {
    pub fp: &'a Fp,
    pub a: u64,
    pub b: u64,
    pub w: &'a Poly,
    pub f10: &'a Poly,
    pub s1: &'a Poly,
}

/// Evaluate canonical trace-differential projection `Pi_4(z, U) in P^2(F_p)` in the cubic
/// fiber ring `F_p[X] / (X^3 + a X + b - z)`.
pub fn eval_pi4_plane_point(
    z: u64,
    u_val: u64,
    ctx: Pi4FiberCtx<'_>,
    ops: &mut OpCounter,
) -> Option<[u64; 3]> {
    let fp = ctx.fp;
    let hz = Poly::from_slice(&[fp.sub(ctx.b, z, ops), ctx.a, 0, 1]);
    let u2 = fp.sqr(u_val, ops);
    let s1_z = ctx.s1.eval(z, fp, ops);
    let c_const = fp.sub(u2, s1_z, ops);
    let denom = ctx
        .f10
        .scale(2, fp, ops)
        .add(&Poly::constant(c_const), fp, ops)
        .rem(&hz, fp, ops);
    let (g, inv_s, _) = denom.xgcd(&hz, fp, ops);
    if g.deg() != 0 {
        return None;
    }
    let inv_denom = inv_s.rem(&hz, fp, ops);
    let u_plus_w = ctx
        .w
        .add(&Poly::constant(u_val), fp, ops)
        .scale(2, fp, ops)
        .rem(&hz, fp, ops);
    let mut cur = u_plus_w.mul(&inv_denom, fp, ops).rem(&hz, fp, ops);
    let x_poly = Poly::from_slice(&[0, 1]);
    let mut proj = [0u64; 3];
    for slot in &mut proj {
        *slot = if cur.n > 2 { cur.c[2] } else { 0 };
        cur = cur.mul(&x_poly, fp, ops).rem(&hz, fp, ops);
    }
    if proj == [0, 0, 0] {
        return None;
    }
    for k in (0..3).rev() {
        if proj[k] != 0 {
            let inv = fp.inv(proj[k], ops);
            return Some([
                fp.mul(proj[0], inv, ops),
                fp.mul(proj[1], inv, ops),
                fp.mul(proj[2], inv, ops),
            ]);
        }
    }
    None
}

fn rank_and_nullspace_mod_p(
    mut mat: Vec<Vec<u64>>,
    ncols: usize,
    fp: &Fp,
    ops: &mut OpCounter,
) -> (usize, Vec<Vec<u64>>) {
    let nrows = mat.len();
    let mut piv_cols = Vec::new();
    let mut row = 0usize;
    for col in 0..ncols {
        if row >= nrows {
            break;
        }
        let Some(piv) = (row..nrows).find(|&r| mat[r][col] != 0) else {
            continue;
        };
        mat.swap(row, piv);
        let inv_pv = fp.inv(mat[row][col], ops);
        for slot in mat[row].iter_mut().take(ncols).skip(col) {
            *slot = fp.mul(*slot, inv_pv, ops);
        }
        for r in 0..nrows {
            if r != row && mat[r][col] != 0 {
                let fac = mat[r][col];
                for c in col..ncols {
                    let sub = fp.mul(fac, mat[row][c], ops);
                    mat[r][c] = fp.sub(mat[r][c], sub, ops);
                }
            }
        }
        piv_cols.push(col);
        row += 1;
    }
    let rank = piv_cols.len();
    let mut is_piv = vec![false; ncols];
    for &c in &piv_cols {
        is_piv[c] = true;
    }
    let mut basis = Vec::new();
    for free_c in 0..ncols {
        if is_piv[free_c] {
            continue;
        }
        let mut vec_ns = vec![0u64; ncols];
        vec_ns[free_c] = 1;
        for (r_idx, &pc) in piv_cols.iter().enumerate() {
            vec_ns[pc] = fp.neg(mat[r_idx][free_c], ops);
        }
        basis.push(vec_ns);
    }
    (rank, basis)
}

pub fn eval_quintic(
    coeffs: &[u64; QUINTIC_MONOMIALS],
    pt: [u64; 3],
    fp: &Fp,
    ops: &mut OpCounter,
) -> u64 {
    let mut pw = [[1u64; 6]; 3];
    for m in 0..3 {
        for e in 1..=5 {
            pw[m][e] = fp.mul(pw[m][e - 1], pt[m], ops);
        }
    }
    let mut acc = 0u64;
    let mut idx = 0usize;
    for i in 0..=5 {
        for j in 0..=(5 - i) {
            let k = 5 - i - j;
            let c = coeffs[idx];
            idx += 1;
            if c != 0 {
                let m01 = fp.mul(pw[0][i], pw[1][j], ops);
                let mon = fp.mul(m01, pw[2][k], ops);
                acc = fp.add(acc, fp.mul(c, mon, ops), ops);
            }
        }
    }
    acc
}

pub fn is_smooth_quintic_point(
    coeffs: &[u64; QUINTIC_MONOMIALS],
    pt: [u64; 3],
    fp: &Fp,
    ops: &mut OpCounter,
) -> bool {
    if eval_quintic(coeffs, pt, fp, ops) != 0 {
        return false;
    }
    let mut pw = [[1u64; 6]; 3];
    for m in 0..3 {
        for e in 1..=5 {
            pw[m][e] = fp.mul(pw[m][e - 1], pt[m], ops);
        }
    }
    let mut grad = [0u64; 3];
    let mut idx = 0usize;
    for i in 0..=5 {
        for j in 0..=(5 - i) {
            let k = 5 - i - j;
            let c = coeffs[idx];
            idx += 1;
            if c == 0 {
                continue;
            }
            if i > 0 {
                let t = fp.mul(
                    (i as u64) % fp.p,
                    fp.mul(pw[0][i - 1], fp.mul(pw[1][j], pw[2][k], ops), ops),
                    ops,
                );
                grad[0] = fp.add(grad[0], fp.mul(c, t, ops), ops);
            }
            if j > 0 {
                let t = fp.mul(
                    (j as u64) % fp.p,
                    fp.mul(pw[1][j - 1], fp.mul(pw[0][i], pw[2][k], ops), ops),
                    ops,
                );
                grad[1] = fp.add(grad[1], fp.mul(c, t, ops), ops);
            }
            if k > 0 {
                let t = fp.mul(
                    (k as u64) % fp.p,
                    fp.mul(pw[2][k - 1], fp.mul(pw[0][i], pw[1][j], ops), ops),
                    ops,
                );
                grad[2] = fp.add(grad[2], fp.mul(c, t, ops), ops);
            }
        }
    }
    grad != [0, 0, 0]
}

/// Top 3 coefficients `(g5, g4, g3)` of `G_5(x, c0 + m x, 1) = g5 x^5 + g4 x^4 + g3 x^3 + ...`.
fn line_quintic_top3(
    xy_grid: &[[u64; 6]; 6],
    m: u64,
    c0: u64,
    fp: &Fp,
    ops: &mut OpCounter,
) -> (u64, u64, u64) {
    let mut m_pow = [1u64; 6];
    for e in 1..=5 {
        m_pow[e] = fp.mul(m_pow[e - 1], m, ops);
    }
    let c0_sq = fp.sqr(c0, ops);

    let mut g5 = 0u64;
    let mut g4 = 0u64;
    let mut g3 = 0u64;

    // Total degree 5: i + j = 5
    for (i, row_i) in xy_grid.iter().enumerate() {
        let j = 5 - i;
        let a_ij = row_i[j];
        if a_ij == 0 {
            continue;
        }
        // x^5: a_ij * m^j
        g5 = fp.add(g5, fp.mul(a_ij, m_pow[j], ops), ops);
        // x^4: a_ij * j * m^{j-1} * c0
        if j >= 1 {
            let term = fp.mul(
                a_ij,
                fp.mul((j as u64) % fp.p, fp.mul(m_pow[j - 1], c0, ops), ops),
                ops,
            );
            g4 = fp.add(g4, term, ops);
        }
        // x^3: a_ij * C(j, 2) * m^{j-2} * c0^2
        if j >= 2 {
            let binom = ((j * (j - 1)) / 2) as u64 % fp.p;
            let term = fp.mul(
                a_ij,
                fp.mul(binom, fp.mul(m_pow[j - 2], c0_sq, ops), ops),
                ops,
            );
            g3 = fp.add(g3, term, ops);
        }
    }

    // Total degree 4: i + j = 4
    for (i, row_i) in xy_grid.iter().enumerate().take(5) {
        let j = 4 - i;
        let a_ij = row_i[j];
        if a_ij == 0 {
            continue;
        }
        g4 = fp.add(g4, fp.mul(a_ij, m_pow[j], ops), ops);
        if j >= 1 {
            let term = fp.mul(
                a_ij,
                fp.mul((j as u64) % fp.p, fp.mul(m_pow[j - 1], c0, ops), ops),
                ops,
            );
            g3 = fp.add(g3, term, ops);
        }
    }

    // Total degree 3: i + j = 3
    for (i, row_i) in xy_grid.iter().enumerate().take(4) {
        let j = 3 - i;
        let a_ij = row_i[j];
        if a_ij != 0 {
            g3 = fp.add(g3, fp.mul(a_ij, m_pow[j], ops), ops);
        }
    }

    (g5, g4, g3)
}

/// Deterministically construct and certify a general asymmetric non-isotrivial Genus-4
/// Recillas-Smith `(2^4)`-correspondence model `C_4 -> D'_4 subset P^2(F_p)` of exact plane
/// quintic degree `d(4) = 5` (`p >= 31`).
pub fn build_certified_phi4_quintic_model(
    p: u64,
    seed: u64,
    setup_ops: &mut OpCounter,
) -> Result<Phi4QuinticModel, String> {
    if p < 31 {
        return Err("build_certified_phi4_quintic_model requires p >= 31".into());
    }
    let tables = FieldTables::build(p, setup_ops);
    let fp = &tables.fp;
    let mut rng = Rng64::new(seed ^ (p.wrapping_mul(0x5048_4934_5155_494E)));
    let mons4 = degree_d_exponents(4);
    let mons5 = degree_d_exponents(5);

    for _attempt in 0..512 {
        let a = 1 + rng.gen_range_u64(p - 1);
        let b = 1 + rng.gen_range_u64(p - 1);
        // MANDATORY GUARD: enforce non-singular depressed cubic with j(h) != 0, 1728 mod p!
        let Ok(cubic_j) = validate_nonspecial_depressed_cubic(p, a, b) else {
            continue;
        };

        let w1 = rng.gen_range_u64(p);
        // disc(x^2 + w1 x + w1^2 + a) = -3*w1^2 - 4*a must be a non-zero square so F_{10}(u1) = 0!
        let three_w1_sq = fp.mul(3 % p, fp.sqr(w1, setup_ops), setup_ops);
        let four_a = fp.dbl(fp.dbl(a, setup_ops), setup_ops);
        let disc = fp.neg(fp.add(three_w1_sq, four_a, setup_ops), setup_ops);
        if tables.chi[disc as usize] != 1 {
            continue;
        }
        let sd = u64::from(tables.sqrt[disc as usize]);
        let u1 = fp.mul(fp.sub(sd, w1, setup_ops), fp.inv2, setup_ops);
        if u1 == w1 {
            continue;
        }

        // Sample monic quartic W_4(x), form W(x) = (x - w1) W_4(x) of degree 5:
        let mut w4_c = [0u64; 5];
        for slot in w4_c.iter_mut().take(4) {
            *slot = rng.gen_range_u64(p);
        }
        w4_c[4] = 1;
        let w4 = Poly::from_slice(&w4_c);
        let lin_w1 = Poly::x_minus(w1, fp, setup_ops);
        let w = w4.mul(&lin_w1, fp, setup_ops);
        let dw = w.deriv(fp, setup_ops);
        if w.gcd_monic(&dw, fp, setup_ops).deg() != 0 {
            continue;
        }
        let h_deriv = Poly::from_slice(&[a, 0, 3 % p]);
        if w.gcd_monic(&h_deriv, fp, setup_ops).deg() != 0 {
            continue;
        }

        let h_poly = Poly::from_slice(&[b, a, 0, 1]);
        let Some(t_z) = charpoly_deg5_mod_w(&h_poly, &w, fp, setup_ops) else {
            continue;
        };
        let dt_z = t_z.deriv(fp, setup_ops);
        if t_z.gcd_monic(&dt_z, fp, setup_ops).deg() != 0 {
            continue;
        }

        let th = t_z.compose(&h_poly, fp, setup_ops);
        let (f10, rem) = th.divrem(&w, fp, setup_ops);
        if !rem.is_zero() || f10.deg() != 10 || f10.lead() != 1 {
            continue;
        }
        let df10 = f10.deriv(fp, setup_ops);
        if f10.gcd_monic(&df10, fp, setup_ops).deg() != 0
            || f10.gcd_monic(&w, fp, setup_ops).deg() != 0
        {
            continue;
        }
        if f10.eval(u1, fp, setup_ops) != 0 {
            continue;
        }

        // Transform Y^2 = F_{10}(X) via (u1, 0) -> inf_odd:
        // X = u1 + c1 / x, Y = c1 * y / x^5 => y^2 = f_9(x) monic of degree 9!
        let f_shift = f10.compose(&Poly::from_slice(&[u1, 1]), fp, setup_ops);
        if f_shift.c[0] != 0 || f_shift.c[1] == 0 {
            continue;
        }
        let c1 = f_shift.c[1];
        let mut f9_c = [0u64; 10];
        f9_c[9] = 1;
        let mut c1_pow = 1u64;
        for m in 2..=10 {
            let cm = if m < f_shift.n { f_shift.c[m] } else { 0 };
            f9_c[10 - m] = fp.mul(cm, c1_pow, setup_ops);
            c1_pow = fp.mul(c1_pow, c1, setup_ops);
        }
        // MANDATORY GUARD: enforce general, asymmetric, non-isotrivial, ordinary (Hasse-Witt rank 4) C_4!
        let Ok(odd_curve) = Curve4::new_general_ordinary(p, &f9_c) else {
            continue;
        };

        let s1 = compute_s1_poly(&f10, a, b, fp, setup_ops);

        // Sample F_p-rational plane points on D'_4 pushed forward from points on C_4:
        let mut plane_pts: Vec<[u64; 3]> = Vec::with_capacity(48);
        for x_odd in 1..p {
            let y2 = odd_curve.f.eval(x_odd, fp, setup_ops);
            if tables.chi[y2 as usize] == -1 {
                continue;
            }
            let y_abs = u64::from(tables.sqrt[y2 as usize]);
            for sign_idx in 0..2 {
                let y_signed = if sign_idx == 0 {
                    y_abs
                } else {
                    fp.neg(y_abs, setup_ops)
                };
                let x_inv = fp.inv(x_odd, setup_ops);
                let x_even = fp.add(u1, fp.mul(c1, x_inv, setup_ops), setup_ops);
                let x_inv2 = fp.sqr(x_inv, setup_ops);
                let x_inv4 = fp.sqr(x_inv2, setup_ops);
                let x_inv5 = fp.mul(x_inv4, x_inv, setup_ops);
                let y_even = fp.mul(fp.mul(c1, y_signed, setup_ops), x_inv5, setup_ops);
                let z = h_poly.eval(x_even, fp, setup_ops);
                let s1_z = s1.eval(z, fp, setup_ops);
                let y_ev2 = fp.sqr(y_even, setup_ops);
                let wx = w.eval(x_even, fp, setup_ops);
                let two_y_wx = fp.dbl(fp.mul(y_even, wx, setup_ops), setup_ops);
                let delta = fp.add(fp.sub(s1_z, y_ev2, setup_ops), two_y_wx, setup_ops);
                if tables.chi[delta as usize] != 1 {
                    if y_abs == 0 {
                        break;
                    }
                    continue;
                }
                let sd_u = u64::from(tables.sqrt[delta as usize]);
                for u_root in [
                    fp.add(y_even, sd_u, setup_ops),
                    fp.sub(y_even, sd_u, setup_ops),
                ] {
                    let pctx = Pi4FiberCtx {
                        fp,
                        a,
                        b,
                        w: &w,
                        f10: &f10,
                        s1: &s1,
                    };
                    if let Some(pt) = eval_pi4_plane_point(z, u_root, pctx, setup_ops) {
                        if !plane_pts.contains(&pt) {
                            plane_pts.push(pt);
                        }
                    }
                }
                if y_abs == 0 {
                    break;
                }
            }
            if plane_pts.len() >= 44 {
                break;
            }
        }
        if plane_pts.len() < 26 {
            continue;
        }

        // Certify degree-4 Vandermonde rank == 15 (NO plane quartic vanishes on D'_4!):
        let mut mat4 = Vec::with_capacity(plane_pts.len());
        for pt in &plane_pts {
            let mut row = Vec::with_capacity(QUARTIC_MONOMIALS);
            for &(i, j, k) in &mons4 {
                let v0 = fp.pow(pt[0], i as u64, setup_ops);
                let v1 = fp.pow(pt[1], j as u64, setup_ops);
                let v2 = fp.pow(pt[2], k as u64, setup_ops);
                row.push(fp.mul(fp.mul(v0, v1, setup_ops), v2, setup_ops));
            }
            mat4.push(row);
        }
        let (rank4, _) = rank_and_nullspace_mod_p(mat4, QUARTIC_MONOMIALS, fp, setup_ops);
        if rank4 != QUARTIC_MONOMIALS {
            continue;
        }

        // Certify degree-5 Vandermonde rank == 20 (1-D nullspace = unique plane quintic G_5, d(4) = 5!):
        let mut mat5 = Vec::with_capacity(plane_pts.len());
        for pt in &plane_pts {
            let mut row = Vec::with_capacity(QUINTIC_MONOMIALS);
            for &(i, j, k) in &mons5 {
                let v0 = fp.pow(pt[0], i as u64, setup_ops);
                let v1 = fp.pow(pt[1], j as u64, setup_ops);
                let v2 = fp.pow(pt[2], k as u64, setup_ops);
                row.push(fp.mul(fp.mul(v0, v1, setup_ops), v2, setup_ops));
            }
            mat5.push(row);
        }
        let (rank5, ns5) = rank_and_nullspace_mod_p(mat5, QUINTIC_MONOMIALS, fp, setup_ops);
        if rank5 != QUINTIC_MONOMIALS - 1 || ns5.len() != 1 {
            continue;
        }
        let mut quintic_coeffs = [0u64; QUINTIC_MONOMIALS];
        quintic_coeffs.copy_from_slice(&ns5[0]);

        let all_vanish = plane_pts
            .iter()
            .all(|&pt| eval_quintic(&quintic_coeffs, pt, fp, setup_ops) == 0);
        let smooth_cnt = plane_pts
            .iter()
            .filter(|&&pt| is_smooth_quintic_point(&quintic_coeffs, pt, fp, setup_ops))
            .count();
        if !all_vanish || smooth_cnt * 2 < plane_pts.len() {
            continue;
        }

        return Ok(Phi4QuinticModel {
            p,
            a,
            b,
            cubic_j_invariant: cubic_j,
            w,
            t_z,
            f10,
            s1,
            u1,
            c1,
            odd_curve,
            quintic_coeffs,
            quartic_rank: rank4,
            quintic_rank: rank5,
            sampled_pts_verified: plane_pts.len(),
        });
    }
    Err(format!(
        "failed to construct certified Phi_4 plane-quintic model at p = {p}"
    ))
}

impl Phi4QuinticModel {
    /// Enumerate all smooth affine `F_p`-rational points `(x, y, 1)` on the plane quintic `D'_4`.
    pub fn smooth_affine_quintic_points(&self, ops: &mut OpCounter) -> Vec<[u64; 3]> {
        let fp = &self.odd_curve.fp;
        let p = self.p;
        let mut xy_grid = [[0u64; 6]; 6];
        let mut idx = 0usize;
        for (i, row_grid) in xy_grid.iter_mut().enumerate() {
            for slot in row_grid.iter_mut().take(6 - i) {
                *slot = self.quintic_coeffs[idx];
                idx += 1;
            }
        }
        let mut pts = Vec::new();
        for x in 0..p {
            let mut x_pow = [1u64; 6];
            for e in 1..=5 {
                x_pow[e] = fp.mul(x_pow[e - 1], x, ops);
            }
            let mut y_poly = [0u64; 6];
            for j in 0..=5 {
                let mut acc = 0u64;
                for i in 0..=(5 - j) {
                    if xy_grid[i][j] != 0 {
                        acc = fp.add(acc, fp.mul(xy_grid[i][j], x_pow[i], ops), ops);
                    }
                }
                y_poly[j] = acc;
            }
            for y in 0..p {
                let mut val = y_poly[5];
                for j in (0..5).rev() {
                    val = fp.add(fp.mul(val, y, ops), y_poly[j], ops);
                }
                if val == 0 {
                    let pt = [x, y, 1];
                    if is_smooth_quintic_point(&self.quintic_coeffs, pt, fp, ops) {
                        pts.push(pt);
                    }
                }
            }
        }
        pts
    }

    /// Push a degree-4 reduced divisor `D = (u, v)` on `C_4` forward via `Phi_4 + Pi_4` onto `8`
    /// smooth `F_p`-rational points on the plane quintic `D'_4` using deterministic Zero-CZ Ferrari
    /// quartic splitting (`1 / (24 * 16) = 1 / 384` hit rate, zero CZ loops!).
    pub fn pushforward_divisor_to_quintic(
        &self,
        d: &Div4,
        tables: &FieldTables,
        plane_pt_map: &HashMap<[u64; 3], usize>,
        ops: &mut OpCounter,
    ) -> Option<[usize; 8]> {
        if d.deg as usize != GENUS {
            return None;
        }
        let fp = &self.odd_curve.fp;
        let (u, v) = self.odd_curve.unpack(d);
        let SplitOutcome::LinearRoots(roots) = split_ferrari_zero_cz(tables, &u, ops) else {
            return None;
        };
        if roots.len() != GENUS || roots.contains(&0) {
            return None;
        }
        for w in roots.windows(2) {
            if w[0] == w[1] {
                return None;
            }
        }

        let mut x_invs = [0u64; GENUS];
        fp.batch_inv(&roots, &mut x_invs, ops);
        let h_poly = Poly::from_slice(&[self.b, self.a, 0, 1]);
        let mut out_cols = [0usize; 8];
        let mut ptr = 0usize;

        for idx in 0..GENUS {
            let x_odd = roots[idx];
            let y_odd = v.eval(x_odd, fp, ops);
            let x_inv = x_invs[idx];
            let x_even = fp.add(self.u1, fp.mul(self.c1, x_inv, ops), ops);
            let x_inv2 = fp.sqr(x_inv, ops);
            let x_inv4 = fp.sqr(x_inv2, ops);
            let x_inv5 = fp.mul(x_inv4, x_inv, ops);
            let y_even = fp.mul(fp.mul(self.c1, y_odd, ops), x_inv5, ops);

            let z = h_poly.eval(x_even, fp, ops);
            let s1_z = self.s1.eval(z, fp, ops);
            let y2 = fp.sqr(y_even, ops);
            let wx = self.w.eval(x_even, fp, ops);
            let two_y_wx = fp.dbl(fp.mul(y_even, wx, ops), ops);
            let delta = fp.add(fp.sub(s1_z, y2, ops), two_y_wx, ops);
            if tables.chi[delta as usize] != 1 {
                return None;
            }
            let sd = u64::from(tables.sqrt[delta as usize]);
            let u_r1 = fp.add(y_even, sd, ops);
            let u_r2 = fp.sub(y_even, sd, ops);
            for u_root in [u_r1, u_r2] {
                let pctx = Pi4FiberCtx {
                    fp,
                    a: self.a,
                    b: self.b,
                    w: &self.w,
                    f10: &self.f10,
                    s1: &self.s1,
                };
                let pt = eval_pi4_plane_point(z, u_root, pctx, ops)?;
                let &uni_idx = plane_pt_map.get(&pt)?;
                out_cols[ptr] = uni_idx;
                ptr += 1;
            }
        }
        Some(out_cols)
    }
}

#[derive(Clone, Debug)]
pub struct Phi4QuinticSolveResult {
    pub d_hat: u128,
    pub verified: bool,
    pub cubic_j_invariant: u64,
    pub quartic_rank: usize,
    pub quintic_rank: usize,
    pub plane_fb_size: usize,
    pub plane_lp_pool: usize,
    pub fb_over_sqrt_r: f64,
    pub line_rels_0lp: usize,
    pub line_rels_1lp: usize,
    pub line_rels_2lp: usize,
    pub pushforward_transfers: usize,
    pub core_stats: Bounded2CoreSystem,
    pub setup_ops: OpCounter,
    pub relation_ops: OpCounter,
    pub la_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
}

/// **Lead R2-L3b** coordinate-only Pure-IC HECDLP solver on `Jac(C_4)(F_p)` via the Recillas-Smith
/// `(2^4)`-correspondence `Phi_4 : Jac(C_4) -> Jac(D'_4)` onto the plane quintic `G_5(X_0, X_1, X_2) = 0`
/// (`d(4) = 5`), Diem point-pencil `0LP + 1LP + 2LP` line-section sieving, and `D_cap` bounded
/// 2-core Sparse Wiedemann (`[d_hat] D_1 == D_2` verified directly on `Jac(C_4)`!).
pub fn solve_r2_l3b_phi4_quintic_diem_ic(
    model: &Phi4QuinticModel,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
    d_cap: usize,
) -> Option<Phi4QuinticSolveResult> {
    let curve = &model.odd_curve;
    let fp = &curve.fp;
    let p = model.p;
    let mut setup_ops = OpCounter::default();
    let mut relation_ops = OpCounter::default();
    let mut la_ops = OpCounter::default();
    let mut verify_ops = OpCounter::default();

    let tables = FieldTables::build(p, &mut setup_ops);
    if !curve.is_valid_divisor(d1, &mut setup_ops) || !curve.is_valid_divisor(d2, &mut setup_ops) {
        return None;
    }
    if d1.is_identity() {
        return None;
    }
    if !curve.scalar_mul(d1, r, &mut setup_ops).is_identity()
        || !curve.scalar_mul(d2, r, &mut setup_ops).is_identity()
    {
        return None;
    }

    let smooth_pts = model.smooth_affine_quintic_points(&mut setup_ops);
    if smooth_pts.len() < 16 {
        return None;
    }

    // Partition smooth plane-quintic points into plane FB (~80%, enforcing |B_plane| < 0.5*sqrt(r))
    // and plane LPs (~20%) so `0LP`, `1LP`, and `2LP` Vieta line sections yield dense connected cycles!
    let n_all = smooth_pts.len();
    let max_sub_sqrt = (((r as f64).sqrt() * 0.45).floor() as usize).max(12);
    let n_fb = ((n_all * 80) / 100).clamp(14.min(n_all), n_all.min(max_sub_sqrt));
    let n_lp_pool = n_all - n_fb;
    let fb_ratio = (n_fb as f64) / (r as f64).sqrt();

    if d2.is_identity() || d1 == d2 {
        let dh = u128::from(d1 == d2);
        let empty_core = Bounded2CoreSystem {
            rows: Vec::new(),
            total_cols: n_fb + 4,
            base_cols: n_fb + 4,
            d_cap,
            initial_2core_rows: 0,
            initial_2core_lps: 0,
            final_rows: 0,
            final_active_lps: 0,
            contracted_lps: 0,
            total_nnz: 0,
            max_row_weight: 0,
        };
        return Some(Phi4QuinticSolveResult {
            d_hat: dh,
            verified: true,
            cubic_j_invariant: model.cubic_j_invariant,
            quartic_rank: model.quartic_rank,
            quintic_rank: model.quintic_rank,
            plane_fb_size: n_fb,
            plane_lp_pool: n_lp_pool,
            fb_over_sqrt_r: fb_ratio,
            line_rels_0lp: 0,
            line_rels_1lp: 0,
            line_rels_2lp: 0,
            pushforward_transfers: 0,
            core_stats: empty_core,
            setup_ops,
            relation_ops,
            la_ops,
            verify_ops,
            total_ops: setup_ops,
        });
    }

    // Base columns before LP columns:
    // 0 .. n_fb     : smooth FB points Q_0 .. Q_{n_fb - 1}
    // n_fb          : col_h (hyperplane section H, weight -1 in every 5-point line relation)
    // n_fb + 1      : col_off (pushforward base offset (Phi_4)_*(4 inf_odd), weight -1 in pushforwards)
    // n_fb + 2      : d1_col (via Relation::alpha)
    // n_fb + 3      : d2_col (via Relation::beta)
    let col_h = n_fb;
    let col_off = n_fb + 1;
    let n_base_fb = n_fb + 2;

    let mut all_pt_lookup: HashMap<[u64; 3], (bool, usize)> = HashMap::with_capacity(n_all);
    let mut unified_pt_map: HashMap<[u64; 3], usize> = HashMap::with_capacity(n_all);
    for (i, &pt) in smooth_pts[..n_fb].iter().enumerate() {
        all_pt_lookup.insert(pt, (true, i));
        unified_pt_map.insert(pt, i);
    }
    for (i, &pt) in smooth_pts[n_fb..].iter().enumerate() {
        all_pt_lookup.insert(pt, (false, i));
        unified_pt_map.insert(pt, n_fb + i);
    }

    let mut xy_grid = [[0u64; 6]; 6];
    let mut idx = 0usize;
    for (i, row_grid) in xy_grid.iter_mut().enumerate() {
        for slot in row_grid.iter_mut().take(6 - i) {
            *slot = model.quintic_coeffs[idx];
            idx += 1;
        }
    }

    let mr = ModR::new(r);
    let mut rels: Vec<Relation> = Vec::new();
    let mut dsu = LpGraphDsu::new();
    let mut line_rels_0lp = 0usize;
    let mut line_rels_1lp = 0usize;
    let mut line_rels_2lp = 0usize;

    // Pin Albanese basepoint gauge x[Q_0] == 0 so the homogeneous degree symmetry (1,...,1,5,8,0,0)
    // is eliminated and the right kernel is strictly 1-dimensional!
    rels.push(Relation {
        fb: vec![(0, 1)],
        lps: Vec::new(),
        alpha: 0,
        beta: 0,
    });

    // Stage 1: Diem Point-Pencil Line-Section Sieve on the plane quintic G_5(x, y, 1) = 0!
    // Each line L_{a, m} through pivot P_a intersects D'_4 in 5 points (`P_a` + degree-4 residual):
    // - 4 extra FB hits => 0LP (5 smooth FB points)
    // - 3 extra FB hits => 1LP (Vieta e_1 linear cofactor root)
    // - 2 extra FB hits => 2LP (Vieta e_1, e_2 quadratic cofactor roots)
    let min_extra_hits = if n_lp_pool == 0 { 4 } else { 2 };
    let mut slope_buckets: Vec<Vec<usize>> = vec![Vec::new(); p as usize];
    let mut active_slopes: Vec<u64> = Vec::new();

    for a_idx in 0..n_fb {
        if dsu.cycles >= n_fb * 2 + 40 {
            break;
        }
        let pa = smooth_pts[a_idx];
        let (xa, ya) = (pa[0], pa[1]);

        let mut b_indices = Vec::with_capacity(n_fb);
        let mut dxs = Vec::with_capacity(n_fb);
        for (b_idx, pb) in smooth_pts[..n_fb].iter().enumerate() {
            if b_idx == a_idx || pb[0] == xa {
                continue;
            }
            b_indices.push(b_idx);
            dxs.push(fp.sub(pb[0], xa, &mut relation_ops));
        }
        if dxs.is_empty() {
            continue;
        }
        let mut inv_dxs = vec![0u64; dxs.len()];
        fp.batch_inv(&dxs, &mut inv_dxs, &mut relation_ops);
        for s in active_slopes.drain(..) {
            slope_buckets[s as usize].clear();
        }
        for (k, &b_idx) in b_indices.iter().enumerate() {
            let dy = fp.sub(smooth_pts[b_idx][1], ya, &mut relation_ops);
            let m = fp.mul(dy, inv_dxs[k], &mut relation_ops);
            let bucket = &mut slope_buckets[m as usize];
            if bucket.is_empty() {
                active_slopes.push(m);
            }
            bucket.push(b_idx);
        }

        for &m in &active_slopes {
            let hits = &slope_buckets[m as usize];
            if hits.len() < min_extra_hits || hits.len() > 4 {
                continue;
            }
            // Process each line once at its minimum FB index:
            if hits.iter().any(|&bi| bi < a_idx) {
                continue;
            }
            let mut xs_hit = Vec::with_capacity(hits.len() + 1);
            xs_hit.push(xa);
            let mut distinct_x = true;
            for &bi in hits {
                let xb = smooth_pts[bi][0];
                if xs_hit.contains(&xb) {
                    distinct_x = false;
                    break;
                }
                xs_hit.push(xb);
            }
            if !distinct_x {
                continue;
            }

            let nl = 4 - hits.len();
            let mut raw_lps: Vec<(usize, i8)> = Vec::with_capacity(2);
            if nl > 0 {
                let c0 = fp.sub(ya, fp.mul(m, xa, &mut relation_ops), &mut relation_ops);
                let (g5, g4, g3) = line_quintic_top3(&xy_grid, m, c0, fp, &mut relation_ops);
                if g5 == 0 {
                    continue;
                }
                let inv_g5 = fp.inv(g5, &mut relation_ops);
                let e1 = fp.neg(fp.mul(g4, inv_g5, &mut relation_ops), &mut relation_ops);
                let mut sum_known = 0u64;
                for &xh in &xs_hit {
                    sum_known = fp.add(sum_known, xh, &mut relation_ops);
                }
                let rem_sum = fp.sub(e1, sum_known, &mut relation_ops);

                let cof_xs: Vec<u64> = if nl == 1 {
                    vec![rem_sum]
                } else {
                    let e2 = fp.mul(g3, inv_g5, &mut relation_ops);
                    let mut e2_known = 0u64;
                    let mut run = 0u64;
                    for &xh in &xs_hit {
                        e2_known = fp.add(
                            e2_known,
                            fp.mul(xh, run, &mut relation_ops),
                            &mut relation_ops,
                        );
                        run = fp.add(run, xh, &mut relation_ops);
                    }
                    let rem_prod = fp.sub(
                        fp.sub(e2, e2_known, &mut relation_ops),
                        fp.mul(sum_known, rem_sum, &mut relation_ops),
                        &mut relation_ops,
                    );
                    let neg_rem_sum = fp.neg(rem_sum, &mut relation_ops);
                    let Some([rx1, rx2]) =
                        split_monic_quadratic(&tables, neg_rem_sum, rem_prod, &mut relation_ops)
                    else {
                        continue;
                    };
                    if rx1 == rx2 {
                        continue;
                    }
                    vec![rx1, rx2]
                };

                let mut cof_ok = true;
                let mut seen_cof = Vec::with_capacity(2);
                for rx in cof_xs {
                    if xs_hit.contains(&rx) || seen_cof.contains(&rx) {
                        cof_ok = false;
                        break;
                    }
                    seen_cof.push(rx);
                    let ry = fp.add(c0, fp.mul(m, rx, &mut relation_ops), &mut relation_ops);
                    let pt = [rx, ry, 1];
                    match all_pt_lookup.get(&pt) {
                        Some(&(false, lp_id)) => raw_lps.push((lp_id, 1i8)),
                        _ => {
                            cof_ok = false;
                            break;
                        }
                    }
                }
                if !cof_ok {
                    continue;
                }
            }

            // Bezout-certified 5-point transverse smooth line intersection on G_5 = 0:
            // sum_{k=1}^5 x[Q_k] - x[col_h] == 0 (mod r).
            let mut fb_vec: Vec<(usize, u128)> = Vec::with_capacity(hits.len() + 2);
            fb_vec.push((a_idx, 1));
            for &bi in hits {
                fb_vec.push((bi, 1));
            }
            fb_vec.push((col_h, r - 1));
            fb_vec.sort_unstable_by_key(|&(c, _)| c);
            raw_lps.sort_unstable_by_key(|&(id, _)| id);

            match raw_lps.len() {
                0 => line_rels_0lp += 1,
                1 => line_rels_1lp += 1,
                2 => line_rels_2lp += 1,
                _ => {}
            }
            dsu.add_relation_lps(&raw_lps);
            rels.push(Relation {
                fb: fb_vec,
                lps: raw_lps,
                alpha: 0,
                beta: 0,
            });
        }
    }

    // Stage 2: W = 32 batched-Cantor walk on Jac(C_4) + homomorphic pushforward Phi_4 + Pi_4
    // transferring `>= 4` divisors W_m = [alpha_m] D_1 + [beta_m] D_2 onto 8 smooth points of D'_4!
    const W_LANES: usize = 32;
    let mut rng = Rng64::new(seed ^ 0x5048_4934_5741_4C4B);
    let mut alphas = [0u128; W_LANES];
    let mut betas = [0u128; W_LANES];
    let mut lanes = [Div4::IDENTITY; W_LANES];
    let mut next_lanes = [Div4::IDENTITY; W_LANES];
    let mut steps = [Div4::IDENTITY; W_LANES];
    let mut step_a = [0u128; W_LANES];
    let mut step_b = [0u128; W_LANES];

    // Two orthogonal 16-lane sub-families (varying alpha at fixed b0, and varying beta at fixed a1)
    // using only 6 scalar_muls total while guaranteeing `[1, alpha_k, beta_k]` has full rank 3!
    let a0 = 1 + rng.gen_range_u128(r - 1);
    let b0 = 1 + rng.gen_range_u128(r - 1);
    let sa0 = 1 + rng.gen_range_u128(r - 1);
    let start0 = {
        let da = curve.scalar_mul(d1, a0, &mut relation_ops);
        let db = curve.scalar_mul(d2, b0, &mut relation_ops);
        curve.add(&da, &db, &mut relation_ops)
    };
    let ustep0 = curve.scalar_mul(d1, sa0, &mut relation_ops);
    lanes[0] = start0;
    alphas[0] = a0;
    betas[0] = b0;
    for lane in 1..16 {
        lanes[lane] = curve.add(&lanes[lane - 1], &ustep0, &mut relation_ops);
        alphas[lane] = mr.add(alphas[lane - 1], sa0, &mut relation_ops);
        betas[lane] = b0;
    }
    let mut bstep0 = ustep0;
    let mut bsa0 = sa0;
    for _ in 0..4 {
        bstep0 = curve.double(&bstep0, &mut relation_ops);
        bsa0 = mr.add(bsa0, bsa0, &mut relation_ops);
    }
    for lane in 0..16 {
        steps[lane] = bstep0;
        step_a[lane] = bsa0;
        step_b[lane] = 0;
    }

    let a1 = 1 + rng.gen_range_u128(r - 1);
    let b1 = 1 + rng.gen_range_u128(r - 1);
    let sb1 = 1 + rng.gen_range_u128(r - 1);
    let start1 = {
        let da = curve.scalar_mul(d1, a1, &mut relation_ops);
        let db = curve.scalar_mul(d2, b1, &mut relation_ops);
        curve.add(&da, &db, &mut relation_ops)
    };
    let ustep1 = curve.scalar_mul(d2, sb1, &mut relation_ops);
    lanes[16] = start1;
    alphas[16] = a1;
    betas[16] = b1;
    for lane in 17..32 {
        lanes[lane] = curve.add(&lanes[lane - 1], &ustep1, &mut relation_ops);
        alphas[lane] = a1;
        betas[lane] = mr.add(betas[lane - 1], sb1, &mut relation_ops);
    }
    let mut bstep1 = ustep1;
    let mut bsb1 = sb1;
    for _ in 0..4 {
        bstep1 = curve.double(&bstep1, &mut relation_ops);
        bsb1 = mr.add(bsb1, bsb1, &mut relation_ops);
    }
    for lane in 16..32 {
        steps[lane] = bstep1;
        step_a[lane] = 0;
        step_b[lane] = bsb1;
    }

    // Restrict pushforward lookup to FB points that actually appeared in >= 1 harvested line
    // relation (plus the LP pool), preventing unconstrained 0-hit plane columns!
    let mut fb_hit_in_lines = vec![false; n_fb];
    for rel in rels.iter().skip(1) {
        for &(c, w) in &rel.fb {
            if c < n_fb && w != 0 {
                fb_hit_in_lines[c] = true;
            }
        }
    }
    if fb_hit_in_lines.iter().filter(|&&b| b).count() < 8 {
        return None;
    }
    unified_pt_map.retain(|_, &mut u_idx| u_idx >= n_fb || fb_hit_in_lines[u_idx]);
    // Re-pin Albanese gauge x[anchor_fb] == 0 on the first active FB point!
    let anchor_fb = fb_hit_in_lines
        .iter()
        .position(|&b| b)
        .expect("active FB point exists");
    rels[0].fb = vec![(anchor_fb, 1)];

    let mut pushforward_transfers = 0usize;
    let mut got_half0 = 0usize;
    let mut got_half1 = 0usize;
    for _round in 0..4096 {
        if pushforward_transfers >= 5 && got_half0 >= 2 && got_half1 >= 2 {
            break;
        }
        for lane in 0..W_LANES {
            if lane < 16 && got_half0 >= 3 && got_half1 < 2 {
                continue;
            }
            if lane >= 16 && got_half1 >= 3 && got_half0 < 2 {
                continue;
            }
            let Some(pts8) = model.pushforward_divisor_to_quintic(
                &lanes[lane],
                &tables,
                &unified_pt_map,
                &mut relation_ops,
            ) else {
                continue;
            };
            let mut fb_map: HashMap<usize, u128> = HashMap::new();
            let mut lps_map: HashMap<usize, i8> = HashMap::new();
            for &uni_idx in &pts8 {
                if uni_idx < n_fb {
                    let e = fb_map.entry(uni_idx).or_insert(0);
                    *e = mr.add(*e, 1, &mut relation_ops);
                } else {
                    let lp_id = uni_idx - n_fb;
                    *lps_map.entry(lp_id).or_insert(0) += 1;
                }
            }
            if lps_map.len() > 2 || lps_map.values().any(|&s| s.abs() > 1) {
                continue;
            }
            let lps: Vec<(usize, i8)> = lps_map.into_iter().filter(|&(_, s)| s != 0).collect();
            if !dsu.would_form_cycle(&lps) {
                continue;
            }
            dsu.add_relation_lps(&lps);

            fb_map.insert(col_off, r - 1);
            let mut fb_vec: Vec<(usize, u128)> =
                fb_map.into_iter().filter(|&(_, w)| w != 0).collect();
            fb_vec.sort_unstable_by_key(|&(c, _)| c);
            let neg_alpha = mr.neg(alphas[lane], &mut relation_ops);
            let neg_beta = mr.neg(betas[lane], &mut relation_ops);
            rels.push(Relation {
                fb: fb_vec,
                lps,
                alpha: neg_alpha,
                beta: neg_beta,
            });
            pushforward_transfers += 1;
            if lane < 16 {
                got_half0 += 1;
            } else {
                got_half1 += 1;
            }
            if pushforward_transfers >= 5 && got_half0 >= 2 && got_half1 >= 2 {
                break;
            }
        }
        if pushforward_transfers >= 5 && got_half0 >= 2 && got_half1 >= 2 {
            break;
        }
        curve.add_batch_lanes(&lanes, &steps, &mut next_lanes, &mut relation_ops);
        lanes = next_lanes;
        for lane in 0..W_LANES {
            alphas[lane] = mr.add(alphas[lane], step_a[lane], &mut relation_ops);
            betas[lane] = mr.add(betas[lane], step_b[lane], &mut relation_ops);
        }
    }

    if pushforward_transfers < 3 {
        return None;
    }

    // Compact base FB columns `0..n_base_fb` to eliminate any 0-hit plane FB columns before Wiedemann:
    let mut col_remap = vec![usize::MAX; n_base_fb];
    let mut compact_base_fb = 0usize;
    for c in 0..n_fb {
        if fb_hit_in_lines[c] {
            col_remap[c] = compact_base_fb;
            compact_base_fb += 1;
        }
    }
    col_remap[col_h] = compact_base_fb;
    compact_base_fb += 1;
    col_remap[col_off] = compact_base_fb;
    compact_base_fb += 1;
    for rel in &mut rels {
        for slot in &mut rel.fb {
            slot.0 = col_remap[slot.0];
        }
        rel.fb.sort_unstable_by_key(|&(c, _)| c);
    }

    // Stage 3: Bounded-D_cap 2-core contraction + Sparse Wiedemann over Z/rZ
    let core = build_bounded_2core(
        &rels,
        compact_base_fb,
        n_lp_pool,
        true,
        true,
        d_cap,
        &mr,
        &mut la_ops,
    );
    let d_hat = wiedemann_target_ratio(
        &core.rows,
        core.total_cols,
        compact_base_fb,
        compact_base_fb + 1,
        &mr,
        &mut rng,
        &mut la_ops,
    )?;

    let check = curve.scalar_mul(d1, d_hat, &mut verify_ops);
    if check != *d2 {
        return None;
    }

    let total_ops = setup_ops + relation_ops + la_ops + verify_ops;
    Some(Phi4QuinticSolveResult {
        d_hat,
        verified: true,
        cubic_j_invariant: model.cubic_j_invariant,
        quartic_rank: model.quartic_rank,
        quintic_rank: model.quintic_rank,
        plane_fb_size: n_fb,
        plane_lp_pool: n_lp_pool,
        fb_over_sqrt_r: fb_ratio,
        line_rels_0lp,
        line_rels_1lp,
        line_rels_2lp,
        pushforward_transfers,
        core_stats: core,
        setup_ops,
        relation_ops,
        la_ops,
        verify_ops,
        total_ops,
    })
}

//! **Lead R3-L3**: Node-Anchored (`deg 5 -> deg 3` Residual, `20x` Smoothness Jump!) &
//! Pointed-Line (`deg 5 -> deg 4` Residual, `5x` Smoothness Jump!) Pencil Sieve on Non-Special
//! Recillas-Smith `Phi_4` 2-Nodal Plane Quintics (`d(4) = 5, delta = 2, j(h) != 0, 1728`),
//! benchmarked head-to-head against `Frozen-R2-Phi4-PlaneQuintic-Diem2LP` across
//! `p in {131, 181, 251, 331, 509}`.
//!
//! ### Exact Algebraic Geometry
//! 1. Every Recillas-Smith plane quintic `D'_4 : G_5(X_0, X_1, X_2) = 0` (`p_a = 6, g = 4`) has
//!    `delta = p_a - g = 2` ordinary double points.
//! 2. Cold `O(p)` Singular-Locus Discovery (`discover_affine_ordinary_nodes_cold`): for each
//!    `x in F_p`, forms `g_x(y) = G_5(x, y, 1)` (`deg <= 5`) and computes `gcd(g_x(y), g_x'(y))`,
//!    locating all affine rational nodes `N_r = [x_N, y_N, 1]` with `G_5(N_r) = grad G_5(N_r) = 0`
//!    and non-degenerate quadratic tangent cone `Delta_node(N_r) = c_{1,1}^2 - 4 c_{2,0} c_{0,2} != 0`
//!    in `O(p)` operations (`~60x` faster than `O(p^2)` grid scanning!).
//! 3. Cold `O(p log p)` Node-Pencil Cubic Fibration (`enumerate_smooth_points_and_node_lines_cold`):
//!    shifting `(u, v) = (x - x_N, y - y_N)` cancels constant and linear terms of `G_5`, so every line
//!    `v = m u` restricts to a **degree-3 cubic** `R_{N, m}(u) = C_5(1,m) u^3 + C_4(1,m) u^2 + C_3(1,m) u + C_2(1,m)`.
//!    Sweeping `m in F_p` (plus `u = 0`) extracts 100% of smooth affine `F_p`-points of `D'_4` in
//!    `O(p log p)` AND harvests all 3-point Node-Anchored relations `[P_1] + [P_2] + [P_3] - H_{N_r} = 0`
//!    (`1/6` split rate vs `1/120` unpointed — `20x` smoothness jump!).
//! 4. Remaining cycles are topped up via Pointed-Line (`deg 5 -> deg 4` residual, `5x` jump) pencils
//!    with batch-inverted leading coefficients, followed by 3 full-rank `(2^4)`-correspondence
//!    pushforwards and Lead R3-L4 Block Wiedemann (`b = 4`), verifying `[d_hat] D_1 == D_2` on `Jac(C_4)`.

use std::collections::HashMap;

use crate::block_wiedemann::block_wiedemann_target_ratio_b4;
use crate::curve::{validate_nonspecial_depressed_cubic, Curve4, Div4, GENUS};
use crate::field::{FieldTables, Fp, ModR, OpCounter, Rng64};
use crate::linalg::{
    build_bounded_2core, wiedemann_target_ratio, Bounded2CoreSystem, LpGraphDsu, Relation,
};
use crate::poly::{
    all_distinct_fp_roots_deg_le3, interpolate_lagrange, split_ferrari_zero_cz,
    split_monic_quadratic, Poly, SplitOutcome,
};

pub const QUARTIC_MONOMIALS: usize = 15;
pub const QUINTIC_MONOMIALS: usize = 21;

/// Certified `F_p`-rational ordinary double point `N = [x_N, y_N, 1]` on `G_5(X_0, X_1, X_2) = 0`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CertifiedOrdinaryNode {
    pub pt: [u64; 3],
    pub tangent_cone_disc: u64,
    /// Univariate polynomials `[C_2(1, m), C_3(1, m), C_4(1, m), C_5(1, m)]` in slope `m`.
    pub c_polys_in_m: [Poly; 4],
    /// Vertical line `u = 0` cubic `c_{0,2} + c_{0,3} v + c_{0,4} v^2 + c_{0,5} v^3`.
    pub vertical_cubic: Poly,
}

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
    pub certified_rational_nodes: usize,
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

fn quintic_coeffs_to_xy_grid(coeffs: &[u64; QUINTIC_MONOMIALS]) -> [[u64; 6]; 6] {
    let mut xy_grid = [[0u64; 6]; 6];
    let mut idx = 0usize;
    for (i, row_grid) in xy_grid.iter_mut().enumerate() {
        for slot in row_grid.iter_mut().take(6 - i) {
            *slot = coeffs[idx];
            idx += 1;
        }
    }
    xy_grid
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

pub fn quintic_gradient(
    coeffs: &[u64; QUINTIC_MONOMIALS],
    pt: [u64; 3],
    fp: &Fp,
    ops: &mut OpCounter,
) -> [u64; 3] {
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
    grad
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
    quintic_gradient(coeffs, pt, fp, ops) != [0, 0, 0]
}

/// Shift `G_5(x, y, 1)` to `(x_N + u, y_N + v, 1)` and certify that `[x_N, y_N, 1]` is an ordinary
/// double point (`C_0 == 0`, `C_1 == 0`, `Delta_node = c_{1,1}^2 - 4 c_{2,0} c_{0,2} != 0 mod p`).
pub fn certify_shifted_ordinary_node(
    xy_grid: &[[u64; 6]; 6],
    xn: u64,
    yn: u64,
    fp: &Fp,
    ops: &mut OpCounter,
) -> Option<CertifiedOrdinaryNode> {
    // First shift x -> xn + u for each fixed y-degree j in 0..=5:
    let shift_x = Poly::from_slice(&[xn, 1]);
    let mut u_y_grid = [[0u64; 6]; 6]; // [u_deg][j]
    for j in 0..=5 {
        let mut px_c = [0u64; 6];
        for i in 0..=(5 - j) {
            px_c[i] = xy_grid[i][j];
        }
        let px = Poly::from_slice(&px_c[..=(5 - j)]);
        let pu = px.compose(&shift_x, fp, ops);
        for a in 0..pu.n {
            u_y_grid[a][j] = pu.c[a];
        }
    }
    // Second shift y -> yn + v for each fixed u-degree a in 0..=5:
    let shift_y = Poly::from_slice(&[yn, 1]);
    let mut sg = [[0u64; 6]; 6]; // [u_deg][v_deg]
    for a in 0..=5 {
        let mut py_c = [0u64; 6];
        py_c[..=(5 - a)].copy_from_slice(&u_y_grid[a][..=(5 - a)]);
        let py = Poly::from_slice(&py_c[..=(5 - a)]);
        let pv = py.compose(&shift_y, fp, ops);
        for b in 0..pv.n {
            sg[a][b] = pv.c[b];
        }
    }

    if sg[0][0] != 0 || sg[1][0] != 0 || sg[0][1] != 0 {
        return None;
    }
    let c20 = sg[2][0];
    let c11 = sg[1][1];
    let c02 = sg[0][2];
    let four_c20_c02 = fp.dbl(fp.dbl(fp.mul(c20, c02, ops), ops), ops);
    let disc_node = fp.sub(fp.sqr(c11, ops), four_c20_c02, ops);
    if disc_node == 0 {
        return None;
    }

    let mut c_polys_in_m = [Poly::ZERO; 4];
    for deg_tot in 2..=5 {
        let mut mc = [0u64; 6];
        for b in 0..=deg_tot {
            mc[b] = sg[deg_tot - b][b];
        }
        c_polys_in_m[deg_tot - 2] = Poly::from_slice(&mc[..=deg_tot]);
    }
    let vertical_cubic = Poly::from_slice(&[sg[0][2], sg[0][3], sg[0][4], sg[0][5]]);

    Some(CertifiedOrdinaryNode {
        pt: [xn, yn, 1],
        tangent_cone_disc: disc_node,
        c_polys_in_m,
        vertical_cubic,
    })
}

/// Cold `O(p)` algebraic discovery of all affine `F_p`-rational singular points of
/// `G_5(X_0, X_1, X_2) = 0` via univariate vertical discriminant `gcd(g_x(y), g_x'(y)) != 1`,
/// certifying ordinary double points (`Delta_node != 0`).
pub fn discover_affine_ordinary_nodes_and_singular_locus_cold(
    quintic_coeffs: &[u64; QUINTIC_MONOMIALS],
    tables: &FieldTables,
    ops: &mut OpCounter,
) -> (Vec<CertifiedOrdinaryNode>, Vec<[u64; 3]>) {
    let fp = &tables.fp;
    let p = fp.p;
    let xy_grid = quintic_coeffs_to_xy_grid(quintic_coeffs);
    let mut nodes = Vec::new();
    let mut singular_pts = Vec::new();

    for x in 0..p {
        let mut x_pow = [1u64; 6];
        for e in 1..=5 {
            x_pow[e] = fp.mul(x_pow[e - 1], x, ops);
        }
        let mut yc = [0u64; 6];
        for j in 0..=5 {
            let mut acc = 0u64;
            for i in 0..=(5 - j) {
                if xy_grid[i][j] != 0 {
                    acc = fp.add(acc, fp.mul(xy_grid[i][j], x_pow[i], ops), ops);
                }
            }
            yc[j] = acc;
        }
        let gy = Poly::from_slice(&yc);
        if gy.is_zero() {
            for y in 0..p {
                let pt = [x, y, 1];
                if quintic_gradient(quintic_coeffs, pt, fp, ops) == [0, 0, 0] {
                    singular_pts.push(pt);
                }
            }
            continue;
        }
        if gy.deg() < 2 {
            continue;
        }
        let dgy = gy.deriv(fp, ops);
        if dgy.is_zero() {
            continue;
        }
        let g = gy.gcd_monic(&dgy, fp, ops);
        if g.deg() == 0 || g.deg() > 3 {
            continue;
        }
        let cand_ys = all_distinct_fp_roots_deg_le3(tables, &g, ops);
        for y in cand_ys {
            let pt = [x, y, 1];
            if quintic_gradient(quintic_coeffs, pt, fp, ops) == [0, 0, 0] {
                singular_pts.push(pt);
                if let Some(node) = certify_shifted_ordinary_node(&xy_grid, x, y, fp, ops) {
                    nodes.push(node);
                }
            }
        }
    }
    (nodes, singular_pts)
}

pub fn discover_affine_ordinary_nodes_cold(
    quintic_coeffs: &[u64; QUINTIC_MONOMIALS],
    tables: &FieldTables,
    ops: &mut OpCounter,
) -> Vec<CertifiedOrdinaryNode> {
    discover_affine_ordinary_nodes_and_singular_locus_cold(quintic_coeffs, tables, ops).0
}

/// Cold `O(p log p)` Node-Pencil Cubic Fibration enumerating 100% of smooth affine `F_p`-rational
/// points of `D'_4 : G_5(x, y, 1) = 0` AND harvesting all Bezout-certified 3-point smooth lines
/// through `node` (`[P_1] + [P_2] + [P_3] - H_{node} = 0`) in a single sweep!
pub fn enumerate_smooth_points_and_node_lines_with_singular_set_cold(
    node: &CertifiedOrdinaryNode,
    singular_pts: &[[u64; 3]],
    tables: &FieldTables,
    ops: &mut OpCounter,
) -> (Vec<[u64; 3]>, Vec<[[u64; 3]; 3]>) {
    let fp = &tables.fp;
    let p = fp.p;
    let (xn, yn) = (node.pt[0], node.pt[1]);
    let mut smooth_pts: Vec<[u64; 3]> = Vec::with_capacity((p as usize) + 32);
    let mut node_triples: Vec<[[u64; 3]; 3]> = Vec::with_capacity((p as usize) / 4);

    for m in 0..p {
        let c2 = node.c_polys_in_m[0].eval(m, fp, ops);
        let c3 = node.c_polys_in_m[1].eval(m, fp, ops);
        let c4 = node.c_polys_in_m[2].eval(m, fp, ops);
        let c5 = node.c_polys_in_m[3].eval(m, fp, ops);
        let cubic = Poly::from_slice(&[c2, c3, c4, c5]);
        if cubic.is_zero() {
            continue;
        }
        let u_roots = all_distinct_fp_roots_deg_le3(tables, &cubic, ops);
        let mut line_smooth = Vec::with_capacity(3);
        for u in u_roots {
            if u == 0 {
                continue;
            }
            let x = fp.add(xn, u, ops);
            let y = fp.add(yn, fp.mul(m, u, ops), ops);
            let pt = [x, y, 1];
            if !singular_pts.contains(&pt) {
                smooth_pts.push(pt);
                line_smooth.push(pt);
            }
        }
        // Bezout 3-point certificate: non-tangent at node (`c2 != 0`), zero intersection at infinity
        // (`c5 != 0`), and 3 distinct smooth affine points!
        if c2 != 0 && c5 != 0 && line_smooth.len() == 3 {
            node_triples.push([line_smooth[0], line_smooth[1], line_smooth[2]]);
        }
    }

    // Vertical line `x = x_N` (`u = 0, v != 0`):
    if !node.vertical_cubic.is_zero() {
        let v_roots = all_distinct_fp_roots_deg_le3(tables, &node.vertical_cubic, ops);
        let mut vert_smooth = Vec::with_capacity(3);
        for v in v_roots {
            if v == 0 {
                continue;
            }
            let pt = [xn, fp.add(yn, v, ops), 1];
            if !singular_pts.contains(&pt) {
                smooth_pts.push(pt);
                vert_smooth.push(pt);
            }
        }
        if node.vertical_cubic.c[0] != 0 && node.vertical_cubic.c[3] != 0 && vert_smooth.len() == 3
        {
            node_triples.push([vert_smooth[0], vert_smooth[1], vert_smooth[2]]);
        }
    }

    smooth_pts.sort_unstable();
    smooth_pts.dedup();
    (smooth_pts, node_triples)
}

pub fn enumerate_smooth_points_and_node_lines_cold(
    quintic_coeffs: &[u64; QUINTIC_MONOMIALS],
    node: &CertifiedOrdinaryNode,
    tables: &FieldTables,
    ops: &mut OpCounter,
) -> (Vec<[u64; 3]>, Vec<[[u64; 3]; 3]>) {
    let (_, singular_pts) =
        discover_affine_ordinary_nodes_and_singular_locus_cold(quintic_coeffs, tables, ops);
    enumerate_smooth_points_and_node_lines_with_singular_set_cold(node, &singular_pts, tables, ops)
}

/// Harvest all Bezout-certified 3-point smooth lines (`0LP`, `1LP`, `2LP`) through a second
/// rational ordinary node `node` using `1` Montgomery batch inversion across smooth FB points!
pub fn harvest_second_node_pencil_lines(
    node: &CertifiedOrdinaryNode,
    smooth_fb: &[[u64; 3]],
    all_pt_lookup: &HashMap<[u64; 3], (bool, usize)>,
    tables: &FieldTables,
    ops: &mut OpCounter,
) -> Vec<[[u64; 3]; 3]> {
    let fp = &tables.fp;
    let p = fp.p;
    let (xn, yn) = (node.pt[0], node.pt[1]);
    let n_fb = smooth_fb.len();

    let mut b_idx = Vec::with_capacity(n_fb);
    let mut dxs = Vec::with_capacity(n_fb);
    for (i, pt) in smooth_fb.iter().enumerate() {
        if pt[0] != xn {
            b_idx.push(i);
            dxs.push(fp.sub(pt[0], xn, ops));
        }
    }
    if dxs.is_empty() {
        return Vec::new();
    }
    let mut inv_dxs = vec![0u64; dxs.len()];
    fp.batch_inv(&dxs, &mut inv_dxs, ops);

    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); p as usize];
    let mut active_m: Vec<u64> = Vec::new();
    for (k, &i) in b_idx.iter().enumerate() {
        let dy = fp.sub(smooth_fb[i][1], yn, ops);
        let m = fp.mul(dy, inv_dxs[k], ops);
        if buckets[m as usize].is_empty() {
            active_m.push(m);
        }
        buckets[m as usize].push(i);
    }

    // Batch-invert `C_5(1, m)` across all active non-tangent slopes with `1 <= hits <= 2`!
    let mut need_vieta_m = Vec::new();
    let mut c5_vals = Vec::new();
    let mut c4_vals = Vec::new();
    let mut c3_vals = Vec::new();
    let mut out = Vec::new();

    for &m in &active_m {
        let hits = &buckets[m as usize];
        let c2 = node.c_polys_in_m[0].eval(m, fp, ops);
        let c5 = node.c_polys_in_m[3].eval(m, fp, ops);
        if c2 == 0 || c5 == 0 {
            continue;
        }
        if hits.len() == 3 {
            let (p0, p1, p2) = (smooth_fb[hits[0]], smooth_fb[hits[1]], smooth_fb[hits[2]]);
            if p0[0] != p1[0] && p1[0] != p2[0] && p0[0] != p2[0] {
                out.push([p0, p1, p2]);
            }
        } else if hits.len() == 1 || hits.len() == 2 {
            if hits.len() == 2 && smooth_fb[hits[0]][0] == smooth_fb[hits[1]][0] {
                continue;
            }
            need_vieta_m.push(m);
            c5_vals.push(c5);
            c4_vals.push(node.c_polys_in_m[2].eval(m, fp, ops));
            c3_vals.push(node.c_polys_in_m[1].eval(m, fp, ops));
        }
    }

    if !c5_vals.is_empty() {
        let mut inv_c5 = vec![0u64; c5_vals.len()];
        fp.batch_inv(&c5_vals, &mut inv_c5, ops);
        for (idx, &m) in need_vieta_m.iter().enumerate() {
            let hits = &buckets[m as usize];
            let e1 = fp.neg(fp.mul(c4_vals[idx], inv_c5[idx], ops), ops);
            if hits.len() == 2 {
                let u1 = fp.sub(smooth_fb[hits[0]][0], xn, ops);
                let u2 = fp.sub(smooth_fb[hits[1]][0], xn, ops);
                let u3 = fp.sub(e1, fp.add(u1, u2, ops), ops);
                if u3 == 0 || u3 == u1 || u3 == u2 {
                    continue;
                }
                let p3 = [fp.add(xn, u3, ops), fp.add(yn, fp.mul(m, u3, ops), ops), 1];
                // Only take when p3 is an LP (`!(true, _)`), avoiding duplicate of 3-FB-hit case:
                if matches!(all_pt_lookup.get(&p3), Some(&(false, _))) {
                    out.push([smooth_fb[hits[0]], smooth_fb[hits[1]], p3]);
                }
            } else {
                let u1 = fp.sub(smooth_fb[hits[0]][0], xn, ops);
                let rem_sum = fp.sub(e1, u1, ops);
                let e2 = fp.mul(c3_vals[idx], inv_c5[idx], ops);
                let rem_prod = fp.sub(e2, fp.mul(u1, rem_sum, ops), ops);
                let neg_rem_sum = fp.neg(rem_sum, ops);
                let Some([u2, u3]) = split_monic_quadratic(tables, neg_rem_sum, rem_prod, ops)
                else {
                    continue;
                };
                if u2 == 0 || u3 == 0 || u2 == u3 || u2 == u1 || u3 == u1 {
                    continue;
                }
                let p2 = [fp.add(xn, u2, ops), fp.add(yn, fp.mul(m, u2, ops), ops), 1];
                let p3 = [fp.add(xn, u3, ops), fp.add(yn, fp.mul(m, u3, ops), ops), 1];
                if matches!(all_pt_lookup.get(&p2), Some(&(false, _)))
                    && matches!(all_pt_lookup.get(&p3), Some(&(false, _)))
                {
                    out.push([smooth_fb[hits[0]], p2, p3]);
                }
            }
        }
    }
    out
}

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

    for (i, row_i) in xy_grid.iter().enumerate() {
        let j = 5 - i;
        let a_ij = row_i[j];
        if a_ij == 0 {
            continue;
        }
        g5 = fp.add(g5, fp.mul(a_ij, m_pow[j], ops), ops);
        if j >= 1 {
            let term = fp.mul(
                a_ij,
                fp.mul((j as u64) % fp.p, fp.mul(m_pow[j - 1], c0, ops), ops),
                ops,
            );
            g4 = fp.add(g4, term, ops);
        }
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
/// quintic degree `d(4) = 5` (`p >= 31`) possessing `>= min_rational_nodes` (`1` or `2`)
/// certified `F_p`-rational ordinary double points!
pub fn build_certified_phi4_nodal_quintic_model(
    p: u64,
    seed: u64,
    min_rational_nodes: usize,
    setup_ops: &mut OpCounter,
) -> Result<Phi4QuinticModel, String> {
    if p < 31 {
        return Err("build_certified_phi4_nodal_quintic_model requires p >= 31".into());
    }
    let tables = FieldTables::build(p, setup_ops);
    let fp = &tables.fp;
    let mut rng = Rng64::new(seed ^ (p.wrapping_mul(0x5048_4934_5155_494E)));
    let mons4 = degree_d_exponents(4);
    let mons5 = degree_d_exponents(5);

    for _attempt in 0..768 {
        let a = 1 + rng.gen_range_u64(p - 1);
        let b = 1 + rng.gen_range_u64(p - 1);
        let Ok(cubic_j) = validate_nonspecial_depressed_cubic(p, a, b) else {
            continue;
        };

        let w1 = rng.gen_range_u64(p);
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
        let Ok(odd_curve) = Curve4::new_general_ordinary(p, &f9_c) else {
            continue;
        };

        let s1 = compute_s1_poly(&f10, a, b, fp, setup_ops);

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

        let nodes = discover_affine_ordinary_nodes_cold(&quintic_coeffs, &tables, setup_ops);
        if nodes.len() < min_rational_nodes {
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
            certified_rational_nodes: nodes.len(),
        });
    }
    Err(format!(
        "failed to construct certified Phi_4 nodal plane-quintic model at p = {p}"
    ))
}

impl Phi4QuinticModel {
    /// Frozen Round-2 `O(p^2)` grid-scan smooth affine point enumerator (kept for frozen baseline
    /// fidelity and exact point-set parity tests against `O(p log p)` node-fibration enumeration).
    pub fn smooth_affine_quintic_points_grid_op2(&self, ops: &mut OpCounter) -> Vec<[u64; 3]> {
        let fp = &self.odd_curve.fp;
        let p = self.p;
        let xy_grid = quintic_coeffs_to_xy_grid(&self.quintic_coeffs);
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
        pts.sort_unstable();
        pts
    }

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
pub struct PlanePencilSmoothnessProfile {
    pub p: u64,
    pub rational_nodes: usize,
    pub node_lines_tested: usize,
    pub node_lines_split_deg3: usize,
    pub node_split_rate: f64,
    pub pointed_lines_tested: usize,
    pub pointed_lines_split_deg4: usize,
    pub pointed_split_rate: f64,
    pub node_vs_pointed_yield_ratio: f64,
    pub node_vs_unpointed_1_over_120_ratio: f64,
}

/// Directly measure empirical residual splitting probabilities on `D'_4`:
/// - Node-Anchored pencil (`deg 5 -> deg 3` residual: theoretical `1 / 3! = 1 / 6 = 0.1667`), vs
/// - Pointed-Line smooth-anchor pencil (`deg 5 -> deg 4` residual: theoretical `1 / 4! = 1 / 24 = 0.0417`), vs
/// - Unpointed plane quintic baseline (`1 / 5! = 1 / 120 = 0.00833`).
pub fn profile_plane_quintic_pencil_smoothness(
    model: &Phi4QuinticModel,
) -> PlanePencilSmoothnessProfile {
    let mut ops = OpCounter::default();
    let tables = FieldTables::build(model.p, &mut ops);
    let fp = &tables.fp;
    let p = model.p;
    let nodes = discover_affine_ordinary_nodes_cold(&model.quintic_coeffs, &tables, &mut ops);
    assert!(!nodes.is_empty());

    let mut node_tested = 0usize;
    let mut node_split = 0usize;
    for node in &nodes {
        let (_, triples) = enumerate_smooth_points_and_node_lines_cold(
            &model.quintic_coeffs,
            node,
            &tables,
            &mut ops,
        );
        node_tested += p as usize;
        node_split += triples.len();
    }

    let (smooth_pts, _) = enumerate_smooth_points_and_node_lines_cold(
        &model.quintic_coeffs,
        &nodes[0],
        &tables,
        &mut ops,
    );
    let xy_grid = quintic_coeffs_to_xy_grid(&model.quintic_coeffs);
    let anchor_sample = smooth_pts.len().min(6);
    let mut pointed_tested = 0usize;
    let mut pointed_split = 0usize;

    for pa in smooth_pts.iter().take(anchor_sample) {
        let shift_pa = {
            let sx = Poly::from_slice(&[pa[0], 1]);
            let sy = Poly::from_slice(&[pa[1], 1]);
            let mut uy = [[0u64; 6]; 6];
            for j in 0..=5 {
                let mut px = [0u64; 6];
                for i in 0..=(5 - j) {
                    px[i] = xy_grid[i][j];
                }
                let pu = Poly::from_slice(&px[..=(5 - j)]).compose(&sx, fp, &mut ops);
                for a in 0..pu.n {
                    uy[a][j] = pu.c[a];
                }
            }
            let mut sg = [[0u64; 6]; 6];
            for a in 0..=5 {
                let mut py = [0u64; 6];
                py[..=(5 - a)].copy_from_slice(&uy[a][..=(5 - a)]);
                let pv = Poly::from_slice(&py[..=(5 - a)]).compose(&sy, fp, &mut ops);
                for b in 0..pv.n {
                    sg[a][b] = pv.c[b];
                }
            }
            sg
        };
        let mut c_m = [Poly::ZERO; 5];
        for d_tot in 1..=5 {
            let mut mc = [0u64; 6];
            for b in 0..=d_tot {
                mc[b] = shift_pa[d_tot - b][b];
            }
            c_m[d_tot - 1] = Poly::from_slice(&mc[..=d_tot]);
        }
        for m in 0..p {
            let c1 = c_m[0].eval(m, fp, &mut ops);
            let c5 = c_m[4].eval(m, fp, &mut ops);
            if c1 == 0 || c5 == 0 {
                continue;
            }
            pointed_tested += 1;
            let q4 = Poly::from_slice(&[
                c1,
                c_m[1].eval(m, fp, &mut ops),
                c_m[2].eval(m, fp, &mut ops),
                c_m[3].eval(m, fp, &mut ops),
                c5,
            ])
            .make_monic(fp, &mut ops);
            if let SplitOutcome::LinearRoots(rs) = split_ferrari_zero_cz(&tables, &q4, &mut ops) {
                if rs.len() == 4 && !rs.contains(&0) && rs.windows(2).all(|w| w[0] != w[1]) {
                    pointed_split += 1;
                }
            }
        }
    }

    let node_rate = (node_split as f64) / (node_tested.max(1) as f64);
    let pointed_rate = (pointed_split as f64) / (pointed_tested.max(1) as f64);
    PlanePencilSmoothnessProfile {
        p,
        rational_nodes: nodes.len(),
        node_lines_tested: node_tested,
        node_lines_split_deg3: node_split,
        node_split_rate: node_rate,
        pointed_lines_tested: pointed_tested,
        pointed_lines_split_deg4: pointed_split,
        pointed_split_rate: pointed_rate,
        node_vs_pointed_yield_ratio: node_rate / pointed_rate.max(1e-9),
        node_vs_unpointed_1_over_120_ratio: node_rate * 120.0,
    }
}

#[derive(Clone, Debug)]
pub struct Phi4QuinticSolveResult {
    pub d_hat: u128,
    pub verified: bool,
    pub cubic_j_invariant: u64,
    pub quartic_rank: usize,
    pub quintic_rank: usize,
    pub rational_nodes_used: usize,
    pub plane_fb_size: usize,
    pub plane_lp_pool: usize,
    pub fb_over_sqrt_r: f64,
    pub node_deg3_rels: usize,
    pub pointed_deg4_rels: usize,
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

/// `Frozen-R2-Phi4-PlaneQuintic-Diem2LP` baseline (exact Round-2 `O(p^2)` grid scan + Pointed-Line
/// Diem `2LP` + `5` pushforwards + Scalar Wiedemann).
pub fn solve_frozen_r2_phi4_quintic_diem_ic(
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

    let smooth_pts = model.smooth_affine_quintic_points_grid_op2(&mut setup_ops);
    if smooth_pts.len() < 16 {
        return None;
    }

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
            active_lp_ids: Vec::new(),
            eliminated_rules: Vec::new(),
        };
        return Some(Phi4QuinticSolveResult {
            d_hat: dh,
            verified: true,
            cubic_j_invariant: model.cubic_j_invariant,
            quartic_rank: model.quartic_rank,
            quintic_rank: model.quintic_rank,
            rational_nodes_used: 0,
            plane_fb_size: n_fb,
            plane_lp_pool: n_lp_pool,
            fb_over_sqrt_r: fb_ratio,
            node_deg3_rels: 0,
            pointed_deg4_rels: 0,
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

    let xy_grid = quintic_coeffs_to_xy_grid(&model.quintic_coeffs);
    let mr = ModR::new(r);
    let mut rels: Vec<Relation> = Vec::new();
    let mut dsu = LpGraphDsu::new();
    let mut line_rels_0lp = 0usize;
    let mut line_rels_1lp = 0usize;
    let mut line_rels_2lp = 0usize;

    rels.push(Relation {
        fb: vec![(0, 1)],
        lps: Vec::new(),
        alpha: 0,
        beta: 0,
    });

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
            if hits.len() < min_extra_hits || hits.len() > 4 || hits.iter().any(|&bi| bi < a_idx) {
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

    let pointed_deg4_rels = line_rels_0lp + line_rels_1lp + line_rels_2lp;
    let pushforward_transfers = run_phi4_pushforward_stage(
        model,
        &tables,
        d1,
        d2,
        r,
        seed,
        n_fb,
        col_off,
        5,
        32,
        &mut unified_pt_map,
        &mut rels,
        &mut dsu,
        &mut relation_ops,
    )?;

    let (compact_base_fb, mut rng) = compact_phi4_base_columns(n_fb, n_base_fb, &mut rels, seed)?;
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
        rational_nodes_used: 0,
        plane_fb_size: n_fb,
        plane_lp_pool: n_lp_pool,
        fb_over_sqrt_r: fb_ratio,
        node_deg3_rels: 0,
        pointed_deg4_rels,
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

/// **Lead R3-L3**: End-to-end coordinate-only Pure-IC HECDLP solver via:
/// - Cold `O(p)` ordinary node discovery (`gcd(g_x, g_x') != 1` + Hessian `Delta_node != 0`),
/// - Cold `O(p log p)` Node-Pencil Cubic Fibration smooth-point enumeration + Node-Anchored
///   (`deg 5 -> deg 3` residual, `20x` smoothness jump!) 3-point relation harvesting,
/// - Pointed-Line (`deg 5 -> deg 4` residual, `5x` jump) batch-inverted top-up,
/// - 3-transfer rank-3 `(2^4)`-correspondence pushforward, and
/// - `D_cap = 3` Bounded 2-Core + Lead R3-L4 Block Wiedemann (`b = 4`)!
pub fn solve_r3_l3_phi4_nodal_sieve_ic(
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

    // Cold O(p) algebraic singular-locus discovery + O(p log p) Node-Pencil Cubic Fibration!
    let (nodes, singular_pts) = discover_affine_ordinary_nodes_and_singular_locus_cold(
        &model.quintic_coeffs,
        &tables,
        &mut setup_ops,
    );
    if nodes.is_empty() {
        return None;
    }
    let (smooth_pts, node0_triples) = enumerate_smooth_points_and_node_lines_with_singular_set_cold(
        &nodes[0],
        &singular_pts,
        &tables,
        &mut setup_ops,
    );
    if smooth_pts.len() < 16 {
        return None;
    }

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
            active_lp_ids: Vec::new(),
            eliminated_rules: Vec::new(),
        };
        return Some(Phi4QuinticSolveResult {
            d_hat: dh,
            verified: true,
            cubic_j_invariant: model.cubic_j_invariant,
            quartic_rank: model.quartic_rank,
            quintic_rank: model.quintic_rank,
            rational_nodes_used: nodes.len(),
            plane_fb_size: n_fb,
            plane_lp_pool: n_lp_pool,
            fb_over_sqrt_r: fb_ratio,
            node_deg3_rels: 0,
            pointed_deg4_rels: 0,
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

    let k_nodes = nodes.len();
    let col_h = n_fb;
    let col_off = n_fb + 1 + k_nodes;
    let n_base_fb = n_fb + 2 + k_nodes;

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

    let mr = ModR::new(r);
    let mut rels: Vec<Relation> = Vec::new();
    let mut dsu = LpGraphDsu::new();
    let mut line_rels_0lp = 0usize;
    let mut line_rels_1lp = 0usize;
    let mut line_rels_2lp = 0usize;
    let mut node_deg3_rels = 0usize;
    let mut pointed_deg4_rels = 0usize;

    // Pin Albanese basepoint gauge (updated to first hit FB col after Stage 1):
    rels.push(Relation {
        fb: vec![(0, 1)],
        lps: Vec::new(),
        alpha: 0,
        beta: 0,
    });

    // Stage 1A: Node-Anchored (`deg 5 -> deg 3` residual, `20x` smoothness jump!) 3-point lines!
    let mut ingest_node_triple = |triple: [[u64; 3]; 3], node_idx: usize| {
        let col_hn = n_fb + 1 + node_idx;
        let mut fb_vec: Vec<(usize, u128)> = Vec::with_capacity(4);
        let mut raw_lps: Vec<(usize, i8)> = Vec::with_capacity(2);
        for pt in triple {
            match all_pt_lookup.get(&pt) {
                Some(&(true, col)) => fb_vec.push((col, 1)),
                Some(&(false, lp_id)) => raw_lps.push((lp_id, 1)),
                None => return,
            }
        }
        if raw_lps.len() > 2 {
            return;
        }
        fb_vec.push((col_hn, r - 1));
        fb_vec.sort_unstable_by_key(|&(c, _)| c);
        raw_lps.sort_unstable_by_key(|&(id, _)| id);
        if raw_lps.len() == 2 && raw_lps[0].0 == raw_lps[1].0 {
            return;
        }
        match raw_lps.len() {
            0 => line_rels_0lp += 1,
            1 => line_rels_1lp += 1,
            2 => line_rels_2lp += 1,
            _ => {}
        }
        node_deg3_rels += 1;
        dsu.add_relation_lps(&raw_lps);
        rels.push(Relation {
            fb: fb_vec,
            lps: raw_lps,
            alpha: 0,
            beta: 0,
        });
    };

    for triple in node0_triples {
        ingest_node_triple(triple, 0);
    }
    for (n_idx, extra_node) in nodes.iter().enumerate().skip(1) {
        let extra_triples = harvest_second_node_pencil_lines(
            extra_node,
            &smooth_pts[..n_fb],
            &all_pt_lookup,
            &tables,
            &mut relation_ops,
        );
        for triple in extra_triples {
            ingest_node_triple(triple, n_idx);
        }
    }

    // Stage 1B: Pointed-Line (`deg 5 -> deg 4` residual, `5x` jump) batch-inverted top-up until
    // `dsu.cycles >= n_fb + n_lp_pool + 20` (saturating the 20% LP pool in DSU so Stage 2 pushforward
    // hits on round 0!):
    let target_cycles = n_fb + n_lp_pool + 20;
    let xy_grid = quintic_coeffs_to_xy_grid(&model.quintic_coeffs);
    let min_extra_hits = if n_lp_pool == 0 { 4 } else { 2 };
    let mut slope_buckets: Vec<Vec<usize>> = vec![Vec::new(); p as usize];
    let mut active_slopes: Vec<u64> = Vec::new();

    for a_idx in 0..n_fb {
        if dsu.cycles >= target_cycles {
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

        // Collect candidate slopes and batch-invert `g5` across all `1LP/2LP` lines in ONE call!
        let mut cand_slopes = Vec::new();
        let mut cand_c0 = Vec::new();
        let mut cand_g5 = Vec::new();
        let mut cand_g4 = Vec::new();
        let mut cand_g3 = Vec::new();

        for &m in &active_slopes {
            let hits = &slope_buckets[m as usize];
            if hits.len() < min_extra_hits || hits.len() > 4 || hits.iter().any(|&bi| bi < a_idx) {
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
            if hits.len() == 4 {
                let mut fb_vec = Vec::with_capacity(6);
                fb_vec.push((a_idx, 1));
                for &bi in hits {
                    fb_vec.push((bi, 1));
                }
                fb_vec.push((col_h, r - 1));
                fb_vec.sort_unstable_by_key(|&(c, _)| c);
                line_rels_0lp += 1;
                pointed_deg4_rels += 1;
                dsu.add_relation_lps(&[]);
                rels.push(Relation {
                    fb: fb_vec,
                    lps: Vec::new(),
                    alpha: 0,
                    beta: 0,
                });
            } else {
                let c0 = fp.sub(ya, fp.mul(m, xa, &mut relation_ops), &mut relation_ops);
                let (g5, g4, g3) = line_quintic_top3(&xy_grid, m, c0, fp, &mut relation_ops);
                if g5 != 0 {
                    cand_slopes.push(m);
                    cand_c0.push(c0);
                    cand_g5.push(g5);
                    cand_g4.push(g4);
                    cand_g3.push(g3);
                }
            }
        }

        if !cand_g5.is_empty() {
            let mut inv_g5s = vec![0u64; cand_g5.len()];
            fp.batch_inv(&cand_g5, &mut inv_g5s, &mut relation_ops);
            for (idx, &m) in cand_slopes.iter().enumerate() {
                let hits = &slope_buckets[m as usize];
                let mut xs_hit = Vec::with_capacity(hits.len() + 1);
                xs_hit.push(xa);
                for &bi in hits {
                    xs_hit.push(smooth_pts[bi][0]);
                }
                let nl = 4 - hits.len();
                let inv_g5 = inv_g5s[idx];
                let c0 = cand_c0[idx];
                let e1 = fp.neg(
                    fp.mul(cand_g4[idx], inv_g5, &mut relation_ops),
                    &mut relation_ops,
                );
                let mut sum_known = 0u64;
                for &xh in &xs_hit {
                    sum_known = fp.add(sum_known, xh, &mut relation_ops);
                }
                let rem_sum = fp.sub(e1, sum_known, &mut relation_ops);

                let cof_xs: Vec<u64> = if nl == 1 {
                    vec![rem_sum]
                } else {
                    let e2 = fp.mul(cand_g3[idx], inv_g5, &mut relation_ops);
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

                let mut raw_lps = Vec::with_capacity(2);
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

                let mut fb_vec = Vec::with_capacity(hits.len() + 2);
                fb_vec.push((a_idx, 1));
                for &bi in hits {
                    fb_vec.push((bi, 1));
                }
                fb_vec.push((col_h, r - 1));
                fb_vec.sort_unstable_by_key(|&(c, _)| c);
                raw_lps.sort_unstable_by_key(|&(id, _)| id);

                match raw_lps.len() {
                    1 => line_rels_1lp += 1,
                    2 => line_rels_2lp += 1,
                    _ => {}
                }
                pointed_deg4_rels += 1;
                dsu.add_relation_lps(&raw_lps);
                rels.push(Relation {
                    fb: fb_vec,
                    lps: raw_lps,
                    alpha: 0,
                    beta: 0,
                });
            }
        }
    }

    // Stage 2: 4-transfer 8-lane rank-3 `(2^4)`-correspondence pushforward (`2` half0 + `2` half1):
    let pushforward_transfers = run_phi4_pushforward_stage(
        model,
        &tables,
        d1,
        d2,
        r,
        seed,
        n_fb,
        col_off,
        4,
        8,
        &mut unified_pt_map,
        &mut rels,
        &mut dsu,
        &mut relation_ops,
    )?;

    // Stage 3: Strip unused plane columns + Bounded-D_cap 2-core + Lead R3-L4 Block Wiedemann (b = 4)!
    let (compact_base_fb, mut rng) = compact_phi4_base_columns(n_fb, n_base_fb, &mut rels, seed)?;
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
    let (d_hat, _) = block_wiedemann_target_ratio_b4(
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
        rational_nodes_used: k_nodes,
        plane_fb_size: n_fb,
        plane_lp_pool: n_lp_pool,
        fb_over_sqrt_r: fb_ratio,
        node_deg3_rels,
        pointed_deg4_rels,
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

#[allow(clippy::too_many_arguments)]
fn run_phi4_pushforward_stage(
    model: &Phi4QuinticModel,
    tables: &FieldTables,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
    n_fb: usize,
    col_off: usize,
    target_transfers: usize,
    w_lanes: usize,
    unified_pt_map: &mut HashMap<[u64; 3], usize>,
    rels: &mut Vec<Relation>,
    dsu: &mut LpGraphDsu,
    relation_ops: &mut OpCounter,
) -> Option<usize> {
    let curve = &model.odd_curve;
    let mr = ModR::new(r);
    let half_lanes = (w_lanes / 2).max(2);
    let w_lanes = half_lanes * 2;
    let mut rng = Rng64::new(seed ^ 0x5048_4934_5741_4C4B);
    let mut alphas = vec![0u128; w_lanes];
    let mut betas = vec![0u128; w_lanes];
    let mut lanes = vec![Div4::IDENTITY; w_lanes];
    let mut next_lanes = vec![Div4::IDENTITY; w_lanes];
    let mut steps = vec![Div4::IDENTITY; w_lanes];
    let mut step_a = vec![0u128; w_lanes];
    let mut step_b = vec![0u128; w_lanes];

    let a0 = 1 + rng.gen_range_u128(r - 1);
    let b0 = 1 + rng.gen_range_u128(r - 1);
    let sa0 = 1 + rng.gen_range_u128(r - 1);
    let start0 = {
        let da = curve.scalar_mul(d1, a0, relation_ops);
        let db = curve.scalar_mul(d2, b0, relation_ops);
        curve.add(&da, &db, relation_ops)
    };
    let ustep0 = curve.scalar_mul(d1, sa0, relation_ops);
    lanes[0] = start0;
    alphas[0] = a0;
    betas[0] = b0;
    for lane in 1..half_lanes {
        lanes[lane] = curve.add(&lanes[lane - 1], &ustep0, relation_ops);
        alphas[lane] = mr.add(alphas[lane - 1], sa0, relation_ops);
        betas[lane] = b0;
    }
    let mut bstep0 = ustep0;
    let mut bsa0 = sa0;
    let lg_half = half_lanes.trailing_zeros();
    for _ in 0..lg_half {
        bstep0 = curve.double(&bstep0, relation_ops);
        bsa0 = mr.add(bsa0, bsa0, relation_ops);
    }
    for lane in 0..half_lanes {
        steps[lane] = bstep0;
        step_a[lane] = bsa0;
        step_b[lane] = 0;
    }

    let a1 = 1 + rng.gen_range_u128(r - 1);
    let b1 = 1 + rng.gen_range_u128(r - 1);
    let sb1 = 1 + rng.gen_range_u128(r - 1);
    let start1 = {
        let da = curve.scalar_mul(d1, a1, relation_ops);
        let db = curve.scalar_mul(d2, b1, relation_ops);
        curve.add(&da, &db, relation_ops)
    };
    let ustep1 = curve.scalar_mul(d2, sb1, relation_ops);
    lanes[half_lanes] = start1;
    alphas[half_lanes] = a1;
    betas[half_lanes] = b1;
    for lane in (half_lanes + 1)..w_lanes {
        lanes[lane] = curve.add(&lanes[lane - 1], &ustep1, relation_ops);
        alphas[lane] = a1;
        betas[lane] = mr.add(betas[lane - 1], sb1, relation_ops);
    }
    let mut bstep1 = ustep1;
    let mut bsb1 = sb1;
    for _ in 0..lg_half {
        bstep1 = curve.double(&bstep1, relation_ops);
        bsb1 = mr.add(bsb1, bsb1, relation_ops);
    }
    for lane in half_lanes..w_lanes {
        steps[lane] = bstep1;
        step_a[lane] = 0;
        step_b[lane] = bsb1;
    }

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
    let anchor_fb = fb_hit_in_lines.iter().position(|&b| b)?;
    rels[0].fb = vec![(anchor_fb, 1)];

    let need_half = 2usize;
    let mut pushforward_transfers = 0usize;
    let mut got_half0 = 0usize;
    let mut got_half1 = 0usize;
    for _round in 0..4096 {
        if pushforward_transfers >= target_transfers
            && got_half0 >= need_half
            && got_half1 >= need_half
        {
            break;
        }
        for lane in 0..w_lanes {
            if lane < half_lanes && got_half0 > need_half && got_half1 < need_half {
                continue;
            }
            if lane >= half_lanes && got_half1 > need_half && got_half0 < need_half {
                continue;
            }
            let Some(pts8) = model.pushforward_divisor_to_quintic(
                &lanes[lane],
                tables,
                unified_pt_map,
                relation_ops,
            ) else {
                continue;
            };
            let mut fb_map: HashMap<usize, u128> = HashMap::new();
            let mut lps_map: HashMap<usize, i8> = HashMap::new();
            for &uni_idx in &pts8 {
                if uni_idx < n_fb {
                    let e = fb_map.entry(uni_idx).or_insert(0);
                    *e = mr.add(*e, 1, relation_ops);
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
            let neg_alpha = mr.neg(alphas[lane], relation_ops);
            let neg_beta = mr.neg(betas[lane], relation_ops);
            rels.push(Relation {
                fb: fb_vec,
                lps,
                alpha: neg_alpha,
                beta: neg_beta,
            });
            pushforward_transfers += 1;
            if lane < half_lanes {
                got_half0 += 1;
            } else {
                got_half1 += 1;
            }
            if pushforward_transfers >= target_transfers
                && got_half0 >= need_half
                && got_half1 >= need_half
            {
                break;
            }
        }
        if pushforward_transfers >= target_transfers
            && got_half0 >= need_half
            && got_half1 >= need_half
        {
            break;
        }
        curve.add_batch_lanes(&lanes, &steps, &mut next_lanes, relation_ops);
        lanes.clone_from_slice(&next_lanes);
        for lane in 0..w_lanes {
            alphas[lane] = mr.add(alphas[lane], step_a[lane], relation_ops);
            betas[lane] = mr.add(betas[lane], step_b[lane], relation_ops);
        }
    }

    if pushforward_transfers < 3 {
        None
    } else {
        Some(pushforward_transfers)
    }
}

fn compact_phi4_base_columns(
    _n_fb: usize,
    n_base_fb: usize,
    rels: &mut [Relation],
    seed: u64,
) -> Option<(usize, Rng64)> {
    let mut col_used = vec![false; n_base_fb];
    for rel in rels.iter() {
        for &(c, w) in &rel.fb {
            if c < n_base_fb && w != 0 {
                col_used[c] = true;
            }
        }
    }
    let mut col_remap = vec![usize::MAX; n_base_fb];
    let mut compact_base_fb = 0usize;
    for c in 0..n_base_fb {
        if col_used[c] {
            col_remap[c] = compact_base_fb;
            compact_base_fb += 1;
        }
    }
    if compact_base_fb < 4 {
        return None;
    }
    for rel in rels.iter_mut() {
        for slot in &mut rel.fb {
            slot.0 = col_remap[slot.0];
        }
        rel.fb.sort_unstable_by_key(|&(c, _)| c);
    }
    Some((compact_base_fb, Rng64::new(seed ^ 0x5048_4934_4C41_3334)))
}

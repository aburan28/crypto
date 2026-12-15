//! **Lead R4-L2**: 2-Node + Multi-Anchor Cremona Conic Pencils (`deg 5 -> deg 3 -> deg 2`
//! Zero-Frobenius Pellet Splitting) on 2-Nodal Recillas-Smith Plane Quintics `Phi_4` (`D'_4`,
//! `d(4) = 5, delta = 2, j(h) != 0, 1728`) + **Zero-Walk (`0 JOPS`) Algebraic Riemann-Roch &
//! Recillas `(2^4)` Pushforward Target Descent** + Markowitz SGE (`R4-L3`) + CSR Delayed-Reduction
//! `b = 8 / b = 4` Block Wiedemann (`R4-L4`), benchmarked head-to-head against
//! **`Frozen-R3-Phi4-NodeAnchored-IC`** (`PR #7588`) across `p in {131, 181, 257, 509, 1031}`.
//!
//! ### Exact Cremona Conic Degree-Drop Identity (`deg 5 -> deg 3 -> deg 2`)
//! 1. Center a projective frame `M_a = [N_1 | N_2 | P_a] in GL_3(F_p)` at BOTH certified rational
//!    ordinary double points `(N_1, N_2)` and smooth FB anchor `P_a in B_plane`. In `U = M_a^{-1} X`,
//!    `deg_{U_0} tilde{G}_5 <= 3`, `deg_{U_1} tilde{G}_5 <= 3`, and `deg_{U_2} tilde{G}_5 <= 4`.
//! 2. Applying the standard Cremona quadratic involution `U = (Y_1 Y_2, Y_0 Y_2, Y_0 Y_1)` factors
//!    `tilde{G}_5 = Y_0^2 Y_1^2 Y_2 * C_a(Y_0, Y_1, Y_2)` where
//!    `C_a(Y) = sum tilde{g}_{i,j,k} Y_0^{3-i} Y_1^{3-j} Y_2^{4-k}` is a **zero-multiplication
//!    monomial permutation**!
//! 3. Straight lines through `Y(P_b)` on `C_a` pull back to the **2-Node + 2-FB-Point Conic Pencil**
//!    through `(N_1, N_2, P_a, P_b)` (`2*5 - 4 - 2 = deg 4`). Bucketing slopes across `P_c in B_plane`
//!    drops `1`-hit buckets to **`deg 3`** and `>= 2`-hit buckets (`N_1, N_2, P_a, P_b, P_{c_1}, P_{c_2}`)
//!    all the way to **`deg 2` Zero-Frobenius Pellet-Stickelberger quadratic splitting** (`1/2` split
//!    rate — `3x` higher than Round-3 single-node `1/6` and `60x` higher than unpointed `1/120`!),
//!    yielding `[P_a] + [P_b] + [Q_1] + [Q_2] + [Q_3] + [Q_4] - H_{N_1} - H_{N_2} = 0` in `Pic^0(tilde{D'_4})`!

use std::collections::{HashMap, HashSet};

use crate::block_wiedemann_b8::{
    block_wiedemann_sign_split_full_logs_mode, block_wiedemann_target_ratio_frozen_r3_b4,
    solve_sge_delayed_bw_full_logs, R4SgeBwStats, R5SignSplitBwMode,
};
use crate::curve::{validate_nonspecial_depressed_cubic, Curve4, Div4};
use crate::field::{jacobi_symbol_u64, FieldTables, Fp, ModR, OpCounter, Rng64};
use crate::odd_sieve_zerowalk::{build_deg5_riemann_roch_anchor, FactorBase, SlopeSieveScratch};
use crate::pellet_ntt_tree::split_pellet_addition_chain_monic;
use crate::poly::{
    all_distinct_fp_roots_deg_le3, interpolate_lagrange, split_monic_quadratic, Poly, SplitOutcome,
};
use crate::sge::{build_bounded_2core, Bounded2CoreSystem, LpGraphDsu, Relation};

pub const QUARTIC_MONOMIALS: usize = 15;
pub const QUINTIC_MONOMIALS: usize = 21;

/// Certified `F_p`-rational ordinary double point `N = [x_N, y_N, 1]` on `G_5(X_0, X_1, X_2) = 0`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CertifiedOrdinaryNode {
    pub pt: [u64; 3],
    pub tangent_cone_disc: u64,
    pub c_polys_in_m: [Poly; 4],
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

#[inline]
fn quintic_monomial_index(i: usize, j: usize) -> usize {
    // Prefix count for rows `0..i` in `for r in 0..=5 { for c in 0..=(5-r) }` is `i*(13 - i)/2`:
    (i * (13 - i)) / 2 + j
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
    let mut zs = [0u64; 5];
    let mut s1_vals = [0u64; 5];
    let neg_2a = fp.neg(fp.dbl(a, ops), ops);

    for z in 0..5u64 {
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
    eval_quintic(coeffs, pt, fp, ops) == 0 && quintic_gradient(coeffs, pt, fp, ops) != [0, 0, 0]
}

pub fn certify_shifted_ordinary_node(
    xy_grid: &[[u64; 6]; 6],
    xn: u64,
    yn: u64,
    fp: &Fp,
    ops: &mut OpCounter,
) -> Option<CertifiedOrdinaryNode> {
    let shift_x = Poly::from_slice(&[xn, 1]);
    let mut u_y_grid = [[0u64; 6]; 6];
    for j in 0..=5 {
        let mut px_c = [0u64; 6];
        for i in 0..=(5 - j) {
            px_c[i] = xy_grid[i][j];
        }
        let pu = Poly::from_slice(&px_c[..=(5 - j)]).compose(&shift_x, fp, ops);
        for a in 0..pu.n {
            u_y_grid[a][j] = pu.c[a];
        }
    }
    let shift_y = Poly::from_slice(&[yn, 1]);
    let mut sg = [[0u64; 6]; 6];
    for a in 0..=5 {
        let mut py_c = [0u64; 6];
        py_c[..=(5 - a)].copy_from_slice(&u_y_grid[a][..=(5 - a)]);
        let pv = Poly::from_slice(&py_c[..=(5 - a)]).compose(&shift_y, fp, ops);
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
        if c2 != 0 && c5 != 0 && line_smooth.len() == 3 {
            node_triples.push([line_smooth[0], line_smooth[1], line_smooth[2]]);
        }
    }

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

/// Evaluate the full degree-`<= 5` univariate restriction `C_a(x, c0 + m x, 1)` on `xy_grid`.
fn eval_line_quintic_full(
    xy_grid: &[[u64; 6]; 6],
    m: u64,
    c0: u64,
    fp: &Fp,
    ops: &mut OpCounter,
) -> Poly {
    let line_y = Poly::from_slice(&[c0, m]);
    let mut y_pows = [Poly::ZERO; 6];
    y_pows[0] = Poly::constant(1);
    for j in 1..=5 {
        y_pows[j] = y_pows[j - 1].mul(&line_y, fp, ops);
    }
    let mut acc_c = [0u64; 6];
    for (i, row_i) in xy_grid.iter().enumerate() {
        for (j, &a_ij) in row_i.iter().enumerate().take(6 - i) {
            if a_ij == 0 {
                continue;
            }
            let yp = &y_pows[j];
            for d in 0..yp.n {
                if yp.c[d] != 0 {
                    let term = fp.mul(a_ij, yp.c[d], ops);
                    acc_c[i + d] = fp.add(acc_c[i + d], term, ops);
                }
            }
        }
    }
    Poly::from_slice(&acc_c)
}

/// **Lead R4-L2 Projective Triangle + Cremona Quadratic Transform Frame `(N_1, N_2, P_a)`**:
/// Holds `M_a = [N_1 | N_2 | P_a] in GL_3(F_p)`, `M_a^{-1}`, and the zero-multiplication
/// monomial-permuted strict-transform quintic `C_a(y_x, y_y, 1)` (`ca_grid`).
#[derive(Clone, Debug)]
pub struct CremonaTwoNodeFrame {
    pub m_fwd: [[u64; 3]; 3],
    pub m_inv: [[u64; 3]; 3],
    pub ca_grid: [[u64; 6]; 6],
}

fn invert_3x3_mod_p(m: &[[u64; 3]; 3], fp: &Fp, ops: &mut OpCounter) -> Option<[[u64; 3]; 3]> {
    let c00 = fp.sub(
        fp.mul(m[1][1], m[2][2], ops),
        fp.mul(m[1][2], m[2][1], ops),
        ops,
    );
    let c01 = fp.sub(
        fp.mul(m[1][2], m[2][0], ops),
        fp.mul(m[1][0], m[2][2], ops),
        ops,
    );
    let c02 = fp.sub(
        fp.mul(m[1][0], m[2][1], ops),
        fp.mul(m[1][1], m[2][0], ops),
        ops,
    );

    let det = fp.add(
        fp.mul(m[0][0], c00, ops),
        fp.add(fp.mul(m[0][1], c01, ops), fp.mul(m[0][2], c02, ops), ops),
        ops,
    );
    if det == 0 {
        return None;
    }
    let inv_det = fp.inv(det, ops);

    let c10 = fp.sub(
        fp.mul(m[0][2], m[2][1], ops),
        fp.mul(m[0][1], m[2][2], ops),
        ops,
    );
    let c11 = fp.sub(
        fp.mul(m[0][0], m[2][2], ops),
        fp.mul(m[0][2], m[2][0], ops),
        ops,
    );
    let c12 = fp.sub(
        fp.mul(m[0][1], m[2][0], ops),
        fp.mul(m[0][0], m[2][1], ops),
        ops,
    );

    let c20 = fp.sub(
        fp.mul(m[0][1], m[1][2], ops),
        fp.mul(m[0][2], m[1][1], ops),
        ops,
    );
    let c21 = fp.sub(
        fp.mul(m[0][2], m[1][0], ops),
        fp.mul(m[0][0], m[1][2], ops),
        ops,
    );
    let c22 = fp.sub(
        fp.mul(m[0][0], m[1][1], ops),
        fp.mul(m[0][1], m[1][0], ops),
        ops,
    );

    Some([
        [
            fp.mul(c00, inv_det, ops),
            fp.mul(c10, inv_det, ops),
            fp.mul(c20, inv_det, ops),
        ],
        [
            fp.mul(c01, inv_det, ops),
            fp.mul(c11, inv_det, ops),
            fp.mul(c21, inv_det, ops),
        ],
        [
            fp.mul(c02, inv_det, ops),
            fp.mul(c12, inv_det, ops),
            fp.mul(c22, inv_det, ops),
        ],
    ])
}

/// Multiply homogeneous degree-`d1` and degree-`d2` ternary polynomials (`d1 + d2 <= 5`).
fn mul_homog_ternary(
    a: &[u64],
    d1: usize,
    b: &[u64],
    d2: usize,
    fp: &Fp,
    ops: &mut OpCounter,
) -> Vec<u64> {
    let d_out = d1 + d2;
    let n_out = (d_out + 1) * (d_out + 2) / 2;
    let mut out = vec![0u64; n_out];
    let mut idx1 = 0usize;
    for i1 in 0..=d1 {
        for j1 in 0..=(d1 - i1) {
            let va = a[idx1];
            idx1 += 1;
            if va == 0 {
                continue;
            }
            let mut idx2 = 0usize;
            for i2 in 0..=d2 {
                for j2 in 0..=(d2 - i2) {
                    let vb = b[idx2];
                    idx2 += 1;
                    if vb == 0 {
                        continue;
                    }
                    let io = i1 + i2;
                    let jo = j1 + j2;
                    let pos = ((io * (2 * d_out + 3 - io)) / 2) + jo;
                    out[pos] = fp.add(out[pos], fp.mul(va, vb, ops), ops);
                }
            }
        }
    }
    out
}

impl CremonaTwoNodeFrame {
    /// Build the exact Cremona quadratic-involution frame centered at `(N_1, N_2, P_a)`:
    /// substitutes `X = M_a U` into `G_5`, verifies the nodal vanishing `deg_{U_0} <= 3, deg_{U_1} <= 3,
    /// deg_{U_2} <= 4`, and applies the zero-multiplication Cremona monomial permutation
    /// `C_a(Y_0, Y_1, Y_2) = sum tilde{g}_{i,j,k} Y_0^{3-i} Y_1^{3-j} Y_2^{4-k}`!
    pub fn build(
        quintic_coeffs: &[u64; QUINTIC_MONOMIALS],
        n1: [u64; 3],
        n2: [u64; 3],
        pa: [u64; 3],
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> Option<Self> {
        let m_fwd = [
            [n1[0], n2[0], pa[0]],
            [n1[1], n2[1], pa[1]],
            [n1[2], n2[2], pa[2]],
        ];
        let m_inv = invert_3x3_mod_p(&m_fwd, fp, ops)?;

        // Powers `L_r^e` (`r in 0..3, e in 0..=5`) of linear forms `X_r = m_fwd[r][0] U_0 + m_fwd[r][1] U_1 + m_fwd[r][2] U_2`:
        let mut l_pows: Vec<Vec<Vec<u64>>> = vec![vec![Vec::new(); 6]; 3];
        for r in 0..3 {
            l_pows[r][0] = vec![1u64];
            // deg 1 order: (1,0,0), (0,1,0), (0,0,1) -> indices (i=0: j=0,1; i=1: j=0):
            // Wait: degree_d_exponents(1) order is (0,0,1), (0,1,0), (1,0,0)!
            l_pows[r][1] = vec![m_fwd[r][2], m_fwd[r][1], m_fwd[r][0]];
            for e in 2..=5 {
                l_pows[r][e] =
                    mul_homog_ternary(&l_pows[r][e - 1], e - 1, &l_pows[r][1], 1, fp, ops);
            }
        }

        let mut g_tilde = [0u64; QUINTIC_MONOMIALS];
        let mut idx = 0usize;
        for i in 0..=5 {
            for j in 0..=(5 - i) {
                let k = 5 - i - j;
                let c = quintic_coeffs[idx];
                idx += 1;
                if c == 0 {
                    continue;
                }
                let p01 = mul_homog_ternary(&l_pows[0][i], i, &l_pows[1][j], j, fp, ops);
                let p012 = mul_homog_ternary(&p01, i + j, &l_pows[2][k], k, fp, ops);
                for (m_idx, &val) in p012.iter().enumerate() {
                    if val != 0 {
                        g_tilde[m_idx] = fp.add(g_tilde[m_idx], fp.mul(c, val, ops), ops);
                    }
                }
            }
        }

        // Certify multi-node + anchor multiplicity drops (`deg_{U_0} <= 3, deg_{U_1} <= 3, deg_{U_2} <= 4`):
        let mut ca_grid = [[0u64; 6]; 6];
        let mut t_idx = 0usize;
        for i in 0..=5 {
            for j in 0..=(5 - i) {
                let k = 5 - i - j;
                let coeff = g_tilde[t_idx];
                t_idx += 1;
                if i > 3 || j > 3 || k > 4 {
                    if coeff != 0 {
                        return None;
                    }
                    continue;
                }
                // Zero-mul Cremona monomial permutation: Y_0^{3-i} Y_1^{3-j} Y_2^{4-k}:
                ca_grid[3 - i][3 - j] = coeff;
            }
        }
        // Reject reducible quintics containing the fundamental line N_1-N_2 (`U_2 == 0`, i.e., `k == 0`):
        if ca_grid[0][1] == 0 && ca_grid[1][0] == 0 {
            return None;
        }

        Some(Self {
            m_fwd,
            m_inv,
            ca_grid,
        })
    }

    #[inline]
    pub fn apply_inv_u(&self, pt: [u64; 3], fp: &Fp, ops: &mut OpCounter) -> [u64; 3] {
        let mut u = [0u64; 3];
        for r in 0..3 {
            let t0 = fp.mul(self.m_inv[r][0], pt[0], ops);
            let t1 = fp.mul(self.m_inv[r][1], pt[1], ops);
            let t2 = fp.mul(self.m_inv[r][2], pt[2], ops);
            u[r] = fp.add(t0, fp.add(t1, t2, ops), ops);
        }
        u
    }

    /// Map an affine Cremona intersection `(yx, yy)` (`yx != 0, yy != 0`) back to `[x, y, 1]` on `D'_4`
    /// via `U = [yy, yx, yx * yy]` and `X = M_a U`.
    #[inline]
    pub fn cremona_xy_to_plane_affine(
        &self,
        yx: u64,
        yy: u64,
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> Option<[u64; 3]> {
        if yx == 0 || yy == 0 {
            return None;
        }
        let u = [yy, yx, fp.mul(yx, yy, ops)];
        let mut x_proj = [0u64; 3];
        for r in 0..3 {
            let t0 = fp.mul(self.m_fwd[r][0], u[0], ops);
            let t1 = fp.mul(self.m_fwd[r][1], u[1], ops);
            let t2 = fp.mul(self.m_fwd[r][2], u[2], ops);
            x_proj[r] = fp.add(t0, fp.add(t1, t2, ops), ops);
        }
        if x_proj[2] == 0 {
            return None;
        }
        let inv_z = fp.inv(x_proj[2], ops);
        Some([
            fp.mul(x_proj[0], inv_z, ops),
            fp.mul(x_proj[1], inv_z, ops),
            1,
        ])
    }
}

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
    let _ = quintic_monomial_index(0, 0);

    for _attempt in 0..1024 {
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
            if plane_pts.len() >= 54 {
                break;
            }
        }
        if plane_pts.len() < 30 {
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

        let (nodes, singular_pts) = discover_affine_ordinary_nodes_and_singular_locus_cold(
            &quintic_coeffs,
            &tables,
            setup_ops,
        );
        // An irreducible geometric-genus-4 plane quintic D'_4 has arithmetic genus C(4,2) = 6,
        // hence at most 6 - 4 = 2 singular points (reject reducible degenerations):
        if nodes.len() < min_rational_nodes || nodes.len() > 2 || singular_pts.len() != nodes.len()
        {
            continue;
        }
        let min_triples = ((p as usize) / 14).max(4);
        let (smooth_chk, triples0_chk) =
            enumerate_smooth_points_and_node_lines_with_singular_set_cold(
                &nodes[0],
                &singular_pts,
                &tables,
                setup_ops,
            );
        if smooth_chk.len() < (p as usize) / 2 || triples0_chk.len() < min_triples {
            continue;
        }
        if nodes.len() >= 2 {
            let (smooth_chk1, triples1_chk) =
                enumerate_smooth_points_and_node_lines_with_singular_set_cold(
                    &nodes[1],
                    &singular_pts,
                    &tables,
                    setup_ops,
                );
            // Both nodes on an irreducible curve must enumerate the same smooth F_p locus and have >= min_triples lines:
            if smooth_chk1.len() != smooth_chk.len() || triples1_chk.len() < min_triples {
                continue;
            }
            let has_valid_cremona = smooth_chk.iter().take(12).any(|&pa| {
                CremonaTwoNodeFrame::build(
                    &quintic_coeffs,
                    nodes[0].pt,
                    nodes[1].pt,
                    pa,
                    fp,
                    setup_ops,
                )
                .is_some()
            });
            if !has_valid_cremona {
                continue;
            }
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
        "failed to construct certified Phi_4 2-nodal plane-quintic model at p = {p}"
    ))
}

impl Phi4QuinticModel {
    /// Push a single directed affine point `(x_odd, y_odd)` (`x_odd != 0`) on `C_4 : y^2 = f_9(x)`
    /// forward along the Recillas `(2, 1)` correspondence to its 2 smooth plane points `[Q_1, Q_2]`
    /// on `D'_4` (`0 JOPS`!).
    pub fn pushforward_single_odd_point(
        &self,
        x_odd: u64,
        y_odd: u64,
        inv_x_odd: u64,
        tables: &FieldTables,
        plane_pt_map: &HashMap<[u64; 3], usize>,
        ops: &mut OpCounter,
    ) -> Option<[usize; 2]> {
        if x_odd == 0 {
            return None;
        }
        let fp = &self.odd_curve.fp;
        let x_even = fp.add(self.u1, fp.mul(self.c1, inv_x_odd, ops), ops);
        let x_inv2 = fp.sqr(inv_x_odd, ops);
        let x_inv4 = fp.sqr(x_inv2, ops);
        let x_inv5 = fp.mul(x_inv4, inv_x_odd, ops);
        let y_even = fp.mul(fp.mul(self.c1, y_odd, ops), x_inv5, ops);

        let h_poly = Poly::from_slice(&[self.b, self.a, 0, 1]);
        let z = h_poly.eval(x_even, fp, ops);
        let s1_z = self.s1.eval(z, fp, ops);
        let y2 = fp.sqr(y_even, ops);
        let wx = self.w.eval(x_even, fp, ops);
        let two_y_wx = fp.dbl(fp.mul(y_even, wx, ops), ops);
        let delta = fp.add(fp.sub(s1_z, y2, ops), two_y_wx, ops);
        if jacobi_symbol_u64(delta, self.p) != 1 {
            return None;
        }
        let sd = u64::from(tables.sqrt[delta as usize]);
        let u_r1 = fp.add(y_even, sd, ops);
        let u_r2 = fp.sub(y_even, sd, ops);
        let pctx = Pi4FiberCtx {
            fp,
            a: self.a,
            b: self.b,
            w: &self.w,
            f10: &self.f10,
            s1: &self.s1,
        };
        let pt1 = eval_pi4_plane_point(z, u_r1, pctx, ops)?;
        let pt2 = eval_pi4_plane_point(z, u_r2, pctx, ops)?;
        if pt1 == pt2 {
            return None;
        }
        let &u_idx1 = plane_pt_map.get(&pt1)?;
        let &u_idx2 = plane_pt_map.get(&pt2)?;
        Some([u_idx1, u_idx2])
    }
}

/// Directed or hyperelliptically-conjugated Recillas-pushable affine point `(x_odd, y_odd)` on `C_4(F_p)`
/// with pre-certified plane fiber `[uni_idx_1, uni_idx_2]` on `D'_4(F_p)` and sign `sign in {+1, -1}`
/// (`Pi_*([P - inf_odd]) = sign * ([Q_1] + [Q_2] - C_pt)`).
#[derive(Clone, Copy, Debug)]
struct RecillasPushPoint {
    x_odd: u64,
    y_odd: u64,
    plane_pair: [usize; 2],
    sign: i8,
}

/// **Zero-Walk (`0 JOPS`!) Algebraic Recillas `(2^4)` Pushforward**:
/// Pre-enumerates all directed affine points `P = (x, y) in C_4(F_p)` (`x != 0`) whose Recillas
/// fiber `Pi_*(P) = {Q_1, Q_2}` lies inside the already-coupled plane graph (`dsu`), harvests `2`
/// homogeneous 6-point gauge relations pinning `col_pt_off = Pi_*(inf_odd)`, and pushes BOTH `D_1`
/// and `D_2` onto `Pic^0(tilde{D'_4})` via pure degree-4 / degree-5 Riemann-Roch polynomial pencils
/// with **ZERO Jacobian group operations (`0 JOPS`!)**!
#[allow(clippy::too_many_arguments)]
fn run_zero_walk_recillas_pushforward_stage(
    model: &Phi4QuinticModel,
    tables: &FieldTables,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    n_fb: usize,
    col_pt_off: usize,
    unified_pt_map: &mut HashMap<[u64; 3], usize>,
    rels: &mut Vec<Relation>,
    dsu: &mut LpGraphDsu,
    ops: &mut OpCounter,
) -> Option<(usize, usize)> {
    let jops_before = ops.jops;
    let curve = &model.odd_curve;
    let fp = &curve.fp;
    let p = model.p;
    let mr = ModR::new(r);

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
    unified_pt_map.retain(|_, &mut u_idx| {
        if u_idx < n_fb {
            fb_hit_in_lines[u_idx]
        } else {
            let lp_id = u_idx - n_fb;
            dsu.would_form_cycle(&[(lp_id, 1)])
        }
    });
    let anchor_fb = fb_hit_in_lines.iter().position(|&b| b)?;
    rels[0].fb = vec![(anchor_fb, 1)];

    // Enumerate directed Recillas-pushable points `S_Pi subset C_4(F_p)` (`0 JOPS`):
    let mut xs_cand = Vec::with_capacity((p as usize) / 2);
    let mut ys_abs_cand = Vec::with_capacity((p as usize) / 2);
    for x in 1..p {
        let y2 = curve.f.eval(x, fp, ops);
        let sq = tables.sqrt[y2 as usize];
        if sq != u32::MAX {
            xs_cand.push(x);
            ys_abs_cand.push(u64::from(sq));
        }
    }
    let mut inv_xs = vec![0u64; xs_cand.len()];
    fp.batch_inv(&xs_cand, &mut inv_xs, ops);

    let mut s_pi: Vec<RecillasPushPoint> = Vec::with_capacity(xs_cand.len() * 2);
    let mut s_pi_by_xy: HashMap<(u64, u64), ([usize; 2], i8)> =
        HashMap::with_capacity(xs_cand.len() * 2);
    for (k, &x) in xs_cand.iter().enumerate() {
        let ya = ys_abs_cand[k];
        let ix = inv_xs[k];
        let pos_opt = model.pushforward_single_odd_point(x, ya, ix, tables, unified_pt_map, ops);
        let yn = fp.neg(ya, ops);
        let neg_opt = if ya != 0 {
            model.pushforward_single_odd_point(x, yn, ix, tables, unified_pt_map, ops)
        } else {
            None
        };
        if let Some(p_pos) = pos_opt {
            s_pi.push(RecillasPushPoint {
                x_odd: x,
                y_odd: ya,
                plane_pair: p_pos,
                sign: 1,
            });
            s_pi_by_xy.insert((x, ya), (p_pos, 1));
            if ya != 0 {
                if let Some(p_neg) = neg_opt {
                    s_pi.push(RecillasPushPoint {
                        x_odd: x,
                        y_odd: yn,
                        plane_pair: p_neg,
                        sign: 1,
                    });
                    s_pi_by_xy.insert((x, yn), (p_neg, 1));
                } else {
                    // Hyperelliptic conjugation: [(-P) - inf_odd] = -[P - inf_odd] => Pi_*(-P) = -([Q_1] + [Q_2] - C_pt)!
                    s_pi.push(RecillasPushPoint {
                        x_odd: x,
                        y_odd: yn,
                        plane_pair: p_pos,
                        sign: -1,
                    });
                    s_pi_by_xy.insert((x, yn), (p_pos, -1));
                }
            }
        } else if let Some(p_neg) = neg_opt {
            s_pi.push(RecillasPushPoint {
                x_odd: x,
                y_odd: yn,
                plane_pair: p_neg,
                sign: 1,
            });
            s_pi_by_xy.insert((x, yn), (p_neg, 1));
            s_pi.push(RecillasPushPoint {
                x_odd: x,
                y_odd: ya,
                plane_pair: p_neg,
                sign: -1,
            });
            s_pi_by_xy.insert((x, ya), (p_neg, -1));
        }
    }
    if s_pi.len() < 10 {
        return None;
    }

    // Build a helper `FactorBase` view over distinct-`x` `+1`-signed points of `s_pi` for `build_deg5_riemann_roch_anchor`:
    let mut anchor_fb_xs = Vec::new();
    let mut anchor_fb_ys = Vec::new();
    let mut anchor_pairs: Vec<([usize; 2], i8)> = Vec::new();
    let mut seen_ax = vec![false; p as usize];
    for pt in &s_pi {
        if pt.sign == 1 && !seen_ax[pt.x_odd as usize] {
            seen_ax[pt.x_odd as usize] = true;
            anchor_fb_xs.push(pt.x_odd);
            anchor_fb_ys.push(pt.y_odd);
            anchor_pairs.push((pt.plane_pair, pt.sign));
        }
    }
    if anchor_fb_xs.len() < 6 {
        return None;
    }
    let anchor_odd_fb = FactorBase {
        xs: anchor_fb_xs,
        ys: anchor_fb_ys,
        divs: Vec::new(),
        x_to_col: Vec::new(),
        inv_dx: Vec::new(),
    };

    let mut scratch = SlopeSieveScratch::new(p);
    let mut seen_wt: HashSet<[u64; 6]> = HashSet::new();

    // Helper: emit a pushforward relation from `k_pts` signed points in `S_Pi` (`signed_pairs`)
    // satisfying `alpha * D_1 + beta * D_2 + sum_{m=1}^{k_pts} s_m * ([Q_{m,1}] + [Q_{m,2}] - C_pt) = 0`!
    // Every `lp_id` in `unified_pt_map` is ALREADY certified connected to `ROOT` in `dsu` by `unified_pt_map.retain`.
    let emit_push_relation = |signed_pairs: &[([usize; 2], i8)],
                              require_nonzero_pt_gauge: bool,
                              alpha_mod: u128,
                              beta_mod: u128,
                              rels: &mut Vec<Relation>,
                              ops: &mut OpCounter|
     -> bool {
        let mut fb_map: HashMap<usize, u128> = HashMap::new();
        let mut lps_map: HashMap<usize, i8> = HashMap::new();
        let mut sum_signs: i64 = 0;
        for &([u1, u2], sgn) in signed_pairs {
            sum_signs += i64::from(sgn);
            let w_fb = if sgn >= 0 { 1u128 } else { mr.r - 1 };
            for u_idx in [u1, u2] {
                if u_idx < n_fb {
                    let e = fb_map.entry(u_idx).or_insert(0);
                    *e = mr.add(*e, w_fb, ops);
                } else {
                    let lp_id = u_idx - n_fb;
                    *lps_map.entry(lp_id).or_insert(0) += sgn;
                }
            }
        }
        if require_nonzero_pt_gauge && sum_signs == 0 {
            return false;
        }
        let mut lps: Vec<(usize, i8)> = lps_map.into_iter().filter(|&(_, s)| s != 0).collect();
        lps.sort_unstable_by_key(|&(id, _)| id);

        if sum_signs != 0 {
            let gauge_w = if sum_signs > 0 {
                mr.neg((sum_signs as u128) % mr.r, ops)
            } else {
                (sum_signs.unsigned_abs() as u128) % mr.r
            };
            if gauge_w != 0 {
                fb_map.insert(col_pt_off, gauge_w);
            }
        }
        let mut fb_vec: Vec<(usize, u128)> = fb_map.into_iter().filter(|&(_, w)| w != 0).collect();
        fb_vec.sort_unstable_by_key(|&(c, _)| c);
        if fb_vec.is_empty() && lps.is_empty() && alpha_mod == 0 && beta_mod == 0 {
            return false;
        }
        rels.push(Relation {
            fb: fb_vec,
            lps,
            alpha: alpha_mod,
            beta: beta_mod,
        });
        true
    };

    // Helper: sieve degree-4 or degree-5 `(u_p, v_p)` over `s_pi` (`0 JOPS`!) until `need_cnt` pushforwards land:
    let mut sieve_poly_over_s_pi = |u_p: &Poly,
                                    v_p: &Poly,
                                    anchor_plane_pairs: &[([usize; 2], i8)],
                                    require_nonzero_pt_gauge: bool,
                                    alpha_mod: u128,
                                    beta_mod: u128,
                                    need_cnt: usize,
                                    rels: &mut Vec<Relation>,
                                    ops: &mut OpCounter|
     -> usize {
        let du = u_p.deg();
        let mut active_idx = Vec::with_capacity(s_pi.len());
        let mut u_vals = Vec::with_capacity(s_pi.len());
        let mut v_vals = Vec::with_capacity(s_pi.len());
        for (idx, pt) in s_pi.iter().enumerate() {
            let uv = u_p.eval(pt.x_odd, fp, ops);
            if uv == 0 {
                continue;
            }
            active_idx.push(idx);
            u_vals.push(uv);
            v_vals.push(v_p.eval(pt.x_odd, fp, ops));
        }
        if active_idx.len() < 3 {
            return 0;
        }
        let mut inv_u = vec![0u64; u_vals.len()];
        fp.batch_inv(&u_vals, &mut inv_u, ops);

        scratch.next_line();
        for (k, &s_idx) in active_idx.iter().enumerate() {
            let t = fp.mul(fp.sub(s_pi[s_idx].y_odd, v_vals[k], ops), inv_u[k], ops);
            if du == 4 || t != 0 {
                scratch.record_hit(t, s_idx);
            }
        }
        let mut hot = scratch.hot_bins.clone();
        hot.sort_unstable_by_key(|&t| std::cmp::Reverse(scratch.counts[t as usize]));

        let mut got = 0usize;
        for t in hot {
            let ti = t as usize;
            let cnt = (scratch.counts[ti] as usize).min(6);
            let hit_slice = scratch.hits[ti];
            let wt = v_p.add(&u_p.scale(t, fp, ops), fp, ops);
            let key_wt = [wt.c[0], wt.c[1], wt.c[2], wt.c[3], wt.c[4], wt.c[5]];
            if seen_wt.contains(&key_wt) {
                continue;
            }
            let (raw_q, rem_chk) = curve.f.sub(&wt.sqr(fp, ops), fp, ops).divrem(u_p, fp, ops);
            if !rem_chk.is_zero() || raw_q.deg() != 5 {
                continue;
            }
            let mut rem_poly = raw_q.make_monic(fp, ops);
            let mut roots_x = Vec::with_capacity(5);
            let mut tried_xh: Vec<u64> = Vec::with_capacity(cnt);
            for &s_idx_u16 in &hit_slice[..cnt] {
                let xh = s_pi[s_idx_u16 as usize].x_odd;
                if tried_xh.contains(&xh) {
                    continue;
                }
                tried_xh.push(xh);
                let lin = Poly::x_minus(xh, fp, ops);
                while rem_poly.deg() >= 1 && rem_poly.eval(xh, fp, ops) == 0 {
                    rem_poly = rem_poly.div_exact(&lin, fp, ops);
                    roots_x.push(xh);
                }
            }
            match rem_poly.deg() {
                0 => {}
                1 => roots_x.push(fp.neg(rem_poly.c[0], ops)),
                2 => {
                    let b1 = rem_poly.c[1];
                    let b0 = rem_poly.c[0];
                    let disc = fp.sub(fp.sqr(b1, ops), fp.dbl(fp.dbl(b0, ops), ops), ops);
                    if jacobi_symbol_u64(disc, p) != 1 {
                        continue;
                    }
                    let Some([r1, r2]) = split_monic_quadratic(tables, b1, b0, ops) else {
                        continue;
                    };
                    roots_x.push(r1);
                    roots_x.push(r2);
                }
                _ => continue,
            }
            if roots_x.len() != 5 {
                continue;
            }

            let mut all_pairs: Vec<([usize; 2], i8)> =
                Vec::with_capacity(anchor_plane_pairs.len() + 5);
            all_pairs.extend_from_slice(anchor_plane_pairs);
            let mut all_in_s_pi = true;
            for &zx in &roots_x {
                let wz = wt.eval(zx, fp, ops);
                if let Some(&spair) = s_pi_by_xy.get(&(zx, wz)) {
                    all_pairs.push(spair);
                } else {
                    all_in_s_pi = false;
                    break;
                }
            }
            if !all_in_s_pi {
                continue;
            }
            if emit_push_relation(
                &all_pairs,
                require_nonzero_pt_gauge,
                alpha_mod,
                beta_mod,
                rels,
                ops,
            ) {
                seen_wt.insert(key_wt);
                got += 1;
                if got >= need_cnt {
                    break;
                }
            }
        }
        got
    };

    // 1. Harvest 2 homogeneous (`alpha = 0, beta = 0`) 10-point Recillas relations pinning `col_pt_off = Pi_*(inf_odd)`!
    let mut hom_pushed = 0usize;
    let n_anch = anchor_odd_fb.len();
    for start in 0..n_anch {
        if hom_pushed >= 2 {
            break;
        }
        let mut xs5 = [0u64; 5];
        let mut ys5 = [0u64; 5];
        let mut pairs5 = [([0usize; 2], 1i8); 5];
        for k in 0..5 {
            let idx = (start + k * 3) % n_anch;
            xs5[k] = anchor_odd_fb.xs[idx];
            ys5[k] = anchor_odd_fb.ys[idx];
            pairs5[k] = anchor_pairs[idx];
        }
        let mut ok = true;
        for a in 0..5 {
            for b in (a + 1)..5 {
                if xs5[a] == xs5[b] {
                    ok = false;
                }
            }
        }
        if !ok {
            continue;
        }
        let (u5, v5) = interpolate_lagrange(&xs5, &ys5, fp, ops);
        hom_pushed +=
            sieve_poly_over_s_pi(&u5, &v5, &pairs5, true, 0, 0, 2 - hom_pushed, rels, ops);
    }
    if hom_pushed == 0 {
        return None;
    }

    // 2. Push `D_1` (`alpha = 1, beta = 0`) and `D_2` (`alpha = 0, beta = 1`) with ZERO group walks (`0 JOPS`!):
    let mut push_one_divisor = |div: &Div4,
                                alpha_mod: u128,
                                beta_mod: u128,
                                rels: &mut Vec<Relation>,
                                ops: &mut OpCounter|
     -> usize {
        let (u_d, v_d) = curve.unpack(div);
        let d = u_d.deg();
        let mut got = 0usize;

        if let SplitOutcome::LinearRoots(roots) =
            split_pellet_addition_chain_monic(tables, &u_d, None, false, ops)
        {
            if roots.len() == d && roots.windows(2).all(|w| w[0] != w[1]) {
                let mut pairs = Vec::with_capacity(d);
                let mut all_ok = true;
                for &xr in &roots {
                    let yr = v_d.eval(xr, fp, ops);
                    if let Some(&spair) = s_pi_by_xy.get(&(xr, yr)) {
                        pairs.push(spair);
                    } else {
                        all_ok = false;
                        break;
                    }
                }
                if all_ok {
                    let neg_a = mr.neg(alpha_mod, ops);
                    let neg_b = mr.neg(beta_mod, ops);
                    if emit_push_relation(&pairs, false, neg_a, neg_b, rels, ops) {
                        got += 1;
                    }
                }
            }
        }

        if got < 2 && d == 4 {
            got += sieve_poly_over_s_pi(
                &u_d,
                &v_d,
                &[],
                false,
                alpha_mod,
                beta_mod,
                2 - got,
                rels,
                ops,
            );
        }

        let pad_k = 5 - d;
        for trial in 0..(n_anch * 2) {
            if got >= 2 {
                break;
            }
            let mut anchors: Vec<(usize, i8)> = Vec::with_capacity(pad_k);
            let mut anchor_p: Vec<([usize; 2], i8)> = Vec::with_capacity(pad_k);
            let mut cur_c = (trial / 2) % n_anch;
            let first_sign: i8 = if (trial & 1) == 0 || anchor_odd_fb.ys[cur_c] == 0 {
                1
            } else {
                -1
            };
            let mut guard = 0usize;
            while anchors.len() < pad_k && guard < n_anch {
                let xc = anchor_odd_fb.xs[cur_c];
                if u_d.eval(xc, fp, ops) != 0 && anchors.iter().all(|&(ac, _)| ac != cur_c) {
                    let s_use = if anchors.is_empty() { first_sign } else { 1 };
                    let yc_signed = if s_use > 0 {
                        anchor_odd_fb.ys[cur_c]
                    } else {
                        fp.neg(anchor_odd_fb.ys[cur_c], ops)
                    };
                    if let Some(&spair) = s_pi_by_xy.get(&(xc, yc_signed)) {
                        anchors.push((cur_c, s_use));
                        anchor_p.push(spair);
                    }
                }
                cur_c = (cur_c + 5) % n_anch;
                guard += 1;
            }
            if anchors.len() != pad_k {
                continue;
            }
            let Some((u5, v5)) =
                build_deg5_riemann_roch_anchor(curve, &anchor_odd_fb, &u_d, &v_d, &anchors, ops)
            else {
                continue;
            };
            got += sieve_poly_over_s_pi(
                &u5,
                &v5,
                &anchor_p,
                false,
                alpha_mod,
                beta_mod,
                2 - got,
                rels,
                ops,
            );
        }

        // 2-anchor degree-6 Riemann-Roch sections `div(y - V_6(x))` (`0 JOPS`!) when `d == 4 && got < 2`:
        if d == 4 && got < 2 {
            for c1 in 0..n_anch {
                if got >= 2 {
                    break;
                }
                let x1 = anchor_odd_fb.xs[c1];
                let u_at_x1 = u_d.eval(x1, fp, ops);
                if u_at_x1 == 0 {
                    continue;
                }
                let inv_u1 = fp.inv(u_at_x1, ops);
                let v_at_x1 = v_d.eval(x1, fp, ops);
                let lin1 = Poly::x_minus(x1, fp, ops);
                let u5_1 = u_d.mul(&lin1, fp, ops);
                let y1 = anchor_odd_fb.ys[c1];
                let lam1 = fp.mul(fp.sub(y1, v_at_x1, ops), inv_u1, ops);
                let v5_1 = v_d.add(&u_d.scale(lam1, fp, ops), fp, ops);
                let sp1 = anchor_pairs[c1];

                for c2 in (c1 + 1)..n_anch {
                    if got >= 2 {
                        break;
                    }
                    let x2 = anchor_odd_fb.xs[c2];
                    let u5_at_x2 = u5_1.eval(x2, fp, ops);
                    if u5_at_x2 == 0 {
                        continue;
                    }
                    let inv_u5_2 = fp.inv(u5_at_x2, ops);
                    let v5_at_x2 = v5_1.eval(x2, fp, ops);
                    let lin2 = Poly::x_minus(x2, fp, ops);
                    let u6 = u5_1.mul(&lin2, fp, ops);
                    let y2 = anchor_odd_fb.ys[c2];
                    let lam2 = fp.mul(fp.sub(y2, v5_at_x2, ops), inv_u5_2, ops);
                    let v6 = v5_1.add(&u5_1.scale(lam2, fp, ops), fp, ops);
                    let sp2 = anchor_pairs[c2];

                    let (q_raw, rem_chk) =
                        curve.f.sub(&v6.sqr(fp, ops), fp, ops).divrem(&u6, fp, ops);
                    if !rem_chk.is_zero() || q_raw.is_zero() || q_raw.deg() > 4 {
                        continue;
                    }
                    let u_prime = q_raw.make_monic(fp, ops);
                    let d_p = u_prime.deg();
                    let w_prime = if d_p == 0 {
                        Poly::ZERO
                    } else {
                        v6.rem(&u_prime, fp, ops)
                    };
                    if let SplitOutcome::LinearRoots(roots) =
                        split_pellet_addition_chain_monic(tables, &u_prime, None, false, ops)
                    {
                        if roots.len() == d_p && roots.windows(2).all(|w| w[0] != w[1]) {
                            let mut all_pairs = Vec::with_capacity(2 + d_p);
                            all_pairs.push(sp1);
                            all_pairs.push(sp2);
                            let mut all_ok = true;
                            for &zr in &roots {
                                let yz = w_prime.eval(zr, fp, ops);
                                if let Some(&spair) = s_pi_by_xy.get(&(zr, yz)) {
                                    all_pairs.push(spair);
                                } else {
                                    all_ok = false;
                                    break;
                                }
                            }
                            if all_ok
                                && emit_push_relation(
                                    &all_pairs, false, alpha_mod, beta_mod, rels, ops,
                                )
                            {
                                got += 1;
                            }
                        }
                    }
                }
            }
        }
        got
    };

    let got_d1 = push_one_divisor(d1, 1, 0, rels, ops);
    let got_d2 = push_one_divisor(d2, 0, 1, rels, ops);
    assert_eq!(
        ops.jops, jops_before,
        "Phi_4 Recillas pushforward must use 0 JOPS"
    );
    if got_d1 == 0 || got_d2 == 0 {
        return None;
    }
    Some((hom_pushed, got_d1 + got_d2))
}

#[derive(Clone, Debug)]
pub struct CremonaSmoothnessProfile {
    pub p: u64,
    pub rational_nodes: usize,
    pub single_node_deg3_tested: usize,
    pub single_node_deg3_split: usize,
    pub single_node_deg3_rate: f64,
    pub cremona_2node_deg2_tested: usize,
    pub cremona_2node_deg2_split: usize,
    pub cremona_2node_deg2_rate: f64,
    pub deg2_vs_single_node_yield_ratio: f64,
    pub deg2_vs_unpointed_1_over_120_ratio: f64,
}

/// Empirically measure the Brill-Noether degree-drop yield jump on `D'_4`:
/// - Round-3 Single-Node lines (`deg 5 -> deg 3`, theoretical `1 / 3! = 16.67%`), vs
/// - **Lead R4-L2** 2-Node + 4-Anchor Cremona Conics (`deg 5 -> deg 2` Zero-Frobenius Pellet,
///   theoretical `1 / 2! = 50.0%` — `3.0x` over Round 3 and `60x` over unpointed `1/120`!).
pub fn profile_cremona_2node_conic_smoothness(
    model: &Phi4QuinticModel,
) -> Option<CremonaSmoothnessProfile> {
    let mut ops = OpCounter::default();
    let tables = FieldTables::build(model.p, &mut ops);
    let fp = &tables.fp;
    let p = model.p;
    let (nodes, singular_pts) = discover_affine_ordinary_nodes_and_singular_locus_cold(
        &model.quintic_coeffs,
        &tables,
        &mut ops,
    );
    if nodes.len() < 2 {
        return None;
    }

    let (smooth_pts, triples0) = enumerate_smooth_points_and_node_lines_with_singular_set_cold(
        &nodes[0],
        &singular_pts,
        &tables,
        &mut ops,
    );
    let single_tested = p as usize;
    let single_split = triples0.len();

    // Sample Cremona frames `(N_1, N_2, P_a)` and test random monic quadratic cofactors / 2-hit buckets:
    let mut deg2_tested = 0usize;
    let mut deg2_split = 0usize;
    let n_sample = smooth_pts.len().min(24);
    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); p as usize];
    let mut active_t: Vec<u64> = Vec::new();

    for a_idx in 0..n_sample.min(8) {
        let Some(frame) = CremonaTwoNodeFrame::build(
            &model.quintic_coeffs,
            nodes[0].pt,
            nodes[1].pt,
            smooth_pts[a_idx],
            fp,
            &mut ops,
        ) else {
            continue;
        };
        let mut crem_pts: Vec<(usize, u64, u64)> = Vec::new();
        for (idx, &pt) in smooth_pts.iter().enumerate() {
            if idx == a_idx {
                continue;
            }
            let u = frame.apply_inv_u(pt, fp, &mut ops);
            if u[0] == 0 || u[1] == 0 || u[2] == 0 {
                continue;
            }
            let iu0 = fp.inv(u[0], &mut ops);
            let iu1 = fp.inv(u[1], &mut ops);
            crem_pts.push((
                idx,
                fp.mul(u[2], iu0, &mut ops),
                fp.mul(u[2], iu1, &mut ops),
            ));
        }

        for b_pos in 0..crem_pts.len().min(18) {
            let (_, yxb, yyb) = crem_pts[b_pos];
            for t in active_t.drain(..) {
                buckets[t as usize].clear();
            }
            for (c_pos, &(_, yxc, yyc)) in crem_pts.iter().enumerate().skip(b_pos + 1) {
                if yxc == yxb {
                    continue;
                }
                let t = fp.mul(
                    fp.sub(yyc, yyb, &mut ops),
                    fp.inv(fp.sub(yxc, yxb, &mut ops), &mut ops),
                    &mut ops,
                );
                if buckets[t as usize].is_empty() {
                    active_t.push(t);
                }
                buckets[t as usize].push(c_pos);
            }
            for &t in &active_t {
                let hits = &buckets[t as usize];
                if hits.len() < 2 {
                    continue;
                }
                let (_, yx1, _) = crem_pts[hits[0]];
                let (_, yx2, _) = crem_pts[hits[1]];
                if yx1 == yx2 {
                    continue;
                }
                let c0 = fp.sub(yyb, fp.mul(t, yxb, &mut ops), &mut ops);
                let (g5, g4, g3) = line_quintic_top3(&frame.ca_grid, t, c0, fp, &mut ops);
                if g5 == 0 {
                    continue;
                }
                let inv_g5 = fp.inv(g5, &mut ops);
                let e1 = fp.neg(fp.mul(g4, inv_g5, &mut ops), &mut ops);
                let e2 = fp.mul(g3, inv_g5, &mut ops);
                let known = [yxb, yx1, yx2];
                let sum_k = fp.add(known[0], fp.add(known[1], known[2], &mut ops), &mut ops);
                let rem_sum = fp.sub(e1, sum_k, &mut ops);
                let e2_k = fp.add(
                    fp.mul(known[0], known[1], &mut ops),
                    fp.mul(fp.add(known[0], known[1], &mut ops), known[2], &mut ops),
                    &mut ops,
                );
                let rem_prod = fp.sub(
                    fp.sub(e2, e2_k, &mut ops),
                    fp.mul(sum_k, rem_sum, &mut ops),
                    &mut ops,
                );
                let disc = fp.sub(
                    fp.sqr(rem_sum, &mut ops),
                    fp.dbl(fp.dbl(rem_prod, &mut ops), &mut ops),
                    &mut ops,
                );
                let pair_weight = hits.len() * (hits.len() - 1) / 2;
                deg2_tested += pair_weight;
                if jacobi_symbol_u64(disc, p) == 1 {
                    deg2_split += pair_weight;
                }
            }
        }
    }

    let s_rate = (single_split as f64) / (single_tested.max(1) as f64);
    let d2_rate = (deg2_split as f64) / (deg2_tested.max(1) as f64);
    Some(CremonaSmoothnessProfile {
        p,
        rational_nodes: nodes.len(),
        single_node_deg3_tested: single_tested,
        single_node_deg3_split: single_split,
        single_node_deg3_rate: s_rate,
        cremona_2node_deg2_tested: deg2_tested,
        cremona_2node_deg2_split: deg2_split,
        cremona_2node_deg2_rate: d2_rate,
        deg2_vs_single_node_yield_ratio: d2_rate / s_rate.max(1e-9),
        deg2_vs_unpointed_1_over_120_ratio: d2_rate * 120.0,
    })
}

#[derive(Clone, Debug)]
pub struct Phi4CremonaSolveResult {
    pub d_hat: u128,
    pub verified: bool,
    pub used_r4_cremona_2node_conics: bool,
    pub cubic_j_invariant: u64,
    pub quartic_rank: usize,
    pub quintic_rank: usize,
    pub rational_nodes_used: usize,
    pub plane_fb_size: usize,
    pub plane_lp_pool: usize,
    pub fb_over_sqrt_r: f64,
    pub node_deg3_rels: usize,
    pub cremona_conic_deg2_rels: usize,
    pub cremona_conic_deg3_rels: usize,
    pub pointed_deg4_rels: usize,
    pub line_rels_0lp: usize,
    pub line_rels_1lp: usize,
    pub line_rels_2lp: usize,
    pub hom_pushforward_rels: usize,
    pub target_pushforward_rels: usize,
    pub active_la_cols_before_sge: usize,
    pub active_la_cols_after_sge: usize,
    pub block_width_used: usize,
    pub sge_bw_stats: Option<R4SgeBwStats>,
    pub frozen_core_stats: Option<Bounded2CoreSystem>,
    pub setup_ops: OpCounter,
    pub relation_ops: OpCounter,
    pub descent_ops: OpCounter,
    pub la_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Phi4SolverVariant {
    FrozenR3SingleNode,
    FrozenR4Cremona,
    R5CremonaDcap3SgeSignSplit,
}

/// **Round-5 `Phi_4` Zero-Mul Cremona 2-Node Conic `deg 5 -> 3 -> 2` Bucket Sieve + `D_cap = 3`
/// + Markowitz SGE + Sign-Split `+-1` Zero-Mul CSR Delayed Adaptive `b = 4 / 8 / 16` BW + `0 JOPS` Descent**.
pub fn solve_r5_phi4_cremona_dcap3_sge_sign_split_ic(
    model: &Phi4QuinticModel,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
) -> Option<Phi4CremonaSolveResult> {
    solve_phi4_configurable_ic(
        model,
        d1,
        d2,
        r,
        seed,
        Phi4SolverVariant::R5CremonaDcap3SgeSignSplit,
    )
}

/// **Lead R4-L2** (`Frozen-R4` baseline): 2-Node Cremona Conic Pencil Sieve + uncapped `D_cap = 0`
/// Markowitz SGE + CSR Delayed-Reduction `b = 8 / b = 4` BW + Zero-Walk Descent.
pub fn solve_r4_l2_phi4_cremona_conic_ic(
    model: &Phi4QuinticModel,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
) -> Option<Phi4CremonaSolveResult> {
    solve_phi4_configurable_ic(model, d1, d2, r, seed, Phi4SolverVariant::FrozenR4Cremona)
}

/// **`Frozen-R3-Phi4-NodeAnchored-IC`** (`PR #7588` baseline).
pub fn solve_frozen_r3_phi4_single_node_ic(
    model: &Phi4QuinticModel,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
) -> Option<Phi4CremonaSolveResult> {
    solve_phi4_configurable_ic(
        model,
        d1,
        d2,
        r,
        seed,
        Phi4SolverVariant::FrozenR3SingleNode,
    )
}

fn solve_phi4_configurable_ic(
    model: &Phi4QuinticModel,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
    variant: Phi4SolverVariant,
) -> Option<Phi4CremonaSolveResult> {
    let use_r4_cremona = variant != Phi4SolverVariant::FrozenR3SingleNode;
    let curve = &model.odd_curve;
    let fp = &curve.fp;
    let p = model.p;
    let mut setup_ops = OpCounter::default();
    let mut relation_ops = OpCounter::default();
    let mut descent_ops = OpCounter::default();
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

    let (nodes, singular_pts) = discover_affine_ordinary_nodes_and_singular_locus_cold(
        &model.quintic_coeffs,
        &tables,
        &mut setup_ops,
    );
    if nodes.is_empty() || (use_r4_cremona && nodes.len() < 2) {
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
    assert!(
        fb_ratio < 0.50,
        "Pure-IC plane factor-base bound violated: |B_plane|/sqrt(r) = {fb_ratio:.4} >= 0.50"
    );

    if d2.is_identity() || d1 == d2 {
        let dh = u128::from(d1 == d2);
        let check = curve.scalar_mul(d1, dh, &mut verify_ops);
        if check != *d2 {
            return None;
        }
        let total_ops = setup_ops + verify_ops;
        return Some(Phi4CremonaSolveResult {
            d_hat: dh,
            verified: true,
            used_r4_cremona_2node_conics: use_r4_cremona,
            cubic_j_invariant: model.cubic_j_invariant,
            quartic_rank: model.quartic_rank,
            quintic_rank: model.quintic_rank,
            rational_nodes_used: nodes.len(),
            plane_fb_size: n_fb,
            plane_lp_pool: n_lp_pool,
            fb_over_sqrt_r: fb_ratio,
            node_deg3_rels: 0,
            cremona_conic_deg2_rels: 0,
            cremona_conic_deg3_rels: 0,
            pointed_deg4_rels: 0,
            line_rels_0lp: 0,
            line_rels_1lp: 0,
            line_rels_2lp: 0,
            hom_pushforward_rels: 0,
            target_pushforward_rels: 0,
            active_la_cols_before_sge: n_fb,
            active_la_cols_after_sge: n_fb,
            block_width_used: 4,
            sge_bw_stats: None,
            frozen_core_stats: None,
            setup_ops,
            relation_ops,
            descent_ops,
            la_ops,
            verify_ops,
            total_ops,
        });
    }

    let k_nodes = nodes.len();
    let col_h = n_fb;
    let col_hn0 = n_fb + 1;
    let col_hn1 = n_fb + 1 + usize::from(k_nodes > 1);
    let col_pt_off = n_fb + 1 + k_nodes;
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
    let mut cremona_conic_deg2_rels = 0usize;
    let mut cremona_conic_deg3_rels = 0usize;
    let mut pointed_deg4_rels = 0usize;

    // Slot 0 reserved for Albanese basepoint pin `[P_anchor] = 0`:
    rels.push(Relation {
        fb: vec![(0, 1)],
        lps: Vec::new(),
        alpha: 0,
        beta: 0,
    });

    // Stage 1A: Single-Node (`deg 5 -> deg 3`) lines through `N_1` and `N_2`:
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

    let target_cycles = n_fb + n_lp_pool + 20;

    if use_r4_cremona {
        // =========================================================================================
        // STAGE 1B (LEAD R4-L2): 2-Node + Multi-Anchor Cremona Conic Pencils (`deg 5 -> 3 -> 2`!)
        // =========================================================================================
        let mut slope_buckets: Vec<Vec<usize>> = vec![Vec::new(); p as usize];
        let mut active_t: Vec<u64> = Vec::new();
        let mut seen_conics: HashSet<[usize; 6]> = HashSet::new();

        for a_idx in 0..n_fb {
            if dsu.cycles >= target_cycles && cremona_conic_deg2_rels >= 8 {
                break;
            }
            let Some(frame) = CremonaTwoNodeFrame::build(
                &model.quintic_coeffs,
                nodes[0].pt,
                nodes[1].pt,
                smooth_pts[a_idx],
                fp,
                &mut relation_ops,
            ) else {
                continue;
            };

            // Batch-invert `(U_0, U_1)` across all smooth FB points `b_idx > a_idx` in ONE Montgomery call!
            let mut valid_fb: Vec<usize> = Vec::with_capacity(n_fb);
            let mut u01_flat: Vec<u64> = Vec::with_capacity(2 * n_fb);
            let mut u2_vals: Vec<u64> = Vec::with_capacity(n_fb);
            for (b_idx, &pb_pt) in smooth_pts.iter().enumerate().take(n_fb).skip(a_idx + 1) {
                let u = frame.apply_inv_u(pb_pt, fp, &mut relation_ops);
                if u[0] == 0 || u[1] == 0 || u[2] == 0 {
                    continue;
                }
                valid_fb.push(b_idx);
                u01_flat.push(u[0]);
                u01_flat.push(u[1]);
                u2_vals.push(u[2]);
            }
            if valid_fb.len() < 4 {
                continue;
            }
            let mut inv_u01 = vec![0u64; u01_flat.len()];
            fp.batch_inv(&u01_flat, &mut inv_u01, &mut relation_ops);

            let mut crem_fb: Vec<(usize, u64, u64)> = Vec::with_capacity(valid_fb.len());
            for (k, &b_idx) in valid_fb.iter().enumerate() {
                let yx = fp.mul(u2_vals[k], inv_u01[2 * k], &mut relation_ops);
                let yy = fp.mul(u2_vals[k], inv_u01[2 * k + 1], &mut relation_ops);
                crem_fb.push((b_idx, yx, yy));
            }

            for b_pos in 0..crem_fb.len() {
                if dsu.cycles >= target_cycles && cremona_conic_deg2_rels >= 8 {
                    break;
                }
                let (b_idx, yxb, yyb) = crem_fb[b_pos];
                let mut c_positions = Vec::with_capacity(crem_fb.len());
                let mut dyxs = Vec::with_capacity(crem_fb.len());
                for (c_pos, &(_, yxc, _)) in crem_fb.iter().enumerate().skip(b_pos + 1) {
                    if yxc != yxb {
                        c_positions.push(c_pos);
                        dyxs.push(fp.sub(yxc, yxb, &mut relation_ops));
                    }
                }
                if dyxs.is_empty() {
                    continue;
                }
                let mut inv_dyxs = vec![0u64; dyxs.len()];
                fp.batch_inv(&dyxs, &mut inv_dyxs, &mut relation_ops);

                for t in active_t.drain(..) {
                    slope_buckets[t as usize].clear();
                }
                for (k, &c_pos) in c_positions.iter().enumerate() {
                    let (_, _, yyc) = crem_fb[c_pos];
                    let t = fp.mul(
                        fp.sub(yyc, yyb, &mut relation_ops),
                        inv_dyxs[k],
                        &mut relation_ops,
                    );
                    if slope_buckets[t as usize].is_empty() {
                        active_t.push(t);
                    }
                    slope_buckets[t as usize].push(c_pos);
                }

                // Batch-invert `g_5(t)` across all `>= 2`-hit (`deg 2` Pellet!) and `3`-hit (`deg 1`!) conic buckets:
                let mut cand_t = Vec::new();
                let mut cand_c0 = Vec::new();
                let mut cand_g5 = Vec::new();
                let mut cand_g4 = Vec::new();
                let mut cand_g3 = Vec::new();

                for &t in &active_t {
                    let hits = &slope_buckets[t as usize];
                    if !(2..=4).contains(&hits.len()) {
                        continue;
                    }
                    let c0 = fp.sub(yyb, fp.mul(t, yxb, &mut relation_ops), &mut relation_ops);
                    if c0 == 0 {
                        // Line passes through Cremona origin [0:0:1] (contracted fundamental line N1-N2): skip!
                        continue;
                    }
                    let (g5, g4, g3) =
                        line_quintic_top3(&frame.ca_grid, t, c0, fp, &mut relation_ops);
                    if g5 == 0 {
                        continue;
                    }
                    // Verify distinct `yx` across hit FB anchors:
                    let mut yxs = Vec::with_capacity(hits.len() + 1);
                    yxs.push(yxb);
                    let mut distinct = true;
                    for &cp in hits {
                        let yxc = crem_fb[cp].1;
                        if yxs.contains(&yxc) {
                            distinct = false;
                            break;
                        }
                        yxs.push(yxc);
                    }
                    if !distinct {
                        continue;
                    }

                    if hits.len() == 4 {
                        // Check constant term `C_a(0, c0, 1) != 0` so none of the 5 intersections lie on `Y_0 = 0`:
                        let y0_val =
                            Poly::from_slice(&frame.ca_grid[0]).eval(c0, fp, &mut relation_ops);
                        if y0_val == 0 {
                            continue;
                        }
                        let mut six = [
                            a_idx,
                            b_idx,
                            crem_fb[hits[0]].0,
                            crem_fb[hits[1]].0,
                            crem_fb[hits[2]].0,
                            crem_fb[hits[3]].0,
                        ];
                        six.sort_unstable();
                        if !seen_conics.insert(six) {
                            continue;
                        }
                        let mut fb_vec: Vec<(usize, u128)> =
                            six.iter().map(|&col| (col, 1u128)).collect();
                        fb_vec.push((col_hn0, r - 1));
                        if col_hn1 == col_hn0 {
                            let last = fb_vec.last_mut().expect("hn0");
                            last.1 = mr.add(last.1, r - 1, &mut relation_ops);
                        } else {
                            fb_vec.push((col_hn1, r - 1));
                        }
                        fb_vec.sort_unstable_by_key(|&(c, _)| c);
                        line_rels_0lp += 1;
                        cremona_conic_deg2_rels += 1;
                        dsu.add_relation_lps(&[]);
                        rels.push(Relation {
                            fb: fb_vec,
                            lps: Vec::new(),
                            alpha: 0,
                            beta: 0,
                        });
                    } else {
                        cand_t.push(t);
                        cand_c0.push(c0);
                        cand_g5.push(g5);
                        cand_g4.push(g4);
                        cand_g3.push(g3);
                    }
                }

                if !cand_g5.is_empty() {
                    let mut inv_g5s = vec![0u64; cand_g5.len()];
                    fp.batch_inv(&cand_g5, &mut inv_g5s, &mut relation_ops);
                    for (idx, &t) in cand_t.iter().enumerate() {
                        let hits = &slope_buckets[t as usize];
                        let c0 = cand_c0[idx];
                        let inv_g5 = inv_g5s[idx];
                        let e1 = fp.neg(
                            fp.mul(cand_g4[idx], inv_g5, &mut relation_ops),
                            &mut relation_ops,
                        );
                        let mut yxs_hit = Vec::with_capacity(hits.len() + 1);
                        yxs_hit.push(yxb);
                        for &cp in hits {
                            yxs_hit.push(crem_fb[cp].1);
                        }
                        let mut sum_known = 0u64;
                        for &xh in &yxs_hit {
                            sum_known = fp.add(sum_known, xh, &mut relation_ops);
                        }
                        let rem_sum = fp.sub(e1, sum_known, &mut relation_ops);

                        let cof_yxs: Vec<u64> = if hits.len() == 3 {
                            if rem_sum == 0 {
                                continue;
                            }
                            vec![rem_sum]
                        } else {
                            // hits.len() == 2 => EXACT `deg 2` Brill-Noether quadratic floor!
                            // Zero-Frobenius Pellet-Stickelberger quadratic check (`jacobi_symbol_u64 == 1`):
                            let e2 = fp.mul(cand_g3[idx], inv_g5, &mut relation_ops);
                            let mut e2_known = 0u64;
                            let mut run = 0u64;
                            for &xh in &yxs_hit {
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
                            if rem_prod == 0 {
                                continue;
                            }
                            let disc = fp.sub(
                                fp.sqr(rem_sum, &mut relation_ops),
                                fp.dbl(fp.dbl(rem_prod, &mut relation_ops), &mut relation_ops),
                                &mut relation_ops,
                            );
                            if jacobi_symbol_u64(disc, p) != 1 {
                                continue;
                            }
                            let neg_rem_sum = fp.neg(rem_sum, &mut relation_ops);
                            let Some([rx1, rx2]) = split_monic_quadratic(
                                &tables,
                                neg_rem_sum,
                                rem_prod,
                                &mut relation_ops,
                            ) else {
                                continue;
                            };
                            if rx1 == 0 || rx2 == 0 || rx1 == rx2 {
                                continue;
                            }
                            vec![rx1, rx2]
                        };

                        let mut uni_six = Vec::with_capacity(6);
                        uni_six.push(a_idx);
                        uni_six.push(b_idx);
                        for &cp in hits {
                            uni_six.push(crem_fb[cp].0);
                        }
                        let mut fb_map: HashMap<usize, u128> = HashMap::with_capacity(8);
                        for &col in &uni_six {
                            *fb_map.entry(col).or_insert(0) += 1;
                        }
                        let mut raw_lps: Vec<(usize, i8)> = Vec::with_capacity(2);
                        let mut ok = true;
                        for rx in cof_yxs {
                            if yxs_hit.contains(&rx) {
                                ok = false;
                                break;
                            }
                            let ry =
                                fp.add(c0, fp.mul(t, rx, &mut relation_ops), &mut relation_ops);
                            if ry == 0 {
                                ok = false;
                                break;
                            }
                            let Some(pt) =
                                frame.cremona_xy_to_plane_affine(rx, ry, fp, &mut relation_ops)
                            else {
                                ok = false;
                                break;
                            };
                            match all_pt_lookup.get(&pt) {
                                Some(&(true, col)) => {
                                    uni_six.push(col);
                                    *fb_map.entry(col).or_insert(0) += 1;
                                }
                                Some(&(false, lp_id)) => {
                                    uni_six.push(n_fb + lp_id);
                                    raw_lps.push((lp_id, 1));
                                }
                                None => {
                                    ok = false;
                                    break;
                                }
                            }
                        }
                        if !ok || uni_six.len() != 6 {
                            continue;
                        }
                        let mut key6 = [
                            uni_six[0], uni_six[1], uni_six[2], uni_six[3], uni_six[4], uni_six[5],
                        ];
                        key6.sort_unstable();
                        if key6.windows(2).any(|w| w[0] == w[1]) || !seen_conics.insert(key6) {
                            continue;
                        }
                        raw_lps.sort_unstable_by_key(|&(id, _)| id);
                        if raw_lps.len() > 2 || (raw_lps.len() == 2 && raw_lps[0].0 == raw_lps[1].0)
                        {
                            continue;
                        }

                        fb_map.insert(col_hn0, r - 1);
                        let e_hn1 = fb_map.entry(col_hn1).or_insert(0);
                        *e_hn1 = mr.add(*e_hn1, r - 1, &mut relation_ops);
                        let mut fb_vec: Vec<(usize, u128)> =
                            fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
                        fb_vec.sort_unstable_by_key(|&(c, _)| c);

                        match raw_lps.len() {
                            0 => line_rels_0lp += 1,
                            1 => line_rels_1lp += 1,
                            2 => line_rels_2lp += 1,
                            _ => {}
                        }
                        cremona_conic_deg2_rels += 1;
                        dsu.add_relation_lps(&raw_lps);
                        rels.push(Relation {
                            fb: fb_vec,
                            lps: raw_lps,
                            alpha: 0,
                            beta: 0,
                        });
                    }
                }

                // Also inspect `1`-hit (`deg 3` cubic Cremona conic!) buckets when `dsu.cycles < target_cycles`
                // on small primes (`p <= 181`):
                if dsu.cycles < target_cycles && p <= 200 {
                    for &t in &active_t {
                        if dsu.cycles >= target_cycles {
                            break;
                        }
                        let hits = &slope_buckets[t as usize];
                        if hits.len() != 1 {
                            continue;
                        }
                        let c0 = fp.sub(yyb, fp.mul(t, yxb, &mut relation_ops), &mut relation_ops);
                        if c0 == 0 {
                            continue;
                        }
                        let full_q =
                            eval_line_quintic_full(&frame.ca_grid, t, c0, fp, &mut relation_ops);
                        if full_q.deg() != 5 || full_q.c[0] == 0 {
                            continue;
                        }
                        let (c_idx, yxc, _) = crem_fb[hits[0]];
                        let l_b = Poly::x_minus(yxb, fp, &mut relation_ops);
                        let l_c = Poly::x_minus(yxc, fp, &mut relation_ops);
                        let (q4, r_b) = full_q.divrem(&l_b, fp, &mut relation_ops);
                        if !r_b.is_zero() {
                            continue;
                        }
                        let (q3_raw, r_c) = q4.divrem(&l_c, fp, &mut relation_ops);
                        if !r_c.is_zero() || q3_raw.deg() != 3 {
                            continue;
                        }
                        let q3 = q3_raw.make_monic(fp, &mut relation_ops);
                        let SplitOutcome::LinearRoots(r3) = split_pellet_addition_chain_monic(
                            &tables,
                            &q3,
                            None,
                            false,
                            &mut relation_ops,
                        ) else {
                            continue;
                        };
                        if r3.len() != 3
                            || r3.contains(&0)
                            || r3.contains(&yxb)
                            || r3.contains(&yxc)
                            || r3.windows(2).any(|w| w[0] == w[1])
                        {
                            continue;
                        }
                        let mut uni_six = vec![a_idx, b_idx, c_idx];
                        let mut fb_map: HashMap<usize, u128> = HashMap::with_capacity(8);
                        for &col in &uni_six {
                            *fb_map.entry(col).or_insert(0) += 1;
                        }
                        let mut raw_lps: Vec<(usize, i8)> = Vec::new();
                        let mut ok = true;
                        for rx in r3 {
                            let ry =
                                fp.add(c0, fp.mul(t, rx, &mut relation_ops), &mut relation_ops);
                            if ry == 0 {
                                ok = false;
                                break;
                            }
                            let Some(pt) =
                                frame.cremona_xy_to_plane_affine(rx, ry, fp, &mut relation_ops)
                            else {
                                ok = false;
                                break;
                            };
                            match all_pt_lookup.get(&pt) {
                                Some(&(true, col)) => {
                                    uni_six.push(col);
                                    *fb_map.entry(col).or_insert(0) += 1;
                                }
                                Some(&(false, lp_id)) => {
                                    uni_six.push(n_fb + lp_id);
                                    raw_lps.push((lp_id, 1));
                                }
                                None => {
                                    ok = false;
                                    break;
                                }
                            }
                        }
                        if !ok || raw_lps.len() > 2 || uni_six.len() != 6 {
                            continue;
                        }
                        let mut key6 = [
                            uni_six[0], uni_six[1], uni_six[2], uni_six[3], uni_six[4], uni_six[5],
                        ];
                        key6.sort_unstable();
                        if key6.windows(2).any(|w| w[0] == w[1]) || !seen_conics.insert(key6) {
                            continue;
                        }
                        raw_lps.sort_unstable_by_key(|&(id, _)| id);
                        fb_map.insert(col_hn0, r - 1);
                        let e_hn1 = fb_map.entry(col_hn1).or_insert(0);
                        *e_hn1 = mr.add(*e_hn1, r - 1, &mut relation_ops);
                        let mut fb_vec: Vec<(usize, u128)> =
                            fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
                        fb_vec.sort_unstable_by_key(|&(c, _)| c);
                        match raw_lps.len() {
                            0 => line_rels_0lp += 1,
                            1 => line_rels_1lp += 1,
                            2 => line_rels_2lp += 1,
                            _ => {}
                        }
                        cremona_conic_deg3_rels += 1;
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
        }
    }

    // Pointed-Line (`deg 5 -> deg 4`) baseline / top-up when `!use_r4_cremona` or `dsu.cycles < target_cycles`:
    if !use_r4_cremona || dsu.cycles < target_cycles {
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

            let mut cand_slopes = Vec::new();
            let mut cand_c0 = Vec::new();
            let mut cand_g5 = Vec::new();
            let mut cand_g4 = Vec::new();
            let mut cand_g3 = Vec::new();

            for &m in &active_slopes {
                let hits = &slope_buckets[m as usize];
                if hits.len() < min_extra_hits
                    || hits.len() > 4
                    || hits.iter().any(|&bi| bi < a_idx)
                {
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
                        let Some([rx1, rx2]) = split_monic_quadratic(
                            &tables,
                            neg_rem_sum,
                            rem_prod,
                            &mut relation_ops,
                        ) else {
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
    }
    assert_eq!(
        relation_ops.jops, 0,
        "Phi_4 plane harvesting must use 0 JOPS"
    );

    // Stage 2: Zero-Walk (`0 JOPS`!) Algebraic Riemann-Roch & Recillas `(2^4)` Pushforward Target Descent!
    let (hom_pushforward_rels, target_pushforward_rels) = run_zero_walk_recillas_pushforward_stage(
        model,
        &tables,
        d1,
        d2,
        r,
        n_fb,
        col_pt_off,
        &mut unified_pt_map,
        &mut rels,
        &mut dsu,
        &mut descent_ops,
    )?;
    assert_eq!(descent_ops.jops, 0, "Phi_4 target descent must use 0 JOPS");

    // Stage 3: Strip unused plane columns + Sparse Linear Algebra (`R5 D_cap=3+SGE+SignSplitBW` vs `Frozen-R4` vs `Frozen-R3`):
    let (compact_base_fb, mut rng) = compact_phi4_base_columns(n_base_fb, &mut rels, seed)?;
    let (d_hat, cols_before, cols_after, bw_used, sge_bw_stats, frozen_core) = match variant {
        Phi4SolverVariant::R5CremonaDcap3SgeSignSplit => {
            let dcap3_core = build_bounded_2core(
                &rels,
                compact_base_fb,
                n_lp_pool,
                true,
                true,
                3,
                &mr,
                &mut la_ops,
            );
            let d1_col = compact_base_fb;
            let d2_col = compact_base_fb + 1;
            let sge_sys = crate::sge::markowitz_sge_mod_r(
                &dcap3_core.rows,
                dcap3_core.total_cols,
                compact_base_fb,
                &[d1_col, d2_col],
                16,
                12,
                &mr,
                &mut la_ops,
            );
            let core_d1 = sge_sys.orig_to_core_col[d1_col];
            let core_d2 = sge_sys.orig_to_core_col[d2_col];
            if core_d1 == usize::MAX || core_d2 == usize::MAX {
                return None;
            }
            let (core_v, krylov, bw_w, _) = block_wiedemann_sign_split_full_logs_mode(
                &sge_sys.core_rows,
                sge_sys.stats.cols_after,
                core_d1,
                &mr,
                &mut rng,
                &mut la_ops,
                R5SignSplitBwMode::AdaptiveB4B8B16,
            )?;
            let ratio = core_v[core_d2];
            (
                ratio,
                sge_sys.stats.active_cols_before,
                sge_sys.stats.cols_after,
                bw_w,
                Some(R4SgeBwStats {
                    sge: sge_sys.stats,
                    krylov,
                    block_width_used: bw_w,
                }),
                Some(dcap3_core),
            )
        }
        Phi4SolverVariant::FrozenR4Cremona => {
            let raw_core = build_bounded_2core(
                &rels,
                compact_base_fb,
                n_lp_pool,
                true,
                true,
                0,
                &mr,
                &mut la_ops,
            );
            let d1_col = compact_base_fb;
            let d2_col = compact_base_fb + 1;
            let sge_sys = crate::sge::markowitz_sge_mod_r(
                &raw_core.rows,
                raw_core.total_cols,
                compact_base_fb,
                &[d1_col, d2_col],
                16,
                12,
                &mr,
                &mut la_ops,
            );
            let core_d1 = sge_sys.orig_to_core_col[d1_col];
            let core_d2 = sge_sys.orig_to_core_col[d2_col];
            if core_d1 == usize::MAX || core_d2 == usize::MAX {
                return None;
            }
            let bw_w =
                if sge_sys.stats.cols_after >= crate::block_wiedemann_b8::ADAPTIVE_B8_MIN_COLS {
                    8
                } else {
                    4
                };
            let (core_v, krylov) = if bw_w == 8 {
                crate::block_wiedemann_b8::block_wiedemann_delayed_right_kernel_b8(
                    &sge_sys.core_rows,
                    sge_sys.stats.cols_after,
                    &mr,
                    &mut rng,
                    &mut la_ops,
                )?
            } else {
                crate::block_wiedemann_b8::block_wiedemann_delayed_right_kernel_b4(
                    &sge_sys.core_rows,
                    sge_sys.stats.cols_after,
                    &mr,
                    &mut rng,
                    &mut la_ops,
                )?
            };
            let full_v = sge_sys.reconstruct_full_logs(&core_v, &mr, &mut la_ops);
            if full_v[d1_col] == 0 {
                let (v2, st2) = solve_sge_delayed_bw_full_logs(
                    &raw_core.rows,
                    raw_core.total_cols,
                    compact_base_fb,
                    d1_col,
                    &mr,
                    &mut rng,
                    &mut la_ops,
                )?;
                let inv_v1 = mr.inv(v2[d1_col], &mut la_ops);
                let ratio = mr.mul(v2[d2_col], inv_v1, &mut la_ops);
                (
                    ratio,
                    st2.sge.active_cols_before,
                    st2.sge.cols_after,
                    st2.block_width_used,
                    Some(st2),
                    None,
                )
            } else {
                let inv_v1 = mr.inv(full_v[d1_col], &mut la_ops);
                let ratio = mr.mul(full_v[d2_col], inv_v1, &mut la_ops);
                (
                    ratio,
                    sge_sys.stats.active_cols_before,
                    sge_sys.stats.cols_after,
                    bw_w,
                    Some(R4SgeBwStats {
                        sge: sge_sys.stats,
                        krylov,
                        block_width_used: bw_w,
                    }),
                    None,
                )
            }
        }
        Phi4SolverVariant::FrozenR3SingleNode => {
            let core = build_bounded_2core(
                &rels,
                compact_base_fb,
                n_lp_pool,
                true,
                true,
                3,
                &mr,
                &mut la_ops,
            );
            let (dh, _) = block_wiedemann_target_ratio_frozen_r3_b4(
                &core.rows,
                core.total_cols,
                compact_base_fb,
                compact_base_fb + 1,
                &mr,
                &mut rng,
                &mut la_ops,
            )?;
            let tc = core.total_cols;
            (dh, tc, tc, 4, None, Some(core))
        }
    };

    let check = curve.scalar_mul(d1, d_hat, &mut verify_ops);
    if check != *d2 {
        return None;
    }

    let total_ops = setup_ops + relation_ops + descent_ops + la_ops + verify_ops;
    Some(Phi4CremonaSolveResult {
        d_hat,
        verified: true,
        used_r4_cremona_2node_conics: use_r4_cremona,
        cubic_j_invariant: model.cubic_j_invariant,
        quartic_rank: model.quartic_rank,
        quintic_rank: model.quintic_rank,
        rational_nodes_used: k_nodes,
        plane_fb_size: n_fb,
        plane_lp_pool: n_lp_pool,
        fb_over_sqrt_r: fb_ratio,
        node_deg3_rels,
        cremona_conic_deg2_rels,
        cremona_conic_deg3_rels,
        pointed_deg4_rels,
        line_rels_0lp,
        line_rels_1lp,
        line_rels_2lp,
        hom_pushforward_rels,
        target_pushforward_rels,
        active_la_cols_before_sge: cols_before,
        active_la_cols_after_sge: cols_after,
        block_width_used: bw_used,
        sge_bw_stats,
        frozen_core_stats: frozen_core,
        setup_ops,
        relation_ops,
        descent_ops,
        la_ops,
        verify_ops,
        total_ops,
    })
}

#[derive(Clone, Debug)]
pub struct CertifiedPhi4Rung {
    pub model: Phi4QuinticModel,
    pub rational_nodes: usize,
    pub jacobian_order: u128,
    pub r: u128,
    pub generator: Div4,
}

/// Deterministically select a certified irreducible 2-nodal Recillas-Smith `Phi_4` plane quintic
/// (`j(E_h) != 0, 1728`, Hasse-Witt rank `4`, MOV `k > 12`, prime subgroup `r >= min_r`).
pub fn select_phi4_2node_rung(p: u64, seed_base: u64, min_r: u128) -> CertifiedPhi4Rung {
    let mut m_ops = OpCounter::default();
    let tables = FieldTables::build(p, &mut m_ops);
    for attempt in 0..64u64 {
        if let Ok(cand) = build_certified_phi4_nodal_quintic_model(
            p,
            seed_base ^ (p << 8) ^ attempt,
            2,
            &mut m_ops,
        ) {
            if let Some((jac_ord, _)) = crate::order::exact_jacobian_order_pure_ic(
                &cand.odd_curve,
                &tables,
                0x7700 ^ p ^ attempt,
                &mut m_ops,
            ) {
                let facs = crate::order::prime_factors_u128(jac_ord);
                if let Some(&(r_big, _)) = facs.last() {
                    if r_big >= min_r
                        && crate::curve::validate_subgroup_order_nonspecial(p, jac_ord, r_big)
                            .is_ok()
                    {
                        let cof = jac_ord / r_big;
                        let mut gen_rng = Rng64::new(0x5048_4745_4E00 ^ p);
                        let d1 = loop {
                            let pt = cand.odd_curve.random_divisor(
                                &tables.sqrt,
                                &mut gen_rng,
                                &mut m_ops,
                            );
                            let g = cand.odd_curve.scalar_mul(&pt, cof, &mut m_ops);
                            if !g.is_identity() {
                                break g;
                            }
                        };
                        return CertifiedPhi4Rung {
                            model: cand,
                            rational_nodes: 2,
                            jacobian_order: jac_ord,
                            r: r_big,
                            generator: d1,
                        };
                    }
                }
            }
        }
    }
    panic!("Failed to select 2-nodal Phi_4 rung at p = {p}");
}

fn compact_phi4_base_columns(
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
    Some((compact_base_fb, Rng64::new(seed ^ 0x5048_4934_4352_454D)))
}

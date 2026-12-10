//! Lead R3-L3: Node-Anchored (`deg 6 -> deg 4`, `30x` smoothness jump!), Four-Node Conic
//! (`deg 4`), Cremona 3-Node Conic (`p < 720` unlock at `p = 509`!), and Pointed-Line
//! (`deg 6 -> deg 5`, `0LP/1LP/2LP`) Pencil Sieve on Strictly Ordinary Non-Special `Phi_5`
//! 5-Nodal Plane Sextics (`d(5) = 6, delta = 5, j(h) != 0, 1728`).
//!
//! Enforces ALL non-special rules:
//! - Depressed cubic `h(x) = x^3 + a x + b` passes `assert_nonspecial_elliptic_or_cubic(p, a, b)`
//!   (`a != 0` => `j != 0`, `b != 0` => `j != 1728`, `4 a^3 + 27 b^2 != 0 mod p`).
//! - Odd-model `C_5 : y^2 = f_{11}(x)` passes `assert_ordinary_nonspecial_curve` (asymmetric,
//!   squarefree, Hasse-Witt rank `5`, non-anomalous, high embedding degree `> 12`).
//! - Explicitly locates all `F_p`-rational ordinary double points (nodes) via `grad(G_6) == 0`
//!   and nonzero 2x2 affine Hessian determinant, then harvests:
//!   1. **Node-Anchored Line Pencil** (`deg 6 -> deg 4`, `1/24` split): `[Q_1]+...+[Q_4] - H_N = 0`
//!   2. **4-Node Conic Pencil** (when `>= 4` rational nodes): `[Q_1]+...+[Q_4] - (sum H_{N_i} - 2H) = 0`
//!   3. **Cremona 3-Node Conic Chart** (when `>= 3` non-collinear rational nodes): applies `PGL_3`
//!      moving `(N_1, N_2, N_3) -> ([1:0:0], [0:1:0], [0:0:1])` + Cremona involution `(1/u:1/v:1/w)`
//!      so smooth conics through `(N_1, N_2, N_3)` become non-degenerate lines `[Q_1]+...+[Q_6]
//!      - (H_{N_1} + H_{N_2} + H_{N_3} - H) = 0`, shattering the `p < 720` barrier at `p = 509`!
//!   4. **Pointed-Line (`0LP/1LP/2LP`) Batched Pencil Sieve** + `D_cap` 2-Core + Block Wiedemann (`b = 4`).

use std::collections::BTreeMap;

use crate::block_wiedemann::{
    contract_2core_dcap_multi, solve_dlog_two_target_cols, LpUnionFind, RelRow,
};
use crate::curve::{
    assert_nonspecial_elliptic_or_cubic, assert_ordinary_nonspecial_curve, CurveCertification,
    Div5, HyperCurve5, GENUS,
};
use crate::field::{
    fp_add, fp_batch_inv, fp_inv, fp_mul, fp_neg, fp_pow, fp_sqr, fp_sub, inv_mod_u64_uncounted,
    mod_r_add, mod_r_neg, sqrt_mod_uncounted, FieldTables, OpCounter, SplitMix64,
};
use crate::poly::{build_mumford_from_points, cz_roots, quad_roots_det, ModU, Poly};
use crate::solvers::{
    scalar_mul_counted, validate_subgroup_inputs, verify_candidate_scalar, SolveOutcome,
};

pub const SEXTIC_MONOMIALS: usize = 28;
pub const QUINTIC_MONOMIALS: usize = 21;

/// Certified strictly ordinary non-special Genus-5 `Phi_5 : J(C_5) -> J(D'_5 subset P^2)` model.
#[derive(Clone, Debug)]
pub struct Phi5ResolventModel {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub w: Poly,
    pub t_z: Poly,
    pub f12: Poly,
    pub s1: Poly,
    pub s2: Poly,
    pub u1: u64,
    pub c1: u64,
    pub odd_curve: HyperCurve5,
    pub curve_cert: CurveCertification,
    pub sextic_coeffs: [u64; SEXTIC_MONOMIALS],
    pub quintic_rank: usize,
    pub sextic_rank: usize,
    pub sampled_pts_verified: usize,
}

/// Breakdown of relations harvested by the R3-L3 nodal plane-sextic sieve.
#[derive(Clone, Debug, Default)]
pub struct Phi5NodalStats {
    pub smooth_points: usize,
    pub rational_nodes: usize,
    pub node_anchored_deg4_rels: u64,
    pub four_node_conic_deg4_rels: u64,
    pub cremona_3node_conic_rels: u64,
    pub straight_line_rels: u64,
    pub cremona_charts_used: usize,
    pub seq_spmv_passes: u64,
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

fn det_6x6_mod_p(mut a: [[u64; 6]; 6], p: u64) -> u64 {
    let mut det = 1u64;
    for col in 0..6 {
        let Some(piv) = (col..6).find(|&r| a[r][col] != 0) else {
            return 0;
        };
        if piv != col {
            a.swap(col, piv);
            det = if det == 0 { 0 } else { p - det };
        }
        let pv = a[col][col];
        det = (det * pv) % p;
        let inv_pv = inv_mod_u64_uncounted(pv, p);
        for r in (col + 1)..6 {
            let factor = (a[r][col] * inv_pv) % p;
            if factor != 0 {
                for c in col..6 {
                    let sub = (factor * a[col][c]) % p;
                    a[r][c] = if a[r][c] >= sub {
                        a[r][c] - sub
                    } else {
                        a[r][c] + p - sub
                    };
                }
            }
        }
    }
    det
}

fn det_3x3_mod_p(m: [[u64; 3]; 3], p: u64) -> u64 {
    let m0 = (m[0][0] * ((m[1][1] * m[2][2] + p - (m[1][2] * m[2][1]) % p) % p)) % p;
    let m1 = (m[0][1] * ((m[1][0] * m[2][2] + p - (m[1][2] * m[2][0]) % p) % p)) % p;
    let m2 = (m[0][2] * ((m[1][0] * m[2][1] + p - (m[1][1] * m[2][0]) % p) % p)) % p;
    (m0 + p - m1 + m2) % p
}

fn inv_3x3_mod_p(m: [[u64; 3]; 3], p: u64) -> Option<[[u64; 3]; 3]> {
    let det = det_3x3_mod_p(m, p);
    if det == 0 {
        return None;
    }
    let inv_d = inv_mod_u64_uncounted(det, p);
    let mut adj = [[0u64; 3]; 3];
    for (c, adj_c) in adj.iter_mut().enumerate() {
        for (r, slot) in adj_c.iter_mut().enumerate() {
            let r1 = if r == 0 { 1 } else { 0 };
            let r2 = if r == 2 { 1 } else { 2 };
            let c1 = if c == 0 { 1 } else { 0 };
            let c2 = if c == 2 { 1 } else { 2 };
            let minor = (m[r1][c1] * m[r2][c2] + p - (m[r1][c2] * m[r2][c1]) % p) % p;
            let cof = if (r + c) % 2 == 1 && minor != 0 {
                p - minor
            } else {
                minor
            };
            *slot = (cof * inv_d) % p;
        }
    }
    Some(adj)
}

fn charpoly_deg6_mod_w(h: &Poly, w: &Poly, p: u64) -> Option<Poly> {
    let mut ops = OpCounter::default();
    let mut cols = [[0u64; 6]; 6];
    let x_poly = Poly::x_minus(0, p);
    let mut basis = Poly::constant(1, p);
    for col_arr in &mut cols {
        let prod = basis.mul(h, p, &mut ops).rem(w, p, &mut ops);
        for (row, slot) in col_arr.iter_mut().enumerate() {
            *slot = prod.coeff(row);
        }
        basis = basis.mul(&x_poly, p, &mut ops).rem(w, p, &mut ops);
    }
    let mut zs = [0u64; 7];
    let mut dets = [0u64; 7];
    for z in 0..7u64 {
        zs[z as usize] = z % p;
        let mut mat = [[0u64; 6]; 6];
        for r in 0..6 {
            for c in 0..6 {
                let neg_m = if cols[c][r] == 0 { 0 } else { p - cols[c][r] };
                mat[r][c] = if r == c { (z + neg_m) % p } else { neg_m };
            }
        }
        dets[z as usize] = det_6x6_mod_p(mat, p);
    }
    let (_, interp) = build_mumford_from_points(p, &zs, &dets, &mut ops);
    if interp.deg() == 6 && interp.lead() == 1 {
        Some(interp)
    } else {
        None
    }
}

fn compute_s1_s2_g5(a: u64, b: u64, f12: &Poly, p: u64) -> (Poly, Poly) {
    let mut ops = OpCounter::default();
    let f12_sq = f12.sqr(p, &mut ops);
    let inv2 = p.div_ceil(2);
    let n_pts = 11usize;
    let mut zs = Vec::with_capacity(n_pts);
    let mut s1_vals = Vec::with_capacity(n_pts);
    let mut s2_vals = Vec::with_capacity(n_pts);
    for z in 0..(n_pts as u64) {
        let c0 = fp_sub(p, b, z, &mut ops);
        let mut pk = [0u64; 25];
        pk[0] = 3 % p;
        pk[1] = 0;
        pk[2] = fp_neg(p, (2 * a) % p, &mut ops);
        for k in 3..=24 {
            let t1 = (a * pk[k - 2]) % p;
            let t2 = (c0 * pk[k - 3]) % p;
            let sum = (t1 + t2) % p;
            pk[k] = if sum == 0 { 0 } else { p - sum };
        }
        let mut s1 = 0u64;
        for m in 0..f12.n {
            s1 = (s1 + f12.c[m] * pk[m]) % p;
        }
        let mut sum_sq = 0u64;
        for m in 0..f12_sq.n {
            sum_sq = (sum_sq + f12_sq.c[m] * pk[m]) % p;
        }
        let diff = if (s1 * s1) % p >= sum_sq {
            (s1 * s1) % p - sum_sq
        } else {
            (s1 * s1) % p + p - sum_sq
        };
        let s2 = (diff * inv2) % p;
        zs.push(z);
        s1_vals.push(s1);
        s2_vals.push(s2);
    }
    let (_, s1_poly) = build_mumford_from_points(p, &zs, &s1_vals, &mut ops);
    let (_, s2_poly) = build_mumford_from_points(p, &zs, &s2_vals, &mut ops);
    (s1_poly, s2_poly)
}

#[derive(Clone, Copy)]
pub struct Pi5FiberCtx<'a> {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub w: &'a Poly,
    pub f12: &'a Poly,
    pub s1: &'a Poly,
}

pub fn eval_pi5_plane_point(
    z: u64,
    u_val: u64,
    ctx: Pi5FiberCtx<'_>,
    ops: &mut OpCounter,
) -> Option<[u64; 3]> {
    let Pi5FiberCtx {
        p,
        a,
        b,
        w,
        f12,
        s1,
    } = ctx;
    let hz = Poly::from_slice(&[fp_sub(p, b, z, ops), a, 0, 1], p);
    let u2 = fp_sqr(p, u_val, ops);
    let s1_z = s1.eval(z, p, ops);
    let c_const = fp_sub(p, u2, s1_z, ops);
    let denom = f12
        .scale(2 % p, p, ops)
        .add(&Poly::constant(c_const, p), p, ops)
        .rem(&hz, p, ops);
    let (g, inv_s, _) = denom.xgcd(&hz, p, ops);
    if g.deg() != 0 {
        return None;
    }
    let inv_denom = inv_s.rem(&hz, p, ops);
    let u_plus_w = w
        .add(&Poly::constant(u_val, p), p, ops)
        .scale(2 % p, p, ops)
        .rem(&hz, p, ops);
    let mut cur = u_plus_w.mul(&inv_denom, p, ops).rem(&hz, p, ops);
    let x_poly = Poly::x_minus(0, p);
    let mut proj = [0u64; 3];
    for item in &mut proj {
        *item = cur.coeff(2);
        cur = cur.mul(&x_poly, p, ops).rem(&hz, p, ops);
    }
    if proj == [0, 0, 0] {
        return None;
    }
    for k in (0..3).rev() {
        if proj[k] != 0 {
            let inv = fp_inv(p, proj[k], ops);
            return Some([
                fp_mul(p, proj[0], inv, ops),
                fp_mul(p, proj[1], inv, ops),
                fp_mul(p, proj[2], inv, ops),
            ]);
        }
    }
    None
}

fn rank_and_nullspace_mod_p(
    mut mat: Vec<Vec<u64>>,
    ncols: usize,
    p: u64,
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
        let inv_pv = inv_mod_u64_uncounted(mat[row][col], p);
        for slot in mat[row].iter_mut().take(ncols).skip(col) {
            *slot = (*slot * inv_pv) % p;
        }
        for r in 0..nrows {
            if r != row && mat[r][col] != 0 {
                let factor = mat[r][col];
                for c in col..ncols {
                    let sub = (factor * mat[row][c]) % p;
                    mat[r][c] = if mat[r][c] >= sub {
                        mat[r][c] - sub
                    } else {
                        mat[r][c] + p - sub
                    };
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
            let v = mat[r_idx][free_c];
            vec_ns[pc] = if v == 0 { 0 } else { p - v };
        }
        basis.push(vec_ns);
    }
    (rank, basis)
}

pub fn eval_sextic(
    coeffs: &[u64; SEXTIC_MONOMIALS],
    pt: [u64; 3],
    p: u64,
    ops: &mut OpCounter,
) -> u64 {
    let mut pw = [[1u64; 7]; 3];
    for m in 0..3 {
        for e in 1..=6 {
            pw[m][e] = fp_mul(p, pw[m][e - 1], pt[m], ops);
        }
    }
    let mut acc = 0u64;
    let mut idx = 0usize;
    for i in 0..=6 {
        for j in 0..=(6 - i) {
            let k = 6 - i - j;
            let c = coeffs[idx];
            idx += 1;
            if c != 0 {
                let m01 = fp_mul(p, pw[0][i], pw[1][j], ops);
                let mon = fp_mul(p, m01, pw[2][k], ops);
                acc = fp_add(p, acc, fp_mul(p, c, mon, ops), ops);
            }
        }
    }
    acc
}

/// Evaluate `(G_6(pt), grad(G_6)(pt))` simultaneously.
pub fn eval_sextic_and_grad(
    coeffs: &[u64; SEXTIC_MONOMIALS],
    pt: [u64; 3],
    p: u64,
    ops: &mut OpCounter,
) -> (u64, [u64; 3]) {
    let mut pw = [[1u64; 7]; 3];
    for m in 0..3 {
        for e in 1..=6 {
            pw[m][e] = fp_mul(p, pw[m][e - 1], pt[m], ops);
        }
    }
    let mut val = 0u64;
    let mut grad = [0u64; 3];
    let mut idx = 0usize;
    for i in 0..=6 {
        for j in 0..=(6 - i) {
            let k = 6 - i - j;
            let c = coeffs[idx];
            idx += 1;
            if c == 0 {
                continue;
            }
            let mon = fp_mul(p, fp_mul(p, pw[0][i], pw[1][j], ops), pw[2][k], ops);
            val = fp_add(p, val, fp_mul(p, c, mon, ops), ops);
            if i > 0 {
                let t = fp_mul(
                    p,
                    (i as u64) % p,
                    fp_mul(p, pw[0][i - 1], fp_mul(p, pw[1][j], pw[2][k], ops), ops),
                    ops,
                );
                grad[0] = fp_add(p, grad[0], fp_mul(p, c, t, ops), ops);
            }
            if j > 0 {
                let t = fp_mul(
                    p,
                    (j as u64) % p,
                    fp_mul(p, pw[1][j - 1], fp_mul(p, pw[0][i], pw[2][k], ops), ops),
                    ops,
                );
                grad[1] = fp_add(p, grad[1], fp_mul(p, c, t, ops), ops);
            }
            if k > 0 {
                let t = fp_mul(
                    p,
                    (k as u64) % p,
                    fp_mul(p, pw[2][k - 1], fp_mul(p, pw[0][i], pw[1][j], ops), ops),
                    ops,
                );
                grad[2] = fp_add(p, grad[2], fp_mul(p, c, t, ops), ops);
            }
        }
    }
    (val, grad)
}

/// Verify that a singular point `pt` (`G_6(pt) == 0`, `grad(pt) == 0`) is an **ordinary double
/// point (node)** by checking that the 2x2 Hessian determinant in its affine chart is nonzero mod `p`.
pub fn is_ordinary_node(
    coeffs: &[u64; SEXTIC_MONOMIALS],
    pt: [u64; 3],
    p: u64,
    ops: &mut OpCounter,
) -> bool {
    // Choose affine chart coordinate `chart in {2, 1, 0}` with `pt[chart] != 0`.
    let (u_var, v_var) = if pt[2] != 0 {
        (0usize, 1usize)
    } else if pt[1] != 0 {
        (0usize, 2usize)
    } else {
        (1usize, 2usize)
    };
    let mut pw = [[1u64; 7]; 3];
    for m in 0..3 {
        for e in 1..=6 {
            pw[m][e] = fp_mul(p, pw[m][e - 1], pt[m], ops);
        }
    }
    let mut h_uu = 0u64;
    let mut h_vv = 0u64;
    let mut h_uv = 0u64;
    let mut idx = 0usize;
    for i in 0..=6 {
        for j in 0..=(6 - i) {
            let k = 6 - i - j;
            let c = coeffs[idx];
            idx += 1;
            if c == 0 {
                continue;
            }
            let exps = [i, j, k];
            let eu = exps[u_var];
            let ev = exps[v_var];
            let w_var = 3 - u_var - v_var;
            let ew = exps[w_var];
            if eu >= 2 {
                let coeff = ((eu * (eu - 1)) as u64) % p;
                let mon = fp_mul(
                    p,
                    pw[u_var][eu - 2],
                    fp_mul(p, pw[v_var][ev], pw[w_var][ew], ops),
                    ops,
                );
                h_uu = fp_add(p, h_uu, fp_mul(p, fp_mul(p, c, coeff, ops), mon, ops), ops);
            }
            if ev >= 2 {
                let coeff = ((ev * (ev - 1)) as u64) % p;
                let mon = fp_mul(
                    p,
                    pw[v_var][ev - 2],
                    fp_mul(p, pw[u_var][eu], pw[w_var][ew], ops),
                    ops,
                );
                h_vv = fp_add(p, h_vv, fp_mul(p, fp_mul(p, c, coeff, ops), mon, ops), ops);
            }
            if eu >= 1 && ev >= 1 {
                let coeff = ((eu * ev) as u64) % p;
                let mon = fp_mul(
                    p,
                    pw[u_var][eu - 1],
                    fp_mul(p, pw[v_var][ev - 1], pw[w_var][ew], ops),
                    ops,
                );
                h_uv = fp_add(p, h_uv, fp_mul(p, fp_mul(p, c, coeff, ops), mon, ops), ops);
            }
        }
    }
    let det = fp_sub(p, fp_mul(p, h_uu, h_vv, ops), fp_sqr(p, h_uv, ops), ops);
    det != 0
}

pub fn is_smooth_sextic_point(
    coeffs: &[u64; SEXTIC_MONOMIALS],
    pt: [u64; 3],
    p: u64,
    ops: &mut OpCounter,
) -> bool {
    let (val, grad) = eval_sextic_and_grad(coeffs, pt, p, ops);
    val == 0 && grad != [0, 0, 0]
}

/// Build and certify a strictly ordinary non-special Genus-5 `Phi_5` plane-sextic (`d(5) = 6`)
/// model over `F_p`, enforcing `j(h) != 0, 1728`, `Delta(h) != 0`, and `rank(M_HW(C_5)) == 5`.
pub fn build_certified_phi5_model(p: u64, seed: u64) -> Result<Phi5ResolventModel, String> {
    if p <= 29 {
        return Err("build_certified_phi5_model requires p >= 31".into());
    }
    let mut rng = SplitMix64::new(seed ^ p.wrapping_mul(0x5555_6666_7777_8888));
    let mons5 = degree_d_exponents(5);
    let mons6 = degree_d_exponents(6);

    for _attempt in 0..256 {
        let a = 1 + rng.gen_range_u64(p - 1);
        let b = 1 + rng.gen_range_u64(p - 1);
        if assert_nonspecial_elliptic_or_cubic(p, a, b).is_err() {
            continue;
        }
        let w1 = rng.gen_range_u64(p);
        let mut ops = OpCounter::default();

        let three_w1_sq = (3 * ((w1 * w1) % p)) % p;
        let four_a = (4 * a) % p;
        let sum_d = (three_w1_sq + four_a) % p;
        let disc = if sum_d == 0 { 0 } else { p - sum_d };
        let Some(sd) = sqrt_mod_uncounted(disc, p) else {
            continue;
        };
        if sd == 0 {
            continue;
        }
        let inv2 = p.div_ceil(2);
        let u1 = (((sd + p - w1) % p) * inv2) % p;
        if u1 == w1 {
            continue;
        }

        let mut w5_c = [0u64; 6];
        for c in w5_c.iter_mut().take(5) {
            *c = rng.gen_range_u64(p);
        }
        w5_c[5] = 1;
        let w5 = Poly::from_slice(&w5_c, p);
        let w = w5.mul(&Poly::x_minus(w1, p), p, &mut ops);
        let dw = w.deriv(p, &mut ops);
        if w.gcd_monic(&dw, p, &mut ops).deg() != 0 {
            continue;
        }
        let h_deriv = Poly::from_slice(&[a, 0, 3 % p], p);
        if w.gcd_monic(&h_deriv, p, &mut ops).deg() != 0 {
            continue;
        }
        let h_poly = Poly::from_slice(&[b, a, 0, 1], p);
        let Some(t_z) = charpoly_deg6_mod_w(&h_poly, &w, p) else {
            continue;
        };
        let dt_z = t_z.deriv(p, &mut ops);
        if t_z.gcd_monic(&dt_z, p, &mut ops).deg() != 0 {
            continue;
        }
        let th = t_z.compose(&h_poly, p, &mut ops);
        let (f12, rem) = th.divrem(&w, p, &mut ops);
        if !rem.is_zero() || f12.deg() != 12 || f12.lead() != 1 {
            continue;
        }
        let df12 = f12.deriv(p, &mut ops);
        if f12.gcd_monic(&df12, p, &mut ops).deg() != 0 || f12.gcd_monic(&w, p, &mut ops).deg() != 0
        {
            continue;
        }
        if f12.eval(u1, p, &mut ops) != 0 {
            continue;
        }

        let f_shift = f12.compose(&Poly::from_slice(&[u1, 1], p), p, &mut ops);
        if f_shift.c[0] != 0 || f_shift.c[1] == 0 {
            continue;
        }
        let c1 = f_shift.c[1];
        let mut f11_c = [0u64; 12];
        f11_c[11] = 1;
        let mut c1_pow = 1u64;
        for m in 2..=12 {
            let cm = f_shift.coeff(m);
            f11_c[12 - m] = (cm * c1_pow) % p;
            c1_pow = (c1_pow * c1) % p;
        }
        let Ok((odd_curve, curve_cert)) = HyperCurve5::new_ordinary_nonspecial(p, &f11_c) else {
            continue;
        };

        let (s1, s2) = compute_s1_s2_g5(a, b, &f12, p);

        let mut plane_pts: Vec<[u64; 3]> = Vec::new();
        for x_odd in 1..p {
            let y2 = odd_curve.f.eval(x_odd, p, &mut ops);
            let Some(y_odd) = sqrt_mod_uncounted(y2, p) else {
                continue;
            };
            for y_signed in [y_odd, if y_odd == 0 { 0 } else { p - y_odd }] {
                let x_inv = inv_mod_u64_uncounted(x_odd, p);
                let x_even = (u1 + c1 * x_inv) % p;
                let x_inv6 = fp_pow(p, x_inv, 6, &mut ops);
                let y_even = (((c1 * y_signed) % p) * x_inv6) % p;
                let z = h_poly.eval(x_even, p, &mut ops);
                let s1_z = s1.eval(z, p, &mut ops);
                let y_ev2 = (y_even * y_even) % p;
                let wx = w.eval(x_even, p, &mut ops);
                let two_y_wx = (2 * ((y_even * wx) % p)) % p;
                let delta = (s1_z + p - y_ev2 + two_y_wx) % p;
                let Some(sd_u) = sqrt_mod_uncounted(delta, p) else {
                    continue;
                };
                if sd_u == 0 {
                    continue;
                }
                for u_root in [(y_even + sd_u) % p, (y_even + p - sd_u) % p] {
                    let pctx = Pi5FiberCtx {
                        p,
                        a,
                        b,
                        w: &w,
                        f12: &f12,
                        s1: &s1,
                    };
                    if let Some(pt) = eval_pi5_plane_point(z, u_root, pctx, &mut ops) {
                        if !plane_pts.contains(&pt) {
                            plane_pts.push(pt);
                        }
                    }
                }
                if y_odd == 0 {
                    break;
                }
            }
            if plane_pts.len() >= 56 {
                break;
            }
        }
        if plane_pts.len() < 34 {
            continue;
        }

        let mut mat5 = Vec::with_capacity(plane_pts.len());
        for pt in &plane_pts {
            let mut row = Vec::with_capacity(QUINTIC_MONOMIALS);
            for &(i, j, k) in &mons5 {
                let v0 = fp_pow(p, pt[0], i as u64, &mut ops);
                let v1 = fp_pow(p, pt[1], j as u64, &mut ops);
                let v2 = fp_pow(p, pt[2], k as u64, &mut ops);
                row.push((((v0 * v1) % p) * v2) % p);
            }
            mat5.push(row);
        }
        let (rank5, _) = rank_and_nullspace_mod_p(mat5, QUINTIC_MONOMIALS, p);
        if rank5 != QUINTIC_MONOMIALS {
            continue;
        }

        let mut mat6 = Vec::with_capacity(plane_pts.len());
        for pt in &plane_pts {
            let mut row = Vec::with_capacity(SEXTIC_MONOMIALS);
            for &(i, j, k) in &mons6 {
                let v0 = fp_pow(p, pt[0], i as u64, &mut ops);
                let v1 = fp_pow(p, pt[1], j as u64, &mut ops);
                let v2 = fp_pow(p, pt[2], k as u64, &mut ops);
                row.push((((v0 * v1) % p) * v2) % p);
            }
            mat6.push(row);
        }
        let (rank6, ns6) = rank_and_nullspace_mod_p(mat6, SEXTIC_MONOMIALS, p);
        if rank6 != SEXTIC_MONOMIALS - 1 || ns6.len() != 1 {
            continue;
        }
        let mut sextic_coeffs = [0u64; SEXTIC_MONOMIALS];
        sextic_coeffs.copy_from_slice(&ns6[0]);
        let mut ok_all = true;
        for &pt in &plane_pts {
            if eval_sextic(&sextic_coeffs, pt, p, &mut ops) != 0 {
                ok_all = false;
                break;
            }
        }
        if !ok_all {
            continue;
        }
        return Ok(Phi5ResolventModel {
            p,
            a,
            b,
            w,
            t_z,
            f12,
            s1,
            s2,
            u1,
            c1,
            odd_curve,
            curve_cert,
            sextic_coeffs,
            quintic_rank: rank5,
            sextic_rank: rank6,
            sampled_pts_verified: plane_pts.len(),
        });
    }
    Err(format!(
        "Failed to build certified ordinary non-special Phi_5 model at p={p}"
    ))
}

impl Phi5ResolventModel {
    /// Fast `O(p log p)` enumeration returning BOTH:
    /// - all smooth affine `F_p`-rational points `(x, y, 1)` on `D'_5`, AND
    /// - all projective `F_p`-rational **ordinary double points (nodes)** `[n_0, n_1, n_2]`
    ///   (both affine `z = 1` AND line at infinity `z = 0`), verified via `grad == 0` and
    ///   nonzero 2x2 Hessian determinant!
    pub fn enumerate_smooth_and_nodes_fast(
        &self,
        tab: &FieldTables,
        rng: &mut SplitMix64,
        ops: &mut OpCounter,
    ) -> (Vec<[u64; 3]>, Vec<[u64; 3]>) {
        let p = self.p;
        let mut xy_grid = [[0u64; 7]; 7];
        let mut idx = 0usize;
        for (i, row_grid) in xy_grid.iter_mut().enumerate() {
            for slot in row_grid.iter_mut().take(7 - i) {
                *slot = self.sextic_coeffs[idx];
                idx += 1;
            }
        }
        let x_poly = Poly::from_slice(&[0, 1], p);
        let mut smooth_pts = Vec::with_capacity((p as usize) + 64);
        let mut nodes = Vec::new();

        for x in 0..p {
            let mut x_pow = [1u64; 7];
            for e in 1..=6 {
                x_pow[e] = fp_mul(p, x_pow[e - 1], x, ops);
            }
            let mut y_c = [0u64; 7];
            for j in 0..=6 {
                let mut acc = 0u64;
                for i in 0..=(6 - j) {
                    if xy_grid[i][j] != 0 {
                        acc = fp_add(p, acc, fp_mul(p, xy_grid[i][j], x_pow[i], ops), ops);
                    }
                }
                y_c[j] = acc;
            }
            let py = Poly::from_slice(&y_c, p);
            let deg_y = py.deg();
            if deg_y <= 0 {
                continue;
            }
            let py_monic = py.make_monic(p, ops);
            let roots: Vec<u64> = if deg_y == 1 {
                vec![fp_neg(p, py_monic.c[0], ops)]
            } else if deg_y == 2 {
                if let Some([r1, r2]) = quad_roots_det(&py_monic, tab, ops) {
                    if r1 == r2 {
                        vec![r1]
                    } else {
                        vec![r1, r2]
                    }
                } else {
                    continue;
                }
            } else {
                let ctx = ModU::from_poly(p, &py_monic);
                let yp = ctx.to_poly(&ctx.pow_xpa(0, p, ops));
                let g = py_monic.gcd_monic(&yp.sub(&x_poly, p, ops), p, ops);
                if g.deg() <= 0 {
                    continue;
                }
                cz_roots(&g, tab, rng, false, ops).unwrap_or_default()
            };
            for y in roots {
                let pt = [x, y, 1];
                let (val, grad) = eval_sextic_and_grad(&self.sextic_coeffs, pt, p, ops);
                if val != 0 {
                    continue;
                }
                if grad != [0, 0, 0] {
                    smooth_pts.push(pt);
                } else if is_ordinary_node(&self.sextic_coeffs, pt, p, ops) && !nodes.contains(&pt)
                {
                    nodes.push(pt);
                }
            }
        }

        // Also check the line at infinity `z = 0`: points `[x, 1, 0]` and `[1, 0, 0]` for nodes!
        let mut inf_c = [0u64; 7];
        for i in 0..=6 {
            inf_c[i] = xy_grid[i][6 - i];
        }
        let p_inf = Poly::from_slice(&inf_c, p);
        if p_inf.deg() > 0 {
            let pm = p_inf.make_monic(p, ops);
            let ctx = ModU::from_poly(p, &pm);
            let xp = ctx.to_poly(&ctx.pow_xpa(0, p, ops));
            let g = pm.gcd_monic(&xp.sub(&x_poly, p, ops), p, ops);
            if g.deg() > 0 {
                if let Some(roots) = cz_roots(&g, tab, rng, false, ops) {
                    for x in roots {
                        let pt = [x, 1, 0];
                        let (val, grad) = eval_sextic_and_grad(&self.sextic_coeffs, pt, p, ops);
                        if val == 0
                            && grad == [0, 0, 0]
                            && is_ordinary_node(&self.sextic_coeffs, pt, p, ops)
                            && !nodes.contains(&pt)
                        {
                            nodes.push(pt);
                        }
                    }
                }
            }
        }
        let pt_inf_x = [1, 0, 0];
        let (val0, grad0) = eval_sextic_and_grad(&self.sextic_coeffs, pt_inf_x, p, ops);
        if val0 == 0
            && grad0 == [0, 0, 0]
            && is_ordinary_node(&self.sextic_coeffs, pt_inf_x, p, ops)
            && !nodes.contains(&pt_inf_x)
        {
            nodes.push(pt_inf_x);
        }

        (smooth_pts, nodes)
    }

    /// Homomorphic pushforward `Phi_5 + Pi_5` of a split degree-5 divisor `D = [u, v]` on
    /// `C_5^{odd}` onto 10 smooth `F_p`-points on `D'_5`.
    pub fn pushforward_divisor_to_sextic(
        &self,
        d: &Div5,
        tab: &FieldTables,
        rng: &mut SplitMix64,
        plane_col_map: &BTreeMap<[u64; 3], u32>,
        ops: &mut OpCounter,
    ) -> Option<[u32; 10]> {
        if d.deg as usize != GENUS {
            return None;
        }
        let p = self.p;
        let (u, v) = d.to_polys();
        if u.c[0] == 0 {
            return None;
        }
        let ctx = ModU::from_poly(p, &u);
        let xp = ctx.pow_xpa(0, p, ops);
        if xp[..GENUS] != ctx.base_xpa(0)[..GENUS] {
            return None;
        }
        let roots = cz_roots(&u, tab, rng, true, ops)?;
        if roots.len() != GENUS || roots.contains(&0) {
            return None;
        }
        let h_poly = Poly::from_slice(&[self.b, self.a, 0, 1], p);
        let x_invs = fp_batch_inv(p, &roots, ops);
        let mut out_cols = [0u32; 10];
        let mut ptr = 0usize;

        for idx in 0..GENUS {
            let x_odd = roots[idx];
            let y_odd = v.eval(x_odd, p, ops);
            let x_inv = x_invs[idx];
            let x_even = fp_add(p, self.u1, fp_mul(p, self.c1, x_inv, ops), ops);
            let x_inv2 = fp_sqr(p, x_inv, ops);
            let x_inv4 = fp_sqr(p, x_inv2, ops);
            let x_inv6 = fp_mul(p, x_inv4, x_inv2, ops);
            let y_even = fp_mul(p, fp_mul(p, self.c1, y_odd, ops), x_inv6, ops);

            let z = h_poly.eval(x_even, p, ops);
            let s1_z = self.s1.eval(z, p, ops);
            let y2 = fp_sqr(p, y_even, ops);
            let wx = self.w.eval(x_even, p, ops);
            let two_y_wx = fp_mul(p, 2 % p, fp_mul(p, y_even, wx, ops), ops);
            let delta = fp_add(p, fp_sub(p, s1_z, y2, ops), two_y_wx, ops);
            if tab.chi[delta as usize] != 1 {
                return None;
            }
            let sd = u64::from(tab.sqrt[delta as usize]);
            let u_r1 = fp_add(p, y_even, sd, ops);
            let u_r2 = fp_sub(p, y_even, sd, ops);
            for u_root in [u_r1, u_r2] {
                let pctx = Pi5FiberCtx {
                    p,
                    a: self.a,
                    b: self.b,
                    w: &self.w,
                    f12: &self.f12,
                    s1: &self.s1,
                };
                let pt = eval_pi5_plane_point(z, u_root, pctx, ops)?;
                let &col = plane_col_map.get(&pt)?;
                out_cols[ptr] = col;
                ptr += 1;
            }
        }
        Some(out_cols)
    }
}

/// Find a triple of non-collinear rational nodes `(i, j, k)` with `det[N_i, N_j, N_k] != 0 mod p`.
fn noncollinear_node_triples(nodes: &[[u64; 3]], p: u64) -> Vec<(usize, usize, usize)> {
    let mut out = Vec::new();
    let m = nodes.len();
    for i in 0..m {
        for j in (i + 1)..m {
            for k in (j + 1)..m {
                let mat = [
                    [nodes[i][0], nodes[j][0], nodes[k][0]],
                    [nodes[i][1], nodes[j][1], nodes[k][1]],
                    [nodes[i][2], nodes[j][2], nodes[k][2]],
                ];
                if det_3x3_mod_p(mat, p) != 0 {
                    out.push((i, j, k));
                }
            }
        }
    }
    out
}

/// Cross product of two projective points giving the homogeneous line `L = A x B`.
fn line_through(a: [u64; 3], b: [u64; 3], p: u64) -> [u64; 3] {
    [
        (a[1] * b[2] + p - (a[2] * b[1]) % p) % p,
        (a[2] * b[0] + p - (a[0] * b[2]) % p) % p,
        (a[0] * b[1] + p - (a[1] * b[0]) % p) % p,
    ]
}

#[inline]
fn eval_line(l: [u64; 3], pt: [u64; 3], p: u64, ops: &mut OpCounter) -> u64 {
    let t0 = fp_mul(p, l[0], pt[0], ops);
    let t1 = fp_mul(p, l[1], pt[1], ops);
    let t2 = fp_mul(p, l[2], pt[2], ops);
    fp_add(p, fp_add(p, t0, t1, ops), t2, ops)
}

/// Helper: convert smooth point index to sparse column (`u32::MAX` for pinned gauge `P_0`).
#[inline]
fn smooth_idx_to_col(idx_pt: usize, n_fb: usize, n_base_cols: usize) -> u32 {
    if idx_pt == 0 {
        u32::MAX
    } else if idx_pt < n_fb {
        (idx_pt - 1) as u32
    } else {
        (n_base_cols + (idx_pt - n_fb)) as u32
    }
}

/// Lead R3-L3: Coordinate-only `Phi_5` 5-Nodal Plane-Sextic HECDLP Solver.
///
/// Modes:
/// - `use_nodal_and_cremona = false`: Frozen Round-2 Line-Only `Phi_5` Baseline (`b = 1` scalar Wiedemann).
/// - `use_nodal_and_cremona = true`: Full Round-3 Lead R3-L3:
///   1. Node-Anchored (`deg 6 -> deg 4`) 4-point line pencil through every rational node,
///   2. 4-Node Conic (`deg 4`) pencil whenever `>= 4` rational nodes exist,
///   3. Cremona 3-Node Conic (`deg 6`) 6-point pencil (unlocking `p = 509 < 720`!),
///   4. Pointed-Line (`deg 6 -> deg 5`) `0LP/1LP/2LP` batched pencil with early exit,
///   5. `D_cap` 2-Core Contraction + Block Wiedemann (`b = 4`).
#[allow(clippy::too_many_arguments)]
pub fn solve_phi5_nodal_r3(
    model: &Phi5ResolventModel,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    d_cap: usize,
    use_nodal_and_cremona: bool,
    seed: u64,
) -> (SolveOutcome, Phi5NodalStats) {
    let curve = &model.odd_curve;
    let p = model.p;
    let mut stats = Phi5NodalStats::default();
    let mut out = SolveOutcome {
        arm: if use_nodal_and_cremona {
            "R3-L3-Phi5-NodalPencil"
        } else {
            "Frozen-R2-Phi5-PlaneSextic"
        },
        p,
        r,
        seed,
        ..SolveOutcome::default()
    };
    if assert_ordinary_nonspecial_curve(curve, None, Some(r)).is_err() {
        out.finalize();
        return (out, stats);
    }
    if !validate_subgroup_inputs(curve, d1, d2, r, &mut out.setup_ops, &mut out.group_ops) {
        out.finalize();
        return (out, stats);
    }
    if d2.is_identity() {
        out.recovered = Some(0);
        out.verified = true;
        out.finalize();
        return (out, stats);
    }

    let tab = FieldTables::new(p);
    let mut rng = SplitMix64::new(seed ^ 0x5555_AAAA_1111_9999);
    let (smooth_pts, nodes) =
        model.enumerate_smooth_and_nodes_fast(&tab, &mut rng, &mut out.setup_ops);
    let n_all = smooth_pts.len();
    stats.smooth_points = n_all;
    stats.rational_nodes = nodes.len();
    if n_all < 24 {
        out.capped_or_exhausted = true;
        out.finalize();
        return (out, stats);
    }

    let n_nodes_used = if use_nodal_and_cremona {
        nodes.len()
    } else {
        0
    };
    let n_fb = if use_nodal_and_cremona {
        ((n_all * 82) / 100).clamp(16.min(n_all), n_all)
    } else {
        ((n_all * 84) / 100).clamp(16.min(n_all), n_all)
    };
    out.fb_size = n_fb;

    // Column layout:
    //   0 .. (n_fb - 1): FB smooth points P_1 .. P_{n_fb - 1} (P_0 pinned to 0)
    //   col_h      = n_fb - 1                      (hyperplane class H - 6 P_0)
    //   col_off    = n_fb                          (pushforward constant class O_10 - 10 P_0)
    //   col_d1     = n_fb + 1                      (generator D_1)
    //   col_d2     = n_fb + 2                      (target D_2)
    //   col_hn[k]  = n_fb + 3 + k  (0..n_nodes)    (node-anchored class H_{N_k} - 4 P_0)
    //   n_base_cols = n_fb + 3 + n_nodes_used
    //   n_base_cols + lp_idx                       (plane LP smooth points)
    let col_h = (n_fb - 1) as u32;
    let col_off = n_fb as u32;
    let col_d1 = (n_fb + 1) as u32;
    let col_d2 = (n_fb + 2) as u32;
    let col_hn_base = (n_fb + 3) as u32;
    let n_base_cols = n_fb + 3 + n_nodes_used;

    let mut pt_to_col: BTreeMap<[u64; 3], u32> = BTreeMap::new();
    pt_to_col.insert(smooth_pts[0], u32::MAX);
    for (i, &pt) in smooth_pts[1..n_fb].iter().enumerate() {
        pt_to_col.insert(pt, i as u32);
    }
    for (i, &pt) in smooth_pts[n_fb..].iter().enumerate() {
        pt_to_col.insert(pt, (n_base_cols + i) as u32);
    }

    let mut rel_rows: Vec<RelRow> = Vec::new();
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex((n_all - n_fb) as u32);
    let mut count_0lp = 0usize;
    let target_surplus = n_fb + n_nodes_used + 88;

    let mut slope_buckets: Vec<Vec<usize>> = vec![Vec::new(); p as usize];
    let mut active_slopes: Vec<u64> = Vec::new();

    // =========================================================================
    // Stage 1A (Lead R3-L3): Node-Anchored Line Pencils (`deg 6 -> deg 4`, `1/24` split!)
    // =========================================================================
    if use_nodal_and_cremona {
        for (node_idx, &nd) in nodes.iter().enumerate() {
            let col_hn = col_hn_base + (node_idx as u32);
            for s in active_slopes.drain(..) {
                slope_buckets[s as usize].clear();
            }
            let mut inf_bucket: Vec<usize> = Vec::new();

            if nd[2] != 0 {
                // Affine node [nx, ny, 1]: pencil parameter t(P) = (y - ny) / (x - nx).
                let (nx, ny) = (nd[0], nd[1]);
                let mut valid_idx = Vec::with_capacity(n_all);
                let mut dxs = Vec::with_capacity(n_all);
                for (i, pt) in smooth_pts.iter().enumerate() {
                    if pt[0] == nx {
                        inf_bucket.push(i);
                    } else {
                        valid_idx.push(i);
                        dxs.push(fp_sub(p, pt[0], nx, &mut out.rel_ops));
                    }
                }
                let inv_dxs = fp_batch_inv(p, &dxs, &mut out.rel_ops);
                for k in 0..valid_idx.len() {
                    let i = valid_idx[k];
                    let dy = fp_sub(p, smooth_pts[i][1], ny, &mut out.rel_ops);
                    let m = fp_mul(p, dy, inv_dxs[k], &mut out.rel_ops);
                    let bucket = &mut slope_buckets[m as usize];
                    if bucket.is_empty() {
                        active_slopes.push(m);
                    }
                    bucket.push(i);
                }
            } else if nd[1] != 0 {
                // Node at infinity [nx, 1, 0]: parallel lines x - nx * y = c (ZERO inversions!).
                let nx = nd[0];
                for (i, pt) in smooth_pts.iter().enumerate() {
                    let c = fp_sub(
                        p,
                        pt[0],
                        fp_mul(p, nx, pt[1], &mut out.rel_ops),
                        &mut out.rel_ops,
                    );
                    let bucket = &mut slope_buckets[c as usize];
                    if bucket.is_empty() {
                        active_slopes.push(c);
                    }
                    bucket.push(i);
                }
            } else {
                // Node [1, 0, 0]: horizontal lines y = c (ZERO inversions!).
                for (i, pt) in smooth_pts.iter().enumerate() {
                    let c = pt[1];
                    let bucket = &mut slope_buckets[c as usize];
                    if bucket.is_empty() {
                        active_slopes.push(c);
                    }
                    bucket.push(i);
                }
            }

            // Harvest every 4-point split line through node `nd` (including vertical `inf_bucket`).
            let mut emit_node_line = |hits: &[usize]| {
                if hits.len() != 4 {
                    return;
                }
                out.trials += 1;
                let mut lp_verts = [0u32; 4];
                let mut n_lp = 0usize;
                for &idx_pt in hits {
                    if idx_pt >= n_fb {
                        lp_verts[n_lp] = (idx_pt - n_fb + 1) as u32;
                        n_lp += 1;
                    }
                }
                if n_lp > 2 {
                    return;
                }
                let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(5);
                for &idx_pt in hits {
                    let col = smooth_idx_to_col(idx_pt, n_fb, n_base_cols);
                    if col != u32::MAX {
                        pairs.push((col, 1));
                    }
                }
                pairs.push((col_hn, -1));
                rel_rows.push(RelRow::from_signed(&pairs, r));
                out.relations += 1;
                out.rels_by_lp[n_lp.min(2)] += 1;
                stats.node_anchored_deg4_rels += 1;
                if n_lp == 0 {
                    count_0lp += 1;
                } else if n_lp == 1 {
                    dsu.add_edge(0, lp_verts[0]);
                } else {
                    dsu.add_edge(lp_verts[0], lp_verts[1]);
                }
            };

            emit_node_line(&inf_bucket);
            for &m in &active_slopes {
                emit_node_line(&slope_buckets[m as usize]);
            }
        }

        // =========================================================================
        // Stage 1B (Lead R3-L3): 4-Node Conic Pencils (`deg 4`, `1/24` split!)
        // If `>= 4` rational nodes exist in general position, `C_1 = L_{12} L_{34}` and
        // `C_2 = L_{13} L_{24}` generate a 1-parameter conic pencil meeting `D'_5` in 4 residual
        // smooth points per conic with exact relation `sum_{j=1}^4 Q_j - (sum H_{N_i} - 2 H) = 0`!
        // =========================================================================
        if nodes.len() >= 4 {
            let m = nodes.len();
            let mut conic_pencils = 0usize;
            'quad_loop: for i0 in 0..m {
                for i1 in (i0 + 1)..m {
                    for i2 in (i1 + 1)..m {
                        for i3 in (i2 + 1)..m {
                            // Verify no 3 of the 4 nodes are collinear.
                            let quad = [i0, i1, i2, i3];
                            let mut general_pos = true;
                            for skip in 0..4 {
                                let mut cols = [[0u64; 3]; 3];
                                let mut ptr = 0;
                                for idx_q in 0..4 {
                                    if idx_q != skip {
                                        cols[0][ptr] = nodes[quad[idx_q]][0];
                                        cols[1][ptr] = nodes[quad[idx_q]][1];
                                        cols[2][ptr] = nodes[quad[idx_q]][2];
                                        ptr += 1;
                                    }
                                }
                                if det_3x3_mod_p(cols, p) == 0 {
                                    general_pos = false;
                                    break;
                                }
                            }
                            if !general_pos {
                                continue;
                            }
                            let l12 = line_through(nodes[i0], nodes[i1], p);
                            let l34 = line_through(nodes[i2], nodes[i3], p);
                            let l13 = line_through(nodes[i0], nodes[i2], p);
                            let l24 = line_through(nodes[i1], nodes[i3], p);

                            for s in active_slopes.drain(..) {
                                slope_buckets[s as usize].clear();
                            }
                            let mut valid_idx = Vec::with_capacity(n_all);
                            let mut nums = Vec::with_capacity(n_all);
                            let mut dens = Vec::with_capacity(n_all);
                            for (pi, &pt) in smooth_pts.iter().enumerate() {
                                let c1 = fp_mul(
                                    p,
                                    eval_line(l12, pt, p, &mut out.rel_ops),
                                    eval_line(l34, pt, p, &mut out.rel_ops),
                                    &mut out.rel_ops,
                                );
                                let c2 = fp_mul(
                                    p,
                                    eval_line(l13, pt, p, &mut out.rel_ops),
                                    eval_line(l24, pt, p, &mut out.rel_ops),
                                    &mut out.rel_ops,
                                );
                                // Skip smooth points on the degenerate pair lines (c1 == 0 or c2 == 0).
                                if c1 == 0 || c2 == 0 {
                                    continue;
                                }
                                valid_idx.push(pi);
                                nums.push(c1);
                                dens.push(c2);
                            }
                            let inv_dens = fp_batch_inv(p, &dens, &mut out.rel_ops);
                            for k in 0..valid_idx.len() {
                                let t = fp_mul(p, nums[k], inv_dens[k], &mut out.rel_ops);
                                // Also skip degenerate third line-pair t where C_1 - t C_2 splits into L_{14} L_{23}.
                                let bucket = &mut slope_buckets[t as usize];
                                if bucket.is_empty() {
                                    active_slopes.push(t);
                                }
                                bucket.push(valid_idx[k]);
                            }
                            // Compute degenerate parameter `t_deg` for L_{14} L_{23} by evaluating on a point on L_{14}.
                            let mid14 = [
                                (nodes[i0][0] + nodes[i3][0]) % p,
                                (nodes[i0][1] + nodes[i3][1]) % p,
                                (nodes[i0][2] + nodes[i3][2]) % p,
                            ];
                            let c1_d = fp_mul(
                                p,
                                eval_line(l12, mid14, p, &mut out.rel_ops),
                                eval_line(l34, mid14, p, &mut out.rel_ops),
                                &mut out.rel_ops,
                            );
                            let c2_d = fp_mul(
                                p,
                                eval_line(l13, mid14, p, &mut out.rel_ops),
                                eval_line(l24, mid14, p, &mut out.rel_ops),
                                &mut out.rel_ops,
                            );
                            let t_deg = if c2_d != 0 {
                                Some(fp_mul(
                                    p,
                                    c1_d,
                                    fp_inv(p, c2_d, &mut out.rel_ops),
                                    &mut out.rel_ops,
                                ))
                            } else {
                                None
                            };

                            for &t in &active_slopes {
                                if Some(t) == t_deg {
                                    continue;
                                }
                                let hits = &slope_buckets[t as usize];
                                if hits.len() != 4 {
                                    continue;
                                }
                                out.trials += 1;
                                let mut lp_verts = [0u32; 4];
                                let mut n_lp = 0usize;
                                for &idx_pt in hits {
                                    if idx_pt >= n_fb {
                                        lp_verts[n_lp] = (idx_pt - n_fb + 1) as u32;
                                        n_lp += 1;
                                    }
                                }
                                if n_lp > 2 {
                                    continue;
                                }
                                let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(9);
                                for &idx_pt in hits {
                                    let col = smooth_idx_to_col(idx_pt, n_fb, n_base_cols);
                                    if col != u32::MAX {
                                        pairs.push((col, 1));
                                    }
                                }
                                pairs.push((col_hn_base + i0 as u32, -1));
                                pairs.push((col_hn_base + i1 as u32, -1));
                                pairs.push((col_hn_base + i2 as u32, -1));
                                pairs.push((col_hn_base + i3 as u32, -1));
                                pairs.push((col_h, 2));
                                rel_rows.push(RelRow::from_signed(&pairs, r));
                                out.relations += 1;
                                out.rels_by_lp[n_lp.min(2)] += 1;
                                stats.four_node_conic_deg4_rels += 1;
                                if n_lp == 0 {
                                    count_0lp += 1;
                                } else if n_lp == 1 {
                                    dsu.add_edge(0, lp_verts[0]);
                                } else {
                                    dsu.add_edge(lp_verts[0], lp_verts[1]);
                                }
                            }
                            conic_pencils += 1;
                            if conic_pencils >= 5 {
                                break 'quad_loop;
                            }
                        }
                    }
                }
            }
        }
    }

    // =========================================================================
    // Stage 1C: Pointed-Line (`deg 6 -> deg 5`) `0LP/1LP/2LP` Batched Pencil Sieve
    // =========================================================================
    for a_idx in 0..n_all {
        if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_surplus {
            break;
        }
        let pa = smooth_pts[a_idx];
        let (xa, ya) = (pa[0], pa[1]);
        let mut b_indices = Vec::with_capacity(n_all - a_idx);
        let mut dxs = Vec::with_capacity(n_all - a_idx);
        for (b_idx, pb) in smooth_pts.iter().enumerate().skip(a_idx + 1) {
            if pb[0] == xa {
                continue;
            }
            b_indices.push(b_idx);
            dxs.push(fp_sub(p, pb[0], xa, &mut out.rel_ops));
        }
        if dxs.is_empty() {
            continue;
        }
        let inv_dxs = fp_batch_inv(p, &dxs, &mut out.rel_ops);
        for s in active_slopes.drain(..) {
            slope_buckets[s as usize].clear();
        }
        for k in 0..b_indices.len() {
            let b_idx = b_indices[k];
            let dy = fp_sub(p, smooth_pts[b_idx][1], ya, &mut out.rel_ops);
            let m = fp_mul(p, dy, inv_dxs[k], &mut out.rel_ops);
            let bucket = &mut slope_buckets[m as usize];
            if bucket.is_empty() {
                active_slopes.push(m);
            }
            bucket.push(b_idx);
            out.rel_ops.fadd += 2;
        }

        for &m in &active_slopes {
            let hits = &slope_buckets[m as usize];
            if hits.len() != 5 {
                continue;
            }
            out.trials += 1;
            let mut line_pts = [0usize; 6];
            line_pts[0] = a_idx;
            line_pts[1..6].copy_from_slice(hits);

            let mut lp_verts = [0u32; 6];
            let mut n_lp = 0usize;
            for &idx_pt in &line_pts {
                if idx_pt >= n_fb {
                    lp_verts[n_lp] = (idx_pt - n_fb + 1) as u32;
                    n_lp += 1;
                }
            }
            if n_lp > 3 {
                continue;
            }

            let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(7);
            for &idx_pt in &line_pts {
                let col = smooth_idx_to_col(idx_pt, n_fb, n_base_cols);
                if col != u32::MAX {
                    pairs.push((col, 1));
                }
            }
            pairs.push((col_h, -1));
            rel_rows.push(RelRow::from_signed(&pairs, r));
            out.relations += 1;
            out.rels_by_lp[n_lp.min(2)] += 1;
            stats.straight_line_rels += 1;
            if n_lp == 0 {
                count_0lp += 1;
            } else if n_lp == 1 {
                dsu.add_edge(0, lp_verts[0]);
            } else {
                dsu.add_edge(lp_verts[0], lp_verts[1]);
            }
        }
    }

    // =========================================================================
    // Stage 1D (Lead R3-L3): Cremona 3-Node Conic 6-Point Sieve!
    // Automatically kicks in whenever straight lines + node pencils haven't reached
    // `target_surplus` (e.g. `p = 509 < 720`, shattering the straight-line threshold!!).
    // =========================================================================
    if use_nodal_and_cremona && count_0lp + dsu.total_cycle_rank_upper_bound() < target_surplus {
        let triples = noncollinear_node_triples(&nodes, p);
        for &(i0, i1, i2) in triples.iter().take(3) {
            if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_surplus {
                break;
            }
            let mat = [
                [nodes[i0][0], nodes[i1][0], nodes[i2][0]],
                [nodes[i0][1], nodes[i1][1], nodes[i2][1]],
                [nodes[i0][2], nodes[i1][2], nodes[i2][2]],
            ];
            let Some(t_mat) = inv_3x3_mod_p(mat, p) else {
                continue;
            };
            // Transform smooth points under `T` and apply Cremona involution `(u:v:w) -> (w/u, w/v, 1)`.
            let mut crem_orig_idx = Vec::with_capacity(n_all);
            let mut u_vals = Vec::with_capacity(n_all);
            let mut v_vals = Vec::with_capacity(n_all);
            let mut w_vals = Vec::with_capacity(n_all);
            for (orig_i, pt) in smooth_pts.iter().enumerate() {
                let u = eval_line(t_mat[0], *pt, p, &mut out.rel_ops);
                let v = eval_line(t_mat[1], *pt, p, &mut out.rel_ops);
                let w = eval_line(t_mat[2], *pt, p, &mut out.rel_ops);
                if u == 0 || v == 0 || w == 0 {
                    continue;
                }
                crem_orig_idx.push(orig_i);
                u_vals.push(u);
                v_vals.push(v);
                w_vals.push(w);
            }
            if crem_orig_idx.len() < 12 {
                continue;
            }
            let inv_u = fp_batch_inv(p, &u_vals, &mut out.rel_ops);
            let inv_v = fp_batch_inv(p, &v_vals, &mut out.rel_ops);
            let crem_pts: Vec<[u64; 2]> = (0..crem_orig_idx.len())
                .map(|k| {
                    [
                        fp_mul(p, w_vals[k], inv_u[k], &mut out.rel_ops),
                        fp_mul(p, w_vals[k], inv_v[k], &mut out.rel_ops),
                    ]
                })
                .collect();
            stats.cremona_charts_used += 1;

            let n_crem = crem_pts.len();
            for a_k in 0..n_crem {
                if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_surplus {
                    break;
                }
                let (xa, ya) = (crem_pts[a_k][0], crem_pts[a_k][1]);
                let mut b_ks = Vec::with_capacity(n_crem - a_k);
                let mut dxs = Vec::with_capacity(n_crem - a_k);
                for (b_k, pb) in crem_pts.iter().enumerate().skip(a_k + 1) {
                    if pb[0] == xa {
                        continue;
                    }
                    b_ks.push(b_k);
                    dxs.push(fp_sub(p, pb[0], xa, &mut out.rel_ops));
                }
                if dxs.is_empty() {
                    continue;
                }
                let inv_dxs = fp_batch_inv(p, &dxs, &mut out.rel_ops);
                for s in active_slopes.drain(..) {
                    slope_buckets[s as usize].clear();
                }
                for k in 0..b_ks.len() {
                    let b_k = b_ks[k];
                    let dy = fp_sub(p, crem_pts[b_k][1], ya, &mut out.rel_ops);
                    let m = fp_mul(p, dy, inv_dxs[k], &mut out.rel_ops);
                    // Exclude horizontal lines (`m == 0`, degenerate conic through `[1:0:0]`).
                    if m == 0 {
                        continue;
                    }
                    let bucket = &mut slope_buckets[m as usize];
                    if bucket.is_empty() {
                        active_slopes.push(m);
                    }
                    bucket.push(b_k);
                    out.rel_ops.fadd += 2;
                }
                for &m in &active_slopes {
                    let hits = &slope_buckets[m as usize];
                    if hits.len() != 5 {
                        continue;
                    }
                    // Exclude lines through origin `(0, 0)` (`y_int == ya - m*xa == 0`, degenerate conic!).
                    let y_int = fp_sub(p, ya, fp_mul(p, m, xa, &mut out.rel_ops), &mut out.rel_ops);
                    if y_int == 0 {
                        continue;
                    }
                    out.trials += 1;
                    let mut orig_pts = [0usize; 6];
                    orig_pts[0] = crem_orig_idx[a_k];
                    for j in 0..5 {
                        orig_pts[j + 1] = crem_orig_idx[hits[j]];
                    }
                    let mut lp_verts = [0u32; 6];
                    let mut n_lp = 0usize;
                    for &idx_pt in &orig_pts {
                        if idx_pt >= n_fb {
                            lp_verts[n_lp] = (idx_pt - n_fb + 1) as u32;
                            n_lp += 1;
                        }
                    }
                    if n_lp > 3 {
                        continue;
                    }
                    // Exact conic divisor relation:
                    // `sum_{j=1}^6 Q_j - (H_{N_0} + H_{N_1} + H_{N_2} - H) == 0`!
                    let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(10);
                    for &idx_pt in &orig_pts {
                        let col = smooth_idx_to_col(idx_pt, n_fb, n_base_cols);
                        if col != u32::MAX {
                            pairs.push((col, 1));
                        }
                    }
                    pairs.push((col_hn_base + i0 as u32, -1));
                    pairs.push((col_hn_base + i1 as u32, -1));
                    pairs.push((col_hn_base + i2 as u32, -1));
                    pairs.push((col_h, 1));
                    rel_rows.push(RelRow::from_signed(&pairs, r));
                    out.relations += 1;
                    out.rels_by_lp[n_lp.min(2)] += 1;
                    stats.cremona_3node_conic_rels += 1;
                    if n_lp == 0 {
                        count_0lp += 1;
                    } else if n_lp == 1 {
                        dsu.add_edge(0, lp_verts[0]);
                    } else {
                        dsu.add_edge(lp_verts[0], lp_verts[1]);
                    }
                }
            }
        }
    }

    // Determine active columns in the 2-core BEFORE target pushforward!
    let mut col_deg = vec![0usize; n_base_cols + (n_all - n_fb)];
    for row in &rel_rows {
        for &(c, _) in &row.entries {
            col_deg[c as usize] += 1;
        }
    }

    // Phase 2: Push forward 3 linearly independent linear combinations `W_k = [alpha_k] D_1 + [beta_k] D_2`
    // from `Jac(C_5^{odd})` onto `D'_5` via `Phi_5 + Pi_5`!
    const STEP_LEN: usize = 16;
    let mut step_table = Vec::with_capacity(STEP_LEN);
    for _ in 0..STEP_LEN {
        let a = 1 + (rng.next_u64() as u128 % (r - 1));
        let b = 1 + (rng.next_u64() as u128 % (r - 1));
        let p1 = scalar_mul_counted(curve, d1, a, &mut out.setup_ops, &mut out.group_ops);
        let p2 = scalar_mul_counted(curve, d2, b, &mut out.setup_ops, &mut out.group_ops);
        out.group_ops += 1;
        let s = curve.add(&p1, &p2, &mut out.setup_ops);
        step_table.push((s, a, b));
    }
    let mut w = step_table[0].0;
    let mut alpha = step_table[0].1;
    let mut beta = step_table[0].2;
    let mut transferred = 0usize;
    let target_transfers = if use_nodal_and_cremona { 3 } else { 4 };

    for step in 1..=250_000u64 {
        if step % 1024 == 0 || w.is_identity() {
            let a = 1 + (rng.next_u64() as u128 % (r - 1));
            let b = 1 + (rng.next_u64() as u128 % (r - 1));
            let p1 = scalar_mul_counted(curve, d1, a, &mut out.ind_ops, &mut out.group_ops);
            let p2 = scalar_mul_counted(curve, d2, b, &mut out.ind_ops, &mut out.group_ops);
            out.group_ops += 1;
            w = curve.add(&p1, &p2, &mut out.ind_ops);
            alpha = a;
            beta = b;
        } else {
            let idx = rng.gen_range_usize(STEP_LEN);
            let (ref s_div, sa, sb) = step_table[idx];
            out.group_ops += 1;
            w = curve.add(&w, s_div, &mut out.ind_ops);
            alpha = mod_r_add(r, alpha, sa);
            beta = mod_r_add(r, beta, sb);
        }

        let Some(cols10) =
            model.pushforward_divisor_to_sextic(&w, &tab, &mut rng, &pt_to_col, &mut out.ind_ops)
        else {
            continue;
        };
        if cols10
            .iter()
            .any(|&c| c != u32::MAX && col_deg[c as usize] < 2)
        {
            continue;
        }

        let mut entries: Vec<(u32, u128)> = Vec::with_capacity(13);
        for &c in &cols10 {
            if c != u32::MAX {
                entries.push((c, 1));
            }
        }
        entries.push((col_off, r - 1));
        entries.push((col_d1, mod_r_neg(r, alpha)));
        entries.push((col_d2, mod_r_neg(r, beta)));
        rel_rows.push(RelRow::from_mod_entries(entries, r));
        transferred += 1;
        if transferred >= target_transfers {
            break;
        }
    }

    if transferred < 3 {
        out.capped_or_exhausted = true;
        out.finalize();
        return (out, stats);
    }

    // Phase 3: Bounded-degree `D_cap` 2-Core Contraction + Block Wiedemann (`b = 4`) / Scalar (`b = 1`)!
    let protected = [col_d1 as usize, col_d2 as usize, col_off as usize];
    let c_res = contract_2core_dcap_multi(
        &rel_rows,
        n_base_cols,
        &protected,
        d_cap,
        24,
        r,
        &mut out.la_ops,
    );
    out.core_rows = c_res.core_rows;
    out.core_cols = c_res.core_cols;
    out.core_nnz = c_res.core_nnz;

    let cd1 = c_res.col_map_old_to_new.get(col_d1 as usize).copied();
    let cd2 = c_res.col_map_old_to_new.get(col_d2 as usize).copied();
    if let (Some(c1_u32), Some(c2_u32)) = (cd1, cd2) {
        if c1_u32 != u32::MAX && c2_u32 != u32::MAX {
            if let Some((d_hat, sol)) = solve_dlog_two_target_cols(
                &c_res.rows,
                c_res.n_cols,
                c1_u32 as usize,
                c2_u32 as usize,
                r,
                seed,
                use_nodal_and_cremona,
                &mut out.la_ops,
            ) {
                out.la_attempts = sol.attempts;
                stats.seq_spmv_passes = sol.seq_spmv_passes;
                if verify_candidate_scalar(
                    curve,
                    d1,
                    d2,
                    r,
                    d_hat,
                    &mut out.verify_ops,
                    &mut out.group_ops,
                ) {
                    out.recovered = Some(d_hat % r);
                    out.verified = true;
                }
            }
        }
    }
    out.finalize();
    (out, stats)
}

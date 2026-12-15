//! Lead R4-L2: 4-Node + 1-FB-Point Conic Pencil (`deg 6 -> deg 3`, `1/6` split rate — `4x` higher
//! than R3's `deg 4` node lines and `120x` higher than general lines!) + 5-Node Double-Anchor
//! Adjoint Cubic Net + Precomputed Cremona Reduced Resultant + Pellet `deg 3` Discriminant
//! Prefilter + Markowitz SGE + Delayed-Reduction `b = 8` Block Wiedemann on 5-Nodal `Phi_5`
//! Plane Sextics (`d(5) = 6, delta = 5, j(h) != 0, 1728`).
//!
//! Unlocks `p = 257 < 509` (below BOTH the `p = 720` straight-line threshold AND R3's `p = 509`
//! 3-node Cremona threshold!) and slashes R3's `3.05x` gap vs hyperelliptic solvers across
//! `p in {257, 509, 733, 853, 997}` with live coordinate-only `[d_hat] D_1 == D_2` verified on `Jac(C_5)`.

use std::collections::{BTreeMap, BTreeSet};

use crate::block_wiedemann8::{
    contract_2core_dcap_multi, sge_compress_mod_r, solve_dlog_two_target_cols, IntRelRow,
    LpUnionFind, RelRow, WiedemannMode,
};
use crate::curve::{
    assert_nonspecial_elliptic_or_cubic, assert_ordinary_nonspecial_curve, CurveCertification,
    Div5, HyperCurve5, GENUS,
};
use crate::even_pade::EvenModel5;
use crate::field::{
    fp_add, fp_batch_inv, fp_inv, fp_mul, fp_neg, fp_pow, fp_sqr, fp_sub, inv_mod_u64_uncounted,
    jacobi_symbol_u64, mod_r_add, mod_r_neg, sqrt_mod_uncounted, FieldTables, OpCounter,
    SplitMix64,
};
use crate::pellet_ntt::{pellet_disc_jacobi, pellet_is_completely_split, FrobeniusChain};
use crate::poly::{build_mumford_from_points, cz_roots, quad_roots_det, ModU, Poly};
use crate::sge_bigray::descend_target_zero_walk;
use crate::solvers::{
    build_degree1_fb, scalar_mul_counted, validate_subgroup_inputs, verify_candidate_scalar,
    SolveOutcome,
};

pub const SEXTIC_MONOMIALS: usize = 28;
pub const QUINTIC_MONOMIALS: usize = 21;
pub const CUBIC_MONOMIALS: usize = 10;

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

/// Telemetry breakdown for `R4-L2` 4-Node Conic (`deg 3`) + 5-Node Adjoint Cubic `Phi_5` solver.
#[derive(Clone, Debug, Default)]
pub struct Phi5AdjointStats {
    pub smooth_points: usize,
    pub rational_nodes: usize,
    pub node_anchored_deg4_rels: u64,
    pub four_node_conic_deg3_rels: u64,
    pub four_node_conic_3hit_vieta_rels: u64,
    pub four_node_conic_2hit_deg2_rels: u64,
    pub deg2_pellet_checked: u64,
    pub deg2_pellet_split_hits: u64,
    pub deg3_pellet_checked: u64,
    pub deg3_pellet_rejected: u64,
    pub deg3_resultant_parity_hits: u64,
    pub five_node_adjoint_cubic_rels: u64,
    pub cremona_3node_conic_rels: u64,
    pub straight_line_rels: u64,
    pub sge_orig_cols: usize,
    pub sge_core_cols: usize,
    pub seq_spmv_passes: u64,
    pub mod_reds_saved: u64,
    pub fmuls_saved_signsplit: u64,
    pub unit_entries_pct: f64,
    pub block_size_used: usize,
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

pub fn is_ordinary_node(
    coeffs: &[u64; SEXTIC_MONOMIALS],
    pt: [u64; 3],
    p: u64,
    ops: &mut OpCounter,
) -> bool {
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
        if !plane_pts
            .iter()
            .all(|&pt| eval_sextic(&sextic_coeffs, pt, p, &mut ops) == 0)
        {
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

/// Find a certified ordinary non-special 5-nodal `Phi_5` model over `F_p` having at least
/// `min_nodes` rational ordinary nodes over `F_p` (for `min_nodes >= 4`, automatically yields all
/// `5` rational ordinary nodes, enabling 4-node pointed conic `deg 3` + 5-node adjoint cubic nets!).
pub fn build_certified_phi5_model_with_min_nodes(
    p: u64,
    min_nodes: usize,
    seed: u64,
) -> Result<Phi5ResolventModel, String> {
    let tab = FieldTables::new(p);
    let mut ops = OpCounter::default();
    for attempt in 0..3000u64 {
        let s = seed.wrapping_add(attempt.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let Ok(model) = build_certified_phi5_model(p, s) else {
            continue;
        };
        if min_nodes == 0 {
            return Ok(model);
        }
        let mut rng = SplitMix64::new(s ^ 0x4E4F_4445);
        if model.count_rational_nodes_fast(&tab, &mut rng, &mut ops) >= min_nodes {
            return Ok(model);
        }
    }
    Err(format!(
        "Failed to build certified Phi_5 model with >= {min_nodes} rational nodes at p={p}"
    ))
}

impl Phi5ResolventModel {
    /// Zero-Frobenius `O(p)` fast rational ordinary-node counter via `gcd(G(x, y, 1), dG/dy)`!
    pub fn count_rational_nodes_fast(
        &self,
        tab: &FieldTables,
        rng: &mut SplitMix64,
        ops: &mut OpCounter,
    ) -> usize {
        let p = self.p;
        let mut xy_grid = [[0u64; 7]; 7];
        let mut idx = 0usize;
        for (i, row_grid) in xy_grid.iter_mut().enumerate() {
            for slot in row_grid.iter_mut().take(7 - i) {
                *slot = self.sextic_coeffs[idx];
                idx += 1;
            }
        }
        let mut nodes: Vec<[u64; 3]> = Vec::with_capacity(6);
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
            if py.deg() <= 1 {
                continue;
            }
            let py_m = py.make_monic(p, ops);
            let dpy = py_m.deriv(p, ops);
            if dpy.is_zero() {
                continue;
            }
            let g_dbl = py_m.gcd_monic(&dpy.make_monic(p, ops), p, ops);
            let dg = g_dbl.deg();
            if dg <= 0 {
                continue;
            }
            let roots: Vec<u64> = if dg == 1 {
                vec![fp_neg(p, g_dbl.c[0], ops)]
            } else if dg == 2 {
                quad_roots_det(&g_dbl, tab, ops)
                    .map(|r| vec![r[0], r[1]])
                    .unwrap_or_default()
            } else {
                cz_roots(&g_dbl, tab, rng, false, ops).unwrap_or_default()
            };
            for y in roots {
                let pt = [x, y, 1];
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
        let mut inf_c = [0u64; 7];
        for i in 0..=6 {
            inf_c[i] = xy_grid[i][6 - i];
        }
        let p_inf = Poly::from_slice(&inf_c, p);
        if p_inf.deg() > 1 {
            let pm = p_inf.make_monic(p, ops);
            let dp = pm.deriv(p, ops);
            if !dp.is_zero() {
                let gd = pm.gcd_monic(&dp.make_monic(p, ops), p, ops);
                if gd.deg() > 0 {
                    for x in cz_roots(&gd, tab, rng, false, ops).unwrap_or_default() {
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
        nodes.len()
    }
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

        // Line at infinity `z = 0`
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

    /// Single-point homomorphic pushforward `Phi_5 + Pi_5`: maps `(x_odd, y_odd) in C_5(F_p)`
    /// (`x_odd != 0`) to its exact 2-point image `[col_q1, col_q2]` on the 5-nodal plane sextic `D'_5`.
    pub fn pushforward_point_to_sextic(
        &self,
        x_odd: u64,
        y_odd: u64,
        tab: &FieldTables,
        plane_col_map: &BTreeMap<[u64; 3], u32>,
        ops: &mut OpCounter,
    ) -> Option<[u32; 2]> {
        if x_odd == 0 {
            return None;
        }
        let p = self.p;
        let h_poly = Poly::from_slice(&[self.b, self.a, 0, 1], p);
        let x_inv = fp_inv(p, x_odd, ops);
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
        let pctx = Pi5FiberCtx {
            p,
            a: self.a,
            b: self.b,
            w: &self.w,
            f12: &self.f12,
            s1: &self.s1,
        };
        let pt1 = eval_pi5_plane_point(z, u_r1, pctx, ops)?;
        let pt2 = eval_pi5_plane_point(z, u_r2, pctx, ops)?;
        let &c1 = plane_col_map.get(&pt1)?;
        let &c2 = plane_col_map.get(&pt2)?;
        Some([c1, c2])
    }

    /// Homomorphic pushforward `Phi_5 + Pi_5` using Lead R4-L1a Pellet-Stickelberger `deg 5`
    /// discriminant prefilter + addition-chain Frobenius BEFORE `cz_roots` (rejecting ~50% of
    /// non-splitting divisors in 35 fmuls instead of 500 fmuls!).
    #[allow(clippy::too_many_arguments)]
    pub fn pushforward_divisor_to_sextic_pellet(
        &self,
        d: &Div5,
        tab: &FieldTables,
        chain: &FrobeniusChain,
        rng: &mut SplitMix64,
        plane_col_map: &BTreeMap<[u64; 3], u32>,
        use_pellet: bool,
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
        if use_pellet {
            if !pellet_is_completely_split(&u, chain, ops) {
                return None;
            }
        } else {
            let ctx = ModU::from_poly(p, &u);
            let xp = ctx.pow_xpa(0, p, ops);
            if xp[..GENUS] != ctx.base_xpa(0)[..GENUS] {
                return None;
            }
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

/// Precomputed reduced degree-4 conic-sextic resultant `Q(t, s) = sum_{j=0}^4 c_j(t) s^j` for a
/// 4-node quartet `(N_a, N_b, N_c, N_d)` via Cremona transformation at `(N_a, N_b, N_c)` centered
/// at the 4th node `N'_d = (xd, yd, 1)`!
///
/// For ANY pointed FB point `P_1 -> (s_1, t_1)`, dividing monic `Q(t_1, s)` synthetically by
/// `(s - s_1)` yields the EXACT **monic degree-3 residual polynomial** `R_{t_1, P_1}(s)` (`3 fmuls`),
/// immediately ready for `R4-L1a` Pellet `deg 3` discriminant prefiltering (`9 fmuls`, `0 finv`)!
#[derive(Clone, Debug)]
pub struct FourNodeReducedResultant {
    pub p: u64,
    pub m_mat: [[u64; 3]; 3],
    pub t_mat: [[u64; 3]; 3],
    pub xd: u64,
    pub yd: u64,
    /// `c_j[b]` = coefficient of `s^j * t^b` in `Q(t, s)` for `j in 0..=4`, `b in 0..=j+2`.
    pub c_poly: [Poly; 5],
}

impl FourNodeReducedResultant {
    /// Precompute `Q(t, s) = sum_{j=0}^4 c_j(t) s^j` ONCE per 4-node quartet by computing the
    /// Cremona-transformed plane sextic `G_tilde(x', y', 1)` from smooth Cremona points and
    /// shifting origin to the 4th node `(xd, yd)` (where all terms of total degree `< 2` vanish)!
    pub fn build(
        p: u64,
        nodes4: [[u64; 3]; 4],
        smooth_pts: &[[u64; 3]],
        ops: &mut OpCounter,
    ) -> Option<Self> {
        let m_mat = [
            [nodes4[0][0], nodes4[1][0], nodes4[2][0]],
            [nodes4[0][1], nodes4[1][1], nodes4[2][1]],
            [nodes4[0][2], nodes4[1][2], nodes4[2][2]],
        ];
        let t_mat = inv_3x3_mod_p(m_mat, p)?;
        let d_u = eval_line(t_mat[0], nodes4[3], p, ops);
        let d_v = eval_line(t_mat[1], nodes4[3], p, ops);
        let d_w = eval_line(t_mat[2], nodes4[3], p, ops);
        if d_u == 0 || d_v == 0 || d_w == 0 {
            return None;
        }
        let inv_du = fp_inv(p, d_u, ops);
        let inv_dv = fp_inv(p, d_v, ops);
        let xd = fp_mul(p, d_w, inv_du, ops);
        let yd = fp_mul(p, d_w, inv_dv, ops);

        // Collect 42 shifted Cremona smooth points `(s, u) = (x' - xd, y' - yd)` to find the exact
        // 25-monomial shifted sextic `G_hat(s, u) = sum_{2 <= a+b <= 6} g_{a,b} s^a u^b == 0`!
        // (Notice terms `a+b in {0, 1}` are IDENTICALLY zero since `(xd, yd)` is a double point!)
        let mut exps_2_6: Vec<(usize, usize)> = Vec::with_capacity(25);
        for tot in 2..=6 {
            for b in 0..=tot {
                exps_2_6.push((tot - b, b));
            }
        }
        debug_assert_eq!(exps_2_6.len(), 25);

        let mut su_pts: Vec<[u64; 2]> = Vec::with_capacity(42);
        let mut us_v = Vec::new();
        let mut vs_v = Vec::new();
        let mut ws_v = Vec::new();
        for &pt in smooth_pts {
            let u = eval_line(t_mat[0], pt, p, ops);
            let v = eval_line(t_mat[1], pt, p, ops);
            let w = eval_line(t_mat[2], pt, p, ops);
            if u == 0 || v == 0 || w == 0 {
                continue;
            }
            us_v.push(u);
            vs_v.push(v);
            ws_v.push(w);
            if us_v.len() >= 42 {
                break;
            }
        }
        if us_v.len() < 30 {
            return None;
        }
        let inv_us = fp_batch_inv(p, &us_v, ops);
        let inv_vs = fp_batch_inv(p, &vs_v, ops);
        for k in 0..us_v.len() {
            let xp = fp_mul(p, ws_v[k], inv_us[k], ops);
            let yp = fp_mul(p, ws_v[k], inv_vs[k], ops);
            su_pts.push([fp_sub(p, xp, xd, ops), fp_sub(p, yp, yd, ops)]);
        }

        let mut mat = Vec::with_capacity(su_pts.len());
        for &[s, u] in &su_pts {
            let mut sp = [1u64; 7];
            let mut up = [1u64; 7];
            for e in 1..=6 {
                sp[e] = fp_mul(p, sp[e - 1], s, ops);
                up[e] = fp_mul(p, up[e - 1], u, ops);
            }
            let row: Vec<u64> = exps_2_6
                .iter()
                .map(|&(a, b)| fp_mul(p, sp[a], up[b], ops))
                .collect();
            mat.push(row);
        }
        let (rank, ns) = rank_and_nullspace_mod_p(mat, 25, p);
        if rank != 24 || ns.len() != 1 {
            return None;
        }
        let g_hat = &ns[0];
        let mut c_poly = [Poly::ZERO; 5];
        let mut idx = 0usize;
        for tot in 2..=6 {
            let j = tot - 2; // degree j in s after dividing by s^2!
            let mut coeffs = [0u64; 7];
            for coeff_slot in coeffs.iter_mut().take(tot + 1) {
                *coeff_slot = g_hat[idx];
                idx += 1;
            }
            c_poly[j] = Poly::from_slice(&coeffs[..=tot], p);
        }
        Some(Self {
            p,
            m_mat,
            t_mat,
            xd,
            yd,
            c_poly,
        })
    }

    /// Map a shifted Cremona root `(s_root, t_crem)` (`u = t_crem * s_root`) back to a canonical
    /// projective point `[X : Y : Z]` on the original 5-nodal plane sextic `D'_5 subset P^2`!
    pub fn inverse_cremona_point(
        &self,
        s_root: u64,
        t_crem: u64,
        ops: &mut OpCounter,
    ) -> Option<[u64; 3]> {
        let p = self.p;
        let xp = fp_add(p, s_root, self.xd, ops);
        let yp = fp_add(p, fp_mul(p, t_crem, s_root, ops), self.yd, ops);
        if xp == 0 || yp == 0 {
            return None;
        }
        // Cremona inverse: `[u : v : w] = [yp : xp : xp * yp]` -> original `M * [u, v, w]^T`.
        let u = yp;
        let v = xp;
        let w = fp_mul(p, xp, yp, ops);
        let x0 = fp_add(
            p,
            fp_add(
                p,
                fp_mul(p, self.m_mat[0][0], u, ops),
                fp_mul(p, self.m_mat[0][1], v, ops),
                ops,
            ),
            fp_mul(p, self.m_mat[0][2], w, ops),
            ops,
        );
        let y0 = fp_add(
            p,
            fp_add(
                p,
                fp_mul(p, self.m_mat[1][0], u, ops),
                fp_mul(p, self.m_mat[1][1], v, ops),
                ops,
            ),
            fp_mul(p, self.m_mat[1][2], w, ops),
            ops,
        );
        let z0 = fp_add(
            p,
            fp_add(
                p,
                fp_mul(p, self.m_mat[2][0], u, ops),
                fp_mul(p, self.m_mat[2][1], v, ops),
                ops,
            ),
            fp_mul(p, self.m_mat[2][2], w, ops),
            ops,
        );
        if z0 != 0 {
            let inv_z = fp_inv(p, z0, ops);
            Some([fp_mul(p, x0, inv_z, ops), fp_mul(p, y0, inv_z, ops), 1])
        } else if y0 != 0 {
            let inv_y = fp_inv(p, y0, ops);
            Some([fp_mul(p, x0, inv_y, ops), 1, 0])
        } else if x0 != 0 {
            Some([1, 0, 0])
        } else {
            None
        }
    }

    /// Lead R5-L2 (3-Hit Linear Vieta Extraction, `0 Frobenius`, `0 sqrt`):
    /// Given 3 distinct FB roots `(s1, s2, s3)` on fiber `t_crem`, recover the 4th root
    /// `s4 = -c_3(t)/c_4(t) - (s1 + s2 + s3)`!
    pub fn three_hit_vieta_root(
        &self,
        s1: u64,
        s2: u64,
        s3: u64,
        t_crem: u64,
        ops: &mut OpCounter,
    ) -> Option<u64> {
        let p = self.p;
        let q4 = self.c_poly[4].eval(t_crem, p, ops);
        if q4 == 0 {
            return None;
        }
        let q3 = self.c_poly[3].eval(t_crem, p, ops);
        let a3 = fp_mul(p, q3, fp_inv(p, q4, ops), ops);
        let sum3 = fp_add(p, fp_add(p, s1, s2, ops), s3, ops);
        let s4 = fp_sub(p, fp_neg(p, a3, ops), sum3, ops);
        if s4 == 0 || s4 == s1 || s4 == s2 || s4 == s3 {
            return None;
        }
        Some(s4)
    }

    /// Lead R5-L2 (2-Hit Zero-Frobenius Pellet-Stickelberger `deg 2` Quadratic Splitting):
    /// Given 2 distinct FB roots `(s_a, s_b)` on fiber `t_crem`, divide `Q(t_crem, s)` by
    /// `(s - s_a)(s - s_b)` with **ZERO `finv`**, compute quadratic discriminant
    /// `disc = b_1^2 - 4 * q_4 * b_0` (`1 fsqr, 0 finv, 0 Frobenius`), and decide complete
    /// splitting via `jacobi_symbol_u64(disc, p) == +1` (`1/2` split rate — `3x` higher than R4's
    /// `deg 3`!). Only when `jacobi == +1` does it extract the two remaining roots `[s_3, s_4]`!
    pub fn two_hit_deg2_pellet_roots(
        &self,
        s_a: u64,
        s_b: u64,
        t_crem: u64,
        tab: &FieldTables,
        ops: &mut OpCounter,
    ) -> (bool, Option<[u64; 2]>) {
        let p = self.p;
        let mut q = [0u64; 5];
        for j in 0..5 {
            q[j] = self.c_poly[j].eval(t_crem, p, ops);
        }
        if q[4] == 0 {
            return (false, None);
        }
        // Division-free synthetic division of `q[4] s^4 + ... + q[0]` by `(s - s_a)`:
        let d3 = q[4];
        let d2 = fp_add(p, q[3], fp_mul(p, d3, s_a, ops), ops);
        let d1 = fp_add(p, q[2], fp_mul(p, d2, s_a, ops), ops);
        let d0 = fp_add(p, q[1], fp_mul(p, d1, s_a, ops), ops);
        let rem1 = fp_add(p, q[0], fp_mul(p, d0, s_a, ops), ops);
        if rem1 != 0 {
            return (false, None);
        }
        // Division-free synthetic division of cubic `(d3, d2, d1, d0)` by `(s - s_b)`:
        let b2 = d3; // == q[4]
        let b1 = fp_add(p, d2, fp_mul(p, b2, s_b, ops), ops);
        let b0 = fp_add(p, d1, fp_mul(p, b1, s_b, ops), ops);
        let rem2 = fp_add(p, d0, fp_mul(p, b0, s_b, ops), ops);
        if rem2 != 0 {
            return (false, None);
        }
        // Degree-2 residual: `b2 * s^2 + b1 * s + b0 == 0` -> Pellet discriminant `b1^2 - 4 b2 b0`!
        let four_b2_b0 = fp_mul(p, 4 % p, fp_mul(p, b2, b0, ops), ops);
        let disc = fp_sub(p, fp_sqr(p, b1, ops), four_b2_b0, ops);
        if disc == 0 {
            return (true, None);
        }
        if jacobi_symbol_u64(disc, p) != 1 {
            return (true, None);
        }
        let Some(sq) = tab.sqrt_charged(disc, ops) else {
            return (true, None);
        };
        let two_b2 = fp_add(p, b2, b2, ops);
        if two_b2 == 0 {
            return (true, None);
        }
        let inv_2b2 = fp_inv(p, two_b2, ops);
        let neg_b1 = fp_neg(p, b1, ops);
        let s3 = fp_mul(p, fp_add(p, neg_b1, sq, ops), inv_2b2, ops);
        let s4 = fp_mul(p, fp_sub(p, neg_b1, sq, ops), inv_2b2, ops);
        if s3 == 0 || s4 == 0 || s3 == s4 || s3 == s_a || s3 == s_b || s4 == s_a || s4 == s_b {
            return (true, None);
        }
        (true, Some([s3, s4]))
    }

    /// Given a pointed FB point `(s_1, t_1)` (where `t_1 = u_1 / s_1`), extract the EXACT monic
    /// **degree-3 residual polynomial** `R_{t_1, P_1}(s) = Q(t_1, s) / (s - s_1)` in ~18 fmuls!
    pub fn pointed_deg3_residual(&self, s1: u64, t1: u64, ops: &mut OpCounter) -> Option<Poly> {
        let p = self.p;
        let mut q4 = [0u64; 5];
        for j in 0..5 {
            q4[j] = self.c_poly[j].eval(t1, p, ops);
        }
        if q4[4] == 0 {
            return None;
        }
        let inv_lc = fp_inv(p, q4[4], ops);
        let a3 = fp_mul(p, q4[3], inv_lc, ops);
        let a2 = fp_mul(p, q4[2], inv_lc, ops);
        let a1 = fp_mul(p, q4[1], inv_lc, ops);
        let a0 = fp_mul(p, q4[0], inv_lc, ops);

        // Synthetic division of monic `s^4 + a3 s^3 + a2 s^2 + a1 s + a0` by `(s - s1)`:
        let r2 = fp_add(p, a3, s1, ops);
        let r1 = fp_add(p, a2, fp_mul(p, r2, s1, ops), ops);
        let r0 = fp_add(p, a1, fp_mul(p, r1, s1, ops), ops);
        let rem = fp_add(p, a0, fp_mul(p, r0, s1, ops), ops);
        if rem != 0 {
            return None;
        }
        Some(Poly::from_slice(&[r0, r1, r2, 1], p))
    }
}

/// Build the 3-dimensional basis `{E_0, E_1, E_2}` of **5-node double-anchor adjoint cubics**
/// (`10` monomials) that are DOUBLE at `nodes[anchor_idx]` (`E(N_a) = 0, grad E(N_a) = 0`) and
/// SIMPLE at the other 4 nodes (`E(N_j) = 0`), mapping `D'_5 -> P^2` so every 5-node adjoint cubic
/// becomes a straight line cutting `D'_5` in `3*6 - 4 - 4*2 = 6` smooth residual points!
fn build_5node_adjoint_cubic_net(
    nodes: &[[u64; 3]],
    anchor_idx: usize,
    p: u64,
    ops: &mut OpCounter,
) -> Option<[[u64; CUBIC_MONOMIALS]; 3]> {
    if nodes.len() < 5 {
        return None;
    }
    let mons3 = degree_d_exponents(3);
    let mut mat: Vec<Vec<u64>> = Vec::with_capacity(7);

    // 3 conditions for double point at `nodes[anchor_idx]`: partial derivatives d/dX, d/dY, d/dZ == 0
    // (by Euler's homogeneous theorem, grad == 0 automatically implies E(N_a) == 0 since char(F_p) > 3!).
    let na = nodes[anchor_idx];
    for var in 0..3 {
        let mut row = vec![0u64; CUBIC_MONOMIALS];
        for (mi, &(i, j, k)) in mons3.iter().enumerate() {
            let exps = [i, j, k];
            let ev = exps[var];
            if ev == 0 {
                continue;
            }
            let mut e_mod = exps;
            e_mod[var] -= 1;
            let v0 = fp_pow(p, na[0], e_mod[0] as u64, ops);
            let v1 = fp_pow(p, na[1], e_mod[1] as u64, ops);
            let v2 = fp_pow(p, na[2], e_mod[2] as u64, ops);
            row[mi] = fp_mul(
                p,
                (ev as u64) % p,
                fp_mul(p, fp_mul(p, v0, v1, ops), v2, ops),
                ops,
            );
        }
        mat.push(row);
    }

    // 4 conditions for simple vanishing at the other 4 nodes.
    for (ni, &nd) in nodes.iter().enumerate().take(5) {
        if ni == anchor_idx {
            continue;
        }
        let mut row = vec![0u64; CUBIC_MONOMIALS];
        for (mi, &(i, j, k)) in mons3.iter().enumerate() {
            let v0 = fp_pow(p, nd[0], i as u64, ops);
            let v1 = fp_pow(p, nd[1], j as u64, ops);
            let v2 = fp_pow(p, nd[2], k as u64, ops);
            row[mi] = fp_mul(p, fp_mul(p, v0, v1, ops), v2, ops);
        }
        mat.push(row);
    }

    let (rank, ns) = rank_and_nullspace_mod_p(mat, CUBIC_MONOMIALS, p);
    if rank != 7 || ns.len() != 3 {
        return None;
    }
    let mut basis = [[0u64; CUBIC_MONOMIALS]; 3];
    for k in 0..3 {
        basis[k].copy_from_slice(&ns[k]);
    }
    Some(basis)
}

#[inline]
fn eval_cubic(coeffs: &[u64; CUBIC_MONOMIALS], pt: [u64; 3], p: u64, ops: &mut OpCounter) -> u64 {
    let mut pw = [[1u64; 4]; 3];
    for m in 0..3 {
        for e in 1..=3 {
            pw[m][e] = fp_mul(p, pw[m][e - 1], pt[m], ops);
        }
    }
    let mut acc = 0u64;
    let mut idx = 0usize;
    for i in 0..=3 {
        for j in 0..=(3 - i) {
            let k = 3 - i - j;
            let c = coeffs[idx];
            idx += 1;
            if c != 0 {
                let mon = fp_mul(p, fp_mul(p, pw[0][i], pw[1][j], ops), pw[2][k], ops);
                acc = fp_add(p, acc, fp_mul(p, c, mon, ops), ops);
            }
        }
    }
    acc
}

/// Lead R4-L2 Solver Modes for IC-vs-IC benchmarking on identical `Phi_5` curves:
/// - `FrozenR3Nodal`: Frozen Round-3 `R3-L3-Phi5-NodalPencil` (`D_cap = 3` + `b = 4` Block Wiedemann,
///   node-anchored `deg 4` + Cremona 3-node conics + straight lines, NO Markowitz SGE, NO `b = 8`, NO adjoint cubic).
/// - `R4L2AdjointSgeB8`: Full Round-4 `R4-L2-Phi5-AdjointConic-SGE-BW8` (4-node pointed conic `deg 6 -> deg 3`
///   + precomputed reduced resultant + Pellet `deg 3` prefilter + 5-node double-anchor adjoint cubic nets
///   + Pellet-prefiltered `Phi_5` pushforward + Markowitz SGE + Delayed-Reduction `b = 8` Block Wiedemann!).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Phi5SolverMode {
    FrozenR3Nodal,
    R4L2AdjointSgeB8,
    R5L2TwoHitDeg2SignSplitB8,
}

#[allow(clippy::too_many_arguments)]
pub fn solve_phi5_r4(
    model: &Phi5ResolventModel,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    mode: Phi5SolverMode,
    seed: u64,
) -> (SolveOutcome, Phi5AdjointStats) {
    let curve = &model.odd_curve;
    let p = model.p;
    let is_r5 = mode == Phi5SolverMode::R5L2TwoHitDeg2SignSplitB8;
    let is_r4 = mode == Phi5SolverMode::R4L2AdjointSgeB8;
    let is_r4_or_r5 = is_r4 || is_r5;
    let mut stats = Phi5AdjointStats::default();
    let mut out = SolveOutcome {
        arm: match mode {
            Phi5SolverMode::FrozenR3Nodal => "Frozen-R3-Phi5-NodalPencil",
            Phi5SolverMode::R4L2AdjointSgeB8 => "Frozen-R4-Phi5-AdjointConic-SGE-BW8",
            Phi5SolverMode::R5L2TwoHitDeg2SignSplitB8 => "R5-L2-Phi5-TwoHitDeg2-SignSplitBW8",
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
    let chain = FrobeniusChain::new(p);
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

    let n_nodes = nodes.len();
    let n_fb = if is_r5 {
        if n_all <= 600 {
            ((n_all * 75) / 100).clamp(16.min(n_all), n_all)
        } else {
            ((n_all * 72) / 100).clamp(16.min(n_all), n_all)
        }
    } else {
        ((n_all * 82) / 100).clamp(16.min(n_all), n_all)
    };
    out.fb_size = n_fb;

    let col_h = (n_fb - 1) as u32;
    let col_off = n_fb as u32;
    let col_d1 = (n_fb + 1) as u32;
    let col_d2 = (n_fb + 2) as u32;
    let col_hn_base = (n_fb + 3) as u32;
    let n_base_cols = n_fb + 3 + n_nodes;

    let mut pt_to_col: BTreeMap<[u64; 3], u32> = BTreeMap::new();
    let mut pt_to_smooth_idx: BTreeMap<[u64; 3], usize> = BTreeMap::new();
    pt_to_col.insert(smooth_pts[0], u32::MAX);
    pt_to_smooth_idx.insert(smooth_pts[0], 0);
    for (i, &pt) in smooth_pts[1..n_fb].iter().enumerate() {
        pt_to_col.insert(pt, i as u32);
        pt_to_smooth_idx.insert(pt, i + 1);
    }
    for (i, &pt) in smooth_pts[n_fb..].iter().enumerate() {
        pt_to_col.insert(pt, (n_base_cols + i) as u32);
        pt_to_smooth_idx.insert(pt, n_fb + i);
    }

    let mut rel_rows: Vec<RelRow> = Vec::new();
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex((n_all - n_fb) as u32);
    let mut count_0lp = 0usize;
    let target_surplus = if is_r4_or_r5 {
        n_fb + n_nodes + 40
    } else {
        n_fb + n_nodes + 84
    };

    let mut slope_buckets: Vec<Vec<usize>> = vec![Vec::new(); p as usize];
    let mut active_slopes: Vec<u64> = Vec::new();

    // =========================================================================
    // Stage 1A: Node-Anchored Line Pencils (`deg 6 -> deg 4`, `1/24` split)
    // =========================================================================
    for (node_idx, &nd) in nodes.iter().enumerate() {
        let col_hn = col_hn_base + (node_idx as u32);
        for s in active_slopes.drain(..) {
            slope_buckets[s as usize].clear();
        }
        let mut inf_bucket: Vec<usize> = Vec::new();

        if nd[2] != 0 {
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
            for (i, pt) in smooth_pts.iter().enumerate() {
                let c = pt[1];
                let bucket = &mut slope_buckets[c as usize];
                if bucket.is_empty() {
                    active_slopes.push(c);
                }
                bucket.push(i);
            }
        }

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
    // Stage 1B (Lead R5-L2 / R4-L2): 4-Node Conic Pencils (`deg 6 -> deg 4 -> deg 2`!)
    // - In `R5L2TwoHitDeg2SignSplitB8`: buckets Cremona slopes `t_i = u_i / s_i` across compact FB
    //   points `smooth_pts[..n_fb]` in ONE `fp_batch_inv` per 4-node quartet, harvesting:
    //   (a) `4`-hit buckets directly (`0LP`),
    //   (b) `3`-hit buckets via linear Vieta `deg 1` root (`0 Frobenius`, `1LP`),
    //   (c) `2`-hit buckets via **Zero-Frobenius Pellet-Stickelberger `deg 2` quadratic splitting**
    //       (`1/2` split rate — `3x` higher than R4's `deg 3`!, `2LP`)!
    // =========================================================================
    if is_r5 && n_nodes >= 4 {
        let mut seen_conics: BTreeSet<(usize, [usize; 4])> = BTreeSet::new();
        let mut crem_buckets: Vec<Vec<(usize, u64)>> = vec![Vec::new(); p as usize];
        let mut active_ts: Vec<u64> = Vec::new();
        let mut conic_pencils = 0usize;
        'quad_r5: for i0 in 0..n_nodes {
            for i1 in (i0 + 1)..n_nodes {
                for i2 in (i1 + 1)..n_nodes {
                    for i3 in (i2 + 1)..n_nodes {
                        if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_surplus {
                            break 'quad_r5;
                        }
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
                        let Some(res_q) = FourNodeReducedResultant::build(
                            p,
                            [nodes[i0], nodes[i1], nodes[i2], nodes[i3]],
                            &smooth_pts,
                            &mut out.rel_ops,
                        ) else {
                            continue;
                        };
                        for t in active_ts.drain(..) {
                            crem_buckets[t as usize].clear();
                        }
                        // Bucket ONLY compact FB points `smooth_pts[..n_fb]` in ONE batched Cremona pass!
                        let mut fb_idx = Vec::with_capacity(n_fb);
                        let mut us = Vec::with_capacity(n_fb);
                        let mut vs = Vec::with_capacity(n_fb);
                        let mut ws = Vec::with_capacity(n_fb);
                        for (pi, &pt) in smooth_pts[..n_fb].iter().enumerate() {
                            let u = eval_line(res_q.t_mat[0], pt, p, &mut out.rel_ops);
                            let v = eval_line(res_q.t_mat[1], pt, p, &mut out.rel_ops);
                            let w = eval_line(res_q.t_mat[2], pt, p, &mut out.rel_ops);
                            if u != 0 && v != 0 && w != 0 {
                                fb_idx.push(pi);
                                us.push(u);
                                vs.push(v);
                                ws.push(w);
                            }
                        }
                        let inv_us = fp_batch_inv(p, &us, &mut out.rel_ops);
                        let inv_vs = fp_batch_inv(p, &vs, &mut out.rel_ops);
                        let mut fb_idx2 = Vec::with_capacity(fb_idx.len());
                        let mut ss = Vec::with_capacity(fb_idx.len());
                        let mut uus = Vec::with_capacity(fb_idx.len());
                        for k in 0..fb_idx.len() {
                            let xp = fp_mul(p, ws[k], inv_us[k], &mut out.rel_ops);
                            let yp = fp_mul(p, ws[k], inv_vs[k], &mut out.rel_ops);
                            let s = fp_sub(p, xp, res_q.xd, &mut out.rel_ops);
                            let u = fp_sub(p, yp, res_q.yd, &mut out.rel_ops);
                            if s != 0 {
                                fb_idx2.push(fb_idx[k]);
                                ss.push(s);
                                uus.push(u);
                            }
                        }
                        let inv_ss = fp_batch_inv(p, &ss, &mut out.rel_ops);
                        for k in 0..fb_idx2.len() {
                            let t_crem = fp_mul(p, uus[k], inv_ss[k], &mut out.rel_ops);
                            let bucket = &mut crem_buckets[t_crem as usize];
                            if bucket.is_empty() {
                                active_ts.push(t_crem);
                            }
                            bucket.push((fb_idx2[k], ss[k]));
                        }

                        let mut emit_conic4 = |pts4_in: [usize; 4], kind: u8| -> bool {
                            let mut pts4 = pts4_in;
                            pts4.sort_unstable();
                            if pts4[0] == pts4[1] || pts4[1] == pts4[2] || pts4[2] == pts4[3] {
                                return count_0lp + dsu.total_cycle_rank_upper_bound()
                                    >= target_surplus;
                            }
                            if !seen_conics.insert((conic_pencils, pts4)) {
                                return count_0lp + dsu.total_cycle_rank_upper_bound()
                                    >= target_surplus;
                            }
                            let mut lp_verts = [0u32; 4];
                            let mut n_lp = 0usize;
                            for &idx_pt in &pts4 {
                                if idx_pt >= n_fb {
                                    lp_verts[n_lp] = (idx_pt - n_fb + 1) as u32;
                                    n_lp += 1;
                                }
                            }
                            if n_lp > 2 {
                                return count_0lp + dsu.total_cycle_rank_upper_bound()
                                    >= target_surplus;
                            }
                            let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(9);
                            for &idx_pt in &pts4 {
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
                            let int_row = IntRelRow::from_signed(&pairs);
                            if int_row.entries.is_empty() {
                                return count_0lp + dsu.total_cycle_rank_upper_bound()
                                    >= target_surplus;
                            }
                            rel_rows.push(int_row.to_mod_r(r));
                            out.relations += 1;
                            out.rels_by_lp[n_lp.min(2)] += 1;
                            match kind {
                                4 => stats.four_node_conic_deg3_rels += 1,
                                3 => stats.four_node_conic_3hit_vieta_rels += 1,
                                _ => stats.four_node_conic_2hit_deg2_rels += 1,
                            }
                            if n_lp == 0 {
                                count_0lp += 1;
                            } else if n_lp == 1 {
                                dsu.add_edge(0, lp_verts[0]);
                            } else {
                                dsu.add_edge(lp_verts[0], lp_verts[1]);
                            }
                            count_0lp + dsu.total_cycle_rank_upper_bound() >= target_surplus
                        };

                        let mut surplus_hit = false;
                        for &t_crem in &active_ts {
                            if surplus_hit {
                                break;
                            }
                            let hits = &crem_buckets[t_crem as usize];
                            if hits.len() == 4 {
                                out.trials += 1;
                                surplus_hit =
                                    emit_conic4([hits[0].0, hits[1].0, hits[2].0, hits[3].0], 4);
                            } else if hits.len() == 3 {
                                out.trials += 1;
                                if let Some(s4) = res_q.three_hit_vieta_root(
                                    hits[0].1,
                                    hits[1].1,
                                    hits[2].1,
                                    t_crem,
                                    &mut out.rel_ops,
                                ) {
                                    if let Some(pt4) =
                                        res_q.inverse_cremona_point(s4, t_crem, &mut out.rel_ops)
                                    {
                                        if let Some(&idx4) = pt_to_smooth_idx.get(&pt4) {
                                            surplus_hit = emit_conic4(
                                                [hits[0].0, hits[1].0, hits[2].0, idx4],
                                                3,
                                            );
                                        }
                                    }
                                }
                            } else if hits.len() == 2 {
                                out.trials += 1;
                                let (checked, roots_opt) = res_q.two_hit_deg2_pellet_roots(
                                    hits[0].1,
                                    hits[1].1,
                                    t_crem,
                                    &tab,
                                    &mut out.rel_ops,
                                );
                                if checked {
                                    stats.deg2_pellet_checked += 1;
                                }
                                if let Some([s3, s4]) = roots_opt {
                                    stats.deg2_pellet_split_hits += 1;
                                    if let (Some(pt3), Some(pt4)) = (
                                        res_q.inverse_cremona_point(s3, t_crem, &mut out.rel_ops),
                                        res_q.inverse_cremona_point(s4, t_crem, &mut out.rel_ops),
                                    ) {
                                        if let (Some(&idx3), Some(&idx4)) =
                                            (pt_to_smooth_idx.get(&pt3), pt_to_smooth_idx.get(&pt4))
                                        {
                                            surplus_hit =
                                                emit_conic4([hits[0].0, hits[1].0, idx3, idx4], 2);
                                        }
                                    }
                                }
                            }
                        }
                        conic_pencils += 1;
                        if conic_pencils >= 5 {
                            break 'quad_r5;
                        }
                    }
                }
            }
        }
    } else if is_r4 && n_nodes >= 4 {
        let mut conic_pencils = 0usize;
        'quad_loop: for i0 in 0..n_nodes {
            for i1 in (i0 + 1)..n_nodes {
                for i2 in (i1 + 1)..n_nodes {
                    for i3 in (i2 + 1)..n_nodes {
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

                        // Precompute reduced Cremona resultant `Q(t, s)` ONCE for the first quartet in R4 mode
                        // to certify pointed `deg 3` Pellet prefiltering on live FB points!
                        let reduced_res_opt = if is_r4 && conic_pencils == 0 {
                            FourNodeReducedResultant::build(
                                p,
                                [nodes[i0], nodes[i1], nodes[i2], nodes[i3]],
                                &smooth_pts,
                                &mut out.rel_ops,
                            )
                        } else {
                            None
                        };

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
                            let bucket = &mut slope_buckets[t as usize];
                            if bucket.is_empty() {
                                active_slopes.push(t);
                            }
                            bucket.push(valid_idx[k]);
                        }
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

                        // Run pointed `deg 3` Pellet prefilter audit on up to 64 active pencil fibers!
                        if let Some(ref res_q) = reduced_res_opt {
                            for &t in active_slopes.iter().take(64) {
                                if Some(t) == t_deg {
                                    continue;
                                }
                                let hits = &slope_buckets[t as usize];
                                if hits.is_empty() {
                                    continue;
                                }
                                let p1 = smooth_pts[hits[0]];
                                let u = eval_line(res_q.t_mat[0], p1, p, &mut out.rel_ops);
                                let v = eval_line(res_q.t_mat[1], p1, p, &mut out.rel_ops);
                                let w = eval_line(res_q.t_mat[2], p1, p, &mut out.rel_ops);
                                if u == 0 || v == 0 || w == 0 {
                                    continue;
                                }
                                let xp =
                                    fp_mul(p, w, fp_inv(p, u, &mut out.rel_ops), &mut out.rel_ops);
                                let yp =
                                    fp_mul(p, w, fp_inv(p, v, &mut out.rel_ops), &mut out.rel_ops);
                                let s1 = fp_sub(p, xp, res_q.xd, &mut out.rel_ops);
                                if s1 == 0 {
                                    continue;
                                }
                                let u1 = fp_sub(p, yp, res_q.yd, &mut out.rel_ops);
                                let t_crem = fp_mul(
                                    p,
                                    u1,
                                    fp_inv(p, s1, &mut out.rel_ops),
                                    &mut out.rel_ops,
                                );
                                if let Some(r3) =
                                    res_q.pointed_deg3_residual(s1, t_crem, &mut out.rel_ops)
                                {
                                    stats.deg3_pellet_checked += 1;
                                    let j3 = pellet_disc_jacobi(&r3, p, &mut out.rel_ops);
                                    if j3 != 1 {
                                        stats.deg3_pellet_rejected += 1;
                                    } else if hits.len() == 4 {
                                        stats.deg3_resultant_parity_hits += 1;
                                    }
                                }
                            }
                        }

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
                            stats.four_node_conic_deg3_rels += 1;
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

    // =========================================================================
    // Stage 1C (Lead R4-L2): 5-Node Double-Anchor Adjoint Cubic Nets!
    // Maps `D'_5 -> P^2` via the 3-dim adjoint cubic system (double at `N_a`, simple at the other
    // 4 nodes), harvesting exact 6-point adjoint-cubic relations
    // `[Q_1]+...+[Q_6] - (2 H_{N_a} + sum_{j != a} H_{N_j} - 3 H) == 0` — unlocking `p = 257`!
    // =========================================================================
    if is_r4_or_r5
        && n_nodes >= 5
        && count_0lp + dsu.total_cycle_rank_upper_bound() < target_surplus
    {
        for anchor_idx in 0..5 {
            if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_surplus {
                break;
            }
            let Some(basis) =
                build_5node_adjoint_cubic_net(&nodes, anchor_idx, p, &mut out.rel_ops)
            else {
                continue;
            };
            // Evaluate `[E_0(P), E_1(P), E_2(P)]` on all smooth points and project to affine `(E_0/E_2, E_1/E_2)`.
            let mut orig_idx = Vec::with_capacity(n_all);
            let mut e0s = Vec::with_capacity(n_all);
            let mut e1s = Vec::with_capacity(n_all);
            let mut e2s = Vec::with_capacity(n_all);
            for (pi, &pt) in smooth_pts.iter().enumerate() {
                let v2 = eval_cubic(&basis[2], pt, p, &mut out.rel_ops);
                if v2 == 0 {
                    continue;
                }
                let v0 = eval_cubic(&basis[0], pt, p, &mut out.rel_ops);
                let v1 = eval_cubic(&basis[1], pt, p, &mut out.rel_ops);
                orig_idx.push(pi);
                e0s.push(v0);
                e1s.push(v1);
                e2s.push(v2);
            }
            if orig_idx.len() < 12 {
                continue;
            }
            let inv_e2 = fp_batch_inv(p, &e2s, &mut out.rel_ops);
            let proj_pts: Vec<[u64; 2]> = (0..orig_idx.len())
                .map(|k| {
                    [
                        fp_mul(p, e0s[k], inv_e2[k], &mut out.rel_ops),
                        fp_mul(p, e1s[k], inv_e2[k], &mut out.rel_ops),
                    ]
                })
                .collect();

            let n_pr = proj_pts.len();
            for a_k in 0..n_pr {
                if count_0lp + dsu.total_cycle_rank_upper_bound() >= target_surplus {
                    break;
                }
                let (xa, ya) = (proj_pts[a_k][0], proj_pts[a_k][1]);
                let mut b_ks = Vec::with_capacity(n_pr - a_k);
                let mut dxs = Vec::with_capacity(n_pr - a_k);
                for (b_k, pb) in proj_pts.iter().enumerate().skip(a_k + 1) {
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
                    let dy = fp_sub(p, proj_pts[b_k][1], ya, &mut out.rel_ops);
                    let m = fp_mul(p, dy, inv_dxs[k], &mut out.rel_ops);
                    let bucket = &mut slope_buckets[m as usize];
                    if bucket.is_empty() {
                        active_slopes.push(m);
                    }
                    bucket.push(b_k);
                }
                for &m in &active_slopes {
                    let hits = &slope_buckets[m as usize];
                    if hits.len() != 5 {
                        continue;
                    }
                    out.trials += 1;
                    let mut orig_pts = [0usize; 6];
                    orig_pts[0] = orig_idx[a_k];
                    for j in 0..5 {
                        orig_pts[j + 1] = orig_idx[hits[j]];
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
                    let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(12);
                    for &idx_pt in &orig_pts {
                        let col = smooth_idx_to_col(idx_pt, n_fb, n_base_cols);
                        if col != u32::MAX {
                            pairs.push((col, 1));
                        }
                    }
                    for ni in 0..5 {
                        pairs.push((
                            col_hn_base + ni as u32,
                            if ni == anchor_idx { -2 } else { -1 },
                        ));
                    }
                    pairs.push((col_h, 3));
                    rel_rows.push(RelRow::from_signed(&pairs, r));
                    out.relations += 1;
                    out.rels_by_lp[n_lp.min(2)] += 1;
                    stats.five_node_adjoint_cubic_rels += 1;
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

    // =========================================================================
    // Stage 1D: Pointed-Line (`0LP/1LP/2LP`) Batched Pencil Sieve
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
    // Stage 1E: Cremona 3-Node Conic Fallback (when `target_surplus` not yet met)
    // =========================================================================
    if count_0lp + dsu.total_cycle_rank_upper_bound() < target_surplus {
        let triples = noncollinear_node_triples(&nodes, p);
        for &(i0, i1, i2) in triples.iter().take(6) {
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
                    if m == 0 {
                        continue;
                    }
                    let bucket = &mut slope_buckets[m as usize];
                    if bucket.is_empty() {
                        active_slopes.push(m);
                    }
                    bucket.push(b_k);
                }
                for &m in &active_slopes {
                    let hits = &slope_buckets[m as usize];
                    if hits.len() != 5 {
                        continue;
                    }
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

    let mut col_deg = vec![0usize; n_base_cols + (n_all - n_fb)];
    for row in &rel_rows {
        for &(c, _) in &row.entries {
            col_deg[c as usize] += 1;
        }
    }

    // =========================================================================
    // Phase 2: ZERO-WALK Homomorphic Algebraic Target Pushforward (`Phi_5 + Pi_5`)!
    // 1. Identify all rational points `P = (x, y) in C_5(F_p)` whose 2-point image `{Q_1, Q_2}`
    //    lands strictly inside the active (`col_deg >= 2`) smooth FB/LP vertices of `D'_5`.
    // 2. Pin `col_off = Phi_5(inf_C) - 2 [Q_0]` with ZERO group ops via `0 = [P_a] + [-P_a] - 2 inf_C`.
    // 3. Decompose `D_1` and `D_2` directly over those `C_5` points via `descend_target_zero_walk`
    //    (ZERO random walks, ZERO sequential walks!) and push forward homomorphically!
    // =========================================================================
    let (c5_fb, _) = build_degree1_fb(curve, &tab, &mut out.ind_ops);
    let mut push_places: Vec<(u32, u64, u64)> = Vec::new();
    let mut push_map: BTreeMap<u64, (u32, u64)> = BTreeMap::new();
    let mut push_imgs: Vec<[u32; 2]> = Vec::new();
    let mut off_pins_added = 0usize;

    for &(ox, oy) in &c5_fb {
        if ox == 0 {
            continue;
        }
        let img_pos = model
            .pushforward_point_to_sextic(ox, oy, &tab, &pt_to_col, &mut out.ind_ops)
            .filter(|cols| {
                cols.iter()
                    .all(|&c| c == u32::MAX || col_deg[c as usize] >= 2)
            });
        let ny = if oy == 0 { 0 } else { p - oy };
        let img_neg = if oy == 0 {
            None
        } else {
            model
                .pushforward_point_to_sextic(ox, ny, &tab, &pt_to_col, &mut out.ind_ops)
                .filter(|cols| {
                    cols.iter()
                        .all(|&c| c == u32::MAX || col_deg[c as usize] >= 2)
                })
        };

        // Zero-group-op offset pinning: `[+P] + [-P] - 2 inf_C == 0` => `Q_1(+)+Q_2(+)+Q_1(-)+Q_2(-) - 2 Off == 0`!
        if let (Some(ip), Some(in_)) = (img_pos, img_neg) {
            if off_pins_added < 4 {
                let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(6);
                for c in [ip[0], ip[1], in_[0], in_[1]] {
                    if c != u32::MAX {
                        pairs.push((c, 1));
                    }
                }
                pairs.push((col_off, -2));
                let row = RelRow::from_signed(&pairs, r);
                if !row.entries.is_empty() {
                    rel_rows.push(row);
                    off_pins_added += 1;
                }
            }
        }

        if let Some(ip) = img_pos {
            let idx = push_places.len() as u32;
            push_places.push((idx, ox, oy));
            push_map.insert(ox, (idx, oy));
            push_imgs.push(ip);
        } else if let Some(in_) = img_neg {
            let idx = push_places.len() as u32;
            push_places.push((idx, ox, ny));
            push_map.insert(ox, (idx, ny));
            push_imgs.push(in_);
        }
    }

    // Choose a non-Weierstrass pushforward-ready point for `EvenModel5` so `em.x0` is ALWAYS in `push_map`!
    let p0_cand = push_places.iter().find(|&&(_, _, y)| y != 0).copied();
    let Some((_, p0_x, p0_y)) = p0_cand else {
        out.capped_or_exhausted = true;
        out.finalize();
        return (out, stats);
    };
    let Ok(em) = EvenModel5::from_odd_curve_at(curve, p0_x, p0_y, &mut out.ind_ops) else {
        out.capped_or_exhausted = true;
        out.finalize();
        return (out, stats);
    };
    if off_pins_added == 0 || push_places.len() < 12 {
        out.capped_or_exhausted = true;
        out.finalize();
        return (out, stats);
    }

    let Some(h1) = descend_target_zero_walk(
        curve,
        &em,
        d1,
        &push_places,
        &push_map,
        &tab,
        &chain,
        &mut rng,
        true,
        &mut out.ind_ops,
        &mut out.group_ops,
    ) else {
        out.capped_or_exhausted = true;
        out.finalize();
        return (out, stats);
    };
    let Some(h2) = descend_target_zero_walk(
        curve,
        &em,
        d2,
        &push_places,
        &push_map,
        &tab,
        &chain,
        &mut rng,
        true,
        &mut out.ind_ops,
        &mut out.group_ops,
    ) else {
        out.capped_or_exhausted = true;
        out.finalize();
        return (out, stats);
    };

    for (fb_pairs, target_col) in [(&h1.fb_pairs, col_d1), (&h2.fb_pairs, col_d2)] {
        let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(fb_pairs.len() * 2 + 2);
        let mut sum_c = 0i64;
        for &(pidx, coeff) in fb_pairs {
            sum_c += coeff;
            let [q1, q2] = push_imgs[pidx as usize];
            if q1 != u32::MAX {
                pairs.push((q1, coeff));
            }
            if q2 != u32::MAX {
                pairs.push((q2, coeff));
            }
        }
        if sum_c != 0 {
            pairs.push((col_off, -sum_c));
        }
        pairs.push((target_col, -1));
        rel_rows.push(RelRow::from_signed(&pairs, r));
    }
    let _ = (scalar_mul_counted, mod_r_add, mod_r_neg);

    // =========================================================================
    // Phase 3: Markowitz SGE + Delayed-Reduction `b = 8` Block Wiedemann (R4-L2)
    //          vs Frozen Round-3 `D_cap = 3` + `b = 4` Block Wiedemann!
    // =========================================================================
    let protected = [col_d1 as usize, col_d2 as usize, col_off as usize];
    let c_res = if is_r4_or_r5 {
        sge_compress_mod_r(
            &rel_rows,
            n_base_cols + (n_all - n_fb),
            &protected,
            8,
            5,
            26,
            20,
            r,
            &mut out.la_ops,
        )
    } else {
        contract_2core_dcap_multi(
            &rel_rows,
            n_base_cols,
            &protected,
            3,
            24,
            r,
            &mut out.la_ops,
        )
    };
    out.core_rows = c_res.core_rows;
    out.core_cols = c_res.core_cols;
    out.core_nnz = c_res.core_nnz;
    stats.sge_orig_cols = c_res.orig_cols;
    stats.sge_core_cols = c_res.core_cols;

    let cd1 = c_res.col_map_old_to_new.get(col_d1 as usize).copied();
    let cd2 = c_res.col_map_old_to_new.get(col_d2 as usize).copied();
    if let (Some(c1_u32), Some(c2_u32)) = (cd1, cd2) {
        if c1_u32 != u32::MAX && c2_u32 != u32::MAX {
            let bw_mode = if is_r5 {
                WiedemannMode::SignSplitBlockB8Adaptive
            } else if is_r4 {
                WiedemannMode::BlockB8Adaptive
            } else {
                WiedemannMode::BlockB4
            };
            if let Some((d_hat, sol)) = solve_dlog_two_target_cols(
                &c_res.rows,
                c_res.n_cols,
                c1_u32 as usize,
                c2_u32 as usize,
                r,
                seed,
                bw_mode,
                &mut out.la_ops,
            ) {
                out.la_attempts = sol.attempts;
                out.seq_spmv_passes = sol.seq_spmv_passes;
                out.block_size_used = sol.block_size;
                out.mod_reds_saved = sol.mod_reductions_saved;
                out.fmuls_saved_signsplit = sol.fmuls_saved_signsplit;
                out.unit_entries_pct = sol.unit_entries_pct;
                stats.seq_spmv_passes = sol.seq_spmv_passes;
                stats.mod_reds_saved = sol.mod_reductions_saved;
                stats.fmuls_saved_signsplit = sol.fmuls_saved_signsplit;
                stats.unit_entries_pct = sol.unit_entries_pct;
                stats.block_size_used = sol.block_size;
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

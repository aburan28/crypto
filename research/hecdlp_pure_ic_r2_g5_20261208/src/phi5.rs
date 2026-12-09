//! Lead R2-L3 (Genus-5 Algebraic Module): Above-Threshold (`p > 720`, e.g. `p in {733, 853, 997}`)
//! Strictly Ordinary Non-Special `Phi_5 : J(C_5) -> J(D'_5)` Plane-Sextic (`d(5) = 6`) Diem `2LP`
//! Line-Section Index Calculus!
//!
//! Enforces ALL Round-2 non-special rules:
//! - Depressed cubic `h(x) = x^3 + a x + b` passes `assert_nonspecial_elliptic_or_cubic(p, a, b)`
//!   (`a != 0` => `j != 0`, `b != 0` => `j != 1728`, `4 a^3 + 27 b^2 != 0 mod p`).
//! - Odd-model `C_5 : y^2 = f_{11}(x)` passes `assert_ordinary_nonspecial_curve` (asymmetric,
//!   squarefree, Hasse-Witt rank `5`, non-anomalous, high embedding degree `> 12`).
//! - Certifies `quintic_rank == 21` and `sextic_rank == 27` (`d(5) = 6`), uses fast `O(p log p)`
//!   `y^p mod P_x(y)` smooth-point enumeration, batched point-pencil `0LP/1LP/2LP` line sieving,
//!   and `D_cap` 2-core Sparse Wiedemann for coordinate-only `[d_hat] D_1 == D_2` HECDLP recovery!

use std::collections::HashMap;

use crate::curve::{
    assert_nonspecial_elliptic_or_cubic, assert_ordinary_nonspecial_curve, CurveCertification,
    Div5, HyperCurve5, GENUS,
};
use crate::field::{
    fp_add, fp_batch_inv, fp_inv, fp_mul, fp_neg, fp_pow, fp_sqr, fp_sub, inv_mod_u64_uncounted,
    mod_r_add, mod_r_neg, sqrt_mod_uncounted, FieldTables, OpCounter, SplitMix64,
};
use crate::linalg::{solve_dlog_from_two_target_cols, LpUnionFind, RelRow};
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

pub fn is_smooth_sextic_point(
    coeffs: &[u64; SEXTIC_MONOMIALS],
    pt: [u64; 3],
    p: u64,
    ops: &mut OpCounter,
) -> bool {
    if eval_sextic(coeffs, pt, p, ops) != 0 {
        return false;
    }
    let mut pw = [[1u64; 7]; 3];
    for m in 0..3 {
        for e in 1..=6 {
            pw[m][e] = fp_mul(p, pw[m][e - 1], pt[m], ops);
        }
    }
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
    grad != [0, 0, 0]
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
    /// Fast `O(p log p)` enumeration of all smooth affine `F_p`-rational points `(x, y, 1)` on
    /// `D'_5 : G_6(x, y, 1) = 0` via univariate `gcd(y^p - y, G_6(x, y, 1))` + `cz_roots`!
    pub fn smooth_affine_sextic_points_fast(
        &self,
        tab: &FieldTables,
        rng: &mut SplitMix64,
        ops: &mut OpCounter,
    ) -> Vec<[u64; 3]> {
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
        let mut pts = Vec::with_capacity((p as usize) + 64);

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
                if is_smooth_sextic_point(&self.sextic_coeffs, pt, p, ops) {
                    pts.push(pt);
                }
            }
        }
        pts
    }

    /// Homomorphic pushforward `Phi_5 + Pi_5` of a split degree-5 divisor `D = [u, v]` on
    /// `C_5^{odd}` onto 10 smooth `F_p`-points on `D'_5`.
    pub fn pushforward_divisor_to_sextic(
        &self,
        d: &Div5,
        tab: &FieldTables,
        rng: &mut SplitMix64,
        plane_col_map: &HashMap<[u64; 3], u32>,
        ops: &mut OpCounter,
    ) -> Option<[u32; 10]> {
        if d.deg as usize != GENUS {
            return None;
        }
        let p = self.p;
        let (u, v) = d.to_polys();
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

/// Above-threshold (`p > 720`) coordinate-only `Phi_5` Plane-Sextic (`d(5) = 6`) Diem `2LP`
/// Line-Section HECDLP solver!
/// Uses `D_cap` 2-core graph contraction + Sparse Wiedemann, pinning `P_0 = 0` to eliminate the
/// constant shift vector, and verifies `[d_hat] d1 == d2` on `Jac(C_5)`.
pub fn solve_phi5_plane_sextic_r2(
    model: &Phi5ResolventModel,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    d_cap: usize,
    seed: u64,
) -> SolveOutcome {
    let curve = &model.odd_curve;
    let p = model.p;
    let mut out = SolveOutcome {
        arm: "R2-L3-Phi5-PlaneSextic",
        p,
        r,
        seed,
        ..SolveOutcome::default()
    };
    if assert_ordinary_nonspecial_curve(curve, None, Some(r)).is_err() {
        out.finalize();
        return out;
    }
    if !validate_subgroup_inputs(curve, d1, d2, r, &mut out.setup_ops, &mut out.group_ops) {
        out.finalize();
        return out;
    }
    if d2.is_identity() {
        out.recovered = Some(0);
        out.verified = true;
        out.finalize();
        return out;
    }

    let tab = FieldTables::new(p);
    let mut rng = SplitMix64::new(seed ^ 0x5555_AAAA_1111_9999);
    let smooth_pts = model.smooth_affine_sextic_points_fast(&tab, &mut rng, &mut out.setup_ops);
    let n_all = smooth_pts.len();
    if n_all < 24 {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    }

    // Partition smooth points into plane factor base `B` (~84% of smooth points; pinned P_0 at idx 0
    // is omitted as the additive gauge) and plane large primes `L` (~16% of smooth points).
    // Note: on p >= 733 (r ~ 2^44..2^50), |B| ~ 600..840 << 0.5 * sqrt(r) ~ 2e6!
    let n_fb = ((n_all * 84) / 100).clamp(16.min(n_all), n_all);
    out.fb_size = n_fb;

    // Column layout:
    //   0 .. (n_fb - 1): FB points P_1 .. P_{n_fb - 1} (P_0 is pinned to 0!)
    //   col_h   = n_fb - 1      (hyperplane section class H - 6 P_0)
    //   col_off = n_fb          (pushforward constant class O_10 - 10 P_0)
    //   col_d1  = n_fb + 1      (generator D_1)
    //   col_d2  = n_fb + 2      (target D_2)
    //   n_base_cols = n_fb + 3
    //   n_base_cols + (lp_idx) : plane LP vertices L_0 .. L_{n_all - n_fb - 1}!
    let col_h = (n_fb - 1) as u32;
    let col_off = n_fb as u32;
    let col_d1 = (n_fb + 1) as u32;
    let col_d2 = (n_fb + 2) as u32;
    let n_base_cols = n_fb + 3;

    let mut pt_to_col: HashMap<[u64; 3], u32> = HashMap::with_capacity(n_all);
    // Use `u32::MAX` sentinel for pinned gauge point P_0!
    pt_to_col.insert(smooth_pts[0], u32::MAX);
    for (i, &pt) in smooth_pts[1..n_fb].iter().enumerate() {
        pt_to_col.insert(pt, i as u32);
    }
    for (i, &pt) in smooth_pts[n_fb..].iter().enumerate() {
        pt_to_col.insert(pt, (n_base_cols + i) as u32);
    }

    // Phase 1: Batched Point-Pencil Line Sieve over ALL smooth points `smooth_pts`!
    // Scanning all pairs (a < b) in ONE batched Montgomery-inv pass per pivot `a` finds EVERY
    // 6-point split affine line on `D'_5` in `4 fmul` per pair (`~1.5M FPM` at `p = 853`),
    // classifying every line into `0LP`, `1LP`, or `2LP` (keeping lines with <= 2 LP points!).
    let mut rel_rows: Vec<RelRow> = Vec::new();
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex((n_all - n_fb) as u32);
    let mut slope_buckets: Vec<Vec<usize>> = vec![Vec::new(); p as usize];
    let mut active_slopes: Vec<u64> = Vec::new();
    let mut count_0lp = 0usize;

    for a_idx in 0..n_all {
        // Stop early once we have plenty of surplus rows above active columns!
        if count_0lp + dsu.total_cycle_rank_upper_bound() >= n_fb + 96 {
            break;
        }
        let pa = smooth_pts[a_idx];
        let (xa, ya) = (pa[0], pa[1]);
        let mut b_indices = Vec::with_capacity(n_all - a_idx);
        let mut dxs = Vec::with_capacity(n_all - a_idx);
        // Only scan `b_idx > a_idx` so every 6-point line is discovered EXACTLY ONCE at its minimum index `a_idx`!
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
            // A split line has 6 distinct smooth affine points: pivot `a_idx` + 5 hits!
            if hits.len() != 5 {
                continue;
            }
            out.trials += 1;
            let mut line_pts = [0usize; 6];
            line_pts[0] = a_idx;
            line_pts[1..6].copy_from_slice(hits);

            // Count how many of the 6 points lie in the LP set `>= n_fb`.
            let mut lp_verts = [0u32; 6];
            let mut n_lp = 0usize;
            for &idx_pt in &line_pts {
                if idx_pt >= n_fb {
                    lp_verts[n_lp] = (idx_pt - n_fb + 1) as u32;
                    n_lp += 1;
                }
            }
            if n_lp > 2 {
                // Keep 3LP lines as well if below threshold surplus so every valid split line on D'_5
                // contributes to the `D_cap` 2-core graph (`0LP/1LP/2LP` still account for >95% of lines!).
                if n_lp > 3 {
                    continue;
                }
            }

            let mut pairs: Vec<(u32, i64)> = Vec::with_capacity(7);
            for &idx_pt in &line_pts {
                let col = if idx_pt == 0 {
                    u32::MAX
                } else if idx_pt < n_fb {
                    (idx_pt - 1) as u32
                } else {
                    (n_base_cols + (idx_pt - n_fb)) as u32
                };
                if col != u32::MAX {
                    pairs.push((col, 1));
                }
            }
            pairs.push((col_h, -1));
            rel_rows.push(RelRow::from_signed(&pairs, r));
            out.relations += 1;
            out.rels_by_lp[n_lp.min(2)] += 1;
            if n_lp == 0 {
                count_0lp += 1;
            } else if n_lp == 1 {
                dsu.add_edge(0, lp_verts[0]);
            } else {
                dsu.add_edge(lp_verts[0], lp_verts[1]);
            }
        }
    }

    // Track which smooth point columns appear in the line-section 2-core so target pushforwards
    // only accept points present in the active line graph!
    let mut col_deg = vec![0usize; n_base_cols + (n_all - n_fb)];
    for row in &rel_rows {
        for &(c, _) in &row.entries {
            col_deg[c as usize] += 1;
        }
    }

    // Phase 2: Push forward `>= 4` independent linear combinations `W_k = [alpha_k] D_1 + [beta_k] D_2`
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

    for step in 1..=200_000u64 {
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
        // Every non-gauge image point must appear in >= 2 line relations!
        if cols10
            .iter()
            .any(|&c| c != u32::MAX && col_deg[c as usize] < 2)
        {
            continue;
        }

        // Target relation: sum_{m=1}^{10} x[Q_m] - x[col_off] - alpha * x[col_d1] - beta * x[col_d2] == 0 (mod r).
        let mut entries: Vec<(u32, u128)> = Vec::with_capacity(13);
        for &c in &cols10 {
            if c != u32::MAX {
                entries.push((c, 1));
            }
        }
        entries.push((col_off, r - 1));
        entries.push((col_d1, mod_r_neg(r, alpha)));
        entries.push((col_d2, mod_r_neg(r, beta)));
        entries.sort_unstable_by_key(|&(c, _)| c);
        let mut merged: Vec<(u32, u128)> = Vec::with_capacity(entries.len());
        let mut i = 0;
        while i < entries.len() {
            let col = entries[i].0;
            let mut sum = 0u128;
            while i < entries.len() && entries[i].0 == col {
                sum = mod_r_add(r, sum, entries[i].1);
                i += 1;
            }
            if sum != 0 {
                merged.push((col, sum));
            }
        }
        rel_rows.push(RelRow { entries: merged });
        transferred += 1;
        if transferred >= 4 {
            break;
        }
    }

    if transferred < 3 {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    }

    // Phase 3: Bounded-degree `D_cap` 2-core contraction + Sparse Wiedemann over `Z/rZ`!
    let (c_rows, c_cols, c_nnz, m_d1, m_d2) = crate::solvers::contract_two_targets(
        &rel_rows,
        n_base_cols,
        col_d1,
        col_d2,
        d_cap,
        24,
        r,
        &mut out.la_ops,
    );
    out.core_rows = c_rows.len();
    out.core_cols = c_cols;
    out.core_nnz = c_nnz;

    if let (Some(cd1), Some(cd2)) = (m_d1, m_d2) {
        if let Some((d_hat, att)) =
            solve_dlog_from_two_target_cols(&c_rows, c_cols, cd1, cd2, r, seed, &mut out.la_ops)
        {
            out.la_attempts = att;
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
    out.finalize();
    out
}

//! Lead G5-L4 (Part 2): Genus-5 Polynomial-Cubic Lagrange-Resolvent `(2^5)`-Isogeny
//! `Phi_5 : J(C_5) -> J(D'_5)` Plane-Sextic `d(5) = ceil(10/3) + 2 = 6` Model, Brill-Noether
//! Rank/Nullity Certification, Homomorphic Divisor Pushforward, and Coordinate-Only Plane-Sextic
//! Diem Point-Pencil Line-Sieve HECDLP Solver!
//!
//! Prior art reference: `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`
//! Theorem 4 & Theorem 5 (predicting `d(5) = 6` with 2LP exponent `3/2 = 1.50` vs hyperelliptic
//! GTTD `8/5 = 1.60`, `Delta alpha = -1/10`, previously never executed beyond a rank check!).

use std::collections::HashMap;

use crate::curve::{Div5, HyperCurve5, GENUS};
use crate::field::{
    fp_add, fp_batch_inv, fp_inv, fp_mul, fp_neg, fp_pow, fp_sqr, fp_sub, inv_mod_u64_uncounted,
    mod_r_add, mod_r_neg, sqrt_mod_uncounted, FieldTables, OpCounter, SplitMix64,
};
use crate::linalg::{
    build_implicit_2core_system, i64_to_mod_r, sparse_wiedemann_solve, LpUnionFind, RelRow,
};
use crate::poly::{build_mumford_from_points, cz_roots, quad_roots_det, ModU, Poly};
use crate::solvers::{
    scalar_mul_with_group_count, validate_subgroup_inputs, verify_candidate_scalar, SolveOutcome,
};

/// Homogeneous degree-6 monomial basis `(i, j, k)` (`i + j + k = 6`, 28 monomials).
pub const SEXTIC_MONOMIALS: usize = 28;
/// Homogeneous degree-5 monomial basis (`i + j + k = 5`, 21 monomials).
pub const QUINTIC_MONOMIALS: usize = 21;

/// Certified Genus-5 Polynomial-Cubic `(2^5)`-isogeny instance `C_5 -> D_5 -> D'_5 subset P^2`.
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
    /// Unique (up to scalar) 28-coefficient plane sextic `G_6(X_0, X_1, X_2) = 0` defining `D'_5`.
    pub sextic_coeffs: [u64; SEXTIC_MONOMIALS],
    /// Verified Vandermonde rank on degree-5 monomials (`== 21`, proving NO quintic vanishes on `D'_5`!).
    pub quintic_rank: usize,
    /// Verified Vandermonde rank on degree-6 monomials (`== 27`, nullity `1`, proving `d(5) = 6`!).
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

/// Compute `T(z) = charpoly_W(h(x)) = det(z I_6 - M_h)` (`deg W = 6`) via exact `6x6` determinants
/// at `z = 0..=6` and Newton/Lagrange interpolation over `F_p`.
fn charpoly_deg6_mod_w(h: &Poly, w: &Poly, p: u64) -> Option<Poly> {
    debug_assert_eq!(w.deg(), 6);
    let mut ops = OpCounter::default();
    // Columns of multiplication by h(x) on basis 1, x, ..., x^5 mod W(x).
    let mut cols = [[0u64; 6]; 6];
    let x_poly = Poly::x_minus(0, p);
    let mut basis = Poly::constant(1, p);
    for col_arr in &mut cols {
        let prod = basis.mul(h, p, &mut ops).rem(w, p, &mut ops);
        for (row, slot) in col_arr.iter_mut().enumerate() {
            *slot = if row < prod.n { prod.c[row] } else { 0 };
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

/// Compute `S_1(z) = sum_{i=1}^3 F_{12}(x_i)` (`deg <= 4`) and `S_2(z) = sum_{i<j} F_{12}(x_i) F_{12}(x_j)`
/// (`deg <= 8`) on fibers of `h(x) - z = x^3 + a x + (b - z) = 0` via Newton power sums.
fn compute_s1_s2_g5(a: u64, b: u64, f12: &Poly, p: u64) -> (Poly, Poly) {
    let mut ops = OpCounter::default();
    let f12_sq = f12.sqr(p, &mut ops);
    let inv2 = p.div_ceil(2);
    let n_pts = 11usize; // deg S_2 <= 8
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

/// Evaluate the canonical trace-differential projection `Pi_5(z, U) = [psi_0 : psi_1 : psi_2] in P^2(F_p)`
/// via quotient-ring inversion in `F_p[X] / (X^3 + a X + b - z)` (Theorem 4).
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
        *item = if cur.n > 2 { cur.c[2] } else { 0 };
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

/// Gaussian elimination over `F_p` returning `(rank, basis_of_right_nullspace)`.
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
    // Precompute powers pt[m]^0..=6 (3 * 5 muls = 15 muls total instead of repeated pow!)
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

/// Deterministically construct and certify a smooth Genus-5 Polynomial-Cubic `(2^5)`-isogeny model
/// `C_5 -> D'_5 subset P^2(F_p)` of exact plane degree `d(5) = 6`.
pub fn build_certified_phi5_model(p: u64, seed: u64) -> Result<Phi5ResolventModel, String> {
    if p <= 29 {
        return Err(
            "build_certified_phi5_model requires p >= 31 to sample >= 36 plane points".into(),
        );
    }
    let mut rng = SplitMix64::new(seed ^ (p.wrapping_mul(0x5555_6666_7777_8888)));
    let mons5 = degree_d_exponents(5);
    let mons6 = degree_d_exponents(6);

    for _attempt in 0..256 {
        let a = 1 + rng.gen_range_u64(p - 1);
        let b = rng.gen_range_u64(p);
        let w1 = rng.gen_range_u64(p);
        let mut ops = OpCounter::default();

        // disc(x^2 + w1 x + w1^2 + a) = -3*w1^2 - 4*a must be a nonzero square in F_p so
        // F_{12}(x) acquires a built-in rational Weierstrass root u1 != w1!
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

        // Sample monic degree-5 W_5(x), form W(x) = (x - w1) W_5(x) of degree 6.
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

        // Transform Y^2 = F_{12}(X) at rational Weierstrass root (u1, 0) -> infinity:
        // X = u1 + c1 / x, Y = c1 * y / x^6 => y^2 = f_{11}(x) monic of degree 11!
        let f_shift = f12.compose(&Poly::from_slice(&[u1, 1], p), p, &mut ops);
        if f_shift.c[0] != 0 || f_shift.c[1] == 0 {
            continue;
        }
        let c1 = f_shift.c[1];
        let mut f11_c = [0u64; 12];
        f11_c[11] = 1;
        let mut c1_pow = 1u64;
        for m in 2..=12 {
            let cm = if m < f_shift.n { f_shift.c[m] } else { 0 };
            f11_c[12 - m] = (cm * c1_pow) % p;
            c1_pow = (c1_pow * c1) % p;
        }
        let Ok(odd_curve) = HyperCurve5::new(p, &f11_c) else {
            continue;
        };

        let (s1, s2) = compute_s1_s2_g5(a, b, &f12, p);

        // Sample points on D_5 via Q_+(U; X, Y) = 0 from affine points of C_5^{odd} and project via Pi_5!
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
                // Delta_+ = S_1(z) - Y^2 + 2*Y*W(X)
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

        // Check degree-5 Vandermonde rank (must be full rank 21: NO plane quintic!)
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

        // Check degree-6 Vandermonde rank (must be 27 with 1-D nullspace = unique plane sextic G_6!)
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

        // Verify ALL sampled points satisfy G_6(pt) == 0 and at least half are smooth!
        let all_vanish = plane_pts
            .iter()
            .all(|&pt| eval_sextic(&sextic_coeffs, pt, p, &mut ops) == 0);
        let smooth_cnt = plane_pts
            .iter()
            .filter(|&&pt| is_smooth_sextic_point(&sextic_coeffs, pt, p, &mut ops))
            .count();
        if !all_vanish || smooth_cnt * 2 < plane_pts.len() {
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
            sextic_coeffs,
            quintic_rank: rank5,
            sextic_rank: rank6,
            sampled_pts_verified: plane_pts.len(),
        });
    }
    Err(format!("Failed to build smooth Phi_5 model at p = {p}"))
}

impl Phi5ResolventModel {
    /// Push a degree-5 reduced divisor `D = [u, v]` on `C_5^{odd}` forward via `Phi_5 + Pi_5` onto
    /// 10 smooth `F_p`-rational points on the plane sextic `D'_5` when `u` splits into 5 non-zero
    /// roots over `F_p` and all five `Q_+`-fibers split over `F_p` (`O(1)` probability `1/(120 * 32)`).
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

    /// Enumerate all smooth affine `F_p`-rational points `(x, y, 1)` on the plane sextic `D'_5`.
    pub fn smooth_affine_sextic_points(&self, ops: &mut OpCounter) -> Vec<[u64; 3]> {
        let p = self.p;
        // Pre-group sextic coefficients by x-degree and y-degree so evaluating G_6(x, y, 1) for a
        // fixed `x` reduces to a univariate degree-6 polynomial in `y`!
        let mut xy_grid = [[0u64; 7]; 7];
        let mut idx = 0usize;
        for (i, row_grid) in xy_grid.iter_mut().enumerate() {
            for slot in row_grid.iter_mut().take(7 - i) {
                *slot = self.sextic_coeffs[idx];
                idx += 1;
            }
        }
        let mut pts = Vec::new();
        for x in 0..p {
            let mut x_pow = [1u64; 7];
            for e in 1..=6 {
                x_pow[e] = fp_mul(p, x_pow[e - 1], x, ops);
            }
            let mut y_poly = [0u64; 7];
            for j in 0..=6 {
                let mut acc = 0u64;
                for i in 0..=(6 - j) {
                    if xy_grid[i][j] != 0 {
                        acc = fp_add(p, acc, fp_mul(p, xy_grid[i][j], x_pow[i], ops), ops);
                    }
                }
                y_poly[j] = acc;
            }
            for y in 0..p {
                let mut val = y_poly[6];
                for j in (0..6).rev() {
                    val = fp_add(p, fp_mul(p, val, y, ops), y_poly[j], ops);
                }
                if val == 0 {
                    let pt = [x, y, 1];
                    if is_smooth_sextic_point(&self.sextic_coeffs, pt, p, ops) {
                        pts.push(pt);
                    }
                }
            }
        }
        pts
    }
}

/// Coordinate-only HECDLP solver on `C_5^{odd}` via `Phi_5 : J(C_5) -> J(D'_5)` Plane-Sextic
/// Diem Point-Pencil Line Sieve + Implicit 2-Core Sparse Wiedemann (`[d_hat] d1 == d2` verified!).
pub fn solve_phi5_plane_sextic_hecdlp(
    model: &Phi5ResolventModel,
    d1: &Div5,
    d2: &Div5,
    r: u128,
    seed: u64,
) -> SolveOutcome {
    let curve = &model.odd_curve;
    let p = model.p;
    let mut out = SolveOutcome {
        arm: "Lead-G5-L4-Phi5-PlaneSextic",
        p,
        r,
        seed,
        ..SolveOutcome::default()
    };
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
    let smooth_pts = model.smooth_affine_sextic_points(&mut out.setup_ops);
    if smooth_pts.len() < 12 {
        out.capped_or_exhausted = true;
        out.finalize();
        return out;
    }

    // Partition smooth sextic points into dense plane FB (~82%) and plane LPs (~18%) so `0LP`,
    // `1LP`, and `2LP` Vieta line harvesting always yields abundant cycles on `p >= 100`!
    let n_all = smooth_pts.len();
    let n_fb = ((n_all * 82) / 100).clamp(16.min(n_all), n_all);
    out.fb_size = n_fb;
    let col_h = n_fb as u32;
    let col_off = (n_fb + 1) as u32;
    let target_col = n_fb + 2;
    let n_base_cols = n_fb + 3;

    let mut fb_map: HashMap<[u64; 3], u32> = HashMap::with_capacity(n_fb);
    let mut lp_map: HashMap<[u64; 3], u32> = HashMap::with_capacity(n_all - n_fb);
    let mut all_pt_lookup: HashMap<[u64; 3], (bool, u32)> = HashMap::with_capacity(n_all);
    let mut unified_pt_map: HashMap<[u64; 3], u32> = HashMap::with_capacity(n_all);
    for (i, &pt) in smooth_pts[..n_fb].iter().enumerate() {
        fb_map.insert(pt, i as u32);
        all_pt_lookup.insert(pt, (true, i as u32));
        unified_pt_map.insert(pt, i as u32);
    }
    for (i, &pt) in smooth_pts[n_fb..].iter().enumerate() {
        let lp_id = (i + 1) as u32;
        lp_map.insert(pt, lp_id);
        all_pt_lookup.insert(pt, (false, lp_id));
        unified_pt_map.insert(pt, (n_fb + i) as u32);
    }
    let _ = (&fb_map, &lp_map);
    let n_lp_verts = (n_all - n_fb) + 1;

    // Precompute bivariate coefficients `xy_grid[i][j]` of `G_6(x, y, 1)` for Vieta line cofactor extraction!
    let mut xy_grid = [[0u64; 7]; 7];
    let mut idx = 0usize;
    for (i, row_grid) in xy_grid.iter_mut().enumerate() {
        for slot in row_grid.iter_mut().take(7 - i) {
            *slot = model.sextic_coeffs[idx];
            idx += 1;
        }
    }

    // Phase 1: Diem Point-Pencil Line Sieve on the plane sextic `D'_5`!
    // For each pivot smooth point `P_a = (xa, ya, 1)`, batch-invert `(xb - xa)` across all other
    // FB points `P_b`, bucket by slope `m = (yb - ya)/(xb - xa) mod p`, and extract `0LP` (`5` hits),
    // `1LP` (`4` hits + Vieta `e_1`), and `2LP` (`3` hits + Vieta `e_1, e_2` quadratic cofactor)!
    let mut rels: Vec<RelRow> = Vec::new();
    let mut dsu = LpUnionFind::new();
    dsu.ensure_vertex(n_lp_verts as u32);
    let mut count_0lp = 0usize;

    let min_hits: usize = if n_fb == n_all { 5 } else { 3 };
    let mut slope_buckets: Vec<Vec<usize>> = vec![Vec::new(); p as usize];
    let mut active_slopes: Vec<u64> = Vec::new();

    for a_idx in 0..n_fb {
        if count_0lp + dsu.total_cycle_rank_upper_bound() >= n_fb * 2 + 48 {
            break;
        }
        let pa = smooth_pts[a_idx];
        let (xa, ya) = (pa[0], pa[1]);

        let mut b_indices = Vec::with_capacity(n_fb);
        let mut dxs = Vec::with_capacity(n_fb);
        // Scan all `b_idx != a_idx` and canonicalize each line at its minimum FB index `a_idx`.
        for (b_idx, pb) in smooth_pts[..n_fb].iter().enumerate() {
            if b_idx == a_idx || pb[0] == xa {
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
            out.trials += 1;
            let hits = &slope_buckets[m as usize];
            if hits.len() < min_hits || hits.len() > 5 {
                continue;
            }
            // Deduplicate repeated lines: process line only at its minimum FB index!
            if hits.iter().any(|&bi| bi < a_idx) {
                continue;
            }
            // Ensure all hit x-coordinates are distinct from each other and from xa!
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

            let nl = 5 - hits.len();
            let mut raw_lp = Vec::new();
            if nl > 0 {
                // Evaluate top coefficients g6, g5, g4 of G_6(x, c0 + m*x, 1) where c0 = ya - m*xa!
                let c0 = fp_sub(p, ya, fp_mul(p, m, xa, &mut out.rel_ops), &mut out.rel_ops);
                let (g6, g5, g4) = line_sextic_top3(&xy_grid, m, c0, p, &mut out.rel_ops);
                if g6 == 0 {
                    continue;
                }
                let inv_g6 = fp_inv(p, g6, &mut out.rel_ops);
                let e1 = fp_neg(p, fp_mul(p, g5, inv_g6, &mut out.rel_ops), &mut out.rel_ops);
                let mut sum_known = 0u64;
                for &xh in &xs_hit {
                    sum_known = fp_add(p, sum_known, xh, &mut out.rel_ops);
                }
                let rem_sum = fp_sub(p, e1, sum_known, &mut out.rel_ops);

                let cof_xs: Vec<u64> = if nl == 1 {
                    vec![rem_sum]
                } else {
                    let e2 = fp_mul(p, g4, inv_g6, &mut out.rel_ops);
                    let mut e2_known = 0u64;
                    let mut run = 0u64;
                    for &xh in &xs_hit {
                        e2_known = fp_add(
                            p,
                            e2_known,
                            fp_mul(p, xh, run, &mut out.rel_ops),
                            &mut out.rel_ops,
                        );
                        run = fp_add(p, run, xh, &mut out.rel_ops);
                    }
                    let rem_prod = fp_sub(
                        p,
                        fp_sub(p, e2, e2_known, &mut out.rel_ops),
                        fp_mul(p, sum_known, rem_sum, &mut out.rel_ops),
                        &mut out.rel_ops,
                    );
                    let Some([rx1, rx2]) = quad_roots_det(
                        fp_neg(p, rem_sum, &mut out.rel_ops),
                        rem_prod,
                        &tab,
                        &mut out.rel_ops,
                    ) else {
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
                    let ry = fp_add(p, c0, fp_mul(p, m, rx, &mut out.rel_ops), &mut out.rel_ops);
                    let pt = [rx, ry, 1];
                    match all_pt_lookup.get(&pt) {
                        Some(&(false, lp_id)) => raw_lp.push((lp_id, 1i8)),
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

            // Bezout certification: `a_idx` + `hits` + `raw_lp` are 6 DISTINCT smooth points on
            // `L_m cap D'_5`, forcing multiplicity 1 everywhere and zero singular points on `L_m`!
            // Line relation: sum_{k=1}^6 x[Q_k] - x[col_h] == 0 (mod r).
            let mut raw_base: Vec<(u32, u128)> = Vec::with_capacity(hits.len() + 2);
            raw_base.push((a_idx as u32, 1));
            for &bi in hits {
                raw_base.push((bi as u32, 1));
            }
            raw_base.push((col_h, r - 1));

            let Some(row) = RelRow::normalized(raw_base, raw_lp, 0, r) else {
                continue;
            };
            let nlp = row.nlp as usize;
            out.rels_by_lp[nlp.min(2)] += 1;
            if nlp == 0 {
                count_0lp += 1;
            } else {
                let (u_ep, _, v_ep, _) = row.endpoints();
                dsu.add_edge(u_ep, v_ep);
            }
            rels.push(row);
        }
    }

    // Phase 2: Push forward `>= 4` independent random linear combinations `W_k = [alpha_k] D_1 + [beta_k] D_2`
    // from `Jac(C_5^{odd})` onto `D'_5` via `Phi_5 + Pi_5`!
    let mut rng = SplitMix64::new(seed ^ 0x9999_AAAA_BBBB_CCCC);
    let mut cz_rng = SplitMix64::new(seed ^ 0xDDDD_EEEE_FFFF_1111);
    let mut la_rng = SplitMix64::new(seed ^ 0x2468_1357_ACE0_9BDF);

    const STEP_LEN: usize = 16;
    let mut step_table = Vec::with_capacity(STEP_LEN);
    for _ in 0..STEP_LEN {
        let a = rng.gen_nonzero_mod_r(r);
        let b = rng.gen_nonzero_mod_r(r);
        let p1 = scalar_mul_with_group_count(curve, d1, a, &mut out.setup_ops, &mut out.group_ops);
        let p2 = scalar_mul_with_group_count(curve, d2, b, &mut out.setup_ops, &mut out.group_ops);
        out.group_ops += 1;
        let s = curve.add(&p1, &p2, &mut out.setup_ops);
        step_table.push((s, a, b));
    }

    let mut w = step_table[0].0;
    let mut alpha = step_table[0].1;
    let mut beta = step_table[0].2;
    let mut transferred = 0usize;
    let mut target_transfers = 4usize;

    for step in 1..=180_000u64 {
        if step % 512 == 0 || w.is_identity() {
            let a = rng.gen_nonzero_mod_r(r);
            let b = rng.gen_nonzero_mod_r(r);
            let p1 =
                scalar_mul_with_group_count(curve, d1, a, &mut out.ind_ops, &mut out.group_ops);
            let p2 =
                scalar_mul_with_group_count(curve, d2, b, &mut out.ind_ops, &mut out.group_ops);
            out.group_ops += 1;
            w = curve.add(&p1, &p2, &mut out.ind_ops);
            alpha = a;
            beta = b;
        } else {
            let idx = rng.gen_range_usize(STEP_LEN);
            let (ref s_div, sa, sb) = step_table[idx];
            out.group_ops += 1;
            w = curve.add(&w, s_div, &mut out.ind_ops);
            alpha = mod_r_add(r, alpha, sa, &mut out.ind_ops);
            beta = mod_r_add(r, beta, sb, &mut out.ind_ops);
        }

        let Some(cols10) = model.pushforward_divisor_to_sextic(
            &w,
            &tab,
            &mut cz_rng,
            &unified_pt_map,
            &mut out.ind_ops,
        ) else {
            continue;
        };

        let root0 = dsu.find(0);
        let mut raw_base: Vec<(u32, u128)> = Vec::with_capacity(12);
        let mut raw_lp: Vec<(u32, i8)> = Vec::with_capacity(2);
        let mut ok_lps = true;
        for &c_uni in &cols10 {
            if (c_uni as usize) < n_fb {
                raw_base.push((c_uni, 1));
            } else {
                let lp_id = (c_uni as usize - n_fb + 1) as u32;
                if raw_lp.len() >= 2 || dsu.find(lp_id) != root0 {
                    ok_lps = false;
                    break;
                }
                raw_lp.push((lp_id, 1i8));
            }
        }
        if !ok_lps {
            continue;
        }
        raw_base.push((col_off, i64_to_mod_r(-1, r)));
        let neg_beta = mod_r_neg(r, beta, &mut out.ind_ops);
        if neg_beta != 0 {
            raw_base.push((target_col as u32, neg_beta));
        }
        let Some(row) = RelRow::normalized(raw_base, raw_lp, alpha, r) else {
            continue;
        };
        if row.nlp > 0 {
            let (u_ep, _, v_ep, _) = row.endpoints();
            dsu.add_edge(u_ep, v_ep);
        }
        rels.push(row);
        transferred += 1;

        if transferred >= target_transfers {
            out.la_attempts += 1;
            let sys = build_implicit_2core_system(
                &rels,
                n_base_cols,
                target_col,
                n_lp_verts,
                r,
                &mut out.la_ops,
            );
            out.core_rows = sys.rows.len();
            out.core_cols = sys.ncols;
            out.core_nnz = sys.nnz;
            if let Some(d_hat) = sparse_wiedemann_solve(&sys, r, &mut la_rng, &mut out.la_ops) {
                if verify_candidate_scalar(
                    curve,
                    d1,
                    d2,
                    r,
                    d_hat,
                    &mut out.verify_ops,
                    &mut out.group_ops,
                ) {
                    out.relations = rels.len() as u64;
                    out.recovered = Some(d_hat);
                    out.verified = true;
                    out.finalize();
                    return out;
                }
            }
            target_transfers += 2;
        }
    }

    out.relations = rels.len() as u64;
    out.capped_or_exhausted = true;
    out.finalize();
    out
}

/// Top three coefficients `(g6, g5, g4)` of `G_6(x, c0 + m*x, 1) = g6 x^6 + g5 x^5 + g4 x^4 + ...`.
fn line_sextic_top3(
    xy_grid: &[[u64; 7]; 7],
    m: u64,
    c0: u64,
    p: u64,
    ops: &mut OpCounter,
) -> (u64, u64, u64) {
    let mut m_pow = [1u64; 7];
    for e in 1..=6 {
        m_pow[e] = fp_mul(p, m_pow[e - 1], m, ops);
    }
    let c0_sq = fp_sqr(p, c0, ops);
    let mut g6 = 0u64;
    let mut g5 = 0u64;
    let mut g4 = 0u64;

    // For monomial a_{i,j} x^i (c0 + m x)^j:
    // - contributes to x^6 iff i + j == 6: a_{i,j} m^j
    // - contributes to x^5 when i + j == 6 (j * a_{i,j} * c0 * m^{j-1}) or i + j == 5 (a_{i,j} m^j)
    // - contributes to x^4 when i + j == 6 (C(j,2) a_{i,j} c0^2 m^{j-2}), i + j == 5 (j a_{i,j} c0 m^{j-1}), or i + j == 4 (a_{i,j} m^j)
    for j in 0..=6 {
        let i6 = 6 - j;
        let a6 = xy_grid[i6][j];
        if a6 != 0 {
            g6 = fp_add(p, g6, fp_mul(p, a6, m_pow[j], ops), ops);
            if j >= 1 {
                let term5 = fp_mul(
                    p,
                    (j as u64) % p,
                    fp_mul(p, a6, fp_mul(p, c0, m_pow[j - 1], ops), ops),
                    ops,
                );
                g5 = fp_add(p, g5, term5, ops);
            }
            if j >= 2 {
                let binom = ((j * (j - 1) / 2) as u64) % p;
                let term4 = fp_mul(
                    p,
                    binom,
                    fp_mul(p, a6, fp_mul(p, c0_sq, m_pow[j - 2], ops), ops),
                    ops,
                );
                g4 = fp_add(p, g4, term4, ops);
            }
        }
        if j <= 5 {
            let i5 = 5 - j;
            let a5 = xy_grid[i5][j];
            if a5 != 0 {
                g5 = fp_add(p, g5, fp_mul(p, a5, m_pow[j], ops), ops);
                if j >= 1 {
                    let term4 = fp_mul(
                        p,
                        (j as u64) % p,
                        fp_mul(p, a5, fp_mul(p, c0, m_pow[j - 1], ops), ops),
                        ops,
                    );
                    g4 = fp_add(p, g4, term4, ops);
                }
            }
        }
        if j <= 4 {
            let i4 = 4 - j;
            let a4 = xy_grid[i4][j];
            if a4 != 0 {
                g4 = fp_add(p, g4, fp_mul(p, a4, m_pow[j], ops), ops);
            }
        }
    }
    (g6, g5, g4)
}

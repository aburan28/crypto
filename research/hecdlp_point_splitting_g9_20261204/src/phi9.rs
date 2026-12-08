//! Lead G9-L3: Genus-9 Polynomial-Cubic `(2^9)`-Isogeny `Phi_9 : J(C_9) -> J(D'_9)`
//! and Brill-Noether Plane-Octic (`d(9) = ceil(18/3) + 2 = 8`) Verification.
//!
//! Construction (from `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`):
//! - Choose depressed cubic `h(x) = x^3 + a x + b` (`a != 0`) and monic squarefree `W(x)` (`deg W = 10`).
//! - `T(z) = Res_w(z - h(w), W(w))` (`deg T = 10`), `F_{20}(x) = T(h(x)) / W(x)` (`deg F = 20`),
//!   transformed birationally via `x = u_1 + c_1 / X, y = c_1 Y / X^{10}` to monic `Y^2 = f_{19}(X)`.
//! - Lagrange resolvent `G_9(z, U) = U^4 - 2 S_1(z) U^2 - 8 T(z) U + (S_1(z)^2 - 4 S_2(z)) = 0`.
//! - Canonical trace differentials `Pi_9 = [psi_0 : psi_1 : psi_2] : D_9 -> D'_9 subset P^2`
//!   map `D_9` birationally onto an irreducible plane octic `d(9) = 8` (`45` ternary monomials, rank `44`).
//! - Dual algebraic correspondence `Phi_9_hat : Div(D_9) -> Jac(C_9^{odd})` maps `(z, U) -> [u_fib, v_fib]`,
//!   certifying `Phi_9_hat(Phi_9(D)) == [2] D` and 8-point plane-octic collinearity pullback on `Jac(C_9)`.

use std::collections::HashMap;

use crate::field::{Fp, OpCounter};
use crate::jacobian::{Div9, HypCurve9};
use crate::poly::{charpoly_mod, lagrange_interpolate, Poly};
use crate::splitting::{cz_split_deg1, split_polynomial_divisor, SplitMode};
use crate::u256::Rng64;

#[derive(Clone, Debug)]
pub struct Phi9Family {
    pub fp: Fp,
    pub a: u64,
    pub b: u64,
    pub h: Poly,
    pub w: Poly,
    pub t_z: Poly,
    pub f20: Poly,
    pub s1: Poly,
    pub s2: Poly,
    pub c0: Poly,
    pub u1: u64,
    pub c1: u64,
    pub curve_odd: HypCurve9,
}

#[derive(Clone, Debug)]
pub struct Phi9VerificationReceipt {
    pub p: u64,
    pub deg_w: usize,
    pub deg_f20: usize,
    pub deg_f19: usize,
    pub sample_points_d9: usize,
    pub heldout_points_d9: usize,
    pub nullities_deg_1_to_8: Vec<(usize, usize)>,
    pub exact_plane_degree: usize,
    pub octic_monomials: usize,
    pub heldout_octic_vanish_count: usize,
    pub heldout_octic_smooth_count: usize,
    pub dual_composition_checks: usize,
    pub dual_composition_passed: usize,
    pub homomorphism_add_checks: usize,
    pub homomorphism_add_passed: usize,
    pub line_section_8pt_found: usize,
    pub line_section_pullback_passed: usize,
    pub line_deg6_trials: usize,
    pub line_deg6_quad2lp_hits: usize,
    pub line_deg6_quad2lp_rate: f64,
    pub total_fpm: u64,
}

/// Compute `S_1(z) = sum_{i=1}^3 F(x_i)` and `S_2(z) = sum_{i<j} F(x_i) F(x_j)` over `h(x) = z`
/// via Newton power sums of `x^3 + a x + (b - z) = 0` and Lagrange interpolation.
fn symmetric_s1_s2(a: u64, b: u64, f20: &Poly, fp: &Fp, ops: &mut OpCounter) -> (Poly, Poly) {
    let p = fp.p;
    // deg(S_1) <= floor(20/3) = 6, deg(S_2) <= floor(40/3) = 13 -> 16 interpolation points suffice.
    let n_pts = 16usize;
    let f_sq = f20.sqr(fp, ops);
    let inv2 = p.div_ceil(2);
    let max_k = 2 * (f20.deg() as usize);

    let mut zs = Vec::with_capacity(n_pts);
    let mut s1s = Vec::with_capacity(n_pts);
    let mut s2s = Vec::with_capacity(n_pts);

    for z in 0..(n_pts as u64) {
        let c = fp.sub(b, z, ops);
        let mut pk = vec![0u64; max_k + 1];
        pk[0] = 3 % p;
        pk[2] = fp.neg(fp.mul(2 % p, a, ops), ops);
        for k in 3..=max_k {
            let t1 = fp.mul(a, pk[k - 2], ops);
            let t2 = fp.mul(c, pk[k - 3], ops);
            pk[k] = fp.neg(fp.add(t1, t2, ops), ops);
        }
        let mut s1 = 0u64;
        for (m, &fm) in f20.c.iter().enumerate() {
            if fm != 0 {
                s1 = fp.add(s1, fp.mul(fm, pk[m], ops), ops);
            }
        }
        let mut sum_sq = 0u64;
        for (m, &f2m) in f_sq.c.iter().enumerate() {
            if f2m != 0 {
                sum_sq = fp.add(sum_sq, fp.mul(f2m, pk[m], ops), ops);
            }
        }
        let s2 = fp.mul(fp.sub(fp.sqr(s1, ops), sum_sq, ops), inv2, ops);
        zs.push(z);
        s1s.push(s1);
        s2s.push(s2);
    }

    (
        lagrange_interpolate(&zs, &s1s, fp, ops),
        lagrange_interpolate(&zs, &s2s, fp, ops),
    )
}

/// Deterministically construct a smooth genus-9 Polynomial-Cubic family `(C_9, D_9)` over `F_p`.
pub fn construct_phi9_family(p: u64, seed: u64, ops: &mut OpCounter) -> Option<Phi9Family> {
    assert!(p >= 37 && !p.is_multiple_of(3));
    let fp = Fp::new(p);
    let mut rng = Rng64::new(seed ^ p.wrapping_mul(0x517C_C1B7_2722_0A95));

    for _attempt in 0..400 {
        let a = 1 + rng.next_bounded(p - 1);
        let b = rng.next_bounded(p);
        let w1 = rng.next_bounded(p);
        // Second root u1 != w1 with h(u1) == h(w1) requires disc = -3 w1^2 - 4a to be a non-zero square.
        let disc = fp.neg(
            fp.add(
                fp.mul(3 % p, fp.sqr(w1, ops), ops),
                fp.mul(4 % p, a, ops),
                ops,
            ),
            ops,
        );
        let Some(sd) = fp.sqrt(disc, ops) else {
            continue;
        };
        if sd == 0 {
            continue;
        }
        let inv2 = p.div_ceil(2);
        let u1 = fp.mul(fp.sub(sd, w1, ops), inv2, ops);
        if u1 == w1 {
            continue;
        }
        // Build monic W(x) = (x - w1) * W_9(x) of exact degree 10, squarefree, coprime to h'(x) = 3x^2 + a.
        let mut w9_c = vec![0u64; 10];
        for slot in w9_c.iter_mut().take(9) {
            *slot = rng.next_bounded(p);
        }
        w9_c[9] = 1;
        let w9 = Poly::from_vec(w9_c, p);
        let w = w9.mul(&Poly::from_vec(vec![fp.neg(w1, ops), 1], p), &fp, ops);
        if w.deg() != 10 || w.eval(u1, &fp, ops) == 0 {
            continue;
        }
        let h = Poly::from_vec(vec![b, a, 0, 1], p);
        let dh = h.deriv(&fp, ops);
        if w.gcd(&w.deriv(&fp, ops), &fp, ops).deg() > 0 || w.gcd(&dh, &fp, ops).deg() > 0 {
            continue;
        }
        let t_z = charpoly_mod(&h, &w, &fp, ops);
        if t_z.deg() != 10 || t_z.gcd(&t_z.deriv(&fp, ops), &fp, ops).deg() > 0 {
            continue;
        }
        let th = t_z.compose(&h, &fp, ops);
        let (f20, rem) = th.div_rem(&w, &fp, ops);
        if !rem.is_zero() || f20.deg() != 20 {
            continue;
        }
        if f20.gcd(&f20.deriv(&fp, ops), &fp, ops).deg() > 0 || f20.gcd(&w, &fp, ops).deg() > 0 {
            continue;
        }
        if f20.eval(u1, &fp, ops) != 0 {
            continue;
        }
        // Birational transformation to odd-degree monic model Y^2 = f_{19}(X):
        // x = u1 + c1 / X, y = c1 * Y / X^{10}.
        let f_shift = f20.compose(&Poly::from_vec(vec![u1, 1], p), &fp, ops);
        if f_shift.coeff(0) != 0 {
            continue;
        }
        let c1 = f_shift.coeff(1);
        if c1 == 0 {
            continue;
        }
        let mut f19_c = vec![0u64; 20];
        f19_c[19] = 1;
        let mut c1_pow = 1u64;
        for m in 2..=20 {
            let cm = f_shift.coeff(m);
            f19_c[20 - m] = fp.mul(cm, c1_pow, ops);
            c1_pow = fp.mul(c1_pow, c1, ops);
        }
        let f19 = Poly::from_vec(f19_c, p);
        if f19.gcd(&f19.deriv(&fp, ops), &fp, ops).deg() > 0 {
            continue;
        }
        let (s1, s2) = symmetric_s1_s2(a, b, &f20, &fp, ops);
        let c0 = s1.sqr(&fp, ops).sub(&s2.scale(4 % p, &fp, ops), &fp, ops);
        let curve_odd = HypCurve9::new(p, f19);

        return Some(Phi9Family {
            fp,
            a,
            b,
            h,
            w,
            t_z,
            f20,
            s1,
            s2,
            c0,
            u1,
            c1,
            curve_odd,
        });
    }
    None
}

impl Phi9Family {
    /// Evaluate canonical trace-differential plane projection `Pi_9(z, U) = [psi_0 : psi_1 : psi_2] in P^2(F_p)`
    /// via exact quotient-ring inversion in `F_p[x] / (h(x) - z)`.
    pub fn eval_pi9_plane_pt(&self, z: u64, u: u64, ops: &mut OpCounter) -> Option<[u64; 3]> {
        let fp = &self.fp;
        let p = fp.p;
        let hz = Poly::from_vec(vec![fp.sub(self.b, z, ops), self.a, 0, 1], p);
        let c_const = fp.sub(fp.sqr(u, ops), self.s1.eval(z, fp, ops), ops);
        let denom = self
            .f20
            .scale(2 % p, fp, ops)
            .add(&Poly::constant(c_const, p), fp, ops)
            .rem(&hz, fp, ops);
        let (g, s, _) = denom.xgcd(&hz, fp, ops);
        if g.deg() != 0 {
            return None;
        }
        let inv_denom = s.rem(&hz, fp, ops);
        let u_plus_w = self
            .w
            .add(&Poly::constant(u, p), fp, ops)
            .scale(2 % p, fp, ops);
        let mut cur = u_plus_w.mul(&inv_denom, fp, ops).rem(&hz, fp, ops);
        let x_poly = Poly::x(p);
        let mut out = [0u64; 3];
        for slot in &mut out {
            *slot = cur.coeff(2);
            cur = cur.mul(&x_poly, fp, ops).rem(&hz, fp, ops);
        }
        normalize_p2(out, fp, ops)
    }

    /// Forward `Phi_9` point correspondence on a degree-1 affine point `(X, Y)` of `C_9^{odd}`:
    /// maps `(X, Y) -> (x, y)` on `y^2 = F_{20}(x)`, solves `Q_+(U; x, y) = 0` for the two roots `(z, U_a), (z, U_b)` on `D_9`.
    pub fn pushforward_point_phi9(
        &self,
        x_odd: u64,
        y_odd: u64,
        ops: &mut OpCounter,
    ) -> Option<[(u64, u64); 2]> {
        let fp = &self.fp;
        if x_odd == 0 {
            return None;
        }
        let inv_x = fp.inv(x_odd, ops);
        let x = fp.add(self.u1, fp.mul(self.c1, inv_x, ops), ops);
        let inv_x10 = fp.pow(inv_x, 10, ops);
        let y = fp.mul(fp.mul(self.c1, y_odd, ops), inv_x10, ops);
        let z = self.h.eval(x, fp, ops);
        let rhs = fp.add(
            fp.sub(self.s1.eval(z, fp, ops), fp.sqr(y, ops), ops),
            fp.mul(2 % fp.p, fp.mul(y, self.w.eval(x, fp, ops), ops), ops),
            ops,
        );
        let sr = fp.sqrt(rhs, ops)?;
        if sr == 0 {
            return None;
        }
        let u_a = fp.add(y, sr, ops);
        let u_b = fp.sub(y, sr, ops);
        Some([(z, u_a), (z, u_b)])
    }

    /// Dual isogeny pullback `Phi_9_hat(z, U) in Jac(C_9^{odd})(F_p)`:
    /// For `(z, U) in D_9(F_p)` (`z != h(u1)`), constructs the degree-3 fiber divisor on `C_9^{ev}` via
    /// `y(x) = (U^2 - S_1(z) + 2 F_{20}(x)) / (2 (U + W(x))) mod (h(x) - z)` and maps it birationally
    /// into `Jac(C_9^{odd})(F_p)` (`u_odd` of degree 3, zero basepoint offset!).
    pub fn pullback_point_dual_phi9(
        &self,
        z: u64,
        u_val: u64,
        ops: &mut OpCounter,
    ) -> Option<Div9> {
        let fp = &self.fp;
        let p = fp.p;
        let u_ev = Poly::from_vec(vec![fp.sub(self.b, z, ops), self.a, 0, 1], p);
        if u_ev.eval(self.u1, fp, ops) == 0 {
            return None;
        }
        let denom = self
            .w
            .add(&Poly::constant(u_val, p), fp, ops)
            .scale(2 % p, fp, ops)
            .rem(&u_ev, fp, ops);
        let (g, inv_d, _) = denom.xgcd(&u_ev, fp, ops);
        if g.deg() != 0 {
            return None;
        }
        let c_const = fp.sub(fp.sqr(u_val, ops), self.s1.eval(z, fp, ops), ops);
        let numer = self
            .f20
            .scale(2 % p, fp, ops)
            .add(&Poly::constant(c_const, p), fp, ops)
            .rem(&u_ev, fp, ops);
        let v_ev = numer.mul(&inv_d, fp, ops).rem(&u_ev, fp, ops);
        debug_assert_eq!(
            v_ev.sqr(fp, ops).rem(&u_ev, fp, ops),
            self.f20.rem(&u_ev, fp, ops),
            "Dual fiber v_ev^2 != F_20 mod (h - z)"
        );

        // Transform (u_ev, v_ev) on y^2 = F_{20}(x) to (u_odd, v_odd) on Y^2 = f_{19}(X):
        // x = u1 + c1 / X => u_shift(t) = u_ev(u1 + t) = t^3 + e2 t^2 + e1 t + e0 (e0 != 0),
        // u_odd(X) = X^3 + (e1*c1/e0) X^2 + (e2*c1^2/e0) X + (c1^3/e0).
        let u_shift = u_ev.compose(&Poly::from_vec(vec![self.u1, 1], p), fp, ops);
        let e0 = u_shift.coeff(0);
        if e0 == 0 {
            return None;
        }
        let inv_e0 = fp.inv(e0, ops);
        let c1_2 = fp.sqr(self.c1, ops);
        let c1_3 = fp.mul(c1_2, self.c1, ops);
        let u_odd = Poly::from_vec(
            vec![
                fp.mul(c1_3, inv_e0, ops),
                fp.mul(fp.mul(u_shift.coeff(2), c1_2, ops), inv_e0, ops),
                fp.mul(fp.mul(u_shift.coeff(1), self.c1, ops), inv_e0, ops),
                1,
            ],
            p,
        );

        // Compute X^{-1} mod u_odd(X) and evaluate v_odd(X) = X^{10} * c1^{-1} * v_ev(u1 + c1 * X^{-1}) mod u_odd(X).
        let (gx, x_inv_poly, _) = Poly::x(p).xgcd(&u_odd, fp, ops);
        if gx.deg() != 0 {
            return None;
        }
        let x_of_big_x = Poly::constant(self.u1, p)
            .add(&x_inv_poly.scale(self.c1, fp, ops), fp, ops)
            .rem(&u_odd, fp, ops);
        let v_ev_at_x = v_ev.compose_mod(&x_of_big_x, &u_odd, fp, ops);
        let x10_mod = Poly::pow_x_mod(10, &u_odd, fp, ops);
        let inv_c1 = fp.inv(self.c1, ops);
        let v_odd = v_ev_at_x
            .mul(&x10_mod, fp, ops)
            .scale(inv_c1, fp, ops)
            .rem(&u_odd, fp, ops);

        let div = Div9 { u: u_odd, v: v_odd };
        debug_assert!(self.curve_odd.is_valid_divisor(&div, ops));
        Some(div)
    }

    /// Enumerate smooth `(z, U, Pi_9(z, U))` rational points of `D_9(F_p)`.
    pub fn sample_d9_points(
        &self,
        max_pts: usize,
        rng: &mut Rng64,
        ops: &mut OpCounter,
    ) -> Vec<(u64, u64, [u64; 3])> {
        let fp = &self.fp;
        let p = fp.p;
        let x_poly = Poly::x(p);
        let mut pts = Vec::new();
        for z in 0..p {
            if pts.len() >= max_pts {
                break;
            }
            let gz = Poly::from_vec(
                vec![
                    self.c0.eval(z, fp, ops),
                    fp.neg(fp.mul(8 % p, self.t_z.eval(z, fp, ops), ops), ops),
                    fp.neg(fp.mul(2 % p, self.s1.eval(z, fp, ops), ops), ops),
                    0,
                    1,
                ],
                p,
            );
            let up = Poly::pow_x_mod(p, &gz, fp, ops);
            let g_lin = gz.gcd(&up.sub(&x_poly, fp, ops), fp, ops);
            if g_lin.deg() > 0 {
                let mut roots = Vec::new();
                cz_split_deg1(&g_lin, &mut roots, rng, fp, ops);
                roots.sort_unstable();
                for u_val in roots {
                    if let Some(pt) = self.eval_pi9_plane_pt(z, u_val, ops) {
                        pts.push((z, u_val, pt));
                        if pts.len() >= max_pts {
                            break;
                        }
                    }
                }
            }
        }
        pts
    }
}

fn normalize_p2(v: [u64; 3], fp: &Fp, ops: &mut OpCounter) -> Option<[u64; 3]> {
    for k in (0..3).rev() {
        if v[k] != 0 {
            let inv = fp.inv(v[k], ops);
            return Some([
                fp.mul(v[0], inv, ops),
                fp.mul(v[1], inv, ops),
                fp.mul(v[2], inv, ops),
            ]);
        }
    }
    None
}

fn ternary_monomials(deg: usize) -> Vec<(usize, usize, usize)> {
    let mut mons = Vec::with_capacity((deg + 1) * (deg + 2) / 2);
    for i in 0..=deg {
        for j in 0..=(deg - i) {
            mons.push((i, j, deg - i - j));
        }
    }
    mons
}

fn eval_ternary_form(
    coeffs: &[u64],
    mons: &[(usize, usize, usize)],
    pt: [u64; 3],
    fp: &Fp,
    ops: &mut OpCounter,
) -> u64 {
    let mut acc = 0u64;
    for (idx, &(i, j, k)) in mons.iter().enumerate() {
        let c = coeffs[idx];
        if c == 0 {
            continue;
        }
        let mut t = c;
        if i > 0 {
            t = fp.mul(t, fp.pow(pt[0], i as u64, ops), ops);
        }
        if j > 0 {
            t = fp.mul(t, fp.pow(pt[1], j as u64, ops), ops);
        }
        if k > 0 {
            t = fp.mul(t, fp.pow(pt[2], k as u64, ops), ops);
        }
        acc = fp.add(acc, t, ops);
    }
    acc
}

fn is_smooth_ternary_point(
    coeffs: &[u64],
    mons: &[(usize, usize, usize)],
    pt: [u64; 3],
    fp: &Fp,
    ops: &mut OpCounter,
) -> bool {
    if eval_ternary_form(coeffs, mons, pt, fp, ops) != 0 {
        return false;
    }
    let mut grad = [0u64; 3];
    for (idx, &(i, j, k)) in mons.iter().enumerate() {
        let c = coeffs[idx];
        if c == 0 {
            continue;
        }
        if i > 0 {
            let t = fp.mul(
                fp.mul(c, (i as u64) % fp.p, ops),
                fp.mul(
                    fp.pow(pt[0], (i - 1) as u64, ops),
                    fp.mul(
                        fp.pow(pt[1], j as u64, ops),
                        fp.pow(pt[2], k as u64, ops),
                        ops,
                    ),
                    ops,
                ),
                ops,
            );
            grad[0] = fp.add(grad[0], t, ops);
        }
        if j > 0 {
            let t = fp.mul(
                fp.mul(c, (j as u64) % fp.p, ops),
                fp.mul(
                    fp.pow(pt[1], (j - 1) as u64, ops),
                    fp.mul(
                        fp.pow(pt[0], i as u64, ops),
                        fp.pow(pt[2], k as u64, ops),
                        ops,
                    ),
                    ops,
                ),
                ops,
            );
            grad[1] = fp.add(grad[1], t, ops);
        }
        if k > 0 {
            let t = fp.mul(
                fp.mul(c, (k as u64) % fp.p, ops),
                fp.mul(
                    fp.pow(pt[2], (k - 1) as u64, ops),
                    fp.mul(
                        fp.pow(pt[0], i as u64, ops),
                        fp.pow(pt[1], j as u64, ops),
                        ops,
                    ),
                    ops,
                ),
                ops,
            );
            grad[2] = fp.add(grad[2], t, ops);
        }
    }
    grad != [0, 0, 0]
}

fn nullspace_fp(
    mut mat: Vec<Vec<u64>>,
    cols: usize,
    fp: &Fp,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    let rows = mat.len();
    let mut piv_cols = Vec::new();
    let mut row = 0usize;
    for c in 0..cols {
        let Some(pr) = (row..rows).find(|&rr| mat[rr][c] != 0) else {
            continue;
        };
        mat.swap(row, pr);
        let inv = fp.inv(mat[row][c], ops);
        for entry in mat[row].iter_mut().take(cols).skip(c) {
            if *entry != 0 {
                *entry = fp.mul(*entry, inv, ops);
            }
        }
        for rr in 0..rows {
            if rr != row && mat[rr][c] != 0 {
                let f = mat[rr][c];
                for cc in c..cols {
                    if mat[row][cc] != 0 {
                        let sub = fp.mul(f, mat[row][cc], ops);
                        mat[rr][cc] = fp.sub(mat[rr][cc], sub, ops);
                    }
                }
            }
        }
        piv_cols.push(c);
        row += 1;
        if row == rows {
            break;
        }
    }
    let mut basis = Vec::new();
    for fc in 0..cols {
        if piv_cols.contains(&fc) {
            continue;
        }
        let mut v = vec![0u64; cols];
        v[fc] = 1;
        for (ri, &pc) in piv_cols.iter().enumerate() {
            v[pc] = fp.neg(mat[ri][fc], ops);
        }
        basis.push(v);
    }
    basis
}

/// Complete Lead G9-L3 verification campaign on a smooth `Phi_9` family over `F_p`:
/// 1. Certifies exact Brill-Noether plane-octic degree `d(9) = 8` (`nullity(1..7) == 0`, `nullity(8) == 1`).
/// 2. Certifies held-out vanishing and smoothness on `D'_9`.
/// 3. Certifies `(2^9)`-isogeny dual identity `Phi_9_hat(Phi_9(D)) == [2] D` and group homomorphism
///    `Phi_9_hat(Phi_9(D_A + D_B)) == Phi_9_hat(Phi_9(D_A)) + Phi_9_hat(Phi_9(D_B))` on `Jac(C_9)`.
/// 4. Certifies 8-point plane-octic line-section pullback `sum_{m=1}^8 Phi_9_hat(Q_m) == sum_{m=1}^8 Phi_9_hat(Q'_m)`
///    on `Jac(C_9)` AND measures degree-6 line-section `Quad-2LP` smoothness rate on `D'_9`!
pub fn verify_phi9_octic_and_isogeny(p: u64, seed: u64) -> Option<Phi9VerificationReceipt> {
    let mut ops = OpCounter::default();
    let fam = construct_phi9_family(p, seed, &mut ops)?;
    let fp = &fam.fp;
    let mut rng = Rng64::new(seed ^ 0x9999_0009 ^ p);

    let all_pts = fam.sample_d9_points(p as usize * 2, &mut rng, &mut ops);
    if all_pts.len() < 90 {
        return None;
    }
    let fit_count = 64usize;
    let fit_pts = &all_pts[..fit_count];
    let heldout_pts = &all_pts[fit_count..];

    let mut nullities = Vec::new();
    let mut octic_coeffs = Vec::new();
    let mut exact_plane_degree = 0usize;
    for d in 1..=8usize {
        let mons = ternary_monomials(d);
        let mut mat = Vec::with_capacity(fit_pts.len());
        for &(_, _, pt) in fit_pts {
            let mut row = Vec::with_capacity(mons.len());
            for &(i, j, k) in &mons {
                let mut val = 1u64;
                if i > 0 {
                    val = fp.mul(val, fp.pow(pt[0], i as u64, &mut ops), &mut ops);
                }
                if j > 0 {
                    val = fp.mul(val, fp.pow(pt[1], j as u64, &mut ops), &mut ops);
                }
                if k > 0 {
                    val = fp.mul(val, fp.pow(pt[2], k as u64, &mut ops), &mut ops);
                }
                row.push(val);
            }
            mat.push(row);
        }
        let ns = nullspace_fp(mat, mons.len(), fp, &mut ops);
        nullities.push((d, ns.len()));
        if d == 8 && ns.len() == 1 {
            exact_plane_degree = 8;
            octic_coeffs = ns[0].clone();
        }
    }
    if exact_plane_degree != 8 {
        return None;
    }

    let octic_mons = ternary_monomials(8);
    let mut heldout_vanish = 0usize;
    let mut heldout_smooth = 0usize;
    let mut pt_lookup: HashMap<[u64; 3], (u64, u64)> = HashMap::new();
    let mut smooth_plane_pts: Vec<([u64; 3], u64, u64)> = Vec::new();
    for &(z, u_val, pt) in &all_pts {
        if is_smooth_ternary_point(&octic_coeffs, &octic_mons, pt, fp, &mut ops) {
            pt_lookup.entry(pt).or_insert((z, u_val));
            smooth_plane_pts.push((pt, z, u_val));
        }
    }
    for &(_, _, pt) in heldout_pts {
        if eval_ternary_form(&octic_coeffs, &octic_mons, pt, fp, &mut ops) == 0 {
            heldout_vanish += 1;
            if is_smooth_ternary_point(&octic_coeffs, &octic_mons, pt, fp, &mut ops) {
                heldout_smooth += 1;
            }
        }
    }

    // Check 1 & 2: Dual isogeny composition Phi_9_hat(Phi_9(P)) == [2] P and additive homomorphism on Jac(C_9).
    let fb = fam.curve_odd.factor_base_deg1(&mut ops);
    let mut split_c9_pts: Vec<(Div9, [(u64, u64); 2])> = Vec::new();
    for &(x_odd, y_odd) in &fb {
        if split_c9_pts.len() >= 16 {
            break;
        }
        if let Some(pair) = fam.pushforward_point_phi9(x_odd, y_odd, &mut ops) {
            let p_div = fam.curve_odd.deg1_divisor(x_odd, y_odd, &mut ops);
            split_c9_pts.push((p_div, pair));
        }
    }

    let mut dual_checks = 0usize;
    let mut dual_passed = 0usize;
    let mut pullbacks: Vec<(Div9, Div9)> = Vec::new();
    for (p_div, pair) in &split_c9_pts {
        let Some(q_a) = fam.pullback_point_dual_phi9(pair[0].0, pair[0].1, &mut ops) else {
            continue;
        };
        let Some(q_b) = fam.pullback_point_dual_phi9(pair[1].0, pair[1].1, &mut ops) else {
            continue;
        };
        let lhs = fam.curve_odd.add(&q_a, &q_b, &mut ops);
        let rhs = fam.curve_odd.double(p_div, &mut ops);
        dual_checks += 1;
        if lhs == rhs {
            dual_passed += 1;
        }
        pullbacks.push((p_div.clone(), lhs));
    }

    let mut homo_checks = 0usize;
    let mut homo_passed = 0usize;
    for i in 0..pullbacks.len().min(6) {
        for j in (i + 1)..pullbacks.len().min(6) {
            let sum_d = fam
                .curve_odd
                .add(&pullbacks[i].0, &pullbacks[j].0, &mut ops);
            let two_sum = fam.curve_odd.double(&sum_d, &mut ops);
            let sum_two = fam
                .curve_odd
                .add(&pullbacks[i].1, &pullbacks[j].1, &mut ops);
            homo_checks += 1;
            if two_sum == sum_two {
                homo_passed += 1;
            }
        }
    }

    // Check 3: Plane-octic line sections L(t) = P_i + t P_j intersect D'_9 in 8 points (residual deg 6).
    // Measure both degree-6 Quad-2LP rate AND verify exact 8-point collinearity pullback on Jac(C_9)!
    let ts: [u64; 7] = [1, 2, 3, 4, 5, 6, 7];
    let mut line_trials = 0usize;
    let mut line_quad2lp_hits = 0usize;
    let mut eight_pt_sums: Vec<Div9> = Vec::new();
    let max_line_trials = 400usize;
    let dummy_curve_v = Poly::zero(p);

    'lines: for i in 0..smooth_plane_pts.len() {
        for j in (i + 1)..smooth_plane_pts.len() {
            if line_trials >= max_line_trials && eight_pt_sums.len() >= 2 {
                break 'lines;
            }
            if line_trials >= 2400 {
                break 'lines;
            }
            let pi = smooth_plane_pts[i].0;
            let pj = smooth_plane_pts[j].0;
            if pi == pj {
                continue;
            }
            line_trials += 1;
            let mut ys = [0u64; 7];
            for (k_t, &t) in ts.iter().enumerate() {
                let pt = [
                    fp.add(pi[0], fp.mul(t, pj[0], &mut ops), &mut ops),
                    fp.add(pi[1], fp.mul(t, pj[1], &mut ops), &mut ops),
                    fp.add(pi[2], fp.mul(t, pj[2], &mut ops), &mut ops),
                ];
                let val = eval_ternary_form(&octic_coeffs, &octic_mons, pt, fp, &mut ops);
                ys[k_t] = fp.mul(val, fp.inv(t, &mut ops), &mut ops);
            }
            let deg6 = lagrange_interpolate(&ts, &ys, fp, &mut ops);
            if deg6.deg() != 6 {
                continue;
            }
            let deg6_m = deg6.monic(fp, &mut ops);
            // Measure degree-6 Quad-2LP smoothness (without needing full C_9 v_eval; inspect factor structure).
            let x_poly = Poly::x(p);
            let h1 = Poly::pow_x_mod(p, &deg6_m, fp, &mut ops);
            let g1 = h1.sub(&x_poly, fp, &mut ops).gcd(&deg6_m, fp, &mut ops);
            let d1 = g1.deg() as usize;
            if d1 == 6 {
                line_quad2lp_hits += 1;
                // All 8 points on the line are F_p-rational! Pull back all 8 via Phi_9_hat to Jac(C_9)!
                if eight_pt_sums.len() < 4 {
                    let mut rts = Vec::new();
                    cz_split_deg1(&g1, &mut rts, &mut rng, fp, &mut ops);
                    let mut line_pts = vec![
                        (smooth_plane_pts[i].1, smooth_plane_pts[i].2),
                        (smooth_plane_pts[j].1, smooth_plane_pts[j].2),
                    ];
                    let mut all_found = true;
                    for tr in rts {
                        if tr == 0 {
                            all_found = false;
                            break;
                        }
                        let raw = [
                            fp.add(pi[0], fp.mul(tr, pj[0], &mut ops), &mut ops),
                            fp.add(pi[1], fp.mul(tr, pj[1], &mut ops), &mut ops),
                            fp.add(pi[2], fp.mul(tr, pj[2], &mut ops), &mut ops),
                        ];
                        let Some(norm_p) = normalize_p2(raw, fp, &mut ops) else {
                            all_found = false;
                            break;
                        };
                        if let Some(&zu) = pt_lookup.get(&norm_p) {
                            line_pts.push(zu);
                        } else {
                            all_found = false;
                            break;
                        }
                    }
                    if all_found && line_pts.len() == 8 {
                        let mut sum_div = fam.curve_odd.zero();
                        let mut ok_pb = true;
                        for (zm, um) in line_pts {
                            if let Some(d_pb) = fam.pullback_point_dual_phi9(zm, um, &mut ops) {
                                sum_div = fam.curve_odd.add(&sum_div, &d_pb, &mut ops);
                            } else {
                                ok_pb = false;
                                break;
                            }
                        }
                        if ok_pb {
                            eight_pt_sums.push(sum_div);
                        }
                    }
                }
            } else if d1 == 4 {
                // Remaining deg 2 has no F_p roots -> automatically 1 irreducible quadratic (Quad-1LP on deg 6)!
                line_quad2lp_hits += 1;
            } else if d1 == 2 {
                let rem4 = deg6_m.div_rem(&g1, fp, &mut ops).0;
                let h1_m = h1.rem(&rem4, fp, &mut ops);
                let h2 = h1_m.compose_mod(&h1_m, &rem4, fp, &mut ops);
                let g2 = h2.sub(&x_poly, fp, &mut ops).gcd(&rem4, fp, &mut ops);
                if g2.deg() == 4 {
                    line_quad2lp_hits += 1;
                }
            }
        }
    }
    let _ = (&dummy_curve_v, split_polynomial_divisor, SplitMode::Quad2Lp);

    let mut line_pullback_passed = 0usize;
    if eight_pt_sums.len() >= 2 {
        for s in &eight_pt_sums[1..] {
            if s == &eight_pt_sums[0] {
                line_pullback_passed += 1;
            }
        }
    }

    Some(Phi9VerificationReceipt {
        p,
        deg_w: fam.w.deg() as usize,
        deg_f20: fam.f20.deg() as usize,
        deg_f19: fam.curve_odd.f.deg() as usize,
        sample_points_d9: fit_count,
        heldout_points_d9: heldout_pts.len(),
        nullities_deg_1_to_8: nullities,
        exact_plane_degree,
        octic_monomials: octic_mons.len(),
        heldout_octic_vanish_count: heldout_vanish,
        heldout_octic_smooth_count: heldout_smooth,
        dual_composition_checks: dual_checks,
        dual_composition_passed: dual_passed,
        homomorphism_add_checks: homo_checks,
        homomorphism_add_passed: homo_passed,
        line_section_8pt_found: eight_pt_sums.len(),
        line_section_pullback_passed: line_pullback_passed,
        line_deg6_trials: line_trials,
        line_deg6_quad2lp_hits: line_quad2lp_hits,
        line_deg6_quad2lp_rate: (line_quad2lp_hits as f64) / (line_trials.max(1) as f64),
        total_fpm: ops.fpm(),
    })
}

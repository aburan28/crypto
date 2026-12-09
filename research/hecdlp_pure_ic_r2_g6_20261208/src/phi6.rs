//! R2-L3 Part 2: Full Coordinate-Only Above-Threshold (`p in {733, 853, 997} > 720`)
//! `Phi_6 : J(C_6) -> J(D'_6)` Plane-Sextic (`d(6) = 6`, residual degree `4`) Diem `2LP`
//! Index Calculus + R2-L4 `D_cap` 2-Core + Native `u128` Sparse Wiedemann + Algebraic
//! Target Pushforward & Homomorphic `[d_hat] D_1 == D_2` Verification on `Jac(C_6)`.

use crate::curve::{assert_nonspecial_elliptic, assert_ordinary_general_g6, Div6, HypCurve6};
use crate::field::{
    fp_add, fp_batch_invert, fp_inv, fp_mul, fp_neg, fp_pow, fp_sqr, fp_sqrt, fp_sub, r_add, r_inv,
    r_mul, r_neg, r_sub, OpCounter, Rng64,
};
use crate::linalg::{
    backsubstitute_contracted_logs, contract_2core_dcap, nullspace_sparse_mod_r,
    sparse_wiedemann_nullvector, GainGraph2Lp,
};
use crate::poly::{
    charpoly_mod, lagrange_interp, nullspace_fp, poly_pow_x_mod, split_completely_pellet_cz, Poly,
};
use crate::solvers::{validate_instance_inputs, SolveOutcome};
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;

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

pub type SexticEnumeration = (SexticModel, Vec<[u64; 3]>, Vec<([u64; 2], [u64; 3])>);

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
    // Mandatory non-special elliptic / cubic invariant guard (j != 0, 1728, Delta != 0)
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

fn is_smooth_sextic(model: &SexticModel, pt: [u64; 3], ops: &mut OpCounter) -> bool {
    let p = model.p;
    if eval_plane_form(&model.mons, &model.coeffs, pt, p, ops) != 0 {
        return false;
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
    gx != 0 || gy != 0 || gz != 0
}

/// Certify the unique degree-6 plane sextic `D'_6 = Pi_6(D_6)` (`d5 = 0, d6 = 1`) and return
/// `(model, smooth_plane_pts, zu_to_plane_pts)`.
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

    let mut smooth_pts: Vec<[u64; 3]> = plane_pts
        .into_iter()
        .filter(|&pt| is_smooth_sextic(&model, pt, ops))
        .collect();
    for cand in [[0u64, 0, 1], [0, 1, 0], [1, 0, 0]] {
        if is_smooth_sextic(&model, cand, ops) {
            smooth_pts.push(cand);
        }
    }
    smooth_pts.sort_unstable();
    smooth_pts.dedup();

    Some((model, smooth_pts, zu_plane))
}

/// Push forward `(xt, yt)` on `C_6: yt^2 = f_{13}(xt)` through `Phi_6 : J(C_6) -> J(D_6)`
/// and `Pi_6 : D_6 -> D'_6`, returning the two smooth plane-sextic point indices when `Phi_6(P)`
/// splits over `F_p` into two smooth points with known logarithms.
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

/// Telemetry for above-threshold (`p > 720`) `Phi_6` Plane-Sextic Diem `2LP` HECDLP.
#[derive(Clone, Debug)]
pub struct Phi6PlaneSexticOutcome {
    pub outcome: SolveOutcome,
    pub deg5_null_dim: usize,
    pub deg6_null_dim: usize,
    pub smooth_sextic_points: usize,
    pub line_trials: u64,
    pub split_lines_deg4: u64,
    pub s_phi_points: usize,
    pub descent_fpm: u64,
    pub la_fpm: u64,
    pub relation_fpm: u64,
}

/// **R2-L3 Above-Threshold (`p in {733, 853, 997} > 720`) Full Coordinate-Only `Phi_6`
/// Plane-Sextic (`d(6) = 6`, residual degree `4`) Diem `2LP` + `D_cap` 2-Core + Native `u128`
/// Sparse Wiedemann HECDLP Solver!**
///
/// 1. Certifies unique degree-6 plane sextic `D'_6 = Pi_6(D_6)` (`d5 = 0, d6 = 1`).
/// 2. Harvests pure degree-6 plane-sextic Diem `2LP` line sections (`deg res = 4` vs `6` on `C_6`).
/// 3. Compresses LP graph via R2-L4 `D_cap = 3` 2-core contraction and solves the sparse core
///    mod `r` via native `u128` Sparse Wiedemann, then back-substitutes all smooth-point logs.
/// 4. Pre-indexes `S_Phi subset C_6(F_p)` whose `Phi_6 + Pi_6` images have known smooth-sextic logs,
///    runs `S_Phi`-filtered batched degree-7 pencil target descent on `(D_1, D_2)` to gather 3
///    homomorphic pushforward equations canceling `Phi_6(infty)`, recovers `d_hat mod r`, and
///    verifies **`[d_hat] D_1 == D_2` directly on `Jac(C_6)`**!
pub fn solve_r2_l3_phi6_plane_sextic_diem(
    fam: &Phi6Family,
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<Phi6PlaneSexticOutcome> {
    let t0 = Instant::now();
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, Some(r), &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(Phi6PlaneSexticOutcome {
                outcome: SolveOutcome {
                    arm: "R2-L3-Phi6-PlaneSextic-Diem",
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
                    wall_us: t0.elapsed().as_micros() as u64,
                },
                deg5_null_dim: 0,
                deg6_null_dim: 1,
                smooth_sextic_points: 0,
                line_trials: 0,
                split_lines_deg4: 0,
                s_phi_points: 0,
                descent_fpm: 0,
                la_fpm: 0,
                relation_fpm: 0,
            });
        }
        Ok(None) => {}
    }

    let p = fam.p;
    let mut rng = Rng64::from_tagged("R2-L3-Phi6-PlaneSextic", p, seed);
    let mut rng_cz = Rng64::from_tagged("R2-L3-Phi6-CZ", p, seed);
    let legendre = crate::field::build_legendre_table(p, &mut ops);
    let (model, smooth_pts, zu_plane) = interpolate_and_enumerate_sextic(fam, &mut ops)?;
    if model.deg5_null_dim != 0 || model.deg6_null_dim != 1 {
        return None;
    }
    let n_tot = smooth_pts.len();
    let fb_ratio = (n_tot as f64) / (r as f64).sqrt();
    if n_tot < 100 || fb_ratio >= 0.5 {
        return None;
    }

    let smooth_idx: BTreeMap<[u64; 3], usize> = smooth_pts
        .iter()
        .enumerate()
        .map(|(i, &pt)| (pt, i))
        .collect();
    // Use 82% of smooth plane-sextic points as dense FB, remaining 18% as 2LP large primes
    // (0LP+1LP+2LP captures ~92.5% of all split lines with substantial 2LP cycle compression!)
    let n_fb = (n_tot * 82) / 100;
    let fpm_before_rel = ops.fpm();

    // Precompute 5 Lagrange basis polynomials at t in {1, 2, 3, 4, 5} for fast residual quartic Q_4(t)
    let ts = [1u64, 2, 3, 4, 5];
    let mut lag_basis: Vec<Poly> = Vec::with_capacity(5);
    for k in 0..5 {
        let mut ys = [0u64; 5];
        ys[k] = 1;
        lag_basis.push(lagrange_interp(&ts, &ys, p, &mut ops));
    }
    let inv_ts = fp_batch_invert(&ts, p, &mut ops);

    // Harvest pure degree-6 plane-sextic Diem 2LP line sections (deg res = 4!)
    // Use deterministic stride over distinct pairs (i < j) to avoid duplicate pair waste!
    let mut raw_rows: Vec<Vec<(usize, u128)>> = Vec::new();
    let mut graph_mon = GainGraph2Lp::new(n_fb, r);
    let mut lp_mon_ids = vec![0usize; n_tot];
    for slot in lp_mon_ids.iter_mut().take(n_tot).skip(n_fb) {
        *slot = graph_mon.alloc_lp_vertex();
    }
    let mut seen_lines: BTreeSet<[usize; 6]> = BTreeSet::new();
    let target_full_rows = n_fb + 12;
    let mut line_trials = 0u64;
    let mut split_lines_deg4 = 0u64;
    let mut rel_0lp = 0u64;
    let mut rel_1lp = 0u64;
    let mut rel_2lp = 0u64;

    // Permute FB index order deterministically by seed so paired seeds test independent lines
    let mut perm: Vec<usize> = (0..n_fb).collect();
    for k in (1..n_fb).rev() {
        let j = (rng.next_u64() as usize) % (k + 1);
        perm.swap(k, j);
    }

    'line_scan: for a_idx in 0..n_fb {
        for b_idx in (a_idx + 1)..n_fb {
            if graph_mon.full_rows.len() >= target_full_rows {
                break 'line_scan;
            }
            line_trials += 1;
            let i = perm[a_idx];
            let j = perm[b_idx];
            let pi = smooth_pts[i];
            let pj = smooth_pts[j];

            // Evaluate F_6(P_i + t P_j) / t at t = 1..5 to interpolate degree-4 residual Q_4(t)
            let mut ys = [0u64; 5];
            for k in 0..5 {
                let t = ts[k];
                let x0 = fp_add(pi[0], fp_mul(t, pj[0], p, &mut ops), p, &mut ops);
                let x1 = fp_add(pi[1], fp_mul(t, pj[1], p, &mut ops), p, &mut ops);
                let x2 = fp_add(pi[2], fp_mul(t, pj[2], p, &mut ops), p, &mut ops);
                let val = eval_plane_form(&model.mons, &model.coeffs, [x0, x1, x2], p, &mut ops);
                ys[k] = fp_mul(val, inv_ts[k], p, &mut ops);
            }
            let mut q4_c = [0u64; 5];
            for k in 0..5 {
                if ys[k] != 0 {
                    for (m, slot) in q4_c.iter_mut().enumerate() {
                        let lm = lag_basis[k].coeff(m);
                        if lm != 0 {
                            *slot = fp_add(*slot, fp_mul(ys[k], lm, p, &mut ops), p, &mut ops);
                        }
                    }
                }
            }
            let q4 = Poly::from_vec(q4_c.to_vec(), p);
            if q4.deg() != 4 {
                continue;
            }
            let q4m = q4.monic(&mut ops);
            if poly_pow_x_mod(p, &q4m, &mut ops) != Poly::x_var(p) {
                continue;
            }
            let Some(roots) = split_completely_pellet_cz(&q4m, &legendre, &mut rng_cz, &mut ops)
            else {
                continue;
            };
            if roots.len() != 4 || roots.contains(&0) {
                continue;
            }

            let mut pts6 = [0usize; 6];
            pts6[0] = i;
            pts6[1] = j;
            let mut ok = true;
            for (idx_r, &rt) in roots.iter().enumerate() {
                let x0 = fp_add(pi[0], fp_mul(rt, pj[0], p, &mut ops), p, &mut ops);
                let x1 = fp_add(pi[1], fp_mul(rt, pj[1], p, &mut ops), p, &mut ops);
                let x2 = fp_add(pi[2], fp_mul(rt, pj[2], p, &mut ops), p, &mut ops);
                let Some(pt) = normalize_p2([x0, x1, x2], p, &mut ops) else {
                    ok = false;
                    break;
                };
                let Some(&sid) = smooth_idx.get(&pt) else {
                    ok = false;
                    break;
                };
                pts6[2 + idx_r] = sid;
            }
            if !ok {
                continue;
            }
            pts6.sort_unstable();
            if (1..6).any(|k| pts6[k] == pts6[k - 1]) || !seen_lines.insert(pts6) {
                continue;
            }
            split_lines_deg4 += 1;

            let mut fb_part: Vec<(usize, u128)> = Vec::new();
            let mut lp_part: Vec<usize> = Vec::new();
            for &sid in &pts6 {
                if sid < n_fb {
                    fb_part.push((sid, 1));
                } else {
                    lp_part.push(sid);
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

    // Step 3: R2-L4 Bounded-degree D_cap = 3 2-core contraction + Native u128 Sparse Wiedemann!
    let fpm_before_la = ops.fpm();
    let contracted = contract_2core_dcap(&raw_rows, n_fb, n_tot, 3, 24, r, &mut ops);
    let (sextic_logs, active_cols, active_nnz, max_row_weight) = if let Some(core_sol) =
        sparse_wiedemann_nullvector(
            &contracted.active_rows,
            contracted.active_cols.len(),
            r,
            seed + 11,
            &mut ops,
        ) {
        // Verify non-trivial solution (not a 1-hot vector on an isolated column)
        let nz_cnt = core_sol.iter().filter(|&&v| v != 0).count();
        if nz_cnt > n_fb / 2 {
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
    };
    let la_fpm = ops.fpm() - fpm_before_la;

    // Step 4: Build S_Phi subset C_6(F_p) of points whose Phi_6 + Pi_6 images have known logs!
    let fpm_before_desc = ops.fpm();
    let mut zu_to_smooth: BTreeMap<[u64; 2], usize> = BTreeMap::new();
    for &(zu, pt) in &zu_plane {
        if let Some(&sid) = smooth_idx.get(&pt) {
            if sextic_logs[sid].is_some() {
                zu_to_smooth.insert(zu, sid);
            }
        }
    }

    let (fb_c6, weier_c6) = curve.enumerate_points(&mut ops);
    // Store each signed point `(x, y_signed, log_phi(x, y_signed))` individually (~p/2 points in S_Phi!)
    let mut s_phi_pts: Vec<(u64, u64, u128)> = Vec::with_capacity(fb_c6.len());
    for &(xt, yt) in &fb_c6 {
        if let Some([a1, b1]) = pushforward_point_phi6_sextic(xt, yt, fam, &zu_to_smooth, &mut ops)
        {
            let l_pos = r_add(
                sextic_logs[a1].unwrap(),
                sextic_logs[b1].unwrap(),
                r,
                &mut ops,
            );
            s_phi_pts.push((xt, yt, l_pos));
        }
        let neg_yt = fp_neg(yt, p, &mut ops);
        if let Some([a2, b2]) =
            pushforward_point_phi6_sextic(xt, neg_yt, fam, &zu_to_smooth, &mut ops)
        {
            let l_neg = r_add(
                sextic_logs[a2].unwrap(),
                sextic_logs[b2].unwrap(),
                r,
                &mut ops,
            );
            s_phi_pts.push((xt, neg_yt, l_neg));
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
            s_phi_pts.push((wx, 0, lw));
        }
    }
    let s_phi_count = s_phi_pts.len();
    if s_phi_count < 20 {
        return None;
    }

    // Group S_Phi entries by distinct x so we evaluate u(x), v(x) and invert u(x) ONCE per x!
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

    // Coordinate-only S_Phi-filtered batched degree-7 pencil target descent on (D_1, D_2):
    // Collect 3 target relations: alpha_k L_1 + beta_k L_2 + 7 * c_0 == R_k (mod r)
    // Subtracting eq 0 from eq 1 and eq 2 cancels c_0 = -l'(Phi_6(infty)) identically!
    let p_us = p as usize;
    let mut hits = vec![0u8; p_us];
    let mut hit_log_sum = vec![0u128; p_us];
    let mut touched = Vec::with_capacity(p_us);
    let mut eqs: Vec<(u128, u128, u128)> = Vec::with_capacity(3);

    // Fast 16-step Cantor combination generator (1 Cantor add per step instead of 150!)
    let mut step_tbl = Vec::with_capacity(16);
    for _ in 0..16 {
        let sa = rng.nonzero_mod_r(r);
        let sb = rng.nonzero_mod_r(r);
        let ga = curve.scalar_mul(sa, d1, &mut ops);
        let gb = curve.scalar_mul(sb, d2, &mut ops);
        step_tbl.push((curve.add(&ga, &gb, &mut ops), sa, sb));
    }
    let mut al = rng.nonzero_mod_r(r);
    let mut be = rng.nonzero_mod_r(r);
    let ga0 = curve.scalar_mul(al, d1, &mut ops);
    let gb0 = curve.scalar_mul(be, d2, &mut ops);
    let mut base = curve.add(&ga0, &gb0, &mut ops);

    let mut d_hat_found = None;
    for _step in 0..16_000u64 {
        let si = (rng.next_u64() as usize) & 15;
        let (ref sd, sa, sb) = step_tbl[si];
        base = curve.add(&base, sd, &mut ops);
        al = r_add(al, sa, r, &mut ops);
        be = r_add(be, sb, r, &mut ops);
        if base.u.deg() != 6 {
            continue;
        }
        let mut idx_active = Vec::with_capacity(s_phi_by_x.len());
        let mut u_vals = Vec::with_capacity(s_phi_by_x.len());
        let mut v_vals = Vec::with_capacity(s_phi_by_x.len());

        for (bi, &(x, _)) in s_phi_by_x.iter().enumerate() {
            let ux = base.u.eval(x, &mut ops);
            if ux != 0 {
                idx_active.push(bi);
                u_vals.push(ux);
                v_vals.push(base.v.eval(x, &mut ops));
            }
        }
        let inv_u = fp_batch_invert(&u_vals, p, &mut ops);

        for &t in &touched {
            hits[t] = 0;
            hit_log_sum[t] = 0;
        }
        touched.clear();

        for i in 0..idx_active.len() {
            let vx = v_vals[i];
            let iu = inv_u[i];
            for &(y_s, lp) in &s_phi_by_x[idx_active[i]].1 {
                let t = fp_mul(fp_sub(y_s, vx, p, &mut ops), iu, p, &mut ops) as usize;
                if hits[t] == 0 {
                    touched.push(t);
                }
                hits[t] += 1;
                hit_log_sum[t] = r_add(hit_log_sum[t], lp, r, &mut ops);
            }
        }

        for &t_us in &touched {
            if hits[t_us] == 7 {
                // Principal divisor on C_6: base + sum_{j=1}^7 (P_j - infty) == O
                // => Phi_6(base) = -sum_{j=1}^7 Phi_6(P_j) - 7*c_0 (mod r)
                let rhs = r_neg(hit_log_sum[t_us], r, &mut ops);
                eqs.push((al, be, rhs));
                if eqs.len() >= 3 {
                    let (a0, b0, r0) = eqs[0];
                    let (a1, b1, r1) = eqs[1];
                    let (a2, b2, r2) = eqs[2];
                    let da1 = r_sub(a1, a0, r, &mut ops);
                    let db1 = r_sub(b1, b0, r, &mut ops);
                    let dr1 = r_sub(r1, r0, r, &mut ops);
                    let da2 = r_sub(a2, a0, r, &mut ops);
                    let db2 = r_sub(b2, b0, r, &mut ops);
                    let dr2 = r_sub(r2, r0, r, &mut ops);
                    let num = r_sub(
                        r_mul(da1, dr2, r, &mut ops),
                        r_mul(da2, dr1, r, &mut ops),
                        r,
                        &mut ops,
                    );
                    let den = r_sub(
                        r_mul(dr1, db2, r, &mut ops),
                        r_mul(dr2, db1, r, &mut ops),
                        r,
                        &mut ops,
                    );
                    if den != 0 {
                        let cand = r_mul(num, r_inv(den, r, &mut ops), r, &mut ops);
                        if curve.scalar_mul(cand, d1, &mut ops) == *d2 {
                            d_hat_found = Some(cand);
                            break;
                        }
                    }
                    eqs.pop();
                }
                break;
            }
        }
        if d_hat_found.is_some() {
            break;
        }
    }
    let descent_fpm = ops.fpm() - fpm_before_desc;
    let d_hat = d_hat_found?;

    Some(Phi6PlaneSexticOutcome {
        outcome: SolveOutcome {
            arm: "R2-L3-Phi6-PlaneSextic-Diem",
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
            wall_us: t0.elapsed().as_micros() as u64,
        },
        deg5_null_dim: model.deg5_null_dim,
        deg6_null_dim: model.deg6_null_dim,
        smooth_sextic_points: n_tot,
        line_trials,
        split_lines_deg4,
        s_phi_points: s_phi_count,
        descent_fpm,
        la_fpm,
        relation_fpm,
    })
}

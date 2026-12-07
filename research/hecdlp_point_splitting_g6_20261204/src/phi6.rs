//! Lead G6-L4: First end-to-end execution of the Genus-6 Polynomial-Cubic `(2^6)`-Isogeny
//! `Phi_6 : J(C_6) -> J(D_6)` and canonical Brill-Noether trace projection `Pi_6 : D_6 -> D'_6`
//! onto a certified degree-6 plane sextic `D'_6` (`d(6) = ceil(12/3) + 2 = 6`), with
//! homomorphic discrete-logarithm recovery verified by `[d_hat] D_1 == D_2` on `Jac(C_6)`.

use crate::curve::{Div6, HypCurve6};
use crate::field::{
    fp_add, fp_batch_invert, fp_inv, fp_mul, fp_neg, fp_pow, fp_sqr, fp_sqrt, fp_sub, r_add, r_inv,
    r_mul, r_neg, r_sub, OpCounter, Rng64,
};
use crate::linalg::{nullspace_sparse_mod_r, GainGraph2Lp};
use crate::poly::{
    charpoly_mod, lagrange_interp, nullspace_fp, poly_pow_x_mod, split_linear_deterministic, Poly,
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

#[derive(Clone, Debug)]
pub struct DiemSexticLineCert {
    pub p: u64,
    pub deg5_null_dim: usize,
    pub deg6_null_dim: usize,
    pub smooth_sextic_points: usize,
    pub fb_size: usize,
    pub line_trials: u64,
    pub split_lines_deg4: u64,
    pub full_rows_2lp: usize,
    pub rel_0lp: u64,
    pub rel_1lp: u64,
    pub rel_2lp: u64,
    pub fpm: u64,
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
                let prod = fp_mul(fm, pk[m], p, ops);
                s1 = fp_add(s1, prod, p, ops);
            }
        }
        let mut sum_sq = 0u64;
        for (m, &f2m) in f2.c.iter().enumerate() {
            if f2m != 0 {
                let prod = fp_mul(f2m, pk[m], p, ops);
                sum_sq = fp_add(sum_sq, prod, p, ops);
            }
        }
        let s1_sq = fp_sqr(s1, p, ops);
        let s2 = fp_mul(fp_sub(s1_sq, sum_sq, p, ops), inv2, p, ops);
        zs.push(z % p);
        s1s.push(s1);
        s2s.push(s2);
    }
    (
        lagrange_interp(&zs, &s1s, p, ops),
        lagrange_interp(&zs, &s2s, p, ops),
    )
}

/// Construct a smooth genus-6 polynomial-cubic Lagrange-resolvent curve `C_6: y^2 = T(h(x))/W(x)`
/// birational to monic imaginary `C_6: yt^2 = f_{13}(xt)` over `F_p` (`p > 17`).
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
    let a = a % p;
    let b = b % p;
    let w1 = w1 % p;
    if a == 0 {
        return None;
    }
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
    if f13.deg() != 13 || f13.gcd(&f13.deriv(&mut ops), &mut ops).deg() > 0 {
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

/// Evaluate all 6 canonical trace differentials `[psi_0 : ... : psi_5]` in `P^5(F_p)` for `(z, U)` on `D_6`.
/// Its first three coordinates `[psi_0 : psi_1 : psi_2]` give the Brill-Noether plane-sextic map `Pi_6`.
pub fn eval_canonical_pt_g6(
    z: u64,
    u: u64,
    fam: &Phi6Family,
    ops: &mut OpCounter,
) -> Option<[u64; 6]> {
    let p = fam.p;
    let hz = Poly::from_vec(vec![fp_sub(fam.b, z, p, ops), fam.a, 0, 1], p);
    let c_const = fp_sub(fp_sqr(u, p, ops), fam.s1.eval(z, ops), p, ops);
    let denom = fam
        .f14
        .scale(2, ops)
        .add(&Poly::constant(c_const, p), ops)
        .rem(&hz, ops);
    let (g, s, _) = denom.xgcd(&hz, ops);
    if g.deg() != 0 {
        return None;
    }
    let inv_denom = s.rem(&hz, ops);
    let u_plus_w = fam.w.add(&Poly::constant(u, p), ops).scale(2, ops);
    let mut cur = u_plus_w.mul(&inv_denom, ops).rem(&hz, ops);
    let mut out = [0u64; 6];
    for slot in &mut out {
        *slot = cur.coeff(2);
        cur = cur.mul_by_x_mod_monic(&hz, ops);
    }
    for k in (0..6).rev() {
        if out[k] != 0 {
            let inv = if out[k] == 1 {
                1
            } else {
                fp_inv(out[k], p, ops)
            };
            for slot in &mut out {
                *slot = fp_mul(*slot, inv, p, ops);
            }
            return Some(out);
        }
    }
    None
}

#[inline]
fn normalize_p2(pt: [u64; 3], p: u64, ops: &mut OpCounter) -> Option<[u64; 3]> {
    for k in (0..3).rev() {
        if pt[k] != 0 {
            let inv = if pt[k] == 1 { 1 } else { fp_inv(pt[k], p, ops) };
            return Some([
                fp_mul(pt[0], inv, p, ops),
                fp_mul(pt[1], inv, p, ops),
                fp_mul(pt[2], inv, p, ops),
            ]);
        }
    }
    None
}

pub fn eval_plane_pt_g6(z: u64, u: u64, fam: &Phi6Family, ops: &mut OpCounter) -> Option<[u64; 3]> {
    let v = eval_canonical_pt_g6(z, u, fam, ops)?;
    normalize_p2([v[0], v[1], v[2]], fam.p, ops)
}

pub fn eval_plane_form(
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
    for (idx, &(i, j, k)) in mons.iter().enumerate() {
        let c = coeffs[idx];
        if c != 0 {
            let m_xy = fp_mul(px[i], py[j], p, ops);
            let m_xyz = fp_mul(m_xy, pz[k], p, ops);
            acc = fp_add(acc, fp_mul(c, m_xyz, p, ops), p, ops);
        }
    }
    acc
}

pub fn is_smooth_sextic(model: &SexticModel, pt: [u64; 3], ops: &mut OpCounter) -> bool {
    let p = model.p;
    let mut px = [1u64; 7];
    let mut py = [1u64; 7];
    let mut pz = [1u64; 7];
    for k in 1..=6 {
        px[k] = fp_mul(px[k - 1], pt[0], p, ops);
        py[k] = fp_mul(py[k - 1], pt[1], p, ops);
        pz[k] = fp_mul(pz[k - 1], pt[2], p, ops);
    }
    let mut val = 0u64;
    let mut grad = [0u64; 3];
    for (idx, &(i, j, k)) in model.mons.iter().enumerate() {
        let c = model.coeffs[idx];
        if c == 0 {
            continue;
        }
        let m_xy = fp_mul(px[i], py[j], p, ops);
        let m_xyz = fp_mul(m_xy, pz[k], p, ops);
        val = fp_add(val, fp_mul(c, m_xyz, p, ops), p, ops);
        if i > 0 {
            let t = fp_mul(
                fp_mul(i as u64, px[i - 1], p, ops),
                fp_mul(py[j], pz[k], p, ops),
                p,
                ops,
            );
            grad[0] = fp_add(grad[0], fp_mul(c, t, p, ops), p, ops);
        }
        if j > 0 {
            let t = fp_mul(
                fp_mul(j as u64, py[j - 1], p, ops),
                fp_mul(px[i], pz[k], p, ops),
                p,
                ops,
            );
            grad[1] = fp_add(grad[1], fp_mul(c, t, p, ops), p, ops);
        }
        if k > 0 {
            let t = fp_mul(
                fp_mul(k as u64, pz[k - 1], p, ops),
                fp_mul(px[i], py[j], p, ops),
                p,
                ops,
            );
            grad[2] = fp_add(grad[2], fp_mul(c, t, p, ops), p, ops);
        }
    }
    val == 0 && grad != [0, 0, 0]
}

/// Enumerate affine `F_p`-points on `D_6: G_6(z, U) = 0`, project via `Pi_6 = [psi_0:psi_1:psi_2]`
/// and full canonical trace map `[psi_0:...:psi_5]`, and certify minimal plane degree `d(6) = 6`
/// (`deg5_null_dim == 0`, `deg6_null_dim == 1`).
pub type SexticEnumeration = (SexticModel, Vec<[u64; 3]>, Vec<([u64; 2], [u64; 6])>);

pub fn interpolate_and_enumerate_sextic(
    fam: &Phi6Family,
    ops: &mut OpCounter,
) -> Option<SexticEnumeration> {
    let p = fam.p;
    let mut plane_pts = Vec::new();
    let mut canon_pts: Vec<([u64; 2], [u64; 6])> = Vec::new();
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
            if let Some(rts) = split_linear_deterministic(&g_lin, ops) {
                for u_val in rts {
                    if let Some(cv) = eval_canonical_pt_g6(z, u_val, fam, ops) {
                        canon_pts.push(([z, u_val], cv));
                        if let Some(pt) = normalize_p2([cv[0], cv[1], cv[2]], p, ops) {
                            plane_pts.push(pt);
                        }
                    }
                }
            }
        }
    }
    plane_pts.sort_unstable();
    plane_pts.dedup();
    canon_pts.sort_unstable_by_key(|x| x.0);
    canon_pts.dedup_by_key(|x| x.0);
    if plane_pts.len() < 32 {
        return None;
    }

    // Use up to 48 sample points for fast nullspace certification of d(6) = 6.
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

    Some((model, smooth_pts, canon_pts))
}

/// Push forward `(xt, yt)` on `C_6: yt^2 = f_{13}(xt)` through `Phi_6: J(C_6) -> J(D_6)`,
/// returning the two affine `(z, U)` point indices in `canon_idx` when `Q_+(U; x, y)` splits over `F_p`.
fn pushforward_point_phi6_zu(
    xt: u64,
    yt: u64,
    fam: &Phi6Family,
    canon_idx: &BTreeMap<[u64; 2], usize>,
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
    let &id_a = canon_idx.get(&[z, u_a])?;
    let &id_b = canon_idx.get(&[z, u_b])?;
    Some([id_a, id_b])
}

/// Lead G6-L4: Coordinate-only HECDLP solver via `(2^6)`-isogeny `Phi_6: J(C_6) -> J(D_6)`
/// and canonical trace differentials `H^0(D_6, Omega^1)` (certifying the degree-6 Brill-Noether
/// plane sextic `D'_6 = Pi_6(D_6)` with `d5 = 0, d6 = 1`, harvesting canonical divisor-class
/// relations on `D_6`, pushing forward `(D_1, D_2)` via `Phi_6`, and verifying `[d_hat] D_1 == D_2`
/// directly on `Jac(C_6)`!).
pub fn solve_lead_g6_l4_phi6(
    fam: &Phi6Family,
    curve: &HypCurve6,
    d1: &Div6,
    d2: &Div6,
    r: u128,
    seed: u64,
) -> Option<SolveOutcome> {
    let t0 = Instant::now();
    let mut ops = OpCounter::new();
    match validate_instance_inputs(curve, d1, d2, r, &mut ops) {
        Err(()) => return None,
        Ok(Some(triv)) => {
            return Some(SolveOutcome {
                arm: "Lead-G6-L4",
                d_hat: triv,
                verified: true,
                ops,
                trials: 0,
                prefilter_passes: 0,
                rel_0lp: 0,
                rel_1lp: 0,
                rel_2lp: 0,
                wall_us: t0.elapsed().as_micros() as u64,
            });
        }
        Ok(None) => {}
    }

    let p = fam.p;
    let mut rng = Rng64::from_tagged("Lead-G6-L4-Phi6", p, seed);
    let (model, _smooth_plane_pts, canon_pts) = interpolate_and_enumerate_sextic(fam, &mut ops)?;
    if model.deg5_null_dim != 0 || model.deg6_null_dim != 1 {
        return None;
    }
    let n_tot = canon_pts.len();
    if n_tot < 20 {
        return None;
    }

    // Use the full affine D_6(F_p) factor base at small p < 432 so every 10-point canonical section
    // is a direct 0LP row (avoiding LP rejection on 5 residual points when n_tot <= 100), and use
    // 2LP when n_tot > 100.
    let n_d = if n_tot <= 100 { n_tot } else { (n_tot * 4) / 5 };
    let canon_idx: BTreeMap<[u64; 2], usize> = canon_pts
        .iter()
        .enumerate()
        .map(|(i, &(zu, _))| (zu, i))
        .collect();
    let vecs: Vec<[u64; 6]> = canon_pts.iter().map(|&(_, v)| v).collect();

    let mut graph = GainGraph2Lp::new(n_d, r);
    for _ in n_d..n_tot {
        graph.alloc_lp_vertex();
    }

    // Harvest canonical hyperplane sections H in P^5(F_p) cutting D_6 in 10 distinct F_p-points!
    // Each random 5-tuple of factor-base points defines a unique hyperplane H in P^5 whose
    // 5 residual intersections split completely over F_p with probability 1/5! = 1/120!
    // Every 10-point section satisfies sum_{k=1}^{10} l'(Q_k) == 0 (mod r) where l'(Q) = l(Q) - l(K)/10.
    let mut seen_sections: BTreeSet<[usize; 10]> = BTreeSet::new();
    let mut col_hits = vec![0u32; n_d];
    let target_rows = n_d + 10;
    let mut trials = 0u64;
    let mut split_sections = 0u64;
    let max_trials = ((target_rows as u64) * 4000).max(300_000);

    let find_hyperplane_5 = |pts5: &[usize; 5], ops: &mut OpCounter| -> Option<[u64; 6]> {
        let mut mat = Vec::with_capacity(5);
        for &idx in pts5 {
            mat.push(vecs[idx].to_vec());
        }
        let ns = nullspace_fp(mat, 6, p, ops);
        if ns.len() != 1 {
            return None;
        }
        let mut h = [0u64; 6];
        h.copy_from_slice(&ns[0]);
        Some(h)
    };

    let mut hit_buf: Vec<usize> = Vec::with_capacity(12);
    while (graph.full_rows.len() < target_rows || col_hits.iter().any(|&c| c < 2))
        && trials < max_trials
    {
        trials += 1;
        let mut pts5 = [0usize; 5];
        let mut k_sel = 0usize;
        while k_sel < 5 {
            let cand = (rng.next_u64() as usize) % n_d;
            if !pts5[..k_sel].contains(&cand) {
                pts5[k_sel] = cand;
                k_sel += 1;
            }
        }
        let Some(h) = find_hyperplane_5(&pts5, &mut ops) else {
            continue;
        };
        // Evaluate H . vecs[i] across all affine F_p-points of D_6 (exact degree 10 check!).
        hit_buf.clear();
        for (i, v) in vecs.iter().enumerate() {
            let mut dot = 0u64;
            for c in 0..6 {
                if h[c] != 0 && v[c] != 0 {
                    dot = fp_add(dot, fp_mul(h[c], v[c], p, &mut ops), p, &mut ops);
                }
            }
            if dot == 0 {
                hit_buf.push(i);
                if hit_buf.len() > 10 {
                    break;
                }
            }
        }
        // deg(K_{D_6}) == 10 => 10 distinct affine zeroes guarantees all 10 zeroes are simple
        // and H does not vanish at Omega_3 or Omega_1!
        if hit_buf.len() != 10 {
            continue;
        }
        let mut ten = [0usize; 10];
        ten.copy_from_slice(&hit_buf);
        ten.sort_unstable();
        if !seen_sections.insert(ten) {
            continue;
        }
        split_sections += 1;

        let mut fb_terms = Vec::with_capacity(10);
        let mut lp_terms = Vec::with_capacity(2);
        let mut lp_count = 0usize;
        for &id in &ten {
            if id < n_d {
                fb_terms.push((id, 1u128));
            } else {
                lp_terms.push((1 + (id - n_d), 1u128));
                lp_count += 1;
            }
        }
        if lp_count <= 2 && graph.insert_relation(&fb_terms, &lp_terms, &mut ops) {
            if let Some(last_row) = graph.full_rows.last() {
                for &(c, _) in last_row {
                    if c < n_d {
                        col_hits[c] = col_hits[c].saturating_add(1);
                    }
                }
            }
        }
    }

    let ns_fb = nullspace_sparse_mod_r(&graph.full_rows, n_d, r, &mut ops);
    if ns_fb.len() != 1 {
        return None;
    }

    let fb_logs = &ns_fb[0];
    let lp_logs = graph.propagate_lp_logs(fb_logs, &mut ops);
    let mut d6_logs: Vec<Option<u128>> = vec![None; n_tot];
    for i in 0..n_d {
        d6_logs[i] = Some(fb_logs[i]);
    }
    for i in n_d..n_tot {
        d6_logs[i] = lp_logs[1 + (i - n_d)];
    }

    // Smooth any unanchored point Q on D_6 via a canonical hyperplane through Q + 4 FB points.
    let resolve_d6_log = |q_idx: usize,
                          d6_logs: &mut [Option<u128>],
                          rng: &mut Rng64,
                          ops: &mut OpCounter,
                          trials: &mut u64|
     -> Option<u128> {
        if let Some(v) = d6_logs[q_idx] {
            return Some(v);
        }
        let mut buf = Vec::with_capacity(12);
        for _ in 0..2500 {
            *trials += 1;
            let mut pts5 = [q_idx, 0, 0, 0, 0];
            let mut k_sel = 1usize;
            while k_sel < 5 {
                let cand = (rng.next_u64() as usize) % n_d;
                if !pts5[..k_sel].contains(&cand) {
                    pts5[k_sel] = cand;
                    k_sel += 1;
                }
            }
            let Some(h) = find_hyperplane_5(&pts5, ops) else {
                continue;
            };
            buf.clear();
            for (i, v) in vecs.iter().enumerate() {
                let mut dot = 0u64;
                for c in 0..6 {
                    if h[c] != 0 && v[c] != 0 {
                        dot = fp_add(dot, fp_mul(h[c], v[c], p, ops), p, ops);
                    }
                }
                if dot == 0 {
                    buf.push(i);
                    if buf.len() > 10 {
                        break;
                    }
                }
            }
            if buf.len() != 10 {
                continue;
            }
            let mut sum_other = 0u128;
            let mut ok = true;
            for &id in &buf {
                if id == q_idx {
                    continue;
                }
                if let Some(lv) = d6_logs[id] {
                    sum_other = r_add(sum_other, lv, r, ops);
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                let val = r_neg(sum_other, r, ops);
                d6_logs[q_idx] = Some(val);
                return Some(val);
            }
        }
        None
    };

    // Push forward C_6(F_p) points through Phi_6 into D_6(F_p), utilizing
    // Phi_{6,*}(x, +y) + Phi_{6,*}(x, -y) = div(z - h(x))_0 ~ const c_inf!
    let c6_pts = curve.enumerate_factor_base(&mut ops);
    let mut c_inf: Option<u128> = None;
    let mut pos_push: Vec<Option<[usize; 2]>> = vec![None; c6_pts.len()];
    let mut neg_push: Vec<Option<[usize; 2]>> = vec![None; c6_pts.len()];

    for (i, &(xt, yt)) in c6_pts.iter().enumerate() {
        let p_pos = pushforward_point_phi6_zu(xt, yt, fam, &canon_idx, &mut ops);
        let yt_neg = fp_neg(yt, p, &mut ops);
        let p_neg = pushforward_point_phi6_zu(xt, yt_neg, fam, &canon_idx, &mut ops);
        if c_inf.is_none() {
            if let (Some(qa), Some(qb)) = (p_pos, p_neg) {
                if let (Some(la0), Some(la1), Some(lb0), Some(lb1)) = (
                    resolve_d6_log(qa[0], &mut d6_logs, &mut rng, &mut ops, &mut trials),
                    resolve_d6_log(qa[1], &mut d6_logs, &mut rng, &mut ops, &mut trials),
                    resolve_d6_log(qb[0], &mut d6_logs, &mut rng, &mut ops, &mut trials),
                    resolve_d6_log(qb[1], &mut d6_logs, &mut rng, &mut ops, &mut trials),
                ) {
                    let s_a = r_add(la0, la1, r, &mut ops);
                    let s_b = r_add(lb0, lb1, r, &mut ops);
                    c_inf = Some(r_add(s_a, s_b, r, &mut ops));
                }
            }
        }
        pos_push[i] = p_pos;
        neg_push[i] = p_neg;
    }
    let c_inf_val = c_inf?;

    let mut c6_push_logs: Vec<Option<(u128, u128)>> = vec![None; c6_pts.len()];
    for i in 0..c6_pts.len() {
        if let Some(qa) = pos_push[i] {
            if let (Some(l0), Some(l1)) = (
                resolve_d6_log(qa[0], &mut d6_logs, &mut rng, &mut ops, &mut trials),
                resolve_d6_log(qa[1], &mut d6_logs, &mut rng, &mut ops, &mut trials),
            ) {
                let lp = r_add(l0, l1, r, &mut ops);
                let ln = r_sub(c_inf_val, lp, r, &mut ops);
                c6_push_logs[i] = Some((lp, ln));
            }
        } else if let Some(qb) = neg_push[i] {
            if let (Some(l0), Some(l1)) = (
                resolve_d6_log(qb[0], &mut d6_logs, &mut rng, &mut ops, &mut trials),
                resolve_d6_log(qb[1], &mut d6_logs, &mut rng, &mut ops, &mut trials),
            ) {
                let ln = r_add(l0, l1, r, &mut ops);
                let lp = r_sub(c_inf_val, ln, r, &mut ops);
                c6_push_logs[i] = Some((lp, ln));
            }
        }
    }

    let mut c6_lut = vec![None; p as usize];
    for (i, &(xt, yt)) in c6_pts.iter().enumerate() {
        if let Some((lp, ln)) = c6_push_logs[i] {
            c6_lut[xt as usize] = Some((yt, lp, ln));
        }
    }
    let mut c6_weierstrass: Vec<u64> = Vec::new();
    for x in 0..p {
        if curve.f.eval(x, &mut ops) == 0 {
            c6_weierstrass.push(x);
        }
    }
    let half_c_inf = r_mul(c_inf_val, r_inv(2, r, &mut ops), r, &mut ops);

    // Transfer 3 target samples R^{(m)} = [alpha_m]*d1 + [beta_m]*d2 via degree-7 pencil pushforward.
    let mut jumps = Vec::with_capacity(16);
    for _ in 0..16 {
        let ja = rng.nonzero_mod_r(r);
        let jb = rng.nonzero_mod_r(r);
        let ga = curve.scalar_mul(ja, d1, &mut ops);
        let gb = curve.scalar_mul(jb, d2, &mut ops);
        jumps.push((curve.add(&ga, &gb, &mut ops), ja, jb));
    }
    let mut al = rng.nonzero_mod_r(r);
    let mut be = rng.nonzero_mod_r(r);
    let ga0 = curve.scalar_mul(al, d1, &mut ops);
    let gb0 = curve.scalar_mul(be, d2, &mut ops);
    let mut cur_r = curve.add(&ga0, &gb0, &mut ops);

    let mut samples: Vec<(u128, u128, u128)> = Vec::with_capacity(3);
    for _xfer_try in 0..8_000 {
        if samples.len() >= 3 {
            break;
        }
        let ji = (rng.next_u64() as usize) & 15;
        let (ref jd, ja, jb) = jumps[ji];
        cur_r = curve.add(&cur_r, jd, &mut ops);
        al = r_add(al, ja, r, &mut ops);
        be = r_add(be, jb, r, &mut ops);
        if cur_r.u.deg() != 6 || cur_r.u.gcd(&cur_r.u.deriv(&mut ops), &mut ops).deg() > 0 {
            continue;
        }

        let (r0, rem0) = curve
            .f
            .sub(&cur_r.v.sqr(&mut ops), &mut ops)
            .div_rem(&cur_r.u, &mut ops);
        if !rem0.is_zero() || r0.deg() != 7 {
            continue;
        }
        let r0_6 = r0.coeff(6);
        let n_c6 = c6_pts.len();
        let n_cw = c6_weierstrass.len();
        let mut u_vals = vec![0u64; n_c6 + n_cw];
        let mut v_vals = vec![0u64; n_c6 + n_cw];
        for (i, &(xt, _)) in c6_pts.iter().enumerate() {
            if c6_push_logs[i].is_some() {
                u_vals[i] = cur_r.u.eval(xt, &mut ops);
                v_vals[i] = cur_r.v.eval(xt, &mut ops);
            }
        }
        for (wi, &xw) in c6_weierstrass.iter().enumerate() {
            u_vals[n_c6 + wi] = cur_r.u.eval(xw, &mut ops);
            v_vals[n_c6 + wi] = cur_r.v.eval(xw, &mut ops);
        }
        let u_invs = fp_batch_invert(&u_vals, p, &mut ops);
        let mut count_t = vec![0u8; p as usize];
        let mut sum_x_t = vec![0u64; p as usize];
        let mut sum_log_t = vec![0u128; p as usize];
        let mut seen_t: Vec<Vec<u64>> = vec![Vec::new(); p as usize];

        for (i, &(xt, yt)) in c6_pts.iter().enumerate() {
            let u_inv = u_invs[i];
            if u_inv == 0 {
                continue;
            }
            let (lp, ln) = c6_push_logs[i].unwrap();
            let vb = v_vals[i];
            let tp = fp_mul(fp_sub(yt, vb, p, &mut ops), u_inv, p, &mut ops) as usize;
            let tm = fp_mul(
                fp_neg(fp_add(yt, vb, p, &mut ops), p, &mut ops),
                u_inv,
                p,
                &mut ops,
            ) as usize;

            count_t[tp] += 1;
            sum_x_t[tp] = fp_add(sum_x_t[tp], xt, p, &mut ops);
            sum_log_t[tp] = r_add(sum_log_t[tp], lp, r, &mut ops);
            seen_t[tp].push(xt);

            count_t[tm] += 1;
            sum_x_t[tm] = fp_add(sum_x_t[tm], xt, p, &mut ops);
            sum_log_t[tm] = r_add(sum_log_t[tm], ln, r, &mut ops);
            seen_t[tm].push(xt);
        }
        for (wi, &xw) in c6_weierstrass.iter().enumerate() {
            let u_inv = u_invs[n_c6 + wi];
            if u_inv == 0 {
                continue;
            }
            let tw = fp_mul(fp_neg(v_vals[n_c6 + wi], p, &mut ops), u_inv, p, &mut ops) as usize;
            count_t[tw] += 1;
            sum_x_t[tw] = fp_add(sum_x_t[tw], xw, p, &mut ops);
            sum_log_t[tw] = r_add(sum_log_t[tw], half_c_inf, r, &mut ops);
            seen_t[tw].push(xw);
        }
        trials += p;

        for t in 0..p {
            let ti = t as usize;
            if count_t[ti] == 7 {
                samples.push((al, be, r_neg(sum_log_t[ti], r, &mut ops)));
                break;
            } else if count_t[ti] == 6 {
                let t2 = fp_sqr(t, p, &mut ops);
                let c6 = fp_sub(r0_6, t2, p, &mut ops);
                let r7 = fp_sub(fp_neg(c6, p, &mut ops), sum_x_t[ti], p, &mut ops);
                if seen_t[ti].contains(&r7) || cur_r.u.eval(r7, &mut ops) == 0 {
                    continue;
                }
                let r0_x = r0.eval(r7, &mut ops);
                let v_x = cur_r.v.eval(r7, &mut ops);
                let u_x = cur_r.u.eval(r7, &mut ops);
                let lin = fp_mul(fp_add(t, t, p, &mut ops), v_x, p, &mut ops);
                let quad = fp_mul(t2, u_x, p, &mut ops);
                if fp_sub(fp_sub(r0_x, lin, p, &mut ops), quad, p, &mut ops) != 0 {
                    continue;
                }
                let y7 = fp_add(v_x, fp_mul(t, u_x, p, &mut ops), p, &mut ops);
                if y7 == 0 {
                    let tot = r_add(sum_log_t[ti], half_c_inf, r, &mut ops);
                    samples.push((al, be, r_neg(tot, r, &mut ops)));
                    break;
                }
                if let Some((y_can, lp, ln)) = c6_lut[r7 as usize] {
                    let l7 = if y7 == y_can { lp } else { ln };
                    let tot = r_add(sum_log_t[ti], l7, r, &mut ops);
                    samples.push((al, be, r_neg(tot, r, &mut ops)));
                    break;
                }
            }
        }
    }

    if samples.len() >= 3 {
        let (a1, b1, l1) = samples[0];
        let (a2, b2, l2) = samples[1];
        let (a3, b3, l3) = samples[2];
        let da12 = r_sub(a1, a2, r, &mut ops);
        let db12 = r_sub(b1, b2, r, &mut ops);
        let dl12 = r_sub(l1, l2, r, &mut ops);
        let da13 = r_sub(a1, a3, r, &mut ops);
        let db13 = r_sub(b1, b3, r, &mut ops);
        let dl13 = r_sub(l1, l3, r, &mut ops);

        let num = r_sub(
            r_mul(dl12, da13, r, &mut ops),
            r_mul(dl13, da12, r, &mut ops),
            r,
            &mut ops,
        );
        let den = r_sub(
            r_mul(dl13, db12, r, &mut ops),
            r_mul(dl12, db13, r, &mut ops),
            r,
            &mut ops,
        );
        if den != 0 {
            let d_hat = r_mul(num, r_inv(den, r, &mut ops), r, &mut ops);
            if curve.scalar_mul(d_hat, d1, &mut ops) == *d2 {
                return Some(SolveOutcome {
                    arm: "Lead-G6-L4",
                    d_hat,
                    verified: true,
                    ops,
                    trials,
                    prefilter_passes: split_sections,
                    rel_0lp: graph.count_0lp,
                    rel_1lp: graph.count_1lp,
                    rel_2lp: graph.count_2lp,
                    wall_us: t0.elapsed().as_micros() as u64,
                });
            }
        }
    }
    None
}

/// Large-prime (`p >= 463`) Diem pure plane-sextic (`d(6) = 6`, residual degree `4`) line-section
/// relation-harvest certification demonstrating the asymptotic `O(p^{3/2})` plane-line regime once
/// `p^2 / 720` exceeds the `O(p^{3/4})` factor base!
pub fn certify_diem_plane_sextic_lines(p: u64, seed: u64) -> Option<DiemSexticLineCert> {
    let mut rng = Rng64::from_tagged("diem_sextic_lines", p, seed);
    let mut ops = OpCounter::new();
    let mut found_fam = None;
    for _ in 0..30 {
        let w1 = rng.range_u64(p - 2) + 1;
        let w6 = [
            rng.range_u64(p),
            rng.range_u64(p),
            rng.range_u64(p),
            rng.range_u64(p),
            rng.range_u64(p),
            rng.range_u64(p),
        ];
        if let Some(fam) = build_phi6_family(p, 2, 5, w1, &w6) {
            if let Some((model, smooth_pts, _)) = interpolate_and_enumerate_sextic(&fam, &mut ops) {
                if model.deg5_null_dim == 0 && model.deg6_null_dim == 1 && smooth_pts.len() >= 200 {
                    found_fam = Some((fam, model, smooth_pts));
                    break;
                }
            }
        }
    }
    let (_fam, model, smooth_pts) = found_fam?;
    let n_tot = smooth_pts.len();
    let n_d = ((n_tot * 4) / 5).max(40);
    let pt_idx: BTreeMap<[u64; 3], usize> = smooth_pts
        .iter()
        .copied()
        .enumerate()
        .map(|(i, pt)| (pt, i))
        .collect();

    // Use a large prime modulus r_cert for graph cycle elimination accounting.
    let r_cert = 1_000_000_007u128;
    let mut graph = GainGraph2Lp::new(n_d, r_cert);
    for _ in n_d..n_tot {
        graph.alloc_lp_vertex();
    }

    let ts = [1u64, 2, 3, 4, 5];
    let inv_ts: [u64; 5] = [
        fp_inv(1, p, &mut ops),
        fp_inv(2, p, &mut ops),
        fp_inv(3, p, &mut ops),
        fp_inv(4, p, &mut ops),
        fp_inv(5, p, &mut ops),
    ];
    let mut lag_basis = Vec::with_capacity(5);
    for i in 0..5 {
        let mut ys = [0u64; 5];
        ys[i] = 1;
        lag_basis.push(lagrange_interp(&ts, &ys, p, &mut ops));
    }

    let mut pairs = Vec::with_capacity(n_d * (n_d - 1) / 2);
    for i in 0..n_d {
        for j in (i + 1)..n_d {
            pairs.push((i, j));
        }
    }
    for idx in (1..pairs.len()).rev() {
        let sw = (rng.next_u64() as usize) % (idx + 1);
        pairs.swap(idx, sw);
    }

    let mut seen_lines: BTreeSet<[usize; 6]> = BTreeSet::new();
    let target_rows = n_d + 16;
    let mut line_trials = 0u64;
    let mut split_lines_deg4 = 0u64;

    for &(pi_idx, pj_idx) in &pairs {
        if graph.full_rows.len() >= target_rows {
            break;
        }
        line_trials += 1;
        let pi = smooth_pts[pi_idx];
        let pj = smooth_pts[pj_idx];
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
                        let prod = fp_mul(ys[k], lm, p, &mut ops);
                        *slot = fp_add(*slot, prod, p, &mut ops);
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
        if q4m.gcd(&q4m.deriv(&mut ops), &mut ops).deg() > 0 {
            continue;
        }
        let Some(rts) = split_linear_deterministic(&q4m, &mut ops) else {
            continue;
        };
        if rts.len() != 4 {
            continue;
        }
        let mut res_ids = [0usize; 4];
        let mut ok = true;
        for (m, &tr) in rts.iter().enumerate() {
            if tr == 0 {
                ok = false;
                break;
            }
            let raw = [
                fp_add(pi[0], fp_mul(tr, pj[0], p, &mut ops), p, &mut ops),
                fp_add(pi[1], fp_mul(tr, pj[1], p, &mut ops), p, &mut ops),
                fp_add(pi[2], fp_mul(tr, pj[2], p, &mut ops), p, &mut ops),
            ];
            let Some(norm) = normalize_p2(raw, p, &mut ops) else {
                ok = false;
                break;
            };
            let Some(&id) = pt_idx.get(&norm) else {
                ok = false;
                break;
            };
            res_ids[m] = id;
        }
        if !ok {
            continue;
        }
        let mut six = [
            pi_idx, pj_idx, res_ids[0], res_ids[1], res_ids[2], res_ids[3],
        ];
        six.sort_unstable();
        if !seen_lines.insert(six) {
            continue;
        }
        split_lines_deg4 += 1;
        let mut fb_terms = Vec::with_capacity(6);
        let mut lp_terms = Vec::with_capacity(2);
        let mut lp_count = 0usize;
        for &id in &six {
            if id < n_d {
                fb_terms.push((id, 1u128));
            } else {
                lp_terms.push((1 + (id - n_d), 1u128));
                lp_count += 1;
            }
        }
        if lp_count <= 2 {
            graph.insert_relation(&fb_terms, &lp_terms, &mut ops);
        }
    }

    Some(DiemSexticLineCert {
        p,
        deg5_null_dim: model.deg5_null_dim,
        deg6_null_dim: model.deg6_null_dim,
        smooth_sextic_points: n_tot,
        fb_size: n_d,
        line_trials,
        split_lines_deg4,
        full_rows_2lp: graph.full_rows.len(),
        rel_0lp: graph.count_0lp,
        rel_1lp: graph.count_1lp,
        rel_2lp: graph.count_2lp,
        fpm: ops.fpm(),
    })
}

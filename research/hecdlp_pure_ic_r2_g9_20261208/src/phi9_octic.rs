//! Round-2 Lead R2-L3 (Part 2):
//! First End-to-End Non-Special Genus-9 Polynomial-Cubic `(2^9)`-Isogeny `Phi_9 : J(C_9) -> J(D'_9)`
//! Brill-Noether Plane-Octic (`d(9) = 8`, `Delta alpha = -1/9`) Live `2LP` Line-Section Index Calculus
//! and Coordinate-Only Sparse Wiedemann DLP on `Jac(C_9)(F_p)`.
//!
//! Strictly enforces:
//! - `validate_non_special_cubic_cover(p, a, b)` (`j != 0, 1728 mod p`, smooth cubic),
//! - `HypCurve9::try_new_ordinary_asymmetric(p, f19)` (smooth, asymmetric, Cartier-Manin rank `== 9`).

use std::collections::{BTreeMap, BTreeSet, HashMap};

use crate::field::{Fp, OpCounter};
use crate::jacobian::{validate_non_special_cubic_cover, Div9, HypCurve9};
use crate::poly::{charpoly_mod, lagrange_interpolate, Poly};
use crate::splitting::{cz_split_deg1, split_polynomial_divisor, PrimePlace, SplitMode};
use crate::u256::{ModR, Rng64, U256};
use crate::wiedemann::{solve_bounded_2core_wiedemann, SparseRelation};

pub type D9PlanePoint = (u64, u64, [u64; 3]);
pub type TetragonalFiber = Vec<(u64, u64)>;
pub type OcticFitResult = (Vec<u64>, Vec<(usize, usize)>, usize, usize);

#[derive(Clone, Debug)]
pub struct Phi9Family {
    pub fp: Fp,
    pub a: u64,
    pub b: u64,
    pub cubic_j_invariant: u64,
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
pub struct Phi9LineSectionReceipt {
    pub p: u64,
    pub cubic_j_invariant: u64,
    pub cartier_manin_rank: usize,
    pub exact_plane_degree: usize,
    pub octic_monomials: usize,
    pub smooth_d9_points: usize,
    pub heldout_vanish: usize,
    pub heldout_total: usize,
    pub dual_2x_passed: usize,
    pub dual_2x_checks: usize,
    pub tetragonal_fiber_checks: usize,
    pub tetragonal_fiber_passed: usize,
    pub secant_lines_tested: usize,
    pub line_8pt_relations_harvested: usize,
    pub line_8pt_pullback_passed: usize,
    pub line_deg6_quad2lp_hits: usize,
    pub total_fpm: u64,
}

#[derive(Clone, Debug)]
pub struct Phi9DlpReceipt {
    pub p: u64,
    pub r: U256,
    pub d_hat: U256,
    pub verified: bool,
    pub plane_8pt_lines_used: usize,
    pub tetragonal_fibers_used: usize,
    pub phi9_bridge_edges_used: usize,
    pub active_rows: usize,
    pub active_cols: usize,
    pub active_nnz: usize,
    pub total_fpm: u64,
    pub la_fpm: u64,
}

fn symmetric_s1_s2(a: u64, b: u64, f20: &Poly, fp: &Fp, ops: &mut OpCounter) -> (Poly, Poly) {
    let p = fp.p;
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

/// Construct a strictly ordinary, asymmetric, non-special (`j != 0, 1728`) `Phi_9` family over `F_p`.
pub fn construct_ordinary_phi9_family(
    p: u64,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<Phi9Family> {
    assert!(p >= 47 && !p.is_multiple_of(3));
    let fp = Fp::new(p);
    let mut rng = Rng64::new(seed ^ p.wrapping_mul(0x517C_C1B7_2722_0A95));

    for _attempt in 0..800 {
        let a = 1 + rng.next_bounded(p - 1);
        let b = 1 + rng.next_bounded(p - 1);
        let Ok(cubic_j_invariant) = validate_non_special_cubic_cover(p, a, b) else {
            continue;
        };
        let w1 = rng.next_bounded(p);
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
        let Ok(curve_odd) = HypCurve9::try_new_ordinary_asymmetric(p, f19) else {
            continue;
        };
        let (s1, s2) = symmetric_s1_s2(a, b, &f20, &fp, ops);
        let c0 = s1.sqr(&fp, ops).sub(&s2.scale(4 % p, &fp, ops), &fp, ops);

        return Some(Phi9Family {
            fp,
            a,
            b,
            cubic_j_invariant,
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
        Some([(z, fp.add(y, sr, ops)), (z, fp.sub(y, sr, ops))])
    }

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

    /// Enumerate all affine `F_p`-rational points `(z, U, Pi_9(z, U))` on `D_9` AND collect all
    /// 4-point tetragonal fibers `{z : G_9(z, U) splits into 4 distinct F_p-roots}`.
    pub fn enumerate_d9_and_tetragonal_fibers(
        &self,
        rng: &mut Rng64,
        ops: &mut OpCounter,
    ) -> (Vec<D9PlanePoint>, Vec<TetragonalFiber>) {
        let fp = &self.fp;
        let p = fp.p;
        let x_poly = Poly::x(p);
        let mut pts = Vec::new();
        let mut fibers = Vec::new();
        for z in 0..p {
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
                let mut fiber_pts = Vec::new();
                for u_val in roots {
                    if let Some(pt) = self.eval_pi9_plane_pt(z, u_val, ops) {
                        pts.push((z, u_val, pt));
                        fiber_pts.push((z, u_val));
                    }
                }
                if g_lin.deg() == 4 && fiber_pts.len() == 4 {
                    fibers.push(fiber_pts);
                }
            }
        }
        (pts, fibers)
    }

    /// Interpolate and certify the unique Brill-Noether plane octic `d(9) = 8` (`45` monomials).
    pub fn interpolate_plane_octic(
        &self,
        all_pts: &[D9PlanePoint],
        ops: &mut OpCounter,
    ) -> Option<OcticFitResult> {
        if all_pts.len() < 56 {
            return None;
        }
        let fp = &self.fp;
        let fit_n = 54usize.min(all_pts.len().saturating_sub(4));
        let fit_pts = &all_pts[..fit_n];
        let heldout_pts = &all_pts[fit_n..];

        let mut nullities = Vec::new();
        let mut octic_coeffs = Vec::new();
        for d in 1..=8usize {
            let mons = ternary_monomials(d);
            let mut mat = Vec::with_capacity(fit_pts.len());
            for &(_, _, pt) in fit_pts {
                let mut row = Vec::with_capacity(mons.len());
                for &(i, j, k) in &mons {
                    row.push(eval_monomial(pt, i, j, k, fp, ops));
                }
                mat.push(row);
            }
            let ns = nullspace_fp(mat, mons.len(), fp, ops);
            nullities.push((d, ns.len()));
            if d < 8 && !ns.is_empty() {
                return None;
            }
            if d == 8 {
                if ns.len() != 1 {
                    return None;
                }
                octic_coeffs = ns[0].clone();
            }
        }
        let octic_mons = ternary_monomials(8);
        let mut heldout_vanish = 0usize;
        for &(_, _, pt) in heldout_pts {
            if eval_ternary_form(&octic_coeffs, &octic_mons, pt, fp, ops) == 0 {
                heldout_vanish += 1;
            }
        }
        Some((octic_coeffs, nullities, heldout_vanish, heldout_pts.len()))
    }
}

/// Harvest live 8-point plane-octic `2LP` secant-line relations on `D'_9 subset P^2(F_p)`,
/// verify dual `Phi_9_hat(Phi_9(P)) == [2] P`, tetragonal 4-point fiber vanishing
/// `sum_{m=1}^4 Phi_9_hat(z, U_m) == 0`, AND 8-point plane-octic collinearity pullback equality
/// `sum_{m=1}^8 Phi_9_hat(Q_m) == sum_{m=1}^8 Phi_9_hat(Q'_m)` on `Jac(C_9)(F_p)`!
pub fn run_phi9_live_line_section_campaign(
    p: u64,
    seed: u64,
    max_secant_lines: usize,
) -> Option<Phi9LineSectionReceipt> {
    let mut ops = OpCounter::default();
    let fam = construct_ordinary_phi9_family(p, seed, &mut ops)?;
    let fp = &fam.fp;
    let mut rng = Rng64::new(seed ^ 0x9999_0009 ^ p);

    let (all_pts, fibers) = fam.enumerate_d9_and_tetragonal_fibers(&mut rng, &mut ops);
    let (octic_coeffs, _nulls, heldout_vanish, heldout_total) =
        fam.interpolate_plane_octic(&all_pts, &mut ops)?;
    let octic_mons = ternary_monomials(8);

    let mut pt_lookup: HashMap<[u64; 3], usize> = HashMap::new();
    let mut smooth_pts: Vec<([u64; 3], u64, u64)> = Vec::new();
    for &(z, u_val, pt) in &all_pts {
        if is_smooth_ternary_point(&octic_coeffs, &octic_mons, pt, fp, &mut ops)
            && !pt_lookup.contains_key(&pt)
        {
            let id = smooth_pts.len();
            pt_lookup.insert(pt, id);
            smooth_pts.push((pt, z, u_val));
        }
    }

    // Verify dual [2] correspondence on 16 rational points of C_9.
    let fb = fam.curve_odd.factor_base_deg1(&mut ops);
    let mut dual_checks = 0usize;
    let mut dual_passed = 0usize;
    for &(x_odd, y_odd) in &fb {
        if dual_checks >= 16 {
            break;
        }
        if let Some(pair) = fam.pushforward_point_phi9(x_odd, y_odd, &mut ops) {
            if let (Some(qa), Some(qb)) = (
                fam.pullback_point_dual_phi9(pair[0].0, pair[0].1, &mut ops),
                fam.pullback_point_dual_phi9(pair[1].0, pair[1].1, &mut ops),
            ) {
                let p_div = fam.curve_odd.deg1_divisor(x_odd, y_odd, &mut ops);
                dual_checks += 1;
                if fam.curve_odd.add(&qa, &qb, &mut ops) == fam.curve_odd.double(&p_div, &mut ops) {
                    dual_passed += 1;
                }
            }
        }
    }

    // Verify 4-point tetragonal fibers sum to 0 in Jac(C_9) under Phi_9_hat!
    let mut tet_checks = 0usize;
    let mut tet_passed = 0usize;
    for fib in fibers.iter().take(12) {
        let mut sum = fam.curve_odd.zero();
        let mut ok = true;
        for &(z, u_val) in fib {
            if let Some(d) = fam.pullback_point_dual_phi9(z, u_val, &mut ops) {
                sum = fam.curve_odd.add(&sum, &d, &mut ops);
            } else {
                ok = false;
                break;
            }
        }
        if ok {
            tet_checks += 1;
            if fam.curve_odd.is_zero(&sum) {
                tet_passed += 1;
            }
        }
    }

    // Harvest live 8-point secant lines L_{i,j} on D'_9!
    let (eight_pt_lines, lines_tested, deg6_quad2lp_hits) = harvest_octic_secant_lines(
        &fam,
        &octic_coeffs,
        &octic_mons,
        &smooth_pts,
        &pt_lookup,
        max_secant_lines,
        &mut rng,
        &mut ops,
    );

    // Certify 8-point plane-octic line-section pullback identity on Jac(C_9)!
    let mut line_sums = Vec::new();
    for line in eight_pt_lines.iter().take(8) {
        let mut s = fam.curve_odd.zero();
        let mut ok = true;
        for &q_id in line {
            let (_, z, u_val) = smooth_pts[q_id];
            if let Some(d) = fam.pullback_point_dual_phi9(z, u_val, &mut ops) {
                s = fam.curve_odd.add(&s, &d, &mut ops);
            } else {
                ok = false;
                break;
            }
        }
        if ok {
            line_sums.push(s);
        }
    }
    let mut pullback_passed = 0usize;
    if line_sums.len() >= 2 {
        for s in &line_sums[1..] {
            if s == &line_sums[0] {
                pullback_passed += 1;
            }
        }
    }

    Some(Phi9LineSectionReceipt {
        p,
        cubic_j_invariant: fam.cubic_j_invariant,
        cartier_manin_rank: fam.curve_odd.cartier_manin_rank,
        exact_plane_degree: 8,
        octic_monomials: octic_mons.len(),
        smooth_d9_points: smooth_pts.len(),
        heldout_vanish,
        heldout_total,
        dual_2x_passed: dual_passed,
        dual_2x_checks: dual_checks,
        tetragonal_fiber_checks: tet_checks,
        tetragonal_fiber_passed: tet_passed,
        secant_lines_tested: lines_tested,
        line_8pt_relations_harvested: eight_pt_lines.len(),
        line_8pt_pullback_passed: pullback_passed,
        line_deg6_quad2lp_hits: deg6_quad2lp_hits,
        total_fpm: ops.fpm(),
    })
}

/// **First End-to-End Coordinate-Only `Phi_9` Plane-Octic (`d(9) = 8`) Index Calculus DLP**:
/// Given ONLY a `Phi_9` family, coordinate-only `(d1, d2)` in the odd prime-order-`r` subgroup of
/// `Jac(C_9)(F_p)`, and PRNG seed:
/// 1. Interpolates the unique Brill-Noether plane octic `D'_9` (`d(9) = 8`),
/// 2. Harvests live 8-point plane-octic secant-line relations (`Q_1 + ... + Q_8 - H = 0`),
///    4-point tetragonal fiber relations (`Q_1 + Q_2 + Q_3 + Q_4 = 0`), and `Phi_9` correspondence
///    bridge equations (`2 [P_j] = Phi_9_hat(Q_a) + Phi_9_hat(Q_b)`),
/// 3. Bridges `(d1, d2)` purely algebraically via `C_9` pencil/B=2 splitting into the coupled
///    `(D'_9, C_9)` relation graph,
/// 4. Solves via Bounded-Degree `D_cap` 2-Core Sparse Wiedemann mod `r` and verifies `[d_hat] d1 == d2`
///    directly on `Jac(C_9)(F_p)`!
pub fn solve_phi9_plane_octic_dlp(
    fam: &Phi9Family,
    d1: &Div9,
    d2: &Div9,
    r: U256,
    seed: u64,
) -> Option<Phi9DlpReceipt> {
    let mut ops = OpCounter::default();
    let fp = &fam.fp;
    let mod_r = ModR::new(r);
    let mut rng = Rng64::new(seed ^ 0x0908_2026);

    if !fam.curve_odd.is_valid_divisor(d1, &mut ops)
        || !fam.curve_odd.is_valid_divisor(d2, &mut ops)
        || !fam
            .curve_odd
            .is_zero(&fam.curve_odd.scalar_mul(&r, d1, &mut ops))
        || !fam
            .curve_odd
            .is_zero(&fam.curve_odd.scalar_mul(&r, d2, &mut ops))
    {
        return None;
    }

    let (all_pts, fibers) = fam.enumerate_d9_and_tetragonal_fibers(&mut rng, &mut ops);
    let (octic_coeffs, _nulls, _hv, _ht) = fam.interpolate_plane_octic(&all_pts, &mut ops)?;
    let octic_mons = ternary_monomials(8);

    let mut pt_lookup: HashMap<[u64; 3], usize> = HashMap::new();
    let mut zu_lookup: HashMap<(u64, u64), usize> = HashMap::new();
    let mut smooth_pts: Vec<([u64; 3], u64, u64)> = Vec::new();
    for &(z, u_val, pt) in &all_pts {
        if is_smooth_ternary_point(&octic_coeffs, &octic_mons, pt, fp, &mut ops)
            && !pt_lookup.contains_key(&pt)
        {
            let id = smooth_pts.len();
            pt_lookup.insert(pt, id);
            zu_lookup.insert((z, u_val), id);
            smooth_pts.push((pt, z, u_val));
        }
    }

    // Harvest 8-point secant lines on D'_9 (up to 4,500 lines).
    let (eight_pt_lines, _tested, _q2) = harvest_octic_secant_lines(
        fam,
        &octic_coeffs,
        &octic_mons,
        &smooth_pts,
        &pt_lookup,
        4_500,
        &mut rng,
        &mut ops,
    );

    // Unified column index space:
    // - `0` = hyperplane class `H` on D'_9
    // - `1 ..= smooth_pts.len()` = smooth points `Q_i` on D'_9
    // - `smooth_pts.len() + 1 ..` = C_9 prime places (`Deg1`, `Deg2`)
    let h_col = 0usize;
    let c9_offset = smooth_pts.len() + 1;
    let mut c9_map: HashMap<PrimePlace, usize> = HashMap::new();
    let mut next_col = c9_offset;
    let mut get_c9_col = |pl: PrimePlace| -> usize {
        *c9_map.entry(pl).or_insert_with(|| {
            let id = next_col;
            next_col += 1;
            id
        })
    };

    let mut relations: Vec<SparseRelation> = Vec::new();
    let mut plane_lines_used = 0usize;
    let mut tet_fibers_used = 0usize;
    let mut bridge_edges_used = 0usize;

    // 1. Add all 8-point plane-octic secant-line relations: sum_{m=1}^8 Q_{i_m} - H == 0 (mod r).
    for line in &eight_pt_lines {
        let mut mp: BTreeMap<usize, U256> = BTreeMap::new();
        mp.insert(h_col, mod_r.neg(U256::ONE));
        for &qid in line {
            let col = 1 + qid;
            let e = mp.entry(col).or_insert(U256::ZERO);
            *e = mod_r.add(*e, U256::ONE);
        }
        let terms: Vec<(usize, U256)> = mp.into_iter().filter(|&(_, v)| !v.is_zero()).collect();
        relations.push(SparseRelation {
            alpha: U256::ZERO,
            beta: U256::ZERO,
            terms,
        });
        plane_lines_used += 1;
    }

    // 2. Add all 4-point tetragonal fiber relations: Q_1 + Q_2 + Q_3 + Q_4 == 0 (mod r).
    for fib in &fibers {
        let mut mp: BTreeMap<usize, U256> = BTreeMap::new();
        let mut all_in = true;
        for &(z, u_val) in fib {
            if let Some(&qid) = zu_lookup.get(&(z, u_val)) {
                let col = 1 + qid;
                let e = mp.entry(col).or_insert(U256::ZERO);
                *e = mod_r.add(*e, U256::ONE);
            } else {
                all_in = false;
                break;
            }
        }
        if all_in {
            let terms: Vec<(usize, U256)> = mp.into_iter().filter(|&(_, v)| !v.is_zero()).collect();
            relations.push(SparseRelation {
                alpha: U256::ZERO,
                beta: U256::ZERO,
                terms,
            });
            tet_fibers_used += 1;
        }
    }

    // 3. Add Phi_9 correspondence bridge equations for all C_9 rational points whose Q_+-fiber splits on D'_9:
    //    2 * [P] - Q_a - Q_b == 0 (mod r)!
    let fb_c9 = fam.curve_odd.factor_base_deg1(&mut ops);
    for &(x_odd, y_canon) in &fb_c9 {
        if let Some(pair) = fam.pushforward_point_phi9(x_odd, y_canon, &mut ops) {
            if let (Some(&qa), Some(&qb)) = (zu_lookup.get(&pair[0]), zu_lookup.get(&pair[1])) {
                let c_p = get_c9_col(PrimePlace::Deg1 { x: x_odd, y_canon });
                let mut mp: BTreeMap<usize, U256> = BTreeMap::new();
                mp.insert(c_p, mod_r.from_u64(2));
                let ea = mp.entry(1 + qa).or_insert(U256::ZERO);
                *ea = mod_r.sub(*ea, U256::ONE);
                let eb = mp.entry(1 + qb).or_insert(U256::ZERO);
                *eb = mod_r.sub(*eb, U256::ONE);
                let terms: Vec<(usize, U256)> =
                    mp.into_iter().filter(|&(_, v)| !v.is_zero()).collect();
                relations.push(SparseRelation {
                    alpha: U256::ZERO,
                    beta: U256::ZERO,
                    terms,
                });
                bridge_edges_used += 1;
            }
        }
    }

    // 4. Add C_9 algebraic relations (including target-bridging relations connecting d1, d2 to the coupled
    //    (D'_9, C_9) system) using pure algebraic B=2 splitting on random combinations of (d1, d2) + C_9 FB.
    let mut step_a = Vec::with_capacity(16);
    let mut step_b = Vec::with_capacity(16);
    let mut step_d = Vec::with_capacity(16);
    for _ in 0..16 {
        let a = rng.next_nonzero_mod_r(&r);
        let b = rng.next_nonzero_mod_r(&r);
        let da = fam.curve_odd.scalar_mul(&a, d1, &mut ops);
        let db = fam.curve_odd.scalar_mul(&b, d2, &mut ops);
        step_d.push(fam.curve_odd.add(&da, &db, &mut ops));
        step_a.push(a);
        step_b.push(b);
    }
    let mut cur_a = rng.next_nonzero_mod_r(&r);
    let mut cur_b = rng.next_nonzero_mod_r(&r);
    let mut cur_d = {
        let da = fam.curve_odd.scalar_mul(&cur_a, d1, &mut ops);
        let db = fam.curve_odd.scalar_mul(&cur_b, d2, &mut ops);
        fam.curve_odd.add(&da, &db, &mut ops)
    };

    let mut c9_rels = 0usize;
    let mut last_try = 0usize;
    let mut la_ops = OpCounter::default();

    for _trial in 0..180_000 {
        let idx = (rng.next_u64() as usize) & 15;
        cur_d = fam.curve_odd.add(&cur_d, &step_d[idx], &mut ops);
        cur_a = mod_r.add(cur_a, step_a[idx]);
        cur_b = mod_r.add(cur_b, step_b[idx]);
        if cur_d.u.deg() <= 0 {
            continue;
        }
        if let Some(decomp) = split_polynomial_divisor(
            &fam.curve_odd,
            &cur_d.u,
            &cur_d.v,
            SplitMode::EngeGaudryB2,
            &mut rng,
            &mut ops,
        ) {
            let mut mp: BTreeMap<usize, U256> = BTreeMap::new();
            for (pl, coeff) in decomp.terms {
                let col = get_c9_col(pl);
                let w = mod_r.from_i64(coeff);
                let e = mp.entry(col).or_insert(U256::ZERO);
                *e = mod_r.add(*e, w);
            }
            let terms: Vec<(usize, U256)> = mp.into_iter().filter(|&(_, v)| !v.is_zero()).collect();
            relations.push(SparseRelation {
                alpha: mod_r.neg(cur_a),
                beta: mod_r.neg(cur_b),
                terms,
            });
            c9_rels += 1;
            if c9_rels >= last_try + 32 {
                last_try = c9_rels;
                let before_la = ops;
                if let Some(sol) = solve_bounded_2core_wiedemann(
                    &relations,
                    c9_offset + fb_c9.len(),
                    3,
                    &mod_r,
                    &mut rng,
                    &mut ops,
                ) {
                    la_ops.add_assign(&ops.delta_since(&before_la));
                    let check = fam.curve_odd.scalar_mul(&sol.d_hat, d1, &mut ops);
                    if check == *d2 {
                        return Some(Phi9DlpReceipt {
                            p: fp.p,
                            r,
                            d_hat: sol.d_hat,
                            verified: true,
                            plane_8pt_lines_used: plane_lines_used,
                            tetragonal_fibers_used: tet_fibers_used,
                            phi9_bridge_edges_used: bridge_edges_used,
                            active_rows: sol.active_rows,
                            active_cols: sol.active_cols,
                            active_nnz: sol.active_nnz,
                            total_fpm: ops.fpm(),
                            la_fpm: la_ops.fpm(),
                        });
                    }
                } else {
                    la_ops.add_assign(&ops.delta_since(&before_la));
                }
            }
        }
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn harvest_octic_secant_lines(
    fam: &Phi9Family,
    octic_coeffs: &[u64],
    octic_mons: &[(usize, usize, usize)],
    smooth_pts: &[([u64; 3], u64, u64)],
    pt_lookup: &HashMap<[u64; 3], usize>,
    max_lines: usize,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> (Vec<[usize; 8]>, usize, usize) {
    let fp = &fam.fp;
    let p = fp.p;
    let ts: [u64; 7] = [1, 2, 3, 4, 5, 6, 7];
    let inv_ts: Vec<u64> = ts.iter().map(|&t| fp.inv(t, ops)).collect();
    let x_poly = Poly::x(p);

    let mut seen_lines: BTreeSet<[usize; 8]> = BTreeSet::new();
    let mut lines_out = Vec::new();
    let mut tested = 0usize;
    let mut deg6_quad2lp_hits = 0usize;

    let n_pts = smooth_pts.len();
    if n_pts < 2 {
        return (lines_out, 0, 0);
    }
    let total_pairs = n_pts * (n_pts - 1) / 2;
    let use_random = total_pairs > max_lines;
    let target_iters = max_lines.min(total_pairs);

    let mut i_seq = 0usize;
    let mut j_seq = 1usize;

    for _ in 0..target_iters {
        let (i, j) = if use_random {
            let a = (rng.next_u64() as usize) % n_pts;
            let mut b = (rng.next_u64() as usize) % (n_pts - 1);
            if b >= a {
                b += 1;
            }
            if a < b {
                (a, b)
            } else {
                (b, a)
            }
        } else {
            let pair = (i_seq, j_seq);
            j_seq += 1;
            if j_seq >= n_pts {
                i_seq += 1;
                j_seq = i_seq + 1;
            }
            pair
        };
        let pi = smooth_pts[i].0;
        let pj = smooth_pts[j].0;
        tested += 1;
        let mut ys = [0u64; 7];
        for (k_t, &t) in ts.iter().enumerate() {
            let pt = [
                fp.add(pi[0], fp.mul(t, pj[0], ops), ops),
                fp.add(pi[1], fp.mul(t, pj[1], ops), ops),
                fp.add(pi[2], fp.mul(t, pj[2], ops), ops),
            ];
            let val = eval_ternary_form(octic_coeffs, octic_mons, pt, fp, ops);
            ys[k_t] = fp.mul(val, inv_ts[k_t], ops);
        }
        let deg6 = lagrange_interpolate(&ts, &ys, fp, ops);
        if deg6.deg() != 6 {
            continue;
        }
        let deg6_m = deg6.monic(fp, ops);
        let h1 = Poly::pow_x_mod(p, &deg6_m, fp, ops);
        let g1 = h1.sub(&x_poly, fp, ops).gcd(&deg6_m, fp, ops);
        let d1 = g1.deg() as usize;
        if d1 == 6 {
            deg6_quad2lp_hits += 1;
            let mut rts = Vec::with_capacity(6);
            cz_split_deg1(&g1, &mut rts, rng, fp, ops);
            let mut ids = [0usize; 8];
            ids[0] = i;
            ids[1] = j;
            let mut all_smooth = true;
            for (slot_idx, tr) in rts.into_iter().enumerate() {
                if tr == 0 {
                    all_smooth = false;
                    break;
                }
                let raw = [
                    fp.add(pi[0], fp.mul(tr, pj[0], ops), ops),
                    fp.add(pi[1], fp.mul(tr, pj[1], ops), ops),
                    fp.add(pi[2], fp.mul(tr, pj[2], ops), ops),
                ];
                let Some(norm_p) = normalize_p2(raw, fp, ops) else {
                    all_smooth = false;
                    break;
                };
                if let Some(&qid) = pt_lookup.get(&norm_p) {
                    ids[2 + slot_idx] = qid;
                } else {
                    all_smooth = false;
                    break;
                }
            }
            if all_smooth {
                ids.sort_unstable();
                if seen_lines.insert(ids) {
                    lines_out.push(ids);
                }
            }
        } else if d1 == 4 {
            deg6_quad2lp_hits += 1;
        } else if d1 == 2 {
            let rem4 = deg6_m.div_rem(&g1, fp, ops).0;
            let h1_m = h1.rem(&rem4, fp, ops);
            let h2 = h1_m.compose_mod(&h1_m, &rem4, fp, ops);
            let g2 = h2.sub(&x_poly, fp, ops).gcd(&rem4, fp, ops);
            if g2.deg() == 4 {
                deg6_quad2lp_hits += 1;
            }
        }
    }
    (lines_out, tested, deg6_quad2lp_hits)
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

fn eval_monomial(pt: [u64; 3], i: usize, j: usize, k: usize, fp: &Fp, ops: &mut OpCounter) -> u64 {
    let mut val = 1u64;
    if i > 0 {
        val = fp.mul(val, fp.pow(pt[0], i as u64, ops), ops);
    }
    if j > 0 {
        val = fp.mul(val, fp.pow(pt[1], j as u64, ops), ops);
    }
    if k > 0 {
        val = fp.mul(val, fp.pow(pt[2], k as u64, ops), ops);
    }
    val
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
        let m = eval_monomial(pt, i, j, k, fp, ops);
        acc = fp.add(acc, fp.mul(c, m, ops), ops);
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
            let m = eval_monomial(pt, i - 1, j, k, fp, ops);
            grad[0] = fp.add(
                grad[0],
                fp.mul(fp.mul(c, (i as u64) % fp.p, ops), m, ops),
                ops,
            );
        }
        if j > 0 {
            let m = eval_monomial(pt, i, j - 1, k, fp, ops);
            grad[1] = fp.add(
                grad[1],
                fp.mul(fp.mul(c, (j as u64) % fp.p, ops), m, ops),
                ops,
            );
        }
        if k > 0 {
            let m = eval_monomial(pt, i, j, k - 1, fp, ops);
            grad[2] = fp.add(
                grad[2],
                fp.mul(fp.mul(c, (k as u64) % fp.p, ops), m, ops),
                ops,
            );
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

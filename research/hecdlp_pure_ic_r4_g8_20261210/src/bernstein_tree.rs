//! Lead R2-L2: Bernstein Subproduct / Remainder-Tree Batch Factor-Base
//! Smoothness Oracle (`P_B(x) mod T_U`).
//!
//! Precomputes `P_B(x) = prod_{x_i in B} (x - x_i)` once in cold setup (charged
//! to cold FPM), then for each batch of `M` candidate monic polynomials
//! `u_1, ..., u_M` (`deg <= 8`):
//! 1. Builds the binary subproduct tree `T_U` bottom-up (`T_root = prod u_j`).
//! 2. Propagates remainders top-down `r_j = P_B(x) mod u_j(x)`.
//! 3. Extracts exact `B`-smooth parts `g_j = gcd(r_j, u_j)` (with multiplicity loop)
//!    and cofactors `c_j = u_j / g_j`, classifying `0LP`, `Deg1-1LP`, `Deg1-2LP`
//!    (Vieta + Tonelli), `Quad-1LP` (Legendre), and `Quad-2LP` (`deg c_j == 4`
//!    via degree-4 Frobenius check) in batch without per-candidate `x^p mod u_j`
//!    on rejected candidates.

use crate::bigint::Prng;
use crate::curve::Curve8;
use crate::field::{DPoly, Fp, OpCounter, Poly};
use crate::pade_even::EvenModel8;
use crate::splitting::{
    canonicalize_quad_place, extract_irreducible_quads, extract_linear_roots, FactorBase1,
    SplitDecomposition,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BatchClass {
    Smooth0Lp,
    Deg1OneLp,
    Deg1TwoLp,
    QuadOneLp,
    QuadTwoLp,
    Rejected,
}

/// Precomputed factor-base product polynomial `P_B(x) = prod (x - x_i)`.
#[derive(Clone, Debug)]
pub struct FactorBaseProductTree {
    pub p_fb: DPoly,
    pub num_roots: usize,
    pub setup_ops: OpCounter,
}

impl FactorBaseProductTree {
    /// Build `P_B(x) = prod_{x in roots} (x - x)` via a balanced binary product tree,
    /// charging all field operations to `k` and recording `setup_ops`.
    pub fn build_from_roots(k: &Fp, roots: &[u64]) -> Self {
        let before = k.ops();
        let leaves: Vec<DPoly> = roots
            .iter()
            .map(|&x| DPoly::from_vec(vec![k.neg(x), 1]))
            .collect();
        let p_fb = product_tree_root(k, &leaves);
        let setup_ops = k.ops().delta_since(before);
        Self {
            p_fb,
            num_roots: roots.len(),
            setup_ops,
        }
    }

    /// Build `P_B(x)` for all degree-1 factor-base points (+ rational Weierstrass points)
    /// on odd-model `C_8`.
    pub fn build_odd_full(curve: &Curve8, fb: &FactorBase1) -> Self {
        let mut roots = Vec::with_capacity(fb.len() + 4);
        for pl in &fb.places {
            roots.push(pl.x);
        }
        for (x, &is_w) in fb.is_weierstrass_x.iter().enumerate() {
            if is_w {
                roots.push(x as u64);
            }
        }
        Self::build_from_roots(&curve.k, &roots)
    }

    /// Build `P_B(X)` for all affine even-model degree-1 factor-base points
    /// (+ rational even-model Weierstrass points) on `C_8^even`.
    pub fn build_even_full(curve: &Curve8, even: &EvenModel8) -> Self {
        let mut roots = Vec::with_capacity(even.fb_even_xy.len() + 4);
        for opt in &even.fb_even_xy {
            if let Some((xe, _)) = *opt {
                roots.push(xe);
            }
        }
        for (x, &is_w) in even.is_even_weierstrass.iter().enumerate() {
            if is_w {
                roots.push(x as u64);
            }
        }
        Self::build_from_roots(&curve.k, &roots)
    }

    /// Build `P_B(x)` for a proper prefix of `fb` of size `fb_limit` (enabling
    /// `Deg1-1LP` and `Deg1-2LP` classification when `fb_limit < fb.len()`).
    pub fn build_odd_subset(curve: &Curve8, fb: &FactorBase1, fb_limit: usize) -> Self {
        let mut roots = Vec::with_capacity(fb_limit + 4);
        for pl in fb.places.iter().take(fb_limit) {
            roots.push(pl.x);
        }
        for (x, &is_w) in fb.is_weierstrass_x.iter().enumerate() {
            if is_w {
                roots.push(x as u64);
            }
        }
        Self::build_from_roots(&curve.k, &roots)
    }

    /// Batch remainder evaluation: compute `r_j(x) = P_B(x) mod u_j(x)` for all
    /// monic polynomials `u_1, ..., u_M` via a balanced binary subproduct & remainder tree.
    pub fn batch_remainders(&self, k: &Fp, polys: &[Poly]) -> Vec<Poly> {
        let m = polys.len();
        if m == 0 {
            return Vec::new();
        }
        if m == 1 {
            return vec![k.dpoly_rem_to_stack(&self.p_fb, &polys[0])];
        }

        // Bottom-up subproduct tree stored as levels: level 0 = leaves, last level = [root]
        let mut levels: Vec<Vec<DPoly>> = Vec::new();
        let leaves: Vec<DPoly> = polys.iter().map(DPoly::from_poly).collect();
        levels.push(leaves);
        while levels.last().unwrap().len() > 1 {
            let prev = levels.last().unwrap();
            let mut next = Vec::with_capacity(prev.len().div_ceil(2));
            let mut i = 0;
            while i < prev.len() {
                if i + 1 < prev.len() {
                    next.push(k.dpoly_mul(&prev[i], &prev[i + 1]));
                } else {
                    next.push(prev[i].clone());
                }
                i += 2;
            }
            levels.push(next);
        }

        // Top-down remainder propagation
        let root_poly = &levels.last().unwrap()[0];
        let mut rems = vec![k.dpoly_rem_monic(&self.p_fb, root_poly)];
        for lvl in (0..(levels.len() - 1)).rev() {
            let nodes = &levels[lvl];
            let mut next_rems = Vec::with_capacity(nodes.len());
            for (parent_idx, parent_rem) in rems.iter().enumerate() {
                let left_idx = 2 * parent_idx;
                let right_idx = left_idx + 1;
                if right_idx < nodes.len() {
                    next_rems.push(k.dpoly_rem_monic(parent_rem, &nodes[left_idx]));
                    next_rems.push(k.dpoly_rem_monic(parent_rem, &nodes[right_idx]));
                } else {
                    next_rems.push(parent_rem.clone());
                }
            }
            rems = next_rems;
        }
        rems.into_iter().map(|r| r.to_poly()).collect()
    }
}

fn product_tree_root(k: &Fp, leaves: &[DPoly]) -> DPoly {
    if leaves.is_empty() {
        return DPoly::one();
    }
    let mut cur = leaves.to_vec();
    while cur.len() > 1 {
        let mut next = Vec::with_capacity(cur.len().div_ceil(2));
        let mut i = 0;
        while i < cur.len() {
            if i + 1 < cur.len() {
                next.push(k.dpoly_mul(&cur[i], &cur[i + 1]));
            } else {
                next.push(cur[i].clone());
            }
            i += 2;
        }
        cur = next;
    }
    cur.pop().unwrap()
}

/// Extract the full `B`-smooth factor `u_smooth` (including multiplicities) and
/// cofactor `c = u / u_smooth` given precomputed `r = P_B(x) mod u(x)`.
fn extract_smooth_and_cofactor(k: &Fp, u: &Poly, r: &Poly) -> (Poly, Poly) {
    let g = k.poly_gcd(r, u);
    if g.n <= 1 {
        return (Poly::ONE, *u);
    }
    let mut smooth = g;
    let (mut cof, _) = k.poly_div_rem(u, &g);
    cof = k.poly_make_monic(&cof);
    // Pull out any repeated roots of `g` that still divide `cof`
    while cof.n > 1 {
        let rep = k.poly_gcd(&cof, &g);
        if rep.n <= 1 {
            break;
        }
        smooth = k.poly_mul(&smooth, &rep);
        let (q, _) = k.poly_div_rem(&cof, &rep);
        cof = k.poly_make_monic(&q);
    }
    (k.poly_make_monic(&smooth), cof)
}

/// Extract all roots (with multiplicity) of a polynomial `s` known to split completely
/// over `F_p` (using squarefree loop + Cantor-Zassenhaus).
fn extract_all_linear_roots_with_mult(k: &Fp, s: &Poly, rng: &mut Prng, out: &mut Vec<u64>) {
    let mut cur = k.poly_make_monic(s);
    while cur.n > 1 {
        let d = k.poly_deriv(&cur);
        let g = k.poly_gcd(&cur, &d);
        let sqf = if g.n > 1 {
            let (q, _) = k.poly_div_rem(&cur, &g);
            k.poly_make_monic(&q)
        } else {
            cur
        };
        extract_linear_roots(k, &sqf, rng, out);
        cur = g;
    }
}

/// Batch-classify and decompose `M` odd-model candidate pairs `(u_j, v_j)` using
/// the Bernstein subproduct / remainder tree `tree` (`P_B mod T_U`).
/// Accepts `0LP`, `Deg1-1LP`, `Deg1-2LP`, `Quad-1LP`, and (when `allow_quad_2lp`)
/// `Quad-2LP` (`deg c_j == 4`).
pub fn bernstein_batch_split_odd(
    curve: &Curve8,
    fb: &FactorBase1,
    tree: &FactorBaseProductTree,
    candidates: &[(Poly, Poly)],
    allow_quad_2lp: bool,
    rng: &mut Prng,
) -> Vec<(BatchClass, Option<SplitDecomposition>)> {
    let k = &curve.k;
    let us: Vec<Poly> = candidates
        .iter()
        .map(|(u, _)| k.poly_make_monic(u))
        .collect();
    let rems = tree.batch_remainders(k, &us);
    classify_odd_from_remainders(curve, fb, candidates, &us, &rems, allow_quad_2lp, rng)
}

/// Shared odd-model cofactor classifier & splitter given precomputed remainders `P_B mod u_j`.
pub(crate) fn classify_odd_from_remainders(
    curve: &Curve8,
    fb: &FactorBase1,
    candidates: &[(Poly, Poly)],
    us: &[Poly],
    rems: &[Poly],
    allow_quad_2lp: bool,
    rng: &mut Prng,
) -> Vec<(BatchClass, Option<SplitDecomposition>)> {
    let k = &curve.k;
    let mut results = Vec::with_capacity(candidates.len());

    for (idx, ((_, v), (u_mon, rem))) in candidates
        .iter()
        .zip(us.iter().zip(rems.iter()))
        .enumerate()
    {
        let _ = idx;
        if u_mon.n <= 1 {
            results.push((BatchClass::Smooth0Lp, Some(SplitDecomposition::default())));
            continue;
        }
        let (smooth, cof) = extract_smooth_and_cofactor(k, u_mon, rem);
        let deg_c = cof.deg();

        let (class, extra_roots, quad_polys) = match deg_c {
            0 => (BatchClass::Smooth0Lp, Vec::new(), Vec::new()),
            1 => {
                let x = k.neg(cof.c[0]);
                (BatchClass::Deg1OneLp, vec![x], Vec::new())
            }
            2 => {
                let q0 = cof.coeff(0);
                let q1 = cof.coeff(1);
                let disc = k.sub(k.sqr(q1), k.mul(4 % k.p, q0));
                let leg = k.legendre(disc);
                if leg == -1 {
                    (BatchClass::QuadOneLp, Vec::new(), vec![cof])
                } else if let Some(sd) = k.sqrt(disc) {
                    let inv2 = (k.p + 1) >> 1;
                    let neg_q1 = k.neg(q1);
                    let r1 = k.mul(k.add(neg_q1, sd), inv2);
                    let r2 = k.mul(k.sub(neg_q1, sd), inv2);
                    (BatchClass::Deg1TwoLp, vec![r1, r2], Vec::new())
                } else {
                    (BatchClass::Rejected, Vec::new(), Vec::new())
                }
            }
            4 if allow_quad_2lp => {
                // Degree-4 cofactor: test whether cof = q_1 * q_2 (two irreducible quadratics)
                // Check squarefree first
                let dc = k.poly_deriv(&cof);
                let g_sqf = k.poly_gcd(&cof, &dc);
                if g_sqf.n > 1 {
                    // Repeated quadratic factor q^2
                    if g_sqf.deg() == 2 {
                        let disc = k.sub(k.sqr(g_sqf.coeff(1)), k.mul(4 % k.p, g_sqf.coeff(0)));
                        if k.legendre(disc) == -1 {
                            (BatchClass::QuadTwoLp, Vec::new(), vec![g_sqf, g_sqf])
                        } else {
                            (BatchClass::Rejected, Vec::new(), Vec::new())
                        }
                    } else {
                        (BatchClass::Rejected, Vec::new(), Vec::new())
                    }
                } else {
                    let h1 = k.poly_pow_mod(Poly::X, k.p, &cof);
                    let g1 = k.poly_gcd(&k.poly_sub(&h1, &Poly::X), &cof);
                    if g1.n == 1 {
                        let h2 = k.poly_compose_mod(&h1, &h1, &cof);
                        if h2 == Poly::X {
                            let mut qs = Vec::new();
                            extract_irreducible_quads(k, &cof, rng, &mut qs);
                            if qs.len() == 2 {
                                (BatchClass::QuadTwoLp, Vec::new(), qs)
                            } else {
                                (BatchClass::Rejected, Vec::new(), Vec::new())
                            }
                        } else {
                            (BatchClass::Rejected, Vec::new(), Vec::new())
                        }
                    } else {
                        (BatchClass::Rejected, Vec::new(), Vec::new())
                    }
                }
            }
            _ => (BatchClass::Rejected, Vec::new(), Vec::new()),
        };

        if class == BatchClass::Rejected {
            results.push((BatchClass::Rejected, None));
            continue;
        }

        // Only now extract linear roots of the accepted smooth part!
        let mut decomp = SplitDecomposition::default();
        let mut ok = true;
        if smooth.n > 1 {
            let mut roots = Vec::with_capacity(smooth.deg());
            extract_all_linear_roots_with_mult(k, &smooth, rng, &mut roots);
            for x in roots {
                let y = k.poly_eval(v, x);
                match fb.resolve_point(x, y) {
                    Ok(Some((fb_i, sgn))) => decomp.accumulate_deg1(fb_i, i32::from(sgn)),
                    Ok(None) => {}
                    Err(_) => {
                        ok = false;
                        break;
                    }
                }
            }
        }
        if ok {
            for x in extra_roots {
                let y = k.poly_eval(v, x);
                match fb.resolve_point(x, y) {
                    Ok(Some((fb_i, sgn))) => decomp.accumulate_deg1(fb_i, i32::from(sgn)),
                    Ok(None) => {}
                    Err(_) => {
                        ok = false;
                        break;
                    }
                }
            }
        }
        if ok {
            for q in quad_polys {
                let vq = k.poly_rem(v, &q);
                match canonicalize_quad_place(k, q.coeff(0), q.coeff(1), vq.coeff(0), vq.coeff(1)) {
                    Ok(Some((qp, sgn))) => decomp.accumulate_quad(qp, i32::from(sgn)),
                    Ok(None) => {}
                    Err(_) => {
                        ok = false;
                        break;
                    }
                }
            }
        }
        if ok {
            decomp.canonicalize();
            results.push((class, Some(decomp)));
        } else {
            results.push((BatchClass::Rejected, None));
        }
    }
    results
}

/// Batch-classify and decompose `M` even-model Padé residuals `(R_j, V_j, reg_coeff_j)`
/// using the even-model Bernstein remainder tree `P_B^even(X) mod T_R`, pulling all
/// places back to canonical `C_8` indices + regulator `D_inf`!
pub fn bernstein_batch_split_even(
    curve: &Curve8,
    even: &EvenModel8,
    tree: &FactorBaseProductTree,
    candidates: &[(Poly, Poly, i32)],
    allow_quad_2lp: bool,
    rng: &mut Prng,
) -> Vec<(BatchClass, Option<SplitDecomposition>)> {
    let k = &curve.k;
    let us: Vec<Poly> = candidates
        .iter()
        .map(|(u, _, _)| k.poly_make_monic(u))
        .collect();
    let rems = tree.batch_remainders(k, &us);
    let mut results = Vec::with_capacity(candidates.len());

    for ((_, v, reg_coeff), (u_mon, rem)) in candidates.iter().zip(us.iter().zip(rems.iter())) {
        if u_mon.n <= 1 {
            let mut decomp = SplitDecomposition::default();
            decomp.accumulate_deg1(even.p0_fb_idx, reg_coeff * i32::from(even.p0_sign));
            decomp.canonicalize();
            results.push((BatchClass::Smooth0Lp, Some(decomp)));
            continue;
        }
        let (smooth, cof) = extract_smooth_and_cofactor(k, u_mon, rem);
        let deg_c = cof.deg();

        let (class, extra_roots, quad_polys) = match deg_c {
            0 => (BatchClass::Smooth0Lp, Vec::new(), Vec::new()),
            1 => (BatchClass::Deg1OneLp, vec![k.neg(cof.c[0])], Vec::new()),
            2 => {
                let q0 = cof.coeff(0);
                let q1 = cof.coeff(1);
                let disc = k.sub(k.sqr(q1), k.mul(4 % k.p, q0));
                let leg = k.legendre(disc);
                if leg == -1 {
                    (BatchClass::QuadOneLp, Vec::new(), vec![cof])
                } else if let Some(sd) = k.sqrt(disc) {
                    let inv2 = (k.p + 1) >> 1;
                    let neg_q1 = k.neg(q1);
                    let r1 = k.mul(k.add(neg_q1, sd), inv2);
                    let r2 = k.mul(k.sub(neg_q1, sd), inv2);
                    (BatchClass::Deg1TwoLp, vec![r1, r2], Vec::new())
                } else {
                    (BatchClass::Rejected, Vec::new(), Vec::new())
                }
            }
            d if (d == 4 && allow_quad_2lp)
                || (even.fb_even_xy.len() <= 14 && (d == 6 || d == 8)) =>
            {
                let dc = k.poly_deriv(&cof);
                let g_sqf = k.poly_gcd(&cof, &dc);
                if g_sqf.n > 1 {
                    if d == 4 && g_sqf.deg() == 2 {
                        let disc = k.sub(k.sqr(g_sqf.coeff(1)), k.mul(4 % k.p, g_sqf.coeff(0)));
                        if k.legendre(disc) == -1 {
                            (BatchClass::QuadTwoLp, Vec::new(), vec![g_sqf, g_sqf])
                        } else {
                            (BatchClass::Rejected, Vec::new(), Vec::new())
                        }
                    } else {
                        (BatchClass::Rejected, Vec::new(), Vec::new())
                    }
                } else {
                    let h1 = k.poly_pow_mod(Poly::X, k.p, &cof);
                    let g1 = k.poly_gcd(&k.poly_sub(&h1, &Poly::X), &cof);
                    if g1.n == 1 {
                        let h2 = k.poly_compose_mod(&h1, &h1, &cof);
                        if h2 == Poly::X {
                            let mut qs = Vec::new();
                            extract_irreducible_quads(k, &cof, rng, &mut qs);
                            if qs.len() * 2 == d {
                                (BatchClass::QuadTwoLp, Vec::new(), qs)
                            } else {
                                (BatchClass::Rejected, Vec::new(), Vec::new())
                            }
                        } else {
                            (BatchClass::Rejected, Vec::new(), Vec::new())
                        }
                    } else {
                        (BatchClass::Rejected, Vec::new(), Vec::new())
                    }
                }
            }
            _ => (BatchClass::Rejected, Vec::new(), Vec::new()),
        };

        if class == BatchClass::Rejected {
            results.push((BatchClass::Rejected, None));
            continue;
        }

        let mut decomp = SplitDecomposition::default();
        let mut ok = true;
        if smooth.n > 1 {
            let mut roots = Vec::with_capacity(smooth.deg());
            extract_all_linear_roots_with_mult(k, &smooth, rng, &mut roots);
            for xe in roots {
                let ye = k.poly_eval(v, xe);
                match even.resolve_even_point(xe, ye) {
                    Ok(Some((fb_i, sgn))) => decomp.accumulate_deg1(fb_i, i32::from(sgn)),
                    Ok(None) => {}
                    Err(_) => {
                        ok = false;
                        break;
                    }
                }
            }
        }
        if ok {
            for xe in extra_roots {
                let ye = k.poly_eval(v, xe);
                match even.resolve_even_point(xe, ye) {
                    Ok(Some((fb_i, sgn))) => decomp.accumulate_deg1(fb_i, i32::from(sgn)),
                    Ok(None) => {}
                    Err(_) => {
                        ok = false;
                        break;
                    }
                }
            }
        }
        if ok {
            for q in quad_polys {
                let vq = k.poly_rem(v, &q);
                match even.pullback_quad(curve, &q, &vq) {
                    Ok(Some((qp, sgn))) => decomp.accumulate_quad(qp, i32::from(sgn)),
                    Ok(None) => {}
                    Err(_) => {
                        ok = false;
                        break;
                    }
                }
            }
        }
        if ok {
            decomp.accumulate_deg1(even.p0_fb_idx, reg_coeff * i32::from(even.p0_sign));
            decomp.canonicalize();
            results.push((class, Some(decomp)));
        } else {
            results.push((BatchClass::Rejected, None));
        }
    }
    results
}

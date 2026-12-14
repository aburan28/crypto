//! Genus-7 point-splitting oracles (`Frozen-R1` Pellet/Frobenius/Quad2LP +
//! `R2-L2` Bernstein subproduct/remainder-tree batch factor-base smoothness oracle).

use crate::curve::{Curve7, Divisor7};
use crate::field::{fp_add, fp_inv, fp_mul, fp_neg, fp_sqr, fp_sub, FieldTables, OpCounter, Rng64};
use crate::poly::{Poly, VecPoly};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplitMode {
    ZeroLpPellet,
    Quad1Lp,
    Quad2Lp,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct QuadPrimeHit {
    pub q2_key: u64,
    pub q1: u64,
    pub q0: u64,
    pub sign: i8,
}

#[derive(Clone, Debug)]
pub struct SplitDecomposition {
    pub linear_hits: Vec<(usize, i8)>,
    pub deg1_lp_hits: Vec<(u64, i8)>,
    pub quad_hits: Vec<QuadPrimeHit>,
}

/// Degree-1 factor base `FB_1` (with optional reduced base size `B <= |FB_1|` so `|B| = o(sqrt(r))`).
#[derive(Clone, Debug)]
pub struct FactorBase7 {
    pub p: u64,
    pub points: Vec<(u64, u64)>,
    pub x_to_idx: Vec<u32>,
    pub inv2: u64,
}

impl FactorBase7 {
    pub fn build(curve: &Curve7, tables: &FieldTables, setup_ops: &mut OpCounter) -> Self {
        let p = curve.p;
        let mut points = Vec::new();
        let mut x_to_idx = vec![u32::MAX; p as usize];
        for x in 0..p {
            let fx = curve.f.eval(x, p, setup_ops);
            if tables.chi2[fx as usize] >= 0 {
                let y = tables.sqrt[fx as usize];
                x_to_idx[x as usize] = points.len() as u32;
                points.push((x, y));
            }
        }
        Self {
            p,
            points,
            x_to_idx,
            inv2: tables.inv2,
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.points.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    #[inline]
    pub fn orient_affine_point(&self, x: u64, y: u64) -> Option<(usize, i8)> {
        let idx = self.x_to_idx[(x % self.p) as usize];
        if idx == u32::MAX {
            return None;
        }
        let (_, y_canon) = self.points[idx as usize];
        if y_canon == 0 {
            Some((idx as usize, 0))
        } else if y % self.p == y_canon {
            Some((idx as usize, 1))
        } else {
            Some((idx as usize, -1))
        }
    }
}

pub fn canonicalize_irreducible_quad(
    q2: &Poly,
    v: &Poly,
    p: u64,
    tables: &FieldTables,
    ops: &mut OpCounter,
) -> Option<QuadPrimeHit> {
    if q2.len != 3 || q2.c[2] != 1 {
        return None;
    }
    let q1 = q2.c[1];
    let q0 = q2.c[0];
    let disc = fp_sub(p, fp_sqr(p, q1, ops), fp_mul(p, 4 % p, q0, ops), ops);
    if tables.chi2[disc as usize] != -1 {
        return None;
    }
    let v_rem = v.rem(q2, p, ops);
    let v1 = v_rem.coeff(1);
    let v0 = v_rem.coeff(0);
    let sign = if v1 == 0 && v0 == 0 {
        0
    } else {
        let lead_nz = if v1 != 0 { v1 } else { v0 };
        if lead_nz <= (p - 1) / 2 {
            1
        } else {
            -1
        }
    };
    Some(QuadPrimeHit {
        q2_key: (q1 << 32) | q0,
        q1,
        q0,
        sign,
    })
}

pub fn try_split_divisor(
    div: &Divisor7,
    mode: SplitMode,
    fb: &FactorBase7,
    tables: &FieldTables,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<SplitDecomposition> {
    let p = fb.p;
    let d = div.u.deg();
    if d <= 0 {
        return None;
    }
    if mode == SplitMode::ZeroLpPellet {
        if !crate::pellet::pellet_allows_even_parity_split(&div.u, p, ops) {
            return None;
        }
        if d > 2 && crate::pellet::x_pow_p_mod_addchain(&div.u, p, ops) != Poly::x_poly() {
            return None;
        }
        let mut roots = Vec::with_capacity(d as usize);
        extract_linear_roots(&div.u, fb.inv2, p, tables, rng, &mut roots, ops);
        if roots.len() != d as usize {
            return None;
        }
        let mut linear_hits = Vec::with_capacity(roots.len());
        for r_x in roots {
            let y = div.v.eval(r_x, p, ops);
            linear_hits.push(fb.orient_affine_point(r_x, y)?);
        }
        return Some(SplitDecomposition {
            linear_hits,
            deg1_lp_hits: Vec::new(),
            quad_hits: Vec::new(),
        });
    }

    if !div.u.is_squarefree(p, ops) {
        return None;
    }
    let h1 = crate::pellet::x_pow_p_mod_addchain(&div.u, p, ops);
    let g1 = div.u.gcd(&h1.sub(&Poly::x_poly(), p, ops), p, ops);
    let rem_deg = d - g1.deg();

    match rem_deg {
        0 => {
            let mut roots = Vec::with_capacity(d as usize);
            extract_linear_roots(&g1, fb.inv2, p, tables, rng, &mut roots, ops);
            let mut linear_hits = Vec::with_capacity(roots.len());
            for r_x in roots {
                let y = div.v.eval(r_x, p, ops);
                linear_hits.push(fb.orient_affine_point(r_x, y)?);
            }
            Some(SplitDecomposition {
                linear_hits,
                deg1_lp_hits: Vec::new(),
                quad_hits: Vec::new(),
            })
        }
        2 => {
            let q2 = div.u.div_exact(&g1, p, ops);
            let q_hit = canonicalize_irreducible_quad(&q2, &div.v, p, tables, ops)?;
            let mut roots = Vec::with_capacity(g1.deg() as usize);
            extract_linear_roots(&g1, fb.inv2, p, tables, rng, &mut roots, ops);
            let mut linear_hits = Vec::with_capacity(roots.len());
            for r_x in roots {
                let y = div.v.eval(r_x, p, ops);
                linear_hits.push(fb.orient_affine_point(r_x, y)?);
            }
            Some(SplitDecomposition {
                linear_hits,
                deg1_lp_hits: Vec::new(),
                quad_hits: vec![q_hit],
            })
        }
        4 if mode == SplitMode::Quad2Lp => {
            let w4 = div.u.div_exact(&g1, p, ops);
            let h1_bar = h1.rem(&w4, p, ops);
            if Poly::compose_mod(&h1_bar, &h1_bar, &w4, p, ops) != Poly::x_poly() {
                return None;
            }
            let (q2a, q2b) = split_two_quadratics_frobenius(&w4, &h1_bar, fb.inv2, p, tables, ops)?;
            let qa_hit = canonicalize_irreducible_quad(&q2a, &div.v, p, tables, ops)?;
            let qb_hit = canonicalize_irreducible_quad(&q2b, &div.v, p, tables, ops)?;
            let mut roots = Vec::with_capacity(g1.deg() as usize);
            extract_linear_roots(&g1, fb.inv2, p, tables, rng, &mut roots, ops);
            let mut linear_hits = Vec::with_capacity(roots.len());
            for r_x in roots {
                let y = div.v.eval(r_x, p, ops);
                linear_hits.push(fb.orient_affine_point(r_x, y)?);
            }
            Some(SplitDecomposition {
                linear_hits,
                deg1_lp_hits: Vec::new(),
                quad_hits: vec![qa_hit, qb_hit],
            })
        }
        _ => None,
    }
}

pub fn split_two_quadratics_frobenius(
    w4: &Poly,
    h1_bar: &Poly,
    inv2: u64,
    p: u64,
    tables: &FieldTables,
    ops: &mut OpCounter,
) -> Option<(Poly, Poly)> {
    let t_poly = h1_bar.add(&Poly::x_poly(), p, ops);
    if t_poly.deg() >= 1 {
        if let Some(pair) = split_by_minimal_quadratic(w4, &t_poly, inv2, p, tables, ops) {
            return Some(pair);
        }
    }
    let n_poly = h1_bar.mul(&Poly::x_poly(), p, ops).rem(w4, p, ops);
    if n_poly.deg() >= 1 {
        return split_by_minimal_quadratic(w4, &n_poly, inv2, p, tables, ops);
    }
    None
}

fn split_by_minimal_quadratic(
    w4: &Poly,
    elem: &Poly,
    inv2: u64,
    p: u64,
    tables: &FieldTables,
    ops: &mut OpCounter,
) -> Option<(Poly, Poly)> {
    let k = elem.len - 1;
    if k == 0 {
        return None;
    }
    let sq = elem.sqr(p, ops).rem(w4, p, ops);
    let inv_tk = fp_inv(p, elem.c[k], ops);
    let m1 = fp_neg(p, fp_mul(p, sq.coeff(k), inv_tk, ops), ops);
    let m0 = fp_neg(
        p,
        fp_add(p, sq.coeff(0), fp_mul(p, m1, elem.coeff(0), ops), ops),
        ops,
    );
    let disc = fp_sub(p, fp_sqr(p, m1, ops), fp_mul(p, 4 % p, m0, ops), ops);
    if tables.chi2[disc as usize] != 1 {
        return None;
    }
    let s = tables.sqrt[disc as usize];
    let root1 = fp_mul(p, fp_sub(p, s, m1, ops), inv2, ops);
    let qa = w4.gcd(&elem.sub(&Poly::constant(root1, p), p, ops), p, ops);
    if qa.deg() != 2 {
        return None;
    }
    let qb = w4.div_exact(&qa, p, ops);
    if qb.deg() != 2 {
        return None;
    }
    Some((qa, qb))
}

pub fn extract_linear_roots(
    g: &Poly,
    inv2: u64,
    p: u64,
    tables: &FieldTables,
    rng: &mut Rng64,
    out: &mut Vec<u64>,
    ops: &mut OpCounter,
) {
    let d = g.deg();
    if d <= 0 {
        return;
    }
    if d == 1 {
        out.push(fp_neg(p, g.c[0], ops));
        return;
    }
    if d == 2 {
        let b = g.c[1];
        let c = g.c[0];
        let disc = fp_sub(p, fp_sqr(p, b, ops), fp_mul(p, 4 % p, c, ops), ops);
        if tables.chi2[disc as usize] == 1 {
            let s = tables.sqrt[disc as usize];
            let neg_b = fp_neg(p, b, ops);
            out.push(fp_mul(p, fp_add(p, neg_b, s, ops), inv2, ops));
            out.push(fp_mul(p, fp_sub(p, neg_b, s, ops), inv2, ops));
        }
        return;
    }
    let exp = ((p - 1) / 2) as u128;
    for _ in 0..64 {
        let shift = rng.gen_range_u64(p);
        let mut lin = Poly::ZERO;
        lin.c[0] = shift;
        lin.c[1] = 1;
        lin.len = 2;
        let pw = lin.pow_mod(exp, g, p, ops);
        let factor = g.gcd(&pw.sub(&Poly::constant(1, p), p, ops), p, ops);
        let fd = factor.deg();
        if fd > 0 && fd < d {
            let other = g.div_exact(&factor, p, ops);
            extract_linear_roots(&factor, inv2, p, tables, rng, out, ops);
            extract_linear_roots(&other, inv2, p, tables, rng, out, ops);
            return;
        }
    }
}

// ── R2-L2: Bernstein Subproduct / Remainder-Tree Batch Smoothness Oracle ─

/// Precomputed factor-base product `P_B(x) = prod_{x_i in B} (x - x_i)` for batch remainder-tree splitting.
#[derive(Clone, Debug)]
pub struct BernsteinRemainderOracle {
    pub p: u64,
    pub p_fb: VecPoly,
}

impl BernsteinRemainderOracle {
    /// Cold-setup construction of `P_B(x) = prod_{x_i in B} (x - x_i)` via balanced product tree.
    pub fn build(fb: &FactorBase7, setup_ops: &mut OpCounter) -> Self {
        let xs: Vec<u64> = fb.points.iter().map(|&(x, _)| x).collect();
        let p_fb = VecPoly::product_of_linears(&xs, fb.p, setup_ops);
        Self { p: fb.p, p_fb }
    }

    /// Propagates `P_B(x)` down the binary subproduct tree `T_U` of `divs` (`M` candidates)
    /// and classifies each leaf `u_j` into `0LP`, `Quad-1LP`, or `Quad-2LP` without per-candidate `x^p mod u_j`!
    pub fn classify_batch(
        &self,
        divs: &[Divisor7],
        fb: &FactorBase7,
        tables: &FieldTables,
        rng: &mut Rng64,
        ops: &mut OpCounter,
    ) -> Vec<Option<SplitDecomposition>> {
        let m = divs.len();
        if m == 0 {
            return Vec::new();
        }
        let p = self.p;
        // Build binary subproduct tree bottom-up (`levels[0]` = leaves, `levels.last()` = root).
        let mut levels: Vec<Vec<VecPoly>> = Vec::new();
        let leaves: Vec<VecPoly> = divs.iter().map(|d| VecPoly::from_poly(&d.u)).collect();
        levels.push(leaves);
        while levels.last().unwrap().len() > 1 {
            let prev = levels.last().unwrap();
            let mut next = Vec::with_capacity(prev.len().div_ceil(2));
            let mut i = 0;
            while i < prev.len() {
                if i + 1 < prev.len() {
                    next.push(prev[i].mul(&prev[i + 1], p, ops));
                } else {
                    next.push(prev[i].clone());
                }
                i += 2;
            }
            levels.push(next);
        }

        // Propagate remainders `P_B(x) mod T_node(x)` top-down!
        let root_rem = self.p_fb.rem(&levels.last().unwrap()[0], p, ops);
        let mut rems = vec![root_rem];
        for lvl in (0..(levels.len() - 1)).rev() {
            let nodes = &levels[lvl];
            let mut next_rems = Vec::with_capacity(nodes.len());
            for (idx, node) in nodes.iter().enumerate() {
                let parent_rem = &rems[idx / 2];
                next_rems.push(parent_rem.rem(node, p, ops));
            }
            rems = next_rems;
        }

        // Leaf classification: `g_j = gcd(P_B mod u_j, u_j)` extracts ALL FB roots with ZERO `x^p mod u_j`!
        let mut out = Vec::with_capacity(m);
        for (div, rem_vp) in divs.iter().zip(rems.iter()) {
            let d = div.u.deg();
            if d <= 0 {
                out.push(None);
                continue;
            }
            let rem_p = rem_vp.to_poly();
            let g1 = div.u.gcd(&rem_p, p, ops);
            let rem_deg = d - g1.deg();
            if rem_deg != 0 && rem_deg != 2 && rem_deg != 4 {
                out.push(None);
                continue;
            }
            if !div.u.is_squarefree(p, ops) {
                out.push(None);
                continue;
            }
            match rem_deg {
                0 => {
                    let mut roots = Vec::with_capacity(d as usize);
                    extract_linear_roots(&g1, fb.inv2, p, tables, rng, &mut roots, ops);
                    let mut linear_hits = Vec::with_capacity(roots.len());
                    let mut ok = true;
                    for rx in roots {
                        let y = div.v.eval(rx, p, ops);
                        if let Some(hit) = fb.orient_affine_point(rx, y) {
                            linear_hits.push(hit);
                        } else {
                            ok = false;
                            break;
                        }
                    }
                    out.push(if ok {
                        Some(SplitDecomposition {
                            linear_hits,
                            deg1_lp_hits: Vec::new(),
                            quad_hits: Vec::new(),
                        })
                    } else {
                        None
                    });
                }
                2 => {
                    let q2 = div.u.div_exact(&g1, p, ops);
                    if let Some(qh) = canonicalize_irreducible_quad(&q2, &div.v, p, tables, ops) {
                        let mut roots = Vec::with_capacity(g1.deg() as usize);
                        extract_linear_roots(&g1, fb.inv2, p, tables, rng, &mut roots, ops);
                        let mut linear_hits = Vec::with_capacity(roots.len());
                        let mut ok = true;
                        for rx in roots {
                            let y = div.v.eval(rx, p, ops);
                            if let Some(hit) = fb.orient_affine_point(rx, y) {
                                linear_hits.push(hit);
                            } else {
                                ok = false;
                                break;
                            }
                        }
                        out.push(if ok {
                            Some(SplitDecomposition {
                                linear_hits,
                                deg1_lp_hits: Vec::new(),
                                quad_hits: vec![qh],
                            })
                        } else {
                            None
                        });
                    } else {
                        out.push(None);
                    }
                }
                4 => {
                    // Pellet + Frobenius fallback ONLY on degree-4 cofactor `w4 = u / g1` (deg 4, not deg 7!).
                    let w4 = div.u.div_exact(&g1, p, ops);
                    if w4.pellet_disc_chi2(p, &tables.chi2, ops) != 1 {
                        out.push(None);
                        continue;
                    }
                    let h1_bar = w4.x_pow_p_mod(p, ops);
                    if Poly::compose_mod(&h1_bar, &h1_bar, &w4, p, ops) != Poly::x_poly() {
                        out.push(None);
                        continue;
                    }
                    if let Some((q2a, q2b)) =
                        split_two_quadratics_frobenius(&w4, &h1_bar, fb.inv2, p, tables, ops)
                    {
                        if let (Some(qa), Some(qb)) = (
                            canonicalize_irreducible_quad(&q2a, &div.v, p, tables, ops),
                            canonicalize_irreducible_quad(&q2b, &div.v, p, tables, ops),
                        ) {
                            let mut roots = Vec::with_capacity(g1.deg() as usize);
                            extract_linear_roots(&g1, fb.inv2, p, tables, rng, &mut roots, ops);
                            let mut linear_hits = Vec::with_capacity(roots.len());
                            let mut ok = true;
                            for rx in roots {
                                let y = div.v.eval(rx, p, ops);
                                if let Some(hit) = fb.orient_affine_point(rx, y) {
                                    linear_hits.push(hit);
                                } else {
                                    ok = false;
                                    break;
                                }
                            }
                            out.push(if ok {
                                Some(SplitDecomposition {
                                    linear_hits,
                                    deg1_lp_hits: Vec::new(),
                                    quad_hits: vec![qa, qb],
                                })
                            } else {
                                None
                            });
                        } else {
                            out.push(None);
                        }
                    } else {
                        out.push(None);
                    }
                }
                _ => out.push(None),
            }
        }
        out
    }
}

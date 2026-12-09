//! Lead R2-L2: Bernstein Subproduct / Remainder-Tree Batch Factor-Base Smoothness
//! Oracle (`P_B(x) mod T_U`).
//!
//! Precomputes `P_B(x) = prod_{x_i in B} (x - x_i)` once in cold setup via a binary
//! subproduct tree (using Karatsuba polynomial multiplication above degree 12),
//! propagates `P_B(x)` down a binary subproduct tree `T_U` of `M`-candidate batches
//! `u_1, ..., u_M`, and classifies every candidate into `0LP`, `Deg1-1LP`, `Deg1-2LP`,
//! or `Quad-1LP` (irreducible quadratic prime divisor!) with batched Montgomery inversion.

use crate::curve::{CurveG2, DivisorG2};
use crate::field::{batch_inv, fadd, fdbl, fmul, fneg, fsqr, fsub, FieldTables, OpCount};
use crate::linalg::{FactorBase, SignedPlace, ZRelation};

/// Monic or general polynomial over `F_p`, lowest degree first, trimmed.
pub type PolyVec = Vec<u64>;

#[inline]
fn poly_trim(a: &mut PolyVec) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

fn poly_add_vec(p: u64, a: &[u64], b: &[u64], ops: &mut OpCount) -> PolyVec {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = fadd(p, av, bv, ops);
    }
    poly_trim(&mut out);
    out
}

fn poly_sub_vec(p: u64, a: &[u64], b: &[u64], ops: &mut OpCount) -> PolyVec {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = fsub(p, av, bv, ops);
    }
    poly_trim(&mut out);
    out
}

/// Counted Karatsuba polynomial multiplication over `F_p`.
pub fn poly_mul_karatsuba(p: u64, a: &[u64], b: &[u64], ops: &mut OpCount) -> PolyVec {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let na = a.len();
    let nb = b.len();
    if na.min(nb) <= 12 {
        let mut out = vec![0u64; na + nb - 1];
        for (i, &ai) in a.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in b.iter().enumerate() {
                let prod = fmul(p, ai, bj, ops);
                out[i + j] = fadd(p, out[i + j], prod, ops);
            }
        }
        poly_trim(&mut out);
        return out;
    }

    let mid = na.max(nb) / 2;
    let (a0, a1) = if mid < na {
        (&a[..mid], &a[mid..])
    } else {
        (a, &[][..])
    };
    let (b0, b1) = if mid < nb {
        (&b[..mid], &b[mid..])
    } else {
        (b, &[][..])
    };

    let z0 = poly_mul_karatsuba(p, a0, b0, ops);
    let z2 = poly_mul_karatsuba(p, a1, b1, ops);
    let sa = poly_add_vec(p, a0, a1, ops);
    let sb = poly_add_vec(p, b0, b1, ops);
    let z1_raw = poly_mul_karatsuba(p, &sa, &sb, ops);
    let z1 = poly_sub_vec(p, &poly_sub_vec(p, &z1_raw, &z0, ops), &z2, ops);

    let mut out = vec![0u64; na + nb - 1];
    for (i, &v) in z0.iter().enumerate() {
        out[i] = v;
    }
    for (i, &v) in z1.iter().enumerate() {
        if i + mid < out.len() {
            out[i + mid] = fadd(p, out[i + mid], v, ops);
        }
    }
    for (i, &v) in z2.iter().enumerate() {
        if i + 2 * mid < out.len() {
            out[i + 2 * mid] = fadd(p, out[i + 2 * mid], v, ops);
        }
    }
    poly_trim(&mut out);
    out
}

/// Remainder `a(x) mod m(x)` for **monic** `m(x)` (`m.last() == Some(&1)`), zero inversions.
pub fn poly_rem_monic(p: u64, a: &[u64], m: &[u64], ops: &mut OpCount) -> PolyVec {
    debug_assert_eq!(m.last(), Some(&1));
    let dm = m.len() - 1;
    if a.len() <= dm {
        let mut out = a.to_vec();
        poly_trim(&mut out);
        return out;
    }
    let mut r = a.to_vec();
    poly_trim(&mut r);
    while r.len() > dm {
        let top = r.len() - 1;
        let coef = r[top];
        r.pop();
        if coef != 0 {
            let shift = top - dm;
            for j in 0..dm {
                let mj = m[j];
                if mj != 0 {
                    let prod = fmul(p, coef, mj, ops);
                    r[shift + j] = fsub(p, r[shift + j], prod, ops);
                }
            }
        }
        poly_trim(&mut r);
    }
    r
}

/// Build `P_B(x) = prod_{x_i in B} (x - x_i)` via a balanced binary subproduct tree (charged to cold setup).
pub fn build_factor_base_product(p: u64, fb_xs: &[u64], ops: &mut OpCount) -> PolyVec {
    if fb_xs.is_empty() {
        return vec![1u64];
    }
    let mut level: Vec<PolyVec> = fb_xs
        .iter()
        .map(|&xi| vec![fneg(p, xi, ops), 1u64])
        .collect();
    while level.len() > 1 {
        let mut next = Vec::with_capacity(level.len().div_ceil(2));
        let mut i = 0;
        while i + 1 < level.len() {
            next.push(poly_mul_karatsuba(p, &level[i], &level[i + 1], ops));
            i += 2;
        }
        if i < level.len() {
            next.push(level[i].clone());
        }
        level = next;
    }
    level.pop().unwrap()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RemainderClassG2 {
    /// Both roots in `B` (`deg c_j == 0`): `[(x1, y1), (x2, y2)]` (or single deg-1 point).
    ZeroLp { count: u8, pts: [(u64, u64); 2] },
    /// One root `(x_fb, y_fb)` in `B` and one linear cofactor root `(x_lp, y_lp)` outside `B`.
    Deg1OneLp {
        fb_pt: (u64, u64),
        lp_pt: (u64, u64),
    },
    /// Two roots outside `B` (`deg c_j == 2, chi(Delta) == +1`).
    Deg1TwoLp { pts: [(u64, u64); 2] },
    /// Irreducible quadratic prime divisor (`deg c_j == 2, chi(Delta) == -1`): `[x^2 + u1*x + u0, v1*x + v0]`.
    QuadOneLp { u0: u64, u1: u64, v0: u64, v1: u64 },
}

/// Precomputed Bernstein factor-base product oracle `P_B(x)` (`deg P_B = |B|`).
#[derive(Clone, Debug)]
pub struct RemainderTreeOracle {
    pub p: u64,
    pub p_fb: PolyVec,
}

impl RemainderTreeOracle {
    pub fn new_cold(fb: &FactorBase, ops: &mut OpCount) -> Self {
        let xs: Vec<u64> = fb.fb_points.iter().map(|&(x, _)| x).collect();
        let p_fb = build_factor_base_product(fb.p, &xs, ops);
        Self { p: fb.p, p_fb }
    }

    /// Compute `[P_B(x) mod u_0(x), ..., P_B(x) mod u_{M-1}(x)]` via a binary subproduct tree `T_U`
    /// capped automatically at subtree degree `<= deg(P_B)` (since `P_B mod T_node == P_B` when `deg T_node > deg P_B`!).
    pub fn batch_remainders_deg2(&self, cands: &[DivisorG2], ops: &mut OpCount) -> Vec<[u64; 2]> {
        let m = cands.len();
        if m == 0 {
            return Vec::new();
        }
        let p = self.p;
        let max_deg = self.p_fb.len().saturating_sub(1).max(2);

        // Build bottom-up levels until combining two nodes would exceed `max_deg`:
        let mut levels: Vec<Vec<PolyVec>> = Vec::new();
        let leaves: Vec<PolyVec> = cands
            .iter()
            .map(|d| match d.deg {
                0 => vec![1u64],
                1 => vec![d.u[0], 1u64],
                2 => vec![d.u[0], d.u[1], 1u64],
                _ => unreachable!(),
            })
            .collect();
        levels.push(leaves);

        while levels.last().unwrap().len() > 1 {
            let cur = levels.last().unwrap();
            if (cur[0].len() - 1) * 2 > max_deg && cur[0].len() > 4 {
                break;
            }
            let mut next = Vec::with_capacity(cur.len().div_ceil(2));
            let mut i = 0;
            while i + 1 < cur.len() {
                next.push(poly_mul_karatsuba(p, &cur[i], &cur[i + 1], ops));
                i += 2;
            }
            if i < cur.len() {
                next.push(cur[i].clone());
            }
            levels.push(next);
        }

        // Top-down remainder propagation:
        let top = levels.last().unwrap();
        let mut rems: Vec<PolyVec> = top
            .iter()
            .map(|mod_poly| poly_rem_monic(p, &self.p_fb, mod_poly, ops))
            .collect();

        for lvl in (0..(levels.len() - 1)).rev() {
            let child_mods = &levels[lvl];
            let mut child_rems = Vec::with_capacity(child_mods.len());
            for (i, parent_rem) in rems.iter().enumerate() {
                let left_idx = 2 * i;
                let right_idx = left_idx + 1;
                child_rems.push(poly_rem_monic(p, parent_rem, &child_mods[left_idx], ops));
                if right_idx < child_mods.len() {
                    child_rems.push(poly_rem_monic(p, parent_rem, &child_mods[right_idx], ops));
                }
            }
            rems = child_rems;
        }

        rems.into_iter()
            .map(|r| {
                [
                    r.first().copied().unwrap_or(0),
                    r.get(1).copied().unwrap_or(0),
                ]
            })
            .collect()
    }

    /// Classify a batch of `M` reduced genus-2 divisors into `0LP`, `Deg1-1LP`, `Deg1-2LP`,
    /// or `Quad-1LP` using the remainder tree + 1 Montgomery batch inversion across linear remainders.
    pub fn classify_batch(
        &self,
        cands: &[DivisorG2],
        fb: &FactorBase,
        tables: &FieldTables,
        ops: &mut OpCount,
    ) -> Vec<Option<RemainderClassG2>> {
        let p = self.p;
        let m = cands.len();
        let rems = self.batch_remainders_deg2(cands, ops);

        let r1s: Vec<u64> = rems.iter().map(|r| r[1]).collect();
        let mut inv_r1s = vec![0u64; m];
        batch_inv(p, &r1s, &mut inv_r1s, ops);

        let mut out = Vec::with_capacity(m);
        for j in 0..m {
            let d = &cands[j];
            if d.is_identity() {
                out.push(None);
                continue;
            }
            if d.deg == 1 {
                let x1 = fneg(p, d.u[0], ops);
                let y1 = d.v[0];
                if rems[j][0] == 0 || fb.is_fb_abscissa(x1) {
                    out.push(Some(RemainderClassG2::ZeroLp {
                        count: 1,
                        pts: [(x1, y1), (0, 0)],
                    }));
                } else {
                    out.push(None);
                }
                continue;
            }

            let (u0, u1) = (d.u[0], d.u[1]);
            let (v0, v1) = (d.v[0], d.v[1]);
            let [rem0, rem1] = rems[j];

            if rem0 == 0 && rem1 == 0 {
                // u_j divides P_B => squarefree and BOTH roots lie in B (`0LP`)!
                let disc = fsub(p, fsqr(p, u1, ops), fdbl(p, fdbl(p, u0, ops), ops), ops);
                let sd = tables.sqrt_tab[disc as usize] as u64;
                let neg_u1 = fneg(p, u1, ops);
                let x1 = fmul(p, fadd(p, neg_u1, sd, ops), tables.inv2, ops);
                let x2 = fsub(p, neg_u1, x1, ops);
                let y1 = fadd(p, fmul(p, v1, x1, ops), v0, ops);
                let y2 = fadd(p, fmul(p, v1, x2, ops), v0, ops);
                out.push(Some(RemainderClassG2::ZeroLp {
                    count: 2,
                    pts: [(x1, y1), (x2, y2)],
                }));
                continue;
            }

            // Check if gcd(rem1*x + rem0, u_j(x)) has degree 1:
            if rem1 != 0 {
                let q0 = fmul(p, rem0, inv_r1s[j], ops);
                let alpha1 = fneg(p, q0, ops);
                // Evaluate u_j(alpha1) = (alpha1 + u1)*alpha1 + u0:
                let u_at_a1 = fadd(p, fmul(p, fadd(p, alpha1, u1, ops), alpha1, ops), u0, ops);
                if u_at_a1 == 0 {
                    let alpha2 = fsub(p, fneg(p, u1, ops), alpha1, ops);
                    let y1 = fadd(p, fmul(p, v1, alpha1, ops), v0, ops);
                    let y2 = fadd(p, fmul(p, v1, alpha2, ops), v0, ops);
                    if alpha1 == alpha2 || fb.is_fb_abscissa(alpha2) {
                        out.push(Some(RemainderClassG2::ZeroLp {
                            count: 2,
                            pts: [(alpha1, y1), (alpha2, y2)],
                        }));
                    } else {
                        out.push(Some(RemainderClassG2::Deg1OneLp {
                            fb_pt: (alpha1, y1),
                            lp_pt: (alpha2, y2),
                        }));
                    }
                    continue;
                }
            }

            // Otherwise gcd == 1: cofactor is c_j(x) = u_j(x) (`deg c_j == 2`):
            let disc = fsub(p, fsqr(p, u1, ops), fdbl(p, fdbl(p, u0, ops), ops), ops);
            let chi = tables.chi[disc as usize];
            if chi < 0 {
                out.push(Some(RemainderClassG2::QuadOneLp { u0, u1, v0, v1 }));
            } else {
                let sd = tables.sqrt_tab[disc as usize] as u64;
                let neg_u1 = fneg(p, u1, ops);
                let x1 = fmul(p, fadd(p, neg_u1, sd, ops), tables.inv2, ops);
                let x2 = if chi == 0 {
                    x1
                } else {
                    fsub(p, neg_u1, x1, ops)
                };
                let y1 = fadd(p, fmul(p, v1, x1, ops), v0, ops);
                let y2 = fadd(p, fmul(p, v1, x2, ops), v0, ops);
                out.push(Some(RemainderClassG2::Deg1TwoLp {
                    pts: [(x1, y1), (x2, y2)],
                }));
            }
        }
        out
    }

    /// Convert a `RemainderClassG2` classification on `[a] D_1 + [b] D_2` into a `ZRelation`.
    #[allow(clippy::too_many_arguments)]
    pub fn class_to_relation(
        cls: &RemainderClassG2,
        fb: &mut FactorBase,
        tables: &FieldTables,
        a_mult: i64,
        b_mult: i64,
        allow_quad_lp: bool,
        max_lp: usize,
        ops: &mut OpCount,
    ) -> Option<ZRelation> {
        match *cls {
            RemainderClassG2::ZeroLp { count, pts } => {
                let mut pl = [SignedPlace::ZeroTorsion; 2];
                for i in 0..(count as usize) {
                    pl[i] = fb.classify_affine_point(pts[i].0, pts[i].1);
                }
                ZRelation::from_signed_places(
                    fb,
                    &pl[..(count as usize)],
                    -b_mult,
                    a_mult,
                    max_lp,
                    ops,
                )
            }
            RemainderClassG2::Deg1OneLp { fb_pt, lp_pt } => {
                let pl = [
                    fb.classify_affine_point(fb_pt.0, fb_pt.1),
                    fb.classify_affine_point(lp_pt.0, lp_pt.1),
                ];
                ZRelation::from_signed_places(fb, &pl, -b_mult, a_mult, max_lp, ops)
            }
            RemainderClassG2::Deg1TwoLp { pts } => {
                let pl = [
                    fb.classify_affine_point(pts[0].0, pts[0].1),
                    fb.classify_affine_point(pts[1].0, pts[1].1),
                ];
                ZRelation::from_signed_places(fb, &pl, -b_mult, a_mult, max_lp, ops)
            }
            RemainderClassG2::QuadOneLp { u0, u1, v0, v1 } => {
                if !allow_quad_lp || max_lp < 1 {
                    return None;
                }
                let q_pl = fb.classify_irreducible_quadratic(u0, u1, v0, v1, tables, ops)?;
                ZRelation::from_signed_places(fb, &[q_pl], -b_mult, a_mult, max_lp, ops)
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct RemainderTreeBenchRow {
    pub p: u64,
    pub fb_size: usize,
    pub batch_m: usize,
    pub num_candidates: usize,
    pub tree_fpm_per_cand_x100: u64,
    pub zero_lp_hits: usize,
    pub deg1_1lp_hits: usize,
    pub deg1_2lp_hits: usize,
    pub quad_1lp_hits: usize,
}

/// Measure Remainder-Tree `P_B mod T_U` amortized `FPM/candidate` across batch sizes `M`.
pub fn benchmark_remainder_tree_batch_sizes(
    curve: &CurveG2,
    d_step: &DivisorG2,
    fb: &FactorBase,
    tables: &FieldTables,
    batch_sizes: &[usize],
) -> Vec<RemainderTreeBenchRow> {
    let total_cands = 512usize;
    let mut gen_ops = OpCount::ZERO;
    let mut cur = *d_step;
    let mut cands = Vec::with_capacity(total_cands);
    for _ in 0..total_cands {
        cur = curve.harley_add(&cur, d_step, &mut gen_ops);
        if cur.is_identity() {
            cur = *d_step;
        }
        cands.push(cur);
    }

    let mut setup_ops = OpCount::ZERO;
    let oracle = RemainderTreeOracle::new_cold(fb, &mut setup_ops);

    let mut rows = Vec::with_capacity(batch_sizes.len());
    for &m in batch_sizes {
        let mut ops = setup_ops;
        let mut z0 = 0usize;
        let mut d1_1 = 0usize;
        let mut d1_2 = 0usize;
        let mut q1 = 0usize;
        for chunk in cands.chunks(m) {
            let classes = oracle.classify_batch(chunk, fb, tables, &mut ops);
            for cls in classes.into_iter().flatten() {
                match cls {
                    RemainderClassG2::ZeroLp { .. } => z0 += 1,
                    RemainderClassG2::Deg1OneLp { .. } => d1_1 += 1,
                    RemainderClassG2::Deg1TwoLp { .. } => d1_2 += 1,
                    RemainderClassG2::QuadOneLp { .. } => q1 += 1,
                }
            }
        }
        rows.push(RemainderTreeBenchRow {
            p: curve.p,
            fb_size: fb.num_fb,
            batch_m: m,
            num_candidates: total_cands,
            tree_fpm_per_cand_x100: ((ops.fpm() as f64 / total_cands as f64) * 100.0).round()
                as u64,
            zero_lp_hits: z0,
            deg1_1lp_hits: d1_1,
            deg1_2lp_hits: d1_2,
            quad_1lp_hits: q1,
        });
    }
    rows
}

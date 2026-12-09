//! Pure Index Calculus linear algebra and factor-base management:
//! - Strict sub-square-root factor base `|B| < 0.5 * sqrt(r)` with optional
//!   regulator column `D_inf = [inf_+] - [inf_-]` (`R2-L1`) and canonical
//!   `Quad-1LP` irreducible-quadratic prime-divisor vertices (`R2-L2`).
//! - `SpanningTree` vs `Implicit2Core` vs **Lead R2-L4a** Bounded-Degree `D_cap`
//!   (`D_cap in {2, 3, 4}`) 2-Core Graph Contraction.
//! - Sparse Wiedemann modulo prime `r`.
//! - **Lead R2-L4b** Order-Free HECDLP via unimodular `Z`-relation contraction +
//!   Multi-Prime CRT Sparse Wiedemann + Euclidean Rational Reconstruction.

use std::collections::HashMap;

use crate::curve::{CurveG2, DivisorG2};
use crate::field::{
    crt_and_rational_reconstruct_u512, deterministic_30bit_crt_primes, fadd, finv, fmul, fneg,
    fsub, gcd_u512, prime_factors_desc, FieldTables, OpCount, Rng64, U512,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SignedPlace {
    /// 2-torsion (`y == 0`), contributes `0`.
    ZeroTorsion,
    /// Excluded even-model anchor `x == x0` (`y0 != 0`) on an odd-model polynomial: must reject relation.
    AnchorExcluded,
    /// Factor-base column `col in 0..num_fb` with integer multiplicity `mult != 0`.
    Base { col: u32, mult: i32 },
    /// Regulator column `D_inf = [inf_+] - [inf_-]` with integer multiplicity `mult != 0`.
    Regulator { mult: i32 },
    /// Degree-1 large-prime vertex `lp_id >= 1` with integer multiplicity `mult != 0`.
    Deg1Lp { lp_id: u32, mult: i32 },
    /// Canonical `Quad-1LP` irreducible quadratic divisor `[x^2 + q1*x + q0, +- (w1*x + w0)]`
    /// assigned `lp_id >= 1` and sign `mult in {-1, +1}`.
    Quad1Lp { lp_id: u32, mult: i32 },
}

/// Degree-1 factor base `B` (`|B| < 0.5 * sqrt(r)`) plus large-prime registry `L`
/// (covering both degree-1 abscissae outside `B` and `Quad-1LP` irreducible quadratics).
#[derive(Clone, Debug)]
pub struct FactorBase {
    pub p: u64,
    pub num_fb: usize,
    pub has_regulator: bool,
    /// Dedicated anchor `(x0, y0)` (`y0 != 0`) when mapped to the R2-L1 split-even model.
    pub anchor_pt: Option<(u64, u64)>,
    pub fb_points: Vec<(u64, u64)>,
    /// Lookup for `x in 0..p`: `(is_fb, id, canon_y)` (`id == u32::MAX` if not split or anchor).
    x_lookup: Vec<(bool, u32, u64)>,
    num_deg1_lp: usize,
    quad_lp_map: HashMap<(u64, u64, u64, u64), u32>,
}

impl FactorBase {
    /// Build a strictly bounded algebraic factor base `|B| <= max_fb`.
    /// When `anchor_x_opt` is `Some((x0, y0))` (for R2-L1 Split-Even Padé), `(x0, +-y0)` maps
    /// to `inf_+, inf_-` (`D_inf = 2[(x0, y0) - inf]`) and is tracked via the dedicated regulator column.
    pub fn new(
        curve: &CurveG2,
        max_fb: usize,
        anchor_pt: Option<(u64, u64)>,
        tables: &FieldTables,
        ops: &mut OpCount,
    ) -> Self {
        let p = curve.p;
        let mut x_lookup = vec![(false, u32::MAX, 0u64); p as usize];
        let mut fb_points = Vec::with_capacity(max_fb);
        let mut num_fb = 0usize;
        let mut num_deg1_lp = 0usize;

        for x in 0..p {
            if let Some((ax, _)) = anchor_pt {
                if x == ax {
                    continue;
                }
            }
            let y2 = curve.eval_f(x, ops);
            if tables.chi[y2 as usize] == 1 {
                let y = tables.sqrt_tab[y2 as usize] as u64;
                if num_fb < max_fb {
                    let col = num_fb as u32;
                    num_fb += 1;
                    fb_points.push((x, y));
                    x_lookup[x as usize] = (true, col, y);
                } else {
                    num_deg1_lp += 1;
                    x_lookup[x as usize] = (false, num_deg1_lp as u32, y);
                }
            }
        }

        Self {
            p,
            num_fb,
            has_regulator: anchor_pt.is_some(),
            anchor_pt,
            fb_points,
            x_lookup,
            num_deg1_lp,
            quad_lp_map: HashMap::new(),
        }
    }

    /// Assert `|B| < 0.5 * sqrt(r)` (with `+1` if regulator column `D_inf` is active) and return `|B| / sqrt(r)`.
    pub fn assert_sub_sqrt_bound(&self, r: u64) -> f64 {
        let eff_cols = self.num_fb + usize::from(self.has_regulator);
        let sr = (r as f64).sqrt();
        let ratio = (eff_cols as f64) / sr;
        assert!(
            ratio < 0.50,
            "Factor base |B|={} violates |B| < 0.5*sqrt(r) (r={}, ratio={:.4})",
            eff_cols,
            r,
            ratio
        );
        ratio
    }

    #[inline]
    pub fn total_lp_vertices(&self) -> usize {
        self.num_deg1_lp + self.quad_lp_map.len()
    }

    #[inline]
    pub fn regulator_col(&self) -> Option<u32> {
        self.has_regulator.then_some(self.num_fb as u32)
    }

    #[inline]
    pub fn dense_base_cols(&self) -> usize {
        self.num_fb + usize::from(self.has_regulator)
    }

    #[inline]
    pub fn is_fb_abscissa(&self, x: u64) -> bool {
        self.x_lookup[x as usize].0
    }

    #[inline]
    pub fn classify_affine_point(&self, x: u64, y: u64) -> SignedPlace {
        if y == 0 {
            return SignedPlace::ZeroTorsion;
        }
        if let Some((ax, _)) = self.anchor_pt {
            if x == ax {
                return SignedPlace::AnchorExcluded;
            }
        }
        let (is_fb, id, canon_y) = self.x_lookup[x as usize];
        if id == u32::MAX {
            return SignedPlace::ZeroTorsion;
        }
        debug_assert!(y == canon_y || y + canon_y == self.p);
        let mult = if y == canon_y { 1 } else { -1 };
        if is_fb {
            SignedPlace::Base { col: id, mult }
        } else {
            SignedPlace::Deg1Lp { lp_id: id, mult }
        }
    }

    /// Canonicalize and register an irreducible quadratic prime divisor `[x^2 + q1*x + q0, w1*x + w0]`
    /// (`Quad-1LP`), asserting irreducibility (`chi[q1^2 - 4*q0] == -1`) and orienting `+- (w1*x + w0)`.
    pub fn classify_irreducible_quadratic(
        &mut self,
        q0: u64,
        q1: u64,
        w0: u64,
        w1: u64,
        tables: &FieldTables,
        ops: &mut OpCount,
    ) -> Option<SignedPlace> {
        let p = self.p;
        let disc = fsub(
            p,
            crate::field::fsqr(p, q1, ops),
            crate::field::fdbl(p, crate::field::fdbl(p, q0, ops), ops),
            ops,
        );
        if tables.chi[disc as usize] != -1 {
            return None;
        }
        if w0 == 0 && w1 == 0 {
            return Some(SignedPlace::ZeroTorsion);
        }
        let nw1 = fneg(p, w1, ops);
        let nw0 = fneg(p, w0, ops);
        let (cw1, cw0, mult) = if (w1, w0) <= (nw1, nw0) {
            (w1, w0, 1i32)
        } else {
            (nw1, nw0, -1i32)
        };
        let next_id = (self.num_deg1_lp + self.quad_lp_map.len() + 1) as u32;
        let lp_id = *self
            .quad_lp_map
            .entry((q0, q1, cw0, cw1))
            .or_insert(next_id);
        Some(SignedPlace::Quad1Lp { lp_id, mult })
    }
}

/// Exact `Z`-linear divisor relation over `(Base + Regulator, LP, D_target, D_gen)`:
/// `sum (col, c)*X_col + sum (lp_id, g)*Y_lp + t_mult * log(D_2) == rhs_mult * log(D_1)` in `Z`.
#[derive(Clone, Debug)]
pub struct ZRelation {
    pub base_terms: Vec<(u32, i64)>,
    pub lp_terms: Vec<(u32, i64)>,
    pub t_mult: i64,
    pub rhs_mult: i64,
}

impl ZRelation {
    pub fn from_signed_places(
        fb: &FactorBase,
        places: &[SignedPlace],
        t_mult: i64,
        rhs_mult: i64,
        max_lp: usize,
        ops: &mut OpCount,
    ) -> Option<Self> {
        let mut base_terms: Vec<(u32, i64)> = Vec::with_capacity(places.len() + 1);
        let mut lp_terms: Vec<(u32, i64)> = Vec::with_capacity(2);
        let reg_col = fb.regulator_col();

        for &pl in places {
            match pl {
                SignedPlace::ZeroTorsion => {}
                SignedPlace::AnchorExcluded => return None,
                SignedPlace::Base { col, mult } => {
                    ops.fadd += 1;
                    if let Some(ex) = base_terms.iter_mut().find(|x| x.0 == col) {
                        ex.1 += mult as i64;
                    } else {
                        base_terms.push((col, mult as i64));
                    }
                }
                SignedPlace::Regulator { mult } => {
                    if let Some(rc) = reg_col {
                        ops.fadd += 1;
                        if let Some(ex) = base_terms.iter_mut().find(|x| x.0 == rc) {
                            ex.1 += mult as i64;
                        } else {
                            base_terms.push((rc, mult as i64));
                        }
                    }
                }
                SignedPlace::Deg1Lp { lp_id, mult } | SignedPlace::Quad1Lp { lp_id, mult } => {
                    ops.fadd += 1;
                    if let Some(ex) = lp_terms.iter_mut().find(|x| x.0 == lp_id) {
                        ex.1 += mult as i64;
                    } else {
                        lp_terms.push((lp_id, mult as i64));
                    }
                }
            }
        }
        base_terms.retain(|x| x.1 != 0);
        lp_terms.retain(|x| x.1 != 0);
        if lp_terms.len() > max_lp {
            return None;
        }
        base_terms.sort_unstable_by_key(|x| x.0);
        lp_terms.sort_unstable_by_key(|x| x.0);
        if base_terms.is_empty() && lp_terms.is_empty() && t_mult == 0 && rhs_mult == 0 {
            return None;
        }
        Some(Self {
            base_terms,
            lp_terms,
            t_mult,
            rhs_mult,
        })
    }
}

pub type SparseRow = (Vec<(u32, u64)>, u64);
type TreePathExpr = (Vec<(u32, u64)>, u64);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LpReduceMode {
    /// Frozen Round-1 BFS spanning-tree path-materialized 2LP elimination.
    SpanningTree,
    /// Unmaterialized 2-core `[A_FB | B_LP]` (`D_cap = 1`).
    Implicit2Core,
    /// Lead R2-L4a: Bounded-degree `D_cap` (`2, 3, 4`) 2-core LP contraction.
    BoundedContract { d_cap: usize },
}

#[derive(Clone, Debug, Default)]
pub struct LinalgTelemetry {
    pub raw_relations: usize,
    pub reduced_rows: usize,
    pub reduced_cols: usize,
    pub nnz: usize,
    pub max_row_weight: usize,
    pub avg_row_weight_x100: u64,
    pub wiedemann_attempts: u32,
    pub reduce_ops: OpCount,
    pub wiedemann_ops: OpCount,
}

#[inline]
pub fn i64_mod_r(v: i64, r: u64) -> u64 {
    v.rem_euclid(r as i64) as u64
}

fn combine_mod_terms(
    r: u64,
    a: &[(u32, u64)],
    sa: u64,
    b: &[(u32, u64)],
    sb: u64,
    ops: &mut OpCount,
) -> Vec<(u32, u64)> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0usize, 0usize);
    let scale = |val: u64, s: u64, ops: &mut OpCount| -> u64 {
        if s == 1 {
            val
        } else if s == r - 1 {
            fneg(r, val, ops)
        } else {
            fmul(r, val, s, ops)
        }
    };
    while i < a.len() && j < b.len() {
        match a[i].0.cmp(&b[j].0) {
            std::cmp::Ordering::Less => {
                let va = scale(a[i].1, sa, ops);
                if va != 0 {
                    out.push((a[i].0, va));
                }
                i += 1;
            }
            std::cmp::Ordering::Greater => {
                let vb = scale(b[j].1, sb, ops);
                if vb != 0 {
                    out.push((b[j].0, vb));
                }
                j += 1;
            }
            std::cmp::Ordering::Equal => {
                let va = scale(a[i].1, sa, ops);
                let vb = scale(b[j].1, sb, ops);
                let sum = fadd(r, va, vb, ops);
                if sum != 0 {
                    out.push((a[i].0, sum));
                }
                i += 1;
                j += 1;
            }
        }
    }
    while i < a.len() {
        let va = scale(a[i].1, sa, ops);
        if va != 0 {
            out.push((a[i].0, va));
        }
        i += 1;
    }
    while j < b.len() {
        let vb = scale(b[j].1, sb, ops);
        if vb != 0 {
            out.push((b[j].0, vb));
        }
        j += 1;
    }
    out
}

/// Spanning-tree path-materialized 2LP elimination modulo `r`.
pub fn reduce_spanning_tree_mod(
    rels: &[ZRelation],
    num_base: usize,
    num_lp: usize,
    r: u64,
    ops: &mut OpCount,
) -> (Vec<SparseRow>, usize, u32) {
    let tcol_orig = num_base as u32;
    if num_lp == 0 {
        let mut rows = Vec::with_capacity(rels.len());
        for rel in rels {
            let mut terms: Vec<(u32, u64)> = rel
                .base_terms
                .iter()
                .filter_map(|&(c, m)| {
                    let v = i64_mod_r(m, r);
                    (v != 0).then_some((c, v))
                })
                .collect();
            let tc = i64_mod_r(rel.t_mult, r);
            if tc != 0 {
                terms.push((tcol_orig, tc));
            }
            if !terms.is_empty() {
                rows.push((terms, i64_mod_r(rel.rhs_mult, r)));
            }
        }
        return peel_columns(&rows, num_base + 1, tcol_orig, ops);
    }

    let nv = num_lp + 1;
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); nv];
    for (idx, rel) in rels.iter().enumerate() {
        match rel.lp_terms.len() {
            0 => {}
            1 => {
                let v = rel.lp_terms[0].0 as usize;
                if v < nv {
                    adj[0].push((v, idx));
                    adj[v].push((0, idx));
                }
            }
            2 => {
                let a = rel.lp_terms[0].0 as usize;
                let b = rel.lp_terms[1].0 as usize;
                if a < nv && b < nv {
                    adj[a].push((b, idx));
                    adj[b].push((a, idx));
                }
            }
            _ => {}
        }
    }

    let mut beta: Vec<Option<TreePathExpr>> = vec![None; nv];
    beta[0] = Some((Vec::new(), 0));
    let mut is_tree = vec![false; rels.len()];
    let mut queue = std::collections::VecDeque::new();
    queue.push_back(0usize);

    while let Some(u) = queue.pop_front() {
        let (bu, rhs_u) = beta[u].clone().expect("visited");
        for &(v, edge_idx) in &adj[u] {
            if beta[v].is_some() {
                continue;
            }
            let rel = &rels[edge_idx];
            let (gu_i, gv_i) = if rel.lp_terms.len() == 1 {
                (0i64, rel.lp_terms[0].1)
            } else if rel.lp_terms[0].0 as usize == u {
                (rel.lp_terms[0].1, rel.lp_terms[1].1)
            } else {
                (rel.lp_terms[1].1, rel.lp_terms[0].1)
            };
            let gu = i64_mod_r(gu_i, r);
            let gv = i64_mod_r(gv_i, r);
            if gv == 0 {
                continue;
            }
            is_tree[edge_idx] = true;

            let inv_gv = if gv == 1 {
                1
            } else if gv == r - 1 {
                r - 1
            } else {
                finv(r, gv, ops)
            };
            let mut base_terms: Vec<(u32, u64)> = rel
                .base_terms
                .iter()
                .filter_map(|&(c, m)| {
                    let vm = i64_mod_r(m, r);
                    (vm != 0).then_some((c, vm))
                })
                .collect();
            let tc = i64_mod_r(rel.t_mult, r);
            if tc != 0 {
                base_terms.push((tcol_orig, tc));
            }
            let rel_rhs = i64_mod_r(rel.rhs_mult, r);
            let rhs_num = if gu == 0 || rhs_u == 0 {
                rel_rhs
            } else {
                fsub(r, rel_rhs, fmul(r, gu, rhs_u, ops), ops)
            };
            let rhs_v = if inv_gv == 1 {
                rhs_num
            } else {
                fmul(r, inv_gv, rhs_num, ops)
            };
            let neg_inv_gv_gu = if gu == 0 {
                0
            } else {
                fneg(r, fmul(r, inv_gv, gu, ops), ops)
            };
            let terms_v = if bu.is_empty() || neg_inv_gv_gu == 0 {
                combine_mod_terms(r, &base_terms, inv_gv, &[], 1, ops)
            } else {
                combine_mod_terms(r, &base_terms, inv_gv, &bu, neg_inv_gv_gu, ops)
            };
            beta[v] = Some((terms_v, rhs_v));
            queue.push_back(v);
        }
    }

    let mut cycle_rows = Vec::new();
    for (idx, rel) in rels.iter().enumerate() {
        if is_tree[idx] {
            continue;
        }
        if rel
            .lp_terms
            .iter()
            .any(|&(v, _)| (v as usize) >= nv || beta[v as usize].is_none())
        {
            continue;
        }
        let mut terms: Vec<(u32, u64)> = rel
            .base_terms
            .iter()
            .filter_map(|&(c, m)| {
                let vm = i64_mod_r(m, r);
                (vm != 0).then_some((c, vm))
            })
            .collect();
        let tc = i64_mod_r(rel.t_mult, r);
        if tc != 0 {
            terms.push((tcol_orig, tc));
        }
        let mut rhs = i64_mod_r(rel.rhs_mult, r);
        for &(v_id, gv_i) in &rel.lp_terms {
            let gv = i64_mod_r(gv_i, r);
            if gv == 0 {
                continue;
            }
            let (bv, rhs_v) = beta[v_id as usize].as_ref().expect("in tree");
            if *rhs_v != 0 {
                let shift = if gv == 1 {
                    *rhs_v
                } else {
                    fmul(r, gv, *rhs_v, ops)
                };
                rhs = fsub(r, rhs, shift, ops);
            }
            if !bv.is_empty() {
                let neg_gv = fneg(r, gv, ops);
                terms = combine_mod_terms(r, &terms, 1, bv, neg_gv, ops);
            }
        }
        if !terms.is_empty() {
            cycle_rows.push((terms, rhs));
        }
    }

    peel_columns(&cycle_rows, num_base + 1, tcol_orig, ops)
}

/// Materialize `[A_base | B_LP | t_col]` modulo `r` and extract the 2-core.
pub fn reduce_implicit_2core_mod(
    rels: &[ZRelation],
    num_base: usize,
    num_lp: usize,
    r: u64,
    ops: &mut OpCount,
) -> (Vec<SparseRow>, usize, u32) {
    let tcol_orig = (num_base + num_lp) as u32;
    let mut rows = Vec::with_capacity(rels.len());
    for rel in rels {
        let mut terms = Vec::with_capacity(rel.base_terms.len() + rel.lp_terms.len() + 1);
        for &(c, m) in &rel.base_terms {
            let v = i64_mod_r(m, r);
            if v != 0 {
                terms.push((c, v));
            }
        }
        for &(lp_id, m) in &rel.lp_terms {
            let v = i64_mod_r(m, r);
            if v != 0 {
                terms.push(((num_base as u32) + lp_id - 1, v));
            }
        }
        let tc = i64_mod_r(rel.t_mult, r);
        if tc != 0 {
            terms.push((tcol_orig, tc));
        }
        if !terms.is_empty() {
            rows.push((terms, i64_mod_r(rel.rhs_mult, r)));
        }
    }
    peel_columns(&rows, num_base + num_lp + 1, tcol_orig, ops)
}

/// Lead R2-L4a: Bounded-Degree `D_cap` (`D_cap in {2, 3, 4}`) 2-Core Graph Contraction.
///
/// Eliminates large-prime columns (`col >= num_base && col != tcol`) whose live column degree
/// satisfies `1 <= deg(col) <= d_cap` (in ascending degree order `1, 2, ..., d_cap`),
/// guarding merged row weight `<= 16` so high-degree hubs never trigger dense fill-in.
pub fn reduce_bounded_contract_mod(
    rels: &[ZRelation],
    num_base: usize,
    num_lp: usize,
    r: u64,
    d_cap: usize,
    ops: &mut OpCount,
) -> (Vec<SparseRow>, usize, u32) {
    const MAX_MERGED_ROW_WEIGHT: usize = 16;
    let total_cols = num_base + num_lp + 1;
    let tcol_orig = (num_base + num_lp) as u32;

    let mut rows: Vec<Option<SparseRow>> = Vec::with_capacity(rels.len());
    let mut col_occ: Vec<Vec<usize>> = vec![Vec::new(); total_cols];

    for rel in rels {
        let mut terms = Vec::with_capacity(rel.base_terms.len() + rel.lp_terms.len() + 1);
        for &(c, m) in &rel.base_terms {
            let v = i64_mod_r(m, r);
            if v != 0 {
                terms.push((c, v));
            }
        }
        for &(lp_id, m) in &rel.lp_terms {
            let v = i64_mod_r(m, r);
            if v != 0 {
                terms.push(((num_base as u32) + lp_id - 1, v));
            }
        }
        let tc = i64_mod_r(rel.t_mult, r);
        if tc != 0 {
            terms.push((tcol_orig, tc));
        }
        if !terms.is_empty() {
            terms.sort_unstable_by_key(|x| x.0);
            let ri = rows.len();
            for &(c, _) in &terms {
                col_occ[c as usize].push(ri);
                ops.fadd += 1;
            }
            rows.push(Some((terms, i64_mod_r(rel.rhs_mult, r))));
        }
    }

    // Iteratively eliminate degree-1 (all non-target cols) and degree <= d_cap (LP cols):
    loop {
        let mut progressed = false;

        // Pass 1: Peel any weight-1 column across base + LP (never tcol_orig):
        for (c, occ) in col_occ.iter_mut().enumerate().take(tcol_orig as usize) {
            occ.retain(|&ri| {
                rows[ri]
                    .as_ref()
                    .is_some_and(|(t, _)| t.binary_search_by_key(&(c as u32), |x| x.0).is_ok())
            });
            occ.sort_unstable();
            occ.dedup();
            if occ.len() == 1 {
                let ri = occ[0];
                rows[ri] = None;
                occ.clear();
                ops.fadd += 1;
                progressed = true;
            }
        }
        if progressed {
            continue;
        }
        if d_cap < 2 {
            break;
        }

        // Pass 2: Contract lowest-degree LP column (`deg in 2..=d_cap`) meeting row-weight guard:
        for target_deg in 2..=d_cap {
            for c in num_base..(tcol_orig as usize) {
                col_occ[c].retain(|&ri| {
                    rows[ri]
                        .as_ref()
                        .is_some_and(|(t, _)| t.binary_search_by_key(&(c as u32), |x| x.0).is_ok())
                });
                col_occ[c].sort_unstable();
                col_occ[c].dedup();
                if col_occ[c].len() != target_deg {
                    continue;
                }
                let inc = col_occ[c].clone();
                // Pick the lightest incident row as pivot:
                let (piv_ri, _) = inc
                    .iter()
                    .map(|&ri| (ri, rows[ri].as_ref().unwrap().0.len()))
                    .min_by_key(|x| x.1)
                    .unwrap();
                let piv_len = rows[piv_ri].as_ref().unwrap().0.len();
                let fits = inc.iter().filter(|&&ri| ri != piv_ri).all(|&ri| {
                    rows[ri].as_ref().unwrap().0.len() + piv_len <= MAX_MERGED_ROW_WEIGHT + 2
                });
                if !fits {
                    continue;
                }

                let (piv_terms, piv_rhs) = rows[piv_ri].take().expect("pivot row alive");
                let piv_pos = piv_terms
                    .binary_search_by_key(&(c as u32), |x| x.0)
                    .expect("pivot col present");
                let piv_coeff = piv_terms[piv_pos].1;
                let inv_piv = if piv_coeff == 1 {
                    1
                } else if piv_coeff == r - 1 {
                    r - 1
                } else {
                    finv(r, piv_coeff, ops)
                };

                for &ri in &inc {
                    if ri == piv_ri {
                        continue;
                    }
                    let (cur_terms, cur_rhs) = rows[ri].take().expect("target row alive");
                    let pos = cur_terms
                        .binary_search_by_key(&(c as u32), |x| x.0)
                        .expect("col present");
                    let cur_c = cur_terms[pos].1;
                    // Eliminate col c: new_row = cur_row - (cur_c * inv_piv) * piv_row
                    let factor = fmul(r, cur_c, inv_piv, ops);
                    let neg_factor = fneg(r, factor, ops);
                    let merged_terms =
                        combine_mod_terms(r, &cur_terms, 1, &piv_terms, neg_factor, ops);
                    let merged_rhs = if piv_rhs == 0 {
                        cur_rhs
                    } else {
                        fsub(r, cur_rhs, fmul(r, factor, piv_rhs, ops), ops)
                    };
                    if !merged_terms.is_empty() {
                        for &(mc, _) in &merged_terms {
                            if !col_occ[mc as usize].contains(&ri) {
                                col_occ[mc as usize].push(ri);
                            }
                        }
                        rows[ri] = Some((merged_terms, merged_rhs));
                    }
                }
                col_occ[c].clear();
                progressed = true;
                break;
            }
            if progressed {
                break;
            }
        }

        if !progressed {
            break;
        }
    }

    let surviving: Vec<SparseRow> = rows.into_iter().flatten().collect();
    peel_columns(&surviving, total_cols, tcol_orig, ops)
}

pub fn peel_columns(
    rows: &[SparseRow],
    ncols: usize,
    tcol: u32,
    ops: &mut OpCount,
) -> (Vec<SparseRow>, usize, u32) {
    let mut col_rows: Vec<Vec<u32>> = vec![Vec::new(); ncols];
    let mut weight = vec![0u32; ncols];
    for (ri, (terms, _)) in rows.iter().enumerate() {
        for &(c, _) in terms {
            col_rows[c as usize].push(ri as u32);
            weight[c as usize] += 1;
            ops.fadd += 1;
        }
    }

    let mut alive = vec![true; rows.len()];
    let mut stack: Vec<u32> = (0..(ncols as u32))
        .filter(|&c| weight[c as usize] == 1 && c != tcol)
        .collect();

    while let Some(c) = stack.pop() {
        if weight[c as usize] != 1 {
            continue;
        }
        let Some(&ri) = col_rows[c as usize].iter().find(|&&i| alive[i as usize]) else {
            continue;
        };
        alive[ri as usize] = false;
        for &(cc, _) in &rows[ri as usize].0 {
            ops.fadd += 1;
            weight[cc as usize] = weight[cc as usize].saturating_sub(1);
            if weight[cc as usize] == 1 && cc != tcol {
                stack.push(cc);
            }
        }
    }

    let mut remap = vec![u32::MAX; ncols];
    let mut next_col = 0u32;
    for c in 0..ncols {
        if (c as u32) != tcol && weight[c] > 0 {
            remap[c] = next_col;
            next_col += 1;
        }
    }
    remap[tcol as usize] = next_col;
    let new_tcol = next_col;
    let new_ncols = (next_col + 1) as usize;

    let mut out = Vec::new();
    for (ri, (terms, rhs)) in rows.iter().enumerate() {
        if alive[ri] {
            let mut mapped: Vec<(u32, u64)> =
                terms.iter().map(|&(c, v)| (remap[c as usize], v)).collect();
            mapped.sort_unstable_by_key(|x| x.0);
            out.push((mapped, *rhs));
        }
    }
    (out, new_ncols, new_tcol)
}

#[inline]
fn sparse_mat_vec(rows: &[SparseRow], x: &[u64], y: &mut [u64], r: u64, ops: &mut OpCount) {
    let neg1 = r - 1;
    for (i, (terms, _)) in rows.iter().enumerate() {
        let mut acc = 0u64;
        for &(c, v) in terms {
            let xv = x[c as usize];
            if xv == 0 {
                continue;
            }
            if v == 1 {
                acc = fadd(r, acc, xv, ops);
            } else if v == neg1 {
                acc = fsub(r, acc, xv, ops);
            } else {
                let prod = fmul(r, v, xv, ops);
                acc = fadd(r, acc, prod, ops);
            }
        }
        y[i] = acc;
    }
}

#[inline]
fn sparse_mat_t_vec(rows: &[SparseRow], y: &[u64], z: &mut [u64], r: u64, ops: &mut OpCount) {
    z.fill(0);
    let neg1 = r - 1;
    for (i, (terms, _)) in rows.iter().enumerate() {
        let yv = y[i];
        if yv == 0 {
            continue;
        }
        for &(c, v) in terms {
            if v == 1 {
                z[c as usize] = fadd(r, z[c as usize], yv, ops);
            } else if v == neg1 {
                z[c as usize] = fsub(r, z[c as usize], yv, ops);
            } else {
                let prod = fmul(r, v, yv, ops);
                z[c as usize] = fadd(r, z[c as usize], prod, ops);
            }
        }
    }
}

#[inline]
fn normal_op_apply(
    rows: &[SparseRow],
    diag: &[u64],
    v: &[u64],
    tmp: &mut [u64],
    out: &mut [u64],
    r: u64,
    ops: &mut OpCount,
) {
    sparse_mat_vec(rows, v, tmp, r, ops);
    for (t, &di) in tmp.iter_mut().zip(diag.iter()) {
        *t = fmul(r, *t, di, ops);
    }
    sparse_mat_t_vec(rows, tmp, out, r, ops);
}

pub fn berlekamp_massey(seq: &[u64], r: u64, ops: &mut OpCount) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_inv = 1u64;

    for n in 0..seq.len() {
        let mut d = seq[n];
        let lim = l.min(c.len() - 1);
        for i in 1..=lim {
            let prod = fmul(r, c[i], seq[n - i], ops);
            d = fadd(r, d, prod, ops);
        }
        if d == 0 {
            m += 1;
            continue;
        }
        let coef = fmul(r, d, b_inv, ops);
        let prev_c = c.clone();
        if c.len() < b.len() + m {
            c.resize(b.len() + m, 0);
        }
        for (i, &bv) in b.iter().enumerate() {
            let term = fmul(r, coef, bv, ops);
            c[i + m] = fsub(r, c[i + m], term, ops);
        }
        if 2 * l <= n {
            l = n + 1 - l;
            b = prev_c;
            b_inv = finv(r, d, ops);
            m = 1;
        } else {
            m += 1;
        }
    }
    c.truncate(l + 1);
    c
}

pub fn sparse_wiedemann_target_coord(
    rows: &[SparseRow],
    ncols: usize,
    tcol: u32,
    r: u64,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> Option<u64> {
    let nr = rows.len();
    if nr < ncols || ncols == 0 {
        return None;
    }
    if !rows
        .iter()
        .any(|(terms, _)| terms.iter().any(|&(c, _)| c == tcol))
    {
        return None;
    }

    let diag: Vec<u64> = (0..nr).map(|_| 1 + rng.gen_range(r - 1)).collect();
    let mut tmp = vec![0u64; nr];
    for i in 0..nr {
        tmp[i] = fmul(r, rows[i].1, diag[i], ops);
    }
    let mut v = vec![0u64; ncols];
    sparse_mat_t_vec(rows, &tmp, &mut v, r, ops);
    if v.iter().all(|&x| x == 0) {
        return None;
    }

    let seq_len = 2 * ncols + 2;
    let mut seq = Vec::with_capacity(seq_len);
    let mut w = vec![0u64; ncols];
    let tc = tcol as usize;

    for _ in 0..seq_len {
        seq.push(v[tc]);
        normal_op_apply(rows, &diag, &v, &mut tmp, &mut w, r, ops);
        std::mem::swap(&mut v, &mut w);
    }

    let c = berlekamp_massey(&seq, r, ops);
    let l = c.len() - 1;
    if l == 0 || c[l] == 0 {
        return None;
    }

    let mut acc = 0u64;
    for j in 0..l {
        let term = fmul(r, c[l - 1 - j], seq[j], ops);
        acc = fadd(r, acc, term, ops);
    }
    let neg_inv_cl = fneg(r, finv(r, c[l], ops), ops);
    Some(fmul(r, acc, neg_inv_cl, ops))
}

pub fn sparse_wiedemann_full_vector(
    rows: &[SparseRow],
    ncols: usize,
    r: u64,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> Option<Vec<u64>> {
    let nr = rows.len();
    if nr < ncols || ncols == 0 {
        return None;
    }
    let diag: Vec<u64> = (0..nr).map(|_| 1 + rng.gen_range(r - 1)).collect();
    let mut tmp = vec![0u64; nr];
    for i in 0..nr {
        tmp[i] = fmul(r, rows[i].1, diag[i], ops);
    }
    let mut bp = vec![0u64; ncols];
    sparse_mat_t_vec(rows, &tmp, &mut bp, r, ops);
    if bp.iter().all(|&x| x == 0) {
        return Some(vec![0u64; ncols]);
    }

    let proj: Vec<u64> = (0..ncols).map(|_| 1 + rng.gen_range(r - 1)).collect();
    let seq_len = 2 * ncols + 2;
    let mut seq = Vec::with_capacity(seq_len);
    let mut v = bp.clone();
    let mut w = vec![0u64; ncols];

    for _ in 0..seq_len {
        let mut s = 0u64;
        for i in 0..ncols {
            let term = fmul(r, proj[i], v[i], ops);
            s = fadd(r, s, term, ops);
        }
        seq.push(s);
        normal_op_apply(rows, &diag, &v, &mut tmp, &mut w, r, ops);
        std::mem::swap(&mut v, &mut w);
    }

    let c = berlekamp_massey(&seq, r, ops);
    let l = c.len() - 1;
    if l == 0 || c[l] == 0 {
        return None;
    }

    let mut acc = vec![0u64; ncols];
    let mut v = bp;
    for j in 0..l {
        let coef = c[l - 1 - j];
        if coef != 0 {
            for i in 0..ncols {
                let term = fmul(r, coef, v[i], ops);
                acc[i] = fadd(r, acc[i], term, ops);
            }
        }
        if j + 1 < l {
            normal_op_apply(rows, &diag, &v, &mut tmp, &mut w, r, ops);
            std::mem::swap(&mut v, &mut w);
        }
    }
    let sc = fneg(r, finv(r, c[l], ops), ops);
    for val in &mut acc {
        *val = fmul(r, *val, sc, ops);
    }

    // Residual check A * acc == rhs (mod r):
    let mut ax = vec![0u64; nr];
    sparse_mat_vec(rows, &acc, &mut ax, r, ops);
    if ax
        .iter()
        .zip(rows.iter())
        .all(|(&lhs, &(_, rhs))| lhs == rhs)
    {
        Some(acc)
    } else {
        None
    }
}

#[allow(clippy::too_many_arguments)]
pub fn reduce_and_solve_mod_r(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    rels: &[ZRelation],
    num_base: usize,
    num_lp: usize,
    mode: LpReduceMode,
    rng: &mut Rng64,
    verify_ops: &mut OpCount,
) -> (Option<u64>, LinalgTelemetry) {
    let mut tel = LinalgTelemetry {
        raw_relations: rels.len(),
        ..LinalgTelemetry::default()
    };

    let (rows, ncols, tcol) = match mode {
        LpReduceMode::SpanningTree => {
            reduce_spanning_tree_mod(rels, num_base, num_lp, r, &mut tel.reduce_ops)
        }
        LpReduceMode::Implicit2Core => {
            reduce_implicit_2core_mod(rels, num_base, num_lp, r, &mut tel.reduce_ops)
        }
        LpReduceMode::BoundedContract { d_cap } => {
            reduce_bounded_contract_mod(rels, num_base, num_lp, r, d_cap, &mut tel.reduce_ops)
        }
    };

    tel.reduced_rows = rows.len();
    tel.reduced_cols = ncols;
    tel.nnz = rows.iter().map(|(t, _)| t.len()).sum();
    tel.max_row_weight = rows.iter().map(|(t, _)| t.len()).max().unwrap_or(0);
    tel.avg_row_weight_x100 = if rows.is_empty() {
        0
    } else {
        ((tel.nnz as u64) * 100) / (rows.len() as u64)
    };

    if rows.len() < ncols || ncols <= 1 {
        return (None, tel);
    }

    for attempt in 0..2 {
        tel.wiedemann_attempts += 1;
        let cand_opt = if attempt == 0 {
            sparse_wiedemann_target_coord(&rows, ncols, tcol, r, rng, &mut tel.wiedemann_ops)
        } else {
            sparse_wiedemann_full_vector(&rows, ncols, r, rng, &mut tel.wiedemann_ops)
                .map(|v| v[tcol as usize])
        };
        if let Some(d_hat) = cand_opt {
            let check = curve.harley_scalar_mul(d1, d_hat, verify_ops);
            if &check == d2 {
                return (Some(d_hat), tel);
            }
        }
    }

    (None, tel)
}

/// Lead R2-L4b: Order-Free HECDLP via Unimodular `Z`-Relation-Lattice Contraction +
/// Multi-Prime CRT Sparse Wiedemann + Euclidean Rational Reconstruction.
///
/// Recovers BOTH `ord(D_1) = r_hat` and `d_hat = log_{D_1}(D_2)` WITHOUT receiving `r` or `#J`.
#[allow(clippy::too_many_arguments)]
pub fn solve_order_free_z_lattice_crt(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    rels: &[ZRelation],
    num_base: usize,
    num_lp: usize,
    rng: &mut Rng64,
    la_ops: &mut OpCount,
    verify_ops: &mut OpCount,
) -> Option<(u64, u64, LinalgTelemetry)> {
    let total_vars = num_base + num_lp;
    let mut hom_rows: Vec<Option<Vec<(usize, i64)>>> = Vec::new();
    let mut gen_decomps: Vec<(Vec<(usize, i64)>, i64)> = Vec::new();

    for rel in rels {
        let mut terms = Vec::with_capacity(rel.base_terms.len() + rel.lp_terms.len());
        for &(c, m) in &rel.base_terms {
            if m != 0 {
                terms.push((c as usize, m));
            }
        }
        for &(lp_id, m) in &rel.lp_terms {
            if m != 0 {
                terms.push((num_base + (lp_id as usize) - 1, m));
            }
        }
        terms.sort_unstable_by_key(|x| x.0);
        if terms.is_empty() {
            continue;
        }
        if rel.t_mult == 0 && rel.rhs_mult == 0 {
            hom_rows.push(Some(terms));
        } else if rel.t_mult == 0 && rel.rhs_mult != 0 {
            gen_decomps.push((terms, rel.rhs_mult));
        }
    }

    if hom_rows.len() < num_base || gen_decomps.is_empty() {
        return None;
    }

    // Build column-occurrence index on homogeneous Z-relations and iteratively peel
    // all weight-1 columns down to the exact homogeneous 2-core:
    let mut col_occ: Vec<Vec<usize>> = vec![Vec::new(); total_vars];
    for (ri, r_opt) in hom_rows.iter().enumerate() {
        if let Some(terms) = r_opt {
            for &(c, _) in terms {
                col_occ[c].push(ri);
                la_ops.fadd += 1;
            }
        }
    }

    loop {
        let mut peeled = false;
        for (c, occ) in col_occ.iter_mut().enumerate() {
            occ.retain(|&ri| {
                hom_rows[ri]
                    .as_ref()
                    .is_some_and(|t| t.binary_search_by_key(&c, |x| x.0).is_ok())
            });
            occ.sort_unstable();
            occ.dedup();
            if occ.len() == 1 {
                let ri = occ[0];
                hom_rows[ri] = None;
                occ.clear();
                la_ops.fadd += 1;
                peeled = true;
            }
        }
        if !peeled {
            break;
        }
    }

    // Select a generator decomposition `sum u_j P_j = [alpha0] D_1` supported inside the 2-core:
    let mut chosen_gen: Option<&(Vec<(usize, i64)>, i64)> = None;
    for gd in &gen_decomps {
        if gd.0.iter().all(|&(c, _)| col_occ[c].len() >= 2) {
            chosen_gen = Some(gd);
            break;
        }
    }
    let (g0_terms, g0_alpha) = chosen_gen.unwrap_or(&gen_decomps[0]);
    if g0_terms.iter().any(|&(c, _)| col_occ[c].is_empty()) {
        return None;
    }

    let mut u_vec = vec![0i64; total_vars];
    for &(c, m) in g0_terms {
        u_vec[c] = m;
    }
    let alpha0 = *g0_alpha;

    // Markowitz minimum-degree unimodular `+-1` contraction over Z (with gentle heavy-row
    // thinning when excess rows exceed +22 so column degrees stay sparse down to <= 10 cols):
    let mut tried_piv = vec![false; total_vars];
    loop {
        for (c, occ) in col_occ.iter_mut().enumerate() {
            occ.retain(|&ri| {
                hom_rows[ri]
                    .as_ref()
                    .is_some_and(|t| t.binary_search_by_key(&c, |x| x.0).is_ok())
            });
            occ.sort_unstable();
            occ.dedup();
        }

        // Peel any newly exposed weight-1 column where u_vec[c] == 0:
        let mut peeled_one = false;
        for (c, occ) in col_occ.iter_mut().enumerate() {
            if occ.len() == 1 && u_vec[c] == 0 {
                let ri = occ[0];
                hom_rows[ri] = None;
                occ.clear();
                la_ops.fadd += 1;
                peeled_one = true;
            }
        }
        if peeled_one {
            continue;
        }

        let live_cols = col_occ.iter().filter(|occ| !occ.is_empty()).count();
        let live_rows = hom_rows.iter().filter(|r| r.is_some()).count();
        if live_cols <= 8 {
            break;
        }

        // If excess rows > 22, prune the single heaviest row whose columns all have weight >= 4:
        if live_rows > live_cols + 22 {
            let mut drop_ri: Option<(usize, usize)> = None;
            for (ri, r_opt) in hom_rows.iter().enumerate() {
                let Some(terms) = r_opt else {
                    continue;
                };
                if terms.len() >= 9 && terms.iter().all(|&(c, _)| col_occ[c].len() >= 4) {
                    let score = terms.len();
                    if drop_ri.is_none_or(|(_, best_s)| score > best_s) {
                        drop_ri = Some((ri, score));
                    }
                }
            }
            if let Some((ri, _)) = drop_ri {
                hom_rows[ri] = None;
                continue;
            }
        }

        // Pick minimum-Markowitz-score `(deg - 1) * (row_len - 1)` `+-1` pivot:
        let mut best_piv: Option<(usize, usize, i64, usize)> = None;
        for (c, occ) in col_occ.iter().enumerate() {
            let deg = occ.len();
            if tried_piv[c] || !(2..=20).contains(&deg) {
                continue;
            }
            for &ri in occ {
                let Some(terms) = hom_rows[ri].as_ref() else {
                    continue;
                };
                if terms.len() > 12 || terms.iter().any(|&(_, m)| m.abs() > 8) {
                    continue;
                }
                let Ok(pos) = terms.binary_search_by_key(&c, |x| x.0) else {
                    continue;
                };
                let m = terms[pos].1;
                if m == 1 || m == -1 {
                    let score = (deg - 1) * terms.len().saturating_sub(1);
                    if best_piv.is_none_or(|(_, _, _, best_s)| score < best_s) {
                        best_piv = Some((c, ri, m, score));
                    }
                }
            }
            if best_piv.is_some_and(|(_, _, _, s)| s <= 2) {
                break;
            }
        }

        let Some((piv_c, piv_ri, piv_sign, _)) = best_piv else {
            break;
        };

        let piv_row = hom_rows[piv_ri].clone().unwrap();
        let inc = col_occ[piv_c].clone();

        // Simulate merged rows to enforce entry/weight cap:
        let mut new_inc_rows: Vec<(usize, Vec<(usize, i64)>)> = Vec::with_capacity(inc.len());
        let mut safe = true;
        for &ri in &inc {
            if ri == piv_ri {
                continue;
            }
            let Some(terms) = hom_rows[ri].as_ref() else {
                continue;
            };
            let Ok(pos) = terms.binary_search_by_key(&piv_c, |x| x.0) else {
                continue;
            };
            let coef = terms[pos].1;
            let scale_piv = -piv_sign * coef;
            let mut merged: Vec<(usize, i64)> = Vec::with_capacity(terms.len() + piv_row.len());
            let (mut i, mut j) = (0usize, 0usize);
            while i < terms.len() && j < piv_row.len() {
                if terms[i].0 == piv_c {
                    i += 1;
                    continue;
                }
                if piv_row[j].0 == piv_c {
                    j += 1;
                    continue;
                }
                match terms[i].0.cmp(&piv_row[j].0) {
                    std::cmp::Ordering::Less => {
                        merged.push(terms[i]);
                        i += 1;
                    }
                    std::cmp::Ordering::Greater => {
                        let v = (scale_piv as i128) * (piv_row[j].1 as i128);
                        if v.abs() > 48 {
                            safe = false;
                            break;
                        }
                        if v != 0 {
                            merged.push((piv_row[j].0, v as i64));
                        }
                        j += 1;
                    }
                    std::cmp::Ordering::Equal => {
                        let v = (terms[i].1 as i128) + (scale_piv as i128) * (piv_row[j].1 as i128);
                        if v.abs() > 48 {
                            safe = false;
                            break;
                        }
                        if v != 0 {
                            merged.push((terms[i].0, v as i64));
                        }
                        i += 1;
                        j += 1;
                    }
                }
            }
            if !safe {
                break;
            }
            while i < terms.len() {
                if terms[i].0 != piv_c {
                    merged.push(terms[i]);
                }
                i += 1;
            }
            while j < piv_row.len() {
                if piv_row[j].0 != piv_c {
                    let v = (scale_piv as i128) * (piv_row[j].1 as i128);
                    if v.abs() > 48 {
                        safe = false;
                        break;
                    }
                    if v != 0 {
                        merged.push((piv_row[j].0, v as i64));
                    }
                }
                j += 1;
            }
            if !safe || merged.len() > 16 {
                safe = false;
                break;
            }
            new_inc_rows.push((ri, merged));
        }

        if !safe {
            tried_piv[piv_c] = true;
            continue;
        }

        let u_piv = u_vec[piv_c];
        if u_piv != 0 {
            let u_fit = piv_row.iter().all(|&(j, pm)| {
                j == piv_c
                    || ((u_vec[j] as i128) - (piv_sign as i128) * (u_piv as i128) * (pm as i128))
                        .abs()
                        <= 1_000_000
            });
            if !u_fit {
                tried_piv[piv_c] = true;
                continue;
            }
        }

        // Commit unimodular Z-elimination of `piv_c`:
        hom_rows[piv_ri] = None;
        if u_piv != 0 {
            u_vec[piv_c] = 0;
            for &(j, pm) in &piv_row {
                if j != piv_c {
                    u_vec[j] -= piv_sign * u_piv * pm;
                    la_ops.fmul += 1;
                    la_ops.fadd += 1;
                }
            }
        }
        for (ri, merged) in new_inc_rows {
            la_ops.fmul += merged.len() as u64;
            la_ops.fadd += merged.len() as u64;
            if merged.is_empty() {
                hom_rows[ri] = None;
            } else {
                for &(mc, _) in &merged {
                    if !col_occ[mc].contains(&ri) {
                        col_occ[mc].push(ri);
                    }
                }
                hom_rows[ri] = Some(merged);
            }
        }
        col_occ[piv_c].clear();
        tried_piv[piv_c] = true;
    }

    // Densely reindex surviving columns in the contracted Z-relation lattice:
    let mut col_map = vec![usize::MAX; total_vars];
    let mut nc = 0usize;
    for terms in hom_rows.iter().flatten() {
        for &(c, _) in terms {
            if col_map[c] == usize::MAX {
                col_map[c] = nc;
                nc += 1;
            }
        }
    }
    if nc == 0
        || u_vec
            .iter()
            .enumerate()
            .any(|(c, &v)| v != 0 && col_map[c] == usize::MAX)
    {
        return None;
    }

    let core_rows: Vec<Vec<(usize, i64)>> = hom_rows
        .into_iter()
        .flatten()
        .map(|terms| terms.into_iter().map(|(c, m)| (col_map[c], m)).collect())
        .collect();
    if core_rows.len() < nc {
        return None;
    }

    let mut u_core = vec![0i64; nc];
    for (c, &v) in u_vec.iter().enumerate() {
        if v != 0 {
            u_core[col_map[c]] = v;
        }
    }

    // 14 deterministic 30-bit CRT primes (`prod ~ 2^418.6 < U512::MAX`, `DEN_BOUND = 2^204`):
    let crt_primes = deterministic_30bit_crt_primes(14);
    let den_bound = U512::pow2(204);
    let alpha_abs = alpha0.unsigned_abs();

    // Project `core_rows` onto random `nc x nc` sparse integer systems `B^{(s)}`,
    // solve `(B^{(s)})^T * eta = u_core` via Multi-Prime CRT Sparse Wiedemann, and take
    // GCD of their `U512` LCM denominators across projections to isolate `ord(D_1)`!
    let mut order_gcd = U512::ZERO;
    for proj_idx in 0..8usize {
        let mut perm: Vec<usize> = (0..core_rows.len()).collect();
        for i in 0..nc {
            let j = i + (rng.gen_range((core_rows.len() - i) as u64) as usize);
            perm.swap(i, j);
        }

        let extra_mix = if proj_idx < 2 { 1usize } else { 2usize };
        let mut b_sq: Vec<Vec<(usize, i64)>> = vec![Vec::new(); nc];
        for (k, b_row) in b_sq.iter_mut().enumerate() {
            let mut acc = vec![0i64; nc];
            for &(c, m) in &core_rows[perm[k]] {
                acc[c] += m;
            }
            for _ in 0..extra_mix {
                let ri = rng.gen_range(core_rows.len() as u64) as usize;
                let sgn = if (rng.next_u64() & 1) == 0 {
                    1i64
                } else {
                    -1i64
                };
                for &(c, m) in &core_rows[ri] {
                    acc[c] += sgn * m;
                    la_ops.fadd += 1;
                }
            }
            for (c, &v) in acc.iter().enumerate() {
                if v != 0 {
                    b_row.push((c, v));
                }
            }
        }

        let mut per_prime_sols: Vec<Vec<u64>> = Vec::with_capacity(crt_primes.len());
        let mut all_primes_ok = true;
        for &qp in &crt_primes {
            let mut bt_rows: Vec<SparseRow> = (0..nc)
                .map(|i| (Vec::new(), i64_mod_r(u_core[i], qp)))
                .collect();
            for (row_j, terms) in b_sq.iter().enumerate() {
                for &(col_i, val) in terms {
                    let vm = i64_mod_r(val, qp);
                    if vm != 0 {
                        bt_rows[col_i].0.push((row_j as u32, vm));
                    }
                }
            }
            for (t, _) in &mut bt_rows {
                t.sort_unstable_by_key(|x| x.0);
            }
            if let Some(sol) = sparse_wiedemann_full_vector(&bt_rows, nc, qp, rng, la_ops) {
                per_prime_sols.push(sol);
            } else {
                all_primes_ok = false;
                break;
            }
        }
        if !all_primes_ok {
            continue;
        }

        let mut lcm_den = U512::ONE;
        let mut recon_ok = true;
        for coord in 0..nc {
            let residues: Vec<u64> = per_prime_sols.iter().map(|sol| sol[coord]).collect();
            let Some((_, _, den)) =
                crt_and_rational_reconstruct_u512(&residues, &crt_primes, &den_bound, la_ops)
            else {
                recon_ok = false;
                break;
            };
            let g = gcd_u512(lcm_den, den);
            let (den_div_g, _) = den.div_rem(&g);
            let Some(next_lcm) = lcm_den.mul_checked(&den_div_g) else {
                recon_ok = false;
                break;
            };
            lcm_den = next_lcm;
            if lcm_den > den_bound {
                recon_ok = false;
                break;
            }
        }
        if !recon_ok || lcm_den <= U512::ONE {
            continue;
        }

        let Some(cand_mult) = lcm_den.mul_u64_checked(alpha_abs) else {
            continue;
        };
        order_gcd = if order_gcd.is_zero() {
            cand_mult
        } else {
            gcd_u512(order_gcd, cand_mult)
        };
        if let Some(n_try) = order_gcd.to_u64_opt() {
            if (2..100_000_000).contains(&n_try)
                && curve.harley_scalar_mul(d1, n_try, verify_ops).is_identity()
            {
                break;
            }
        }
    }

    let mut r_hat = order_gcd.to_u64_opt()?;
    if r_hat <= 1 || !curve.harley_scalar_mul(d1, r_hat, verify_ops).is_identity() {
        return None;
    }

    // Strip any spurious prime factors of `r_hat` to certify exact prime order `ord(D_1)`:
    for pf in prime_factors_desc(r_hat) {
        while r_hat.is_multiple_of(pf) {
            let reduced = r_hat / pf;
            if reduced > 1
                && curve
                    .harley_scalar_mul(d1, reduced, verify_ops)
                    .is_identity()
            {
                r_hat = reduced;
            } else {
                break;
            }
        }
    }

    // Final stage: solve the collected Z-relations modulo certified `r_hat` via BoundedContract(3) Wiedemann!
    let (d_opt, mut tel) = reduce_and_solve_mod_r(
        curve,
        d1,
        d2,
        r_hat,
        rels,
        num_base,
        num_lp,
        LpReduceMode::BoundedContract { d_cap: 3 },
        rng,
        verify_ops,
    );
    *la_ops += tel.reduce_ops + tel.wiedemann_ops;
    tel.reduce_ops = OpCount::ZERO;
    tel.wiedemann_ops = *la_ops;
    d_opt.map(|d_hat| (d_hat, r_hat, tel))
}

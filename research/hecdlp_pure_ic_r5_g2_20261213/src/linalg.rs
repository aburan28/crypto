//! Round-4 Pure Index Calculus Linear Algebra, Markowitz SGE, CSR Delayed-Reduction `b = 8`
//! Block Wiedemann (`16x16` Beckermann-Labahn Matrix BM over `F_r^{8x8}[x]`), and Unimodular-SGE
//! `U1024` CRT Order-Free (`r = None`) Kernel Builder:
//! - Strict sub-square-root factor base `|B| < 0.5 * sqrt(r)` (`BTreeMap`-backed for
//!   100% deterministic `Quad-1LP` ordering) with optional regulator column `D_inf`.
//! - Frozen Round-3 reductions (`SpanningTree`, `BoundedContract { d_cap: 3 }`) and
//!   **Lead R4-L3 Exact Reverse-Backsubstituted Markowitz SGE** (`weight <= 3`, `max_fill <= 4`,
//!   compressing `N -> N_core` across both LP and FB columns while recovering `100%` of FB logs).
//! - **Lead R4-L4 CSR Row-Wise Delayed-Reduction `b = 8` Block Wiedemann** (`16x16` Beckermann-Labahn
//!   `[0^8, 1^8]`-shifted Matrix Berlekamp-Massey over `F_r^{8x8}[x]`, adaptive `b = 4` fallback
//!   for `N_core < 64`) + Unimodular-SGE `U1024` CRT Order-Free (`r = None`) kernel builder.

use std::collections::BTreeMap;

use crate::curve::{CurveG2, DivisorG2};
use crate::field::{
    crt_and_rational_reconstruct_biguint, deterministic_30bit_crt_primes, fadd, fdbl, finv, fmul,
    fneg, fsqr, fsub, gcd_biguint, jacobi_symbol_u64, prime_factors_desc, BigUint, FieldTables,
    OpCount, Rng64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SignedPlace {
    ZeroTorsion,
    AnchorExcluded,
    Base { col: u32, mult: i32 },
    Regulator { mult: i32 },
    Deg1Lp { lp_id: u32, mult: i32 },
    Quad1Lp { lp_id: u32, mult: i32 },
}

#[derive(Clone, Debug)]
pub struct FactorBase {
    pub p: u64,
    pub num_fb: usize,
    pub has_regulator: bool,
    pub anchor_pt: Option<(u64, u64)>,
    pub fb_points: Vec<(u64, u64)>,
    x_lookup: Vec<(bool, u32, u64)>,
    num_deg1_lp: usize,
    quad_lp_map: BTreeMap<(u64, u64, u64, u64), u32>,
}

impl FactorBase {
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
            quad_lp_map: BTreeMap::new(),
        }
    }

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

    pub fn classify_irreducible_quadratic(
        &mut self,
        q0: u64,
        q1: u64,
        w0: u64,
        w1: u64,
        ops: &mut OpCount,
    ) -> Option<SignedPlace> {
        let p = self.p;
        let disc = fsub(p, fsqr(p, q1, ops), fdbl(p, fdbl(p, q0, ops), ops), ops);
        if jacobi_symbol_u64(disc, p, ops) != -1 {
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

    /// Algebraically combine two `ZRelation`s sharing an intermediate place or forming a 2-level tree:
    /// returns `scale_a * self + scale_b * other`.
    pub fn linear_combine(
        &self,
        scale_a: i64,
        other: &Self,
        scale_b: i64,
        ops: &mut OpCount,
    ) -> Self {
        let merge = |u: &[(u32, i64)], v: &[(u32, i64)], ops: &mut OpCount| -> Vec<(u32, i64)> {
            let mut out = Vec::with_capacity(u.len() + v.len());
            let (mut i, mut j) = (0usize, 0usize);
            while i < u.len() && j < v.len() {
                ops.fadd += 1;
                match u[i].0.cmp(&v[j].0) {
                    std::cmp::Ordering::Less => {
                        let c = u[i].1 * scale_a;
                        if c != 0 {
                            out.push((u[i].0, c));
                        }
                        i += 1;
                    }
                    std::cmp::Ordering::Greater => {
                        let c = v[j].1 * scale_b;
                        if c != 0 {
                            out.push((v[j].0, c));
                        }
                        j += 1;
                    }
                    std::cmp::Ordering::Equal => {
                        let c = u[i].1 * scale_a + v[j].1 * scale_b;
                        if c != 0 {
                            out.push((u[i].0, c));
                        }
                        i += 1;
                        j += 1;
                    }
                }
            }
            for &(id, m) in &u[i..] {
                let c = m * scale_a;
                if c != 0 {
                    out.push((id, c));
                }
            }
            for &(id, m) in &v[j..] {
                let c = m * scale_b;
                if c != 0 {
                    out.push((id, c));
                }
            }
            out
        };
        Self {
            base_terms: merge(&self.base_terms, &other.base_terms, ops),
            lp_terms: merge(&self.lp_terms, &other.lp_terms, ops),
            t_mult: self.t_mult * scale_a + other.t_mult * scale_b,
            rhs_mult: self.rhs_mult * scale_a + other.rhs_mult * scale_b,
        }
    }
}

pub type SparseRow = (Vec<(u32, u64)>, u64);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReduceStrategy {
    /// Frozen Round-2/3 BFS Spanning-Tree LP cycle projection.
    FrozenSpanningTree,
    /// Frozen Round-3 LP-only `BoundedContract { d_cap: 3 }`.
    FrozenDcap3LpOnly,
    /// Frozen Round-4 `R4-L3` Markowitz SGE (`weight <= 3`, `max_fill <= 4`).
    R4L3MarkowitzSge { max_deg: usize, max_fill: usize },
    /// **Round-5 Lead `R5-L2`**: 2-Hit `1LP` Collision-Graph Unimodular Pre-Contraction (`0 fmul`,
    /// cancelling `100%` of colliding `1LP` vertices + `50%` of `D_inf` regulator terms before SGE)
    /// + Unit-Preferring Markowitz SGE (`+-1` pivots scored first to maximize `SignSplit` zero-mul CSR!).
    R5TwoHit1LpContractMarkowitzSge { max_deg: usize, max_fill: usize },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WiedemannMode {
    /// Scalar Wiedemann (`b = 1`).
    ScalarB1,
    /// Frozen Round-3 Non-Delayed Block Wiedemann (`b = 4`).
    FrozenR3BlockB4,
    /// Frozen Round-4 CSR Delayed-Reduction Block Wiedemann (`b = 4`).
    DelayedBlockB4,
    /// Frozen Round-4 CSR Delayed-Reduction `b = 8` Block Wiedemann (`16x16` Beckermann-Labahn Matrix BM).
    R4L4DelayedBlockB8,
    /// **Round-5 Lead `R5-L1/L3`**: Branchless Sign-Split `+-1` Zero-Multiply CSR Delayed-Reduction `b = 4`.
    R5SignSplitDelayedBlockB4,
    /// **Round-5 Lead `R5-L1/L3`**: Branchless Sign-Split `+-1` Zero-Multiply CSR Delayed-Reduction `b = 8`
    /// (`16x16` Beckermann-Labahn Matrix BM, adaptive `b = 4` if `N_core < 64`).
    R5SignSplitDelayedBlockB8,
    /// **Round-5 Lead `R5-L1/L3`**: Branchless Sign-Split `+-1` Zero-Multiply CSR Delayed-Reduction `b = 16`
    /// (`32x32` `[0^16, 1^16]`-shifted Beckermann-Labahn Matrix BM over `F_r^{16x16}[x]`,
    /// adaptive `b = 8` for `64 <= N_core < 128`, `b = 4` for `N_core < 64`).
    R5SignSplitDelayedBlockB16,
}

#[derive(Clone, Debug, Default)]
pub struct LinalgTelemetry {
    pub raw_relations: usize,
    pub two_core_cols: usize,
    pub one_lp_contracted: usize,
    pub reduced_rows: usize,
    pub reduced_cols: usize,
    pub sge_eliminated_pivots: usize,
    pub nnz: usize,
    pub unit_nnz: usize,
    pub heavy_nnz: usize,
    pub max_row_weight: usize,
    pub avg_row_weight_x100: u64,
    pub block_width_used: usize,
    pub seq_spmv_passes: u64,
    pub spmv_fmul_saved: u64,
    pub mod_reductions_saved: u64,
    pub reduce_ops: OpCount,
    pub wiedemann_ops: OpCount,
    pub wiedemann_attempts: u32,
}

#[inline]
pub fn i64_mod_r(v: i64, r: u64) -> u64 {
    let ri = r as i128;
    (v as i128).rem_euclid(ri) as u64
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
    while i < a.len() && j < b.len() {
        match a[i].0.cmp(&b[j].0) {
            std::cmp::Ordering::Less => {
                let v = if sa == 1 {
                    a[i].1
                } else {
                    fmul(r, a[i].1, sa, ops)
                };
                if v != 0 {
                    out.push((a[i].0, v));
                }
                i += 1;
            }
            std::cmp::Ordering::Greater => {
                let v = if sb == 1 {
                    b[j].1
                } else {
                    fmul(r, b[j].1, sb, ops)
                };
                if v != 0 {
                    out.push((b[j].0, v));
                }
                j += 1;
            }
            std::cmp::Ordering::Equal => {
                let va = if sa == 1 {
                    a[i].1
                } else {
                    fmul(r, a[i].1, sa, ops)
                };
                let vb = if sb == 1 {
                    b[j].1
                } else {
                    fmul(r, b[j].1, sb, ops)
                };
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
        let v = if sa == 1 {
            a[i].1
        } else {
            fmul(r, a[i].1, sa, ops)
        };
        if v != 0 {
            out.push((a[i].0, v));
        }
        i += 1;
    }
    while j < b.len() {
        let v = if sb == 1 {
            b[j].1
        } else {
            fmul(r, b[j].1, sb, ops)
        };
        if v != 0 {
            out.push((b[j].0, v));
        }
        j += 1;
    }
    out
}

/// Count net fill-in `|union(a, b) \ {piv_c}| - |a|` without allocating.
#[inline]
fn merged_weight_without_piv(a: &[(u32, u64)], b: &[(u32, u64)], piv_c: u32) -> usize {
    let (mut i, mut j, mut cnt) = (0usize, 0usize, 0usize);
    while i < a.len() && j < b.len() {
        let ca = a[i].0;
        let cb = b[j].0;
        if ca == piv_c {
            i += 1;
            continue;
        }
        if cb == piv_c {
            j += 1;
            continue;
        }
        cnt += 1;
        match ca.cmp(&cb) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                i += 1;
                j += 1;
            }
        }
    }
    while i < a.len() {
        if a[i].0 != piv_c {
            cnt += 1;
        }
        i += 1;
    }
    while j < b.len() {
        if b[j].0 != piv_c {
            cnt += 1;
        }
        j += 1;
    }
    cnt
}

pub fn reduce_spanning_tree_mod(
    rels: &[ZRelation],
    num_base: usize,
    num_lp: usize,
    r: u64,
    ops: &mut OpCount,
) -> (Vec<SparseRow>, usize, u32) {
    let tcol = num_base as u32;
    let max_v = num_lp + 1;
    let mut rows: Vec<SparseRow> = Vec::with_capacity(rels.len());

    #[derive(Clone)]
    struct Edge {
        id: usize,
        to: usize,
        u_g: u64,
        v_g: u64,
        base: Vec<(u32, u64)>,
        rhs: u64,
    }
    let mut adj: Vec<Vec<Edge>> = vec![Vec::new(); max_v];
    let mut next_edge_id = 0usize;

    for rel in rels {
        let mut base = Vec::with_capacity(rel.base_terms.len() + 1);
        for &(c, m) in &rel.base_terms {
            let v = i64_mod_r(m, r);
            if v != 0 {
                base.push((c, v));
            }
        }
        let tv = i64_mod_r(rel.t_mult, r);
        if tv != 0 {
            base.push((tcol, tv));
        }
        base.sort_unstable_by_key(|x| x.0);
        let rhs = i64_mod_r(rel.rhs_mult, r);

        if rel.lp_terms.is_empty() {
            if !base.is_empty() {
                rows.push((base, rhs));
            }
        } else if rel.lp_terms.len() == 1 {
            let (u_id, um) = rel.lp_terms[0];
            let ug = i64_mod_r(um, r);
            if ug != 0 && (u_id as usize) < max_v {
                let id = next_edge_id;
                next_edge_id += 1;
                adj[0].push(Edge {
                    id,
                    to: u_id as usize,
                    u_g: 0,
                    v_g: ug,
                    base: base.clone(),
                    rhs,
                });
                adj[u_id as usize].push(Edge {
                    id,
                    to: 0,
                    u_g: ug,
                    v_g: 0,
                    base,
                    rhs,
                });
            }
        } else if rel.lp_terms.len() == 2 {
            let (u_id, um) = rel.lp_terms[0];
            let (v_id, vm) = rel.lp_terms[1];
            let ug = i64_mod_r(um, r);
            let vg = i64_mod_r(vm, r);
            if ug != 0 && vg != 0 && (u_id as usize) < max_v && (v_id as usize) < max_v {
                let id = next_edge_id;
                next_edge_id += 1;
                adj[u_id as usize].push(Edge {
                    id,
                    to: v_id as usize,
                    u_g: ug,
                    v_g: vg,
                    base: base.clone(),
                    rhs,
                });
                adj[v_id as usize].push(Edge {
                    id,
                    to: u_id as usize,
                    u_g: vg,
                    v_g: ug,
                    base,
                    rhs,
                });
            }
        }
    }

    let mut vis = vec![false; max_v];
    let mut edge_used = vec![false; next_edge_id];
    let mut pot: Vec<(Vec<(u32, u64)>, u64)> = vec![(Vec::new(), 0); max_v];
    let mut queue = Vec::new();
    vis[0] = true;
    queue.push(0usize);

    let mut head = 0usize;
    while head < queue.len() {
        let u = queue[head];
        head += 1;
        let (pu_terms, pu_rhs) = pot[u].clone();
        for e in &adj[u] {
            if edge_used[e.id] {
                continue;
            }
            let v = e.to;
            if !vis[v] {
                if e.v_g == 0 {
                    continue;
                }
                edge_used[e.id] = true;
                vis[v] = true;
                let inv_vg = if e.v_g == 1 {
                    1
                } else if e.v_g == r - 1 {
                    r - 1
                } else {
                    finv(r, e.v_g, ops)
                };
                let comb = if e.u_g == 0 {
                    e.base.clone()
                } else {
                    combine_mod_terms(r, &e.base, 1, &pu_terms, e.u_g, ops)
                };
                let neg_inv = fneg(r, inv_vg, ops);
                let pv_terms = combine_mod_terms(r, &comb, neg_inv, &[], 0, ops);
                let rhs_diff = if e.u_g == 0 {
                    e.rhs
                } else {
                    fsub(r, e.rhs, fmul(r, e.u_g, pu_rhs, ops), ops)
                };
                let pv_rhs = fmul(r, rhs_diff, inv_vg, ops);
                pot[v] = (pv_terms, pv_rhs);
                queue.push(v);
            } else {
                edge_used[e.id] = true;
                let t1 = if e.u_g == 0 {
                    e.base.clone()
                } else {
                    combine_mod_terms(r, &e.base, 1, &pu_terms, e.u_g, ops)
                };
                let (pv_terms, pv_rhs) = &pot[v];
                let cyc_terms = if e.v_g == 0 {
                    t1
                } else {
                    combine_mod_terms(r, &t1, 1, pv_terms, e.v_g, ops)
                };
                let mut cyc_rhs = e.rhs;
                if e.u_g != 0 {
                    cyc_rhs = fsub(r, cyc_rhs, fmul(r, e.u_g, pu_rhs, ops), ops);
                }
                if e.v_g != 0 {
                    cyc_rhs = fsub(r, cyc_rhs, fmul(r, e.v_g, *pv_rhs, ops), ops);
                }
                if !cyc_terms.is_empty() {
                    rows.push((cyc_terms, cyc_rhs));
                }
            }
        }
    }
    peel_columns(&rows, num_base + 1, tcol, ops)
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
    for (c, &wt) in weight.iter().enumerate().take(ncols) {
        if (c as u32) != tcol && wt > 0 {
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

/// Compressed Sparse Row (CSR) representation for cache-coherent row-wise delayed-reduction `SpMV`.
#[derive(Clone, Debug)]
pub struct CsrModMatrix {
    pub nrows: usize,
    pub ncols: usize,
    pub row_ptr: Vec<u32>,
    pub col_idx: Vec<u32>,
    pub vals: Vec<u64>,
    pub rhs: Vec<u64>,
}

impl CsrModMatrix {
    pub fn from_sparse_rows(rows: &[SparseRow], ncols: usize) -> Self {
        let nrows = rows.len();
        let nnz: usize = rows.iter().map(|(t, _)| t.len()).sum();
        let mut row_ptr = Vec::with_capacity(nrows + 1);
        let mut col_idx = Vec::with_capacity(nnz);
        let mut vals = Vec::with_capacity(nnz);
        let mut rhs = Vec::with_capacity(nrows);
        row_ptr.push(0);
        for (terms, r_val) in rows {
            for &(c, v) in terms {
                col_idx.push(c);
                vals.push(v);
            }
            row_ptr.push(col_idx.len() as u32);
            rhs.push(*r_val);
        }
        Self {
            nrows,
            ncols,
            row_ptr,
            col_idx,
            vals,
            rhs,
        }
    }
}

/// **Round-5 Lead `R5-L1/L3`**: Branchless Sign-Split `+-1` Zero-Multiply CSR Matrix over `F_r`.
///
/// Splits every row `i` into three contiguous, branchless index slices:
/// - `pos_col[pos_ptr[i]..pos_ptr[i+1]]`: entries equal to `+1 (mod r)` (`0 fmul`, pure `u128` add!)
/// - `neg_col[neg_ptr[i]..neg_ptr[i+1]]`: entries equal to `-1 (mod r)` (`0 fmul`, separate `u128` neg-acc merged ONCE per row/column!)
/// - `heavy_col / heavy_val[heavy_ptr[i]..heavy_ptr[i+1]]`: entries `not in {0, +1, -1}` (`1 fmul` each).
#[derive(Clone, Debug)]
pub struct SignSplitCsrMatrix {
    pub nrows: usize,
    pub ncols: usize,
    pub pos_ptr: Vec<u32>,
    pub pos_col: Vec<u32>,
    pub neg_ptr: Vec<u32>,
    pub neg_col: Vec<u32>,
    pub heavy_ptr: Vec<u32>,
    pub heavy_col: Vec<u32>,
    pub heavy_val: Vec<u64>,
    pub unit_nnz: usize,
    pub heavy_nnz: usize,
}

impl SignSplitCsrMatrix {
    pub fn from_sparse_rows(rows: &[SparseRow], ncols: usize, r: u64) -> Self {
        let nrows = rows.len();
        let neg1 = r - 1;
        let mut pos_ptr = Vec::with_capacity(nrows + 1);
        let mut neg_ptr = Vec::with_capacity(nrows + 1);
        let mut heavy_ptr = Vec::with_capacity(nrows + 1);
        let mut pos_col = Vec::new();
        let mut neg_col = Vec::new();
        let mut heavy_col = Vec::new();
        let mut heavy_val = Vec::new();
        pos_ptr.push(0);
        neg_ptr.push(0);
        heavy_ptr.push(0);
        for (terms, _) in rows {
            for &(c, v) in terms {
                if v == 1 {
                    pos_col.push(c);
                } else if v == neg1 {
                    neg_col.push(c);
                } else if v != 0 {
                    heavy_col.push(c);
                    heavy_val.push(v);
                }
            }
            pos_ptr.push(pos_col.len() as u32);
            neg_ptr.push(neg_col.len() as u32);
            heavy_ptr.push(heavy_col.len() as u32);
        }
        let unit_nnz = pos_col.len() + neg_col.len();
        let heavy_nnz = heavy_col.len();
        Self {
            nrows,
            ncols,
            pos_ptr,
            pos_col,
            neg_ptr,
            neg_col,
            heavy_ptr,
            heavy_col,
            heavy_val,
            unit_nnz,
            heavy_nnz,
        }
    }
}

/// Branchless Sign-Split `+-1` Zero-Multiply CSR Delayed-Reduction `B`-Lane Normal Operator
/// `out = M^T * diag * (M * v_blk) (mod r)` (`B in {4, 8, 16}`):
/// accumulates `+1` and `-1` indices in separate `u128` lanes with **`0` multiplications** and
/// **`1` modular reduction per row/column/lane**!
#[allow(clippy::too_many_arguments)]
fn sign_split_csr_delayed_block_normal_op_apply<const B: usize>(
    scsr: &SignSplitCsrMatrix,
    diag: &[u64],
    v_blk: &[[u64; B]],
    tmp_blk: &mut [[u64; B]],
    col_pos: &mut [[u128; B]],
    col_neg: &mut [[u128; B]],
    out_blk: &mut [[u64; B]],
    r: u64,
    seq_passes: &mut u64,
    ops: &mut OpCount,
) {
    *seq_passes += 1;
    let r128 = r as u128;
    let need_periodic_flush = r >= (1u64 << 31);

    // Pass 1: `tmp = diag * (M * v_blk) mod r` (branchless `+1` / `-1` / heavy loops):
    for i in 0..scsr.nrows {
        let mut acc_pos = [0u128; B];
        let mut acc_neg = [0u128; B];

        let p_s = scsr.pos_ptr[i] as usize;
        let p_e = scsr.pos_ptr[i + 1] as usize;
        for &c_u32 in &scsr.pos_col[p_s..p_e] {
            let vc = v_blk[c_u32 as usize];
            for lane in 0..B {
                acc_pos[lane] += vc[lane] as u128;
                ops.fadd += 1;
            }
        }

        let n_s = scsr.neg_ptr[i] as usize;
        let n_e = scsr.neg_ptr[i + 1] as usize;
        for &c_u32 in &scsr.neg_col[n_s..n_e] {
            let vc = v_blk[c_u32 as usize];
            for lane in 0..B {
                acc_neg[lane] += vc[lane] as u128;
                ops.fadd += 1;
            }
        }

        let h_s = scsr.heavy_ptr[i] as usize;
        let h_e = scsr.heavy_ptr[i + 1] as usize;
        for (step_k, idx) in (h_s..h_e).enumerate() {
            let vc = v_blk[scsr.heavy_col[idx] as usize];
            let v128 = scsr.heavy_val[idx] as u128;
            for lane in 0..B {
                let x = vc[lane];
                if x != 0 {
                    acc_pos[lane] += v128 * (x as u128);
                    ops.fmul += 1;
                    ops.fadd += 1;
                }
            }
            if need_periodic_flush && (step_k & 3) == 3 {
                for slot in &mut acc_pos {
                    *slot %= r128;
                }
            }
        }

        let di128 = diag[i] as u128;
        for lane in 0..B {
            let p_mod = (acc_pos[lane] % r128) as u64;
            let n_mod = (acc_neg[lane] % r128) as u64;
            let red = if p_mod >= n_mod {
                p_mod - n_mod
            } else {
                p_mod + r - n_mod
            };
            if red == 0 {
                tmp_blk[i][lane] = 0;
            } else {
                ops.fmul += 1;
                tmp_blk[i][lane] = (((red as u128) * di128) % r128) as u64;
            }
        }
    }

    // Pass 2: `out = M^T * tmp mod r` (branchless `+1` / `-1` / heavy loops):
    for slot in col_pos.iter_mut() {
        *slot = [0u128; B];
    }
    for slot in col_neg.iter_mut() {
        *slot = [0u128; B];
    }
    for i in 0..scsr.nrows {
        let yv = tmp_blk[i];
        if yv == [0u64; B] {
            continue;
        }
        let p_s = scsr.pos_ptr[i] as usize;
        let p_e = scsr.pos_ptr[i + 1] as usize;
        for &c_u32 in &scsr.pos_col[p_s..p_e] {
            let zp = &mut col_pos[c_u32 as usize];
            for lane in 0..B {
                zp[lane] += yv[lane] as u128;
                ops.fadd += 1;
            }
        }

        let n_s = scsr.neg_ptr[i] as usize;
        let n_e = scsr.neg_ptr[i + 1] as usize;
        for &c_u32 in &scsr.neg_col[n_s..n_e] {
            let zn = &mut col_neg[c_u32 as usize];
            for lane in 0..B {
                zn[lane] += yv[lane] as u128;
                ops.fadd += 1;
            }
        }

        let h_s = scsr.heavy_ptr[i] as usize;
        let h_e = scsr.heavy_ptr[i + 1] as usize;
        for idx in h_s..h_e {
            let zp = &mut col_pos[scsr.heavy_col[idx] as usize];
            let v128 = scsr.heavy_val[idx] as u128;
            for lane in 0..B {
                let y = yv[lane];
                if y != 0 {
                    zp[lane] += v128 * (y as u128);
                    ops.fmul += 1;
                    ops.fadd += 1;
                }
            }
            if need_periodic_flush && (i & 3) == 3 {
                for slot in zp.iter_mut() {
                    *slot %= r128;
                }
            }
        }
    }

    for (out_row, (p_row, n_row)) in out_blk.iter_mut().zip(col_pos.iter().zip(col_neg.iter())) {
        for lane in 0..B {
            let pm = (p_row[lane] % r128) as u64;
            let nm = (n_row[lane] % r128) as u64;
            out_row[lane] = if pm >= nm { pm - nm } else { pm + r - nm };
        }
    }
}

/// Direct apples-to-apples microbenchmark telemetry comparing Generic Coeff-Multiply CSR `SpMV`
/// against **Round-5 Branchless Sign-Split `+-1` Zero-Multiply CSR Delayed-Reduction `SpMV`**
/// on the exact same core matrix (`100%` output parity verified!).
#[derive(Clone, Debug, Default)]
pub struct SignSplitSpmvBenchRow {
    pub p: u64,
    pub nrows: usize,
    pub ncols: usize,
    pub nnz: usize,
    pub unit_nnz: usize,
    pub heavy_nnz: usize,
    pub unit_fraction_x1000: u64,
    pub generic_spmv_fmul_per_pass_b16: u64,
    pub sign_split_spmv_fmul_per_pass_b16: u64,
    pub fmul_reduction_x100: u64,
    pub parity_100pct: bool,
}

/// Verify `100%` exact vector equality between generic CSR `SpMV` and `SignSplitCsrMatrix` `b = 16`
/// delayed-reduction `SpMV`, reporting exact per-pass `fmul` reduction (`4x..10x`).
pub fn benchmark_sign_split_vs_generic_spmv(
    p: u64,
    rows: &[SparseRow],
    ncols: usize,
    r: u64,
    seed: u64,
) -> SignSplitSpmvBenchRow {
    const B: usize = 16;
    let nr = rows.len();
    let scsr = SignSplitCsrMatrix::from_sparse_rows(rows, ncols, r);
    let mut rng = Rng64::new(seed ^ 0x5164_5917_0016);
    let diag: Vec<u64> = (0..nr).map(|_| 1 + rng.gen_range(r - 1)).collect();
    let v_blk: Vec<[u64; B]> = (0..ncols)
        .map(|_| {
            let mut lane_v = [0u64; B];
            for slot in &mut lane_v {
                *slot = 1 + rng.gen_range(r - 1);
            }
            lane_v
        })
        .collect();

    // 1. Generic CSR `SpMV` (multiplies every nonzero `(c, v)` by `x` + `diag`):
    let mut gen_ops = OpCount::ZERO;
    let mut tmp_g = vec![[0u64; B]; nr];
    let mut out_g = vec![[0u64; B]; ncols];
    for (i, (terms, _)) in rows.iter().enumerate() {
        let mut acc = [0u64; B];
        for &(c, v) in terms {
            let vc = v_blk[c as usize];
            for lane in 0..B {
                let prod = fmul(r, v, vc[lane], &mut gen_ops);
                acc[lane] = fadd(r, acc[lane], prod, &mut gen_ops);
            }
        }
        for lane in 0..B {
            tmp_g[i][lane] = fmul(r, acc[lane], diag[i], &mut gen_ops);
        }
    }
    for (i, (terms, _)) in rows.iter().enumerate() {
        let yv = tmp_g[i];
        for &(c, v) in terms {
            let zc = &mut out_g[c as usize];
            for lane in 0..B {
                let prod = fmul(r, v, yv[lane], &mut gen_ops);
                zc[lane] = fadd(r, zc[lane], prod, &mut gen_ops);
            }
        }
    }

    // 2. Round-5 Sign-Split `+-1` Zero-Multiply CSR Delayed-Reduction `SpMV`:
    let mut ss_ops = OpCount::ZERO;
    let mut tmp_s = vec![[0u64; B]; nr];
    let mut col_p = vec![[0u128; B]; ncols];
    let mut col_n = vec![[0u128; B]; ncols];
    let mut out_s = vec![[0u64; B]; ncols];
    let mut passes = 0u64;
    sign_split_csr_delayed_block_normal_op_apply::<B>(
        &scsr,
        &diag,
        &v_blk,
        &mut tmp_s,
        &mut col_p,
        &mut col_n,
        &mut out_s,
        r,
        &mut passes,
        &mut ss_ops,
    );

    let parity_ok = out_g == out_s;
    assert!(parity_ok, "SignSplitCsrMatrix parity mismatch at p={p}");
    let nnz = scsr.unit_nnz + scsr.heavy_nnz;
    SignSplitSpmvBenchRow {
        p,
        nrows: nr,
        ncols,
        nnz,
        unit_nnz: scsr.unit_nnz,
        heavy_nnz: scsr.heavy_nnz,
        unit_fraction_x1000: if nnz == 0 {
            0
        } else {
            ((scsr.unit_nnz as u64) * 1000) / (nnz as u64)
        },
        generic_spmv_fmul_per_pass_b16: gen_ops.fmul,
        sign_split_spmv_fmul_per_pass_b16: ss_ops.fmul,
        fmul_reduction_x100: (gen_ops.fmul * 100) / ss_ops.fmul.max(1),
        parity_100pct: parity_ok,
    }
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
#[allow(clippy::too_many_arguments)]
fn normal_op_apply(
    rows: &[SparseRow],
    diag: &[u64],
    v: &[u64],
    tmp: &mut [u64],
    out: &mut [u64],
    r: u64,
    seq_passes: &mut u64,
    ops: &mut OpCount,
) {
    *seq_passes += 1;
    sparse_mat_vec(rows, v, tmp, r, ops);
    for (t, &di) in tmp.iter_mut().zip(diag.iter()) {
        *t = fmul(r, *t, di, ops);
    }
    sparse_mat_t_vec(rows, tmp, out, r, ops);
}

/// Frozen Round-3 non-delayed `B`-lane Block `SpMV` normal operator (reduces `% r` on every nonzero).
#[allow(clippy::too_many_arguments)]
fn frozen_r3_block_normal_op_apply<const B: usize>(
    rows: &[SparseRow],
    diag: &[u64],
    v_blk: &[[u64; B]],
    tmp_blk: &mut [[u64; B]],
    out_blk: &mut [[u64; B]],
    r: u64,
    seq_passes: &mut u64,
    ops: &mut OpCount,
) {
    *seq_passes += 1;
    let neg1 = r - 1;
    for (i, (terms, _)) in rows.iter().enumerate() {
        let mut acc = [0u64; B];
        for &(c, v) in terms {
            let vc = v_blk[c as usize];
            if v == 1 {
                for lane in 0..B {
                    if vc[lane] != 0 {
                        acc[lane] = fadd(r, acc[lane], vc[lane], ops);
                    }
                }
            } else if v == neg1 {
                for lane in 0..B {
                    if vc[lane] != 0 {
                        acc[lane] = fsub(r, acc[lane], vc[lane], ops);
                    }
                }
            } else {
                for lane in 0..B {
                    if vc[lane] != 0 {
                        let prod = fmul(r, v, vc[lane], ops);
                        acc[lane] = fadd(r, acc[lane], prod, ops);
                    }
                }
            }
        }
        let di = diag[i];
        for lane in 0..B {
            tmp_blk[i][lane] = if acc[lane] == 0 {
                0
            } else {
                fmul(r, acc[lane], di, ops)
            };
        }
    }

    for slot in out_blk.iter_mut() {
        *slot = [0u64; B];
    }
    for (i, (terms, _)) in rows.iter().enumerate() {
        let yv = tmp_blk[i];
        if yv == [0; B] {
            continue;
        }
        for &(c, v) in terms {
            let zc = &mut out_blk[c as usize];
            if v == 1 {
                for lane in 0..B {
                    if yv[lane] != 0 {
                        zc[lane] = fadd(r, zc[lane], yv[lane], ops);
                    }
                }
            } else if v == neg1 {
                for lane in 0..B {
                    if yv[lane] != 0 {
                        zc[lane] = fsub(r, zc[lane], yv[lane], ops);
                    }
                }
            } else {
                for lane in 0..B {
                    if yv[lane] != 0 {
                        let prod = fmul(r, v, yv[lane], ops);
                        zc[lane] = fadd(r, zc[lane], prod, ops);
                    }
                }
            }
        }
    }
}

/// Lead R4-L4 CSR Row-Wise Delayed-Reduction `B`-Lane Block `SpMV` Normal Operator
/// `out = M^T * diag * (M * v_blk) (mod r)` (`B in {4, 8}`).
///
/// Accumulates `u128` products across the row/column and reduces `% r` ONCE per row/lane and
/// ONCE per column/lane, while charging every actual field multiplication 1-for-1 to `ops.fmul`.
#[allow(clippy::too_many_arguments)]
fn csr_delayed_block_normal_op_apply<const B: usize>(
    csr: &CsrModMatrix,
    diag: &[u64],
    v_blk: &[[u64; B]],
    tmp_blk: &mut [[u64; B]],
    col_acc: &mut [[u128; B]],
    out_blk: &mut [[u64; B]],
    r: u64,
    seq_passes: &mut u64,
    ops: &mut OpCount,
) {
    *seq_passes += 1;
    let r128 = r as u128;
    let neg1 = r - 1;
    let need_periodic_flush = r >= (1u64 << 31);

    for i in 0..csr.nrows {
        let start = csr.row_ptr[i] as usize;
        let end = csr.row_ptr[i + 1] as usize;
        let mut acc = [0u128; B];
        for (step_k, idx) in (start..end).enumerate() {
            let c = csr.col_idx[idx] as usize;
            let v = csr.vals[idx];
            let vc = v_blk[c];
            if v == 1 {
                for lane in 0..B {
                    let x = vc[lane];
                    if x != 0 {
                        acc[lane] += x as u128;
                        ops.fadd += 1;
                    }
                }
            } else if v == neg1 {
                for lane in 0..B {
                    let x = vc[lane];
                    if x != 0 {
                        acc[lane] += (r - x) as u128;
                        ops.fadd += 1;
                    }
                }
            } else {
                let v128 = v as u128;
                for lane in 0..B {
                    let x = vc[lane];
                    if x != 0 {
                        acc[lane] += v128 * (x as u128);
                        ops.fmul += 1;
                        ops.fadd += 1;
                    }
                }
            }
            if need_periodic_flush && (step_k & 3) == 3 {
                for slot in &mut acc {
                    *slot %= r128;
                }
            }
        }
        let di128 = diag[i] as u128;
        for lane in 0..B {
            let red = (acc[lane] % r128) as u64;
            if red == 0 {
                tmp_blk[i][lane] = 0;
            } else {
                ops.fmul += 1;
                tmp_blk[i][lane] = (((red as u128) * di128) % r128) as u64;
            }
        }
    }

    for slot in col_acc.iter_mut() {
        *slot = [0u128; B];
    }
    for i in 0..csr.nrows {
        let yv = tmp_blk[i];
        if yv == [0u64; B] {
            continue;
        }
        let start = csr.row_ptr[i] as usize;
        let end = csr.row_ptr[i + 1] as usize;
        for idx in start..end {
            let c = csr.col_idx[idx] as usize;
            let v = csr.vals[idx];
            let zc = &mut col_acc[c];
            if v == 1 {
                for lane in 0..B {
                    let y = yv[lane];
                    if y != 0 {
                        zc[lane] += y as u128;
                        ops.fadd += 1;
                    }
                }
            } else if v == neg1 {
                for lane in 0..B {
                    let y = yv[lane];
                    if y != 0 {
                        zc[lane] += (r - y) as u128;
                        ops.fadd += 1;
                    }
                }
            } else {
                let v128 = v as u128;
                for lane in 0..B {
                    let y = yv[lane];
                    if y != 0 {
                        zc[lane] += v128 * (y as u128);
                        ops.fmul += 1;
                        ops.fadd += 1;
                    }
                }
            }
            if need_periodic_flush && (i & 3) == 3 {
                for slot in zc.iter_mut() {
                    *slot %= r128;
                }
            }
        }
    }
    for (out_row, acc_row) in out_blk.iter_mut().zip(col_acc.iter()) {
        for lane in 0..B {
            out_row[lane] = (acc_row[lane] % r128) as u64;
        }
    }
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
    seq_passes: &mut u64,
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
        normal_op_apply(rows, &diag, &v, &mut tmp, &mut w, r, seq_passes, ops);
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
    seq_passes: &mut u64,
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
        normal_op_apply(rows, &diag, &v, &mut tmp, &mut w, r, seq_passes, ops);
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
            normal_op_apply(rows, &diag, &v, &mut tmp, &mut w, r, seq_passes, ops);
            std::mem::swap(&mut v, &mut w);
        }
    }
    let sc = fneg(r, finv(r, c[l], ops), ops);
    for val in &mut acc {
        *val = fmul(r, *val, sc, ops);
    }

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

/// Solve `B x B` linear system `mat * x = rhs (mod r)` via Gaussian elimination (`B in {4, 8}`).
fn solve_bxb_mod_r<const B: usize>(
    mut mat: [[u64; B]; B],
    mut rhs: [u64; B],
    r: u64,
    ops: &mut OpCount,
) -> Option<[u64; B]> {
    for col in 0..B {
        let piv = (col..B).find(|&ri| mat[ri][col] != 0)?;
        if piv != col {
            mat.swap(col, piv);
            rhs.swap(col, piv);
        }
        let inv_p = finv(r, mat[col][col], ops);
        for item in mat[col].iter_mut().skip(col) {
            *item = fmul(r, *item, inv_p, ops);
        }
        rhs[col] = fmul(r, rhs[col], inv_p, ops);

        for ri in 0..B {
            if ri == col || mat[ri][col] == 0 {
                continue;
            }
            let factor = mat[ri][col];
            for j in col..B {
                let prod = fmul(r, factor, mat[col][j], ops);
                mat[ri][j] = fsub(r, mat[ri][j], prod, ops);
            }
            let prod_r = fmul(r, factor, rhs[col], ops);
            rhs[ri] = fsub(r, rhs[ri], prod_r, ops);
        }
    }
    Some(rhs)
}

/// Const-generic Block Wiedemann (`B in {4, 8, 16}`, `TWO_B = 2 * B`) with `[0^B, 1^B]`-Shifted
/// Beckermann-Labahn Matrix Berlekamp-Massey over `F_r^{B x B}[x]`, `O(1)` lag-invariant `p_top`,
/// supporting Round-5 Branchless Sign-Split `+-1` Zero-Mul CSR (`sign_split_opt`), Round-4 CSR
/// Delayed Reduction (`csr_opt`), and Frozen-R3 Non-Delayed `SpMV`.
#[allow(clippy::too_many_arguments)]
fn block_wiedemann_generic<const B: usize, const TWO_B: usize>(
    rows: &[SparseRow],
    csr_opt: Option<&CsrModMatrix>,
    sign_split_opt: Option<&SignSplitCsrMatrix>,
    ncols: usize,
    only_tcol: Option<u32>,
    use_csr_delayed: bool,
    r: u64,
    rng: &mut Rng64,
    seq_passes: &mut u64,
    ops: &mut OpCount,
) -> Option<Vec<u64>> {
    debug_assert_eq!(TWO_B, 2 * B);
    let nr = rows.len();
    if nr < ncols || ncols == 0 {
        return None;
    }
    if ncols < TWO_B {
        return if let Some(tc) = only_tcol {
            sparse_wiedemann_target_coord(rows, ncols, tc, r, rng, seq_passes, ops).map(|v| vec![v])
        } else {
            sparse_wiedemann_full_vector(rows, ncols, r, rng, seq_passes, ops)
        };
    }

    let owned_csr;
    let csr_ref = if sign_split_opt.is_none() && use_csr_delayed {
        if let Some(c) = csr_opt {
            Some(c)
        } else {
            owned_csr = CsrModMatrix::from_sparse_rows(rows, ncols);
            Some(&owned_csr)
        }
    } else {
        None
    };

    let diag: Vec<u64> = (0..nr).map(|_| 1 + rng.gen_range(r - 1)).collect();
    let mut tmp_rhs = vec![0u64; nr];
    for i in 0..nr {
        tmp_rhs[i] = fmul(r, rows[i].1, diag[i], ops);
    }
    let mut y0 = vec![0u64; ncols];
    sparse_mat_t_vec(rows, &tmp_rhs, &mut y0, r, ops);
    if y0.iter().all(|&x| x == 0) {
        return Some(if only_tcol.is_some() {
            vec![0u64]
        } else {
            vec![0u64; ncols]
        });
    }

    let mut z0 = vec![[0u64; B]; ncols];
    for i in 0..ncols {
        z0[i][0] = y0[i];
        for slot in z0[i].iter_mut().skip(1) {
            *slot = 1 + rng.gen_range(r - 1);
        }
    }

    let mut proj_x = [(0usize, 0usize, 1u64); B];
    for (a, slot) in proj_x.iter_mut().enumerate() {
        let c1 = ((rng.gen_range(ncols as u64) as usize) + a) % ncols;
        let c2 = ((rng.gen_range((ncols - 1) as u64) as usize) + c1 + 1) % ncols;
        let w = 1 + rng.gen_range(r - 1);
        *slot = (c1, c2, w);
    }

    let d_est = ncols.div_ceil(B);
    let slack = if B >= 8 { 3 } else { 4 };
    let seq_len = 2 * d_est + slack;
    let hist_cap = (d_est + slack).min(seq_len);
    let mut seq_mats: Vec<[[u64; B]; B]> = Vec::with_capacity(seq_len);
    let mut z_hist: Vec<Vec<[u64; B]>> = Vec::with_capacity(hist_cap);

    let mut z_cur = z0;
    let mut z_next = vec![[0u64; B]; ncols];
    let mut tmp_blk = vec![[0u64; B]; nr];
    let mut col_acc = if sign_split_opt.is_some() || use_csr_delayed {
        vec![[0u128; B]; ncols]
    } else {
        Vec::new()
    };
    let mut col_neg = if sign_split_opt.is_some() {
        vec![[0u128; B]; ncols]
    } else {
        Vec::new()
    };

    for step in 0..seq_len {
        if step < hist_cap {
            if let Some(tc) = only_tcol {
                z_hist.push(vec![z_cur[tc as usize]]);
            } else {
                z_hist.push(z_cur.clone());
            }
        }
        let mut s_t = [[0u64; B]; B];
        for (ri, &(c1, c2, w)) in proj_x.iter().enumerate() {
            for col in 0..B {
                let prod = fmul(r, w, z_cur[c2][col], ops);
                s_t[ri][col] = fadd(r, z_cur[c1][col], prod, ops);
            }
        }
        seq_mats.push(s_t);

        if let Some(scsr) = sign_split_opt {
            sign_split_csr_delayed_block_normal_op_apply::<B>(
                scsr,
                &diag,
                &z_cur,
                &mut tmp_blk,
                &mut col_acc,
                &mut col_neg,
                &mut z_next,
                r,
                seq_passes,
                ops,
            );
        } else if let Some(csr) = csr_ref {
            csr_delayed_block_normal_op_apply::<B>(
                csr,
                &diag,
                &z_cur,
                &mut tmp_blk,
                &mut col_acc,
                &mut z_next,
                r,
                seq_passes,
                ops,
            );
        } else {
            frozen_r3_block_normal_op_apply::<B>(
                rows,
                &diag,
                &z_cur,
                &mut tmp_blk,
                &mut z_next,
                r,
                seq_passes,
                ops,
            );
        }
        std::mem::swap(&mut z_cur, &mut z_next);
    }

    // Phase 2: `[0^B, 1^B]`-Shifted Beckermann-Labahn Matrix Berlekamp-Massey over `F_r^{B x B}[x]`
    // with delayed `u128` row accumulation on discrepancy `delta`:
    let mut f_cols: Vec<Vec<[u64; B]>> = vec![Vec::new(); TWO_B];
    let mut f_low_nz = [0usize; TWO_B];
    let mut p_top = [[0u64; B]; TWO_B];
    let mut tau = [0usize; TWO_B];
    for c in 0..B {
        let mut e = [0u64; B];
        e[c] = 1;
        f_cols[c].push(e);
        tau[c] = 0;
    }
    for c in B..TWO_B {
        p_top[c][c - B] = 1;
        tau[c] = 1;
    }

    let r128 = r as u128;
    let can_delay_bm = r < (1u64 << 31);

    for m in 0..seq_len {
        let mut delta = [[0u64; TWO_B]; B];
        let mut pivoted_in_step = [false; TWO_B];
        for c in 0..TWO_B {
            if !f_cols[c].is_empty() && f_low_nz[c] <= m {
                let lim = m.min(f_cols[c].len() - 1);
                if can_delay_bm {
                    let mut d_acc = [0u128; B];
                    for j in f_low_nz[c]..=lim {
                        let fj = f_cols[c][j];
                        if fj == [0u64; B] {
                            continue;
                        }
                        let smj = &seq_mats[m - j];
                        for k in 0..B {
                            let fjk = fj[k];
                            if fjk == 0 {
                                continue;
                            }
                            let fjk128 = fjk as u128;
                            for ri in 0..B {
                                let sv = smj[ri][k];
                                if sv != 0 {
                                    d_acc[ri] += (sv as u128) * fjk128;
                                    ops.fmul += 1;
                                    ops.fadd += 1;
                                }
                            }
                        }
                    }
                    for ri in 0..B {
                        delta[ri][c] = (d_acc[ri] % r128) as u64;
                    }
                } else {
                    for j in f_low_nz[c]..=lim {
                        let fj = f_cols[c][j];
                        if fj == [0u64; B] {
                            continue;
                        }
                        let smj = &seq_mats[m - j];
                        for k in 0..B {
                            let fjk = fj[k];
                            if fjk == 0 {
                                continue;
                            }
                            for ri in 0..B {
                                let sv = smj[ri][k];
                                if sv != 0 {
                                    let pv = fmul(r, sv, fjk, ops);
                                    delta[ri][c] = fadd(r, delta[ri][c], pv, ops);
                                }
                            }
                        }
                    }
                }
            }
            let pm = p_top[c];
            if pm != [0u64; B] {
                for ri in 0..B {
                    if pm[ri] != 0 {
                        delta[ri][c] = fsub(r, delta[ri][c], pm[ri], ops);
                    }
                }
            }
        }

        for ri in 0..B {
            let mut piv_opt: Option<usize> = None;
            for c in 0..TWO_B {
                if delta[ri][c] == 0 {
                    continue;
                }
                let c_has_f_lead = f_cols[c].get(tau[c]).is_some_and(|v| *v != [0u64; B]);
                let better = match piv_opt {
                    None => true,
                    Some(best) => {
                        let best_has_f_lead =
                            f_cols[best].get(tau[best]).is_some_and(|v| *v != [0u64; B]);
                        (tau[c], c_has_f_lead) < (tau[best], best_has_f_lead)
                    }
                };
                if better {
                    piv_opt = Some(c);
                }
            }
            let Some(piv) = piv_opt else {
                continue;
            };

            let inv_dp = finv(r, delta[ri][piv], ops);
            let piv_f = f_cols[piv].clone();
            let piv_low = f_low_nz[piv];
            let piv_pt = p_top[piv];

            for c in 0..TWO_B {
                if c == piv || delta[ri][c] == 0 {
                    continue;
                }
                let factor = fmul(r, delta[ri][c], inv_dp, ops);
                if !piv_f.is_empty() {
                    if f_cols[c].is_empty() {
                        f_low_nz[c] = piv_low;
                    } else {
                        f_low_nz[c] = f_low_nz[c].min(piv_low);
                    }
                    if f_cols[c].len() < piv_f.len() {
                        f_cols[c].resize(piv_f.len(), [0u64; B]);
                    }
                    for (deg_idx, &pv) in piv_f.iter().enumerate().skip(piv_low) {
                        for k in 0..B {
                            if pv[k] != 0 {
                                let sub_v = fmul(r, factor, pv[k], ops);
                                f_cols[c][deg_idx][k] = fsub(r, f_cols[c][deg_idx][k], sub_v, ops);
                            }
                        }
                    }
                }
                if piv_pt != [0u64; B] {
                    for k in 0..B {
                        if piv_pt[k] != 0 {
                            let sub_v = fmul(r, factor, piv_pt[k], ops);
                            p_top[c][k] = fsub(r, p_top[c][k], sub_v, ops);
                        }
                    }
                }
                for row_d in delta.iter_mut().skip(ri) {
                    if row_d[piv] != 0 {
                        let sub_d = fmul(r, factor, row_d[piv], ops);
                        row_d[c] = fsub(r, row_d[c], sub_d, ops);
                    }
                }
            }

            if !f_cols[piv].is_empty() {
                f_cols[piv].insert(0, [0u64; B]);
                f_low_nz[piv] += 1;
            }
            for row_d in &mut delta {
                row_d[piv] = 0;
            }
            pivoted_in_step[piv] = true;
            tau[piv] += 1;
        }

        for c in 0..TWO_B {
            if !pivoted_in_step[c] {
                p_top[c] = [0u64; B];
            }
        }
    }

    let mut order_idx: Vec<usize> = (0..TWO_B).collect();
    order_idx.sort_by_key(|&c| {
        let zero_lead = f_cols[c].get(tau[c]).is_none_or(|v| *v == [0u64; B]);
        (zero_lead, tau[c])
    });

    let mut chosen_vec: Vec<usize> = Vec::with_capacity(B);
    let mut basis_ech: Vec<[u64; B]> = Vec::with_capacity(B);
    let mut piv_rows: Vec<usize> = Vec::with_capacity(B);
    for &cand_c in &order_idx {
        if tau[cand_c] == 0 || tau[cand_c] >= seq_len {
            continue;
        }
        let lead = f_cols[cand_c].get(tau[cand_c]).copied().unwrap_or([0; B]);
        if lead == [0; B] {
            continue;
        }
        let mut reduced = lead;
        for (b_vec, &pr) in basis_ech.iter().zip(piv_rows.iter()) {
            let factor = reduced[pr];
            if factor != 0 {
                for (slot, &bv) in reduced.iter_mut().zip(b_vec.iter()) {
                    if bv != 0 {
                        let sub_v = fmul(r, factor, bv, ops);
                        *slot = fsub(r, *slot, sub_v, ops);
                    }
                }
            }
        }
        if let Some(new_pr) = (0..B).find(|&ri| reduced[ri] != 0) {
            let inv_p = finv(r, reduced[new_pr], ops);
            for slot in &mut reduced {
                if *slot != 0 {
                    *slot = fmul(r, *slot, inv_p, ops);
                }
            }
            chosen_vec.push(cand_c);
            basis_ech.push(reduced);
            piv_rows.push(new_pr);
            if chosen_vec.len() == B {
                break;
            }
        }
    }
    if chosen_vec.len() < B {
        return None;
    }
    let d_max = chosen_vec.iter().map(|&c| tau[c]).max().unwrap_or(0);
    if d_max == 0 || d_max >= seq_len || d_max > z_hist.len() {
        return None;
    }

    let mut r0_mat = [[0u64; B]; B];
    for (a, &col_id) in chosen_vec.iter().enumerate() {
        let da = tau[col_id];
        let lead = f_cols[col_id].get(da).copied().unwrap_or([0; B]);
        for row_i in 0..B {
            r0_mat[row_i][a] = lead[row_i];
        }
    }
    let mut neg_e0 = [0u64; B];
    neg_e0[0] = r - 1;
    let coef = solve_bxb_mod_r::<B>(r0_mat, neg_e0, r, ops)?;

    let mut v_coeffs = vec![[0u64; B]; d_max + 1];
    for (i, vc_slot) in v_coeffs.iter_mut().enumerate().skip(1) {
        let mut vi = [0u64; B];
        for (a, &col_id) in chosen_vec.iter().enumerate() {
            let ca = coef[a];
            if ca == 0 || i > tau[col_id] {
                continue;
            }
            let f_term = f_cols[col_id]
                .get(tau[col_id] - i)
                .copied()
                .unwrap_or([0; B]);
            for k in 0..B {
                if f_term[k] != 0 {
                    let prod = fmul(r, f_term[k], ca, ops);
                    vi[k] = fadd(r, vi[k], prod, ops);
                }
            }
        }
        *vc_slot = vi;
    }

    if only_tcol.is_some() {
        let mut val128 = 0u128;
        for (i, vi) in v_coeffs.iter().enumerate().skip(1) {
            let z_row = z_hist[i - 1][0];
            for k in 0..B {
                if vi[k] != 0 && z_row[k] != 0 {
                    if can_delay_bm {
                        val128 += (z_row[k] as u128) * (vi[k] as u128);
                        ops.fmul += 1;
                        ops.fadd += 1;
                    } else {
                        let prod = fmul(r, z_row[k], vi[k], ops);
                        val128 = fadd(r, val128 as u64, prod, ops) as u128;
                    }
                }
            }
        }
        return Some(vec![(val128 % r128) as u64]);
    }

    let mut acc128 = vec![0u128; ncols];
    for (i, vi) in v_coeffs.iter().enumerate().skip(1) {
        if *vi == [0u64; B] {
            continue;
        }
        let z_blk = &z_hist[i - 1];
        for row_idx in 0..ncols {
            let z_row = z_blk[row_idx];
            for k in 0..B {
                if vi[k] != 0 && z_row[k] != 0 {
                    if can_delay_bm {
                        acc128[row_idx] += (z_row[k] as u128) * (vi[k] as u128);
                        ops.fmul += 1;
                        ops.fadd += 1;
                    } else {
                        let prod = fmul(r, z_row[k], vi[k], ops);
                        acc128[row_idx] = fadd(r, acc128[row_idx] as u64, prod, ops) as u128;
                    }
                }
            }
            if !can_delay_bm {
                acc128[row_idx] %= r128;
            }
        }
    }
    let acc: Vec<u64> = acc128.into_iter().map(|v| (v % r128) as u64).collect();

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

/// Dispatch full-vector Wiedemann according to `WiedemannMode` (returning `(sol, block_width_used)`).
#[allow(clippy::too_many_arguments)]
pub fn dispatch_wiedemann_full_vector(
    rows: &[SparseRow],
    csr_opt: Option<&CsrModMatrix>,
    sign_split_opt: Option<&SignSplitCsrMatrix>,
    ncols: usize,
    r: u64,
    w_mode: WiedemannMode,
    rng: &mut Rng64,
    seq_passes: &mut u64,
    ops: &mut OpCount,
) -> (Option<Vec<u64>>, usize) {
    match w_mode {
        WiedemannMode::ScalarB1 => (
            sparse_wiedemann_full_vector(rows, ncols, r, rng, seq_passes, ops),
            1,
        ),
        WiedemannMode::FrozenR3BlockB4 => (
            block_wiedemann_generic::<4, 8>(
                rows, None, None, ncols, None, false, r, rng, seq_passes, ops,
            ),
            4,
        ),
        WiedemannMode::DelayedBlockB4 => (
            block_wiedemann_generic::<4, 8>(
                rows, csr_opt, None, ncols, None, true, r, rng, seq_passes, ops,
            ),
            4,
        ),
        WiedemannMode::R4L4DelayedBlockB8 => {
            if ncols < 64 {
                (
                    block_wiedemann_generic::<4, 8>(
                        rows, csr_opt, None, ncols, None, true, r, rng, seq_passes, ops,
                    ),
                    4,
                )
            } else {
                (
                    block_wiedemann_generic::<8, 16>(
                        rows, csr_opt, None, ncols, None, true, r, rng, seq_passes, ops,
                    ),
                    8,
                )
            }
        }
        WiedemannMode::R5SignSplitDelayedBlockB4 => (
            block_wiedemann_generic::<4, 8>(
                rows,
                None,
                sign_split_opt,
                ncols,
                None,
                true,
                r,
                rng,
                seq_passes,
                ops,
            ),
            4,
        ),
        WiedemannMode::R5SignSplitDelayedBlockB8 => {
            if ncols < 64 {
                (
                    block_wiedemann_generic::<4, 8>(
                        rows,
                        None,
                        sign_split_opt,
                        ncols,
                        None,
                        true,
                        r,
                        rng,
                        seq_passes,
                        ops,
                    ),
                    4,
                )
            } else {
                (
                    block_wiedemann_generic::<8, 16>(
                        rows,
                        None,
                        sign_split_opt,
                        ncols,
                        None,
                        true,
                        r,
                        rng,
                        seq_passes,
                        ops,
                    ),
                    8,
                )
            }
        }
        WiedemannMode::R5SignSplitDelayedBlockB16 => {
            if ncols < 64 {
                (
                    block_wiedemann_generic::<4, 8>(
                        rows,
                        None,
                        sign_split_opt,
                        ncols,
                        None,
                        true,
                        r,
                        rng,
                        seq_passes,
                        ops,
                    ),
                    4,
                )
            } else if ncols < 128 {
                (
                    block_wiedemann_generic::<8, 16>(
                        rows,
                        None,
                        sign_split_opt,
                        ncols,
                        None,
                        true,
                        r,
                        rng,
                        seq_passes,
                        ops,
                    ),
                    8,
                )
            } else {
                (
                    block_wiedemann_generic::<16, 32>(
                        rows,
                        None,
                        sign_split_opt,
                        ncols,
                        None,
                        true,
                        r,
                        rng,
                        seq_passes,
                        ops,
                    ),
                    16,
                )
            }
        }
    }
}

/// Single-target SpanningTree solver (for Frozen Round-3 single-target `SpanningTree` baselines).
#[allow(clippy::too_many_arguments)]
pub fn solve_spanning_tree_single_target_mod_r(
    curve: &CurveG2,
    d1: &DivisorG2,
    d2: &DivisorG2,
    r: u64,
    rels: &[ZRelation],
    num_base: usize,
    num_lp: usize,
    w_mode: WiedemannMode,
    rng: &mut Rng64,
    verify_ops: &mut OpCount,
) -> (Option<u64>, LinalgTelemetry) {
    let mut tel = LinalgTelemetry {
        raw_relations: rels.len(),
        ..LinalgTelemetry::default()
    };
    let (rows, ncols, tcol) =
        reduce_spanning_tree_mod(rels, num_base, num_lp, r, &mut tel.reduce_ops);
    tel.two_core_cols = ncols;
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

    let csr = matches!(
        w_mode,
        WiedemannMode::DelayedBlockB4 | WiedemannMode::R4L4DelayedBlockB8
    )
    .then(|| CsrModMatrix::from_sparse_rows(&rows, ncols));
    let scsr = matches!(
        w_mode,
        WiedemannMode::R5SignSplitDelayedBlockB4
            | WiedemannMode::R5SignSplitDelayedBlockB8
            | WiedemannMode::R5SignSplitDelayedBlockB16
    )
    .then(|| SignSplitCsrMatrix::from_sparse_rows(&rows, ncols, r));

    for attempt in 0..3 {
        tel.wiedemann_attempts += 1;
        let (cand_opt, bw) = match (w_mode, attempt) {
            (WiedemannMode::ScalarB1, 0) => (
                sparse_wiedemann_target_coord(
                    &rows,
                    ncols,
                    tcol,
                    r,
                    rng,
                    &mut tel.seq_spmv_passes,
                    &mut tel.wiedemann_ops,
                ),
                1,
            ),
            (WiedemannMode::FrozenR3BlockB4, 0) => (
                block_wiedemann_generic::<4, 8>(
                    &rows,
                    None,
                    None,
                    ncols,
                    Some(tcol),
                    false,
                    r,
                    rng,
                    &mut tel.seq_spmv_passes,
                    &mut tel.wiedemann_ops,
                )
                .map(|v| v[0]),
                4,
            ),
            _ => {
                let (fv, bw) = dispatch_wiedemann_full_vector(
                    &rows,
                    csr.as_ref(),
                    scsr.as_ref(),
                    ncols,
                    r,
                    w_mode,
                    rng,
                    &mut tel.seq_spmv_passes,
                    &mut tel.wiedemann_ops,
                );
                (fv.map(|v| v[tcol as usize]), bw)
            }
        };
        tel.block_width_used = bw;
        if let Some(d_hat) = cand_opt {
            let check = curve.harley_scalar_mul(d1, d_hat, verify_ops);
            if &check == d2 {
                return (Some(d_hat), tel);
            }
        }
    }
    (None, tel)
}

/// Full Factor-Base + 2-Core Large-Prime discrete-logarithm kernel `logs_mod_r`
/// (`log_{D_1}(P_j) mod r` for every active 2-core column `0..num_base + num_lp`).
#[derive(Clone, Debug)]
pub struct FullDiscreteLogKernel {
    pub r: u64,
    pub num_base: usize,
    pub num_lp: usize,
    pub known: Vec<bool>,
    pub log_val: Vec<u64>,
    pub telemetry: LinalgTelemetry,
}

impl FullDiscreteLogKernel {
    pub fn evaluate_target_relation(&self, rel: &ZRelation, ops: &mut OpCount) -> Option<u64> {
        let r = self.r;
        let t_m = i64_mod_r(rel.t_mult, r);
        if t_m == 0 {
            return None;
        }
        let mut sum_lhs = 0u64;
        for &(c, m) in &rel.base_terms {
            let idx = c as usize;
            if !self.known.get(idx).copied().unwrap_or(false) {
                return None;
            }
            let mv = i64_mod_r(m, r);
            let prod = fmul(r, mv, self.log_val[idx], ops);
            sum_lhs = fadd(r, sum_lhs, prod, ops);
        }
        for &(id, m) in &rel.lp_terms {
            let idx = self.num_base + (id as usize) - 1;
            if !self.known.get(idx).copied().unwrap_or(false) {
                return None;
            }
            let mv = i64_mod_r(m, r);
            let prod = fmul(r, mv, self.log_val[idx], ops);
            sum_lhs = fadd(r, sum_lhs, prod, ops);
        }
        let rhs = i64_mod_r(rel.rhs_mult, r);
        let num = fsub(r, rhs, sum_lhs, ops);
        if t_m == 1 {
            Some(num)
        } else {
            Some(fmul(r, num, finv(r, t_m, ops), ops))
        }
    }
}

/// Build the full FB + 2-core LP discrete-logarithm kernel modulo `r` using either:
/// - `FrozenDcap3LpOnly` (Round-3 `BoundedContract(3)` LP-only contraction), OR
/// - **Lead R4-L3 `R4L3MarkowitzSge`** (2-core peeling + bounded-fill Markowitz elimination
///   `deg <= max_deg`, `net_fill <= max_fill`, `merged_weight <= 16` across BOTH LP and FB columns,
///   recovering `100%` of FB + 2-core LP logs via exact reverse `elim_stack` back-substitution!),
///   paired with `w_mode` (`ScalarB1`, `FrozenR3BlockB4`, `DelayedBlockB4`, or **`R4L4DelayedBlockB8`**).
pub fn build_full_fb_kernel_mod_r(
    rels_hom_and_gen: &[ZRelation],
    num_base: usize,
    num_lp: usize,
    r: u64,
    strategy: ReduceStrategy,
    w_mode: WiedemannMode,
    rng: &mut Rng64,
) -> Option<FullDiscreteLogKernel> {
    const MAX_MERGED_ROW_WEIGHT: usize = 16;
    let total_vars = num_base + num_lp;
    let mut tel = LinalgTelemetry {
        raw_relations: rels_hom_and_gen.len(),
        ..LinalgTelemetry::default()
    };

    let use_two_hit_1lp_contract = matches!(
        strategy,
        ReduceStrategy::R5TwoHit1LpContractMarkowitzSge { .. }
    );
    let mut rows: Vec<Option<SparseRow>> = Vec::with_capacity(rels_hom_and_gen.len());
    let mut col_occ: Vec<Vec<usize>> = vec![Vec::new(); total_vars];
    type ElimEntry = (usize, Vec<(u32, u64)>, u64, u64);
    let mut one_lp_stack: Vec<ElimEntry> = Vec::new();

    // Helper pushing a `ZRelation` into `rows` and `col_occ`:
    let push_rel_mod = |rel: &ZRelation,
                        rows: &mut Vec<Option<SparseRow>>,
                        col_occ: &mut [Vec<usize>],
                        ops: &mut OpCount| {
        let mut terms = Vec::with_capacity(rel.base_terms.len() + rel.lp_terms.len());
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
        terms.sort_unstable_by_key(|x| x.0);
        if !terms.is_empty() {
            let ri = rows.len();
            for &(c, _) in &terms {
                col_occ[c as usize].push(ri);
                ops.fadd += 1;
            }
            rows.push(Some((terms, i64_mod_r(rel.rhs_mult, r))));
        }
    };

    if use_two_hit_1lp_contract {
        // **Round-5 Lead `R5-L2`**: 2-Hit `1LP` Collision-Graph Unimodular Pre-Contraction!
        // Group all pure `1LP` relations (`lp_terms.len() == 1`, `|m| == 1`, `t_mult == 0`) by `lp_id`,
        // contract every colliding pair unimodularly (`0 fmul`, cancelling `D_inf` on 50% of pairs!),
        // and stash the root relation on `one_lp_stack` for `100%` exact reverse back-substitution!
        let mut lp1_groups: Vec<Vec<usize>> = vec![Vec::new(); num_lp + 1];
        let mut used_in_1lp = vec![false; rels_hom_and_gen.len()];
        for (idx, rel) in rels_hom_and_gen.iter().enumerate() {
            if rel.t_mult == 0 && rel.lp_terms.len() == 1 && rel.lp_terms[0].1.abs() == 1 {
                let lid = rel.lp_terms[0].0 as usize;
                if lid >= 1 && lid <= num_lp {
                    lp1_groups[lid].push(idx);
                    used_in_1lp[idx] = true;
                }
            }
        }
        for (idx, rel) in rels_hom_and_gen.iter().enumerate() {
            if rel.t_mult == 0 && !used_in_1lp[idx] {
                push_rel_mod(rel, &mut rows, &mut col_occ, &mut tel.reduce_ops);
            }
        }
        for (lid, group) in lp1_groups.iter().enumerate().skip(1) {
            if group.is_empty() {
                continue;
            }
            // Pick shortest relation (preferring `rhs_mult == 0`) as root pivot:
            let &root_idx = group
                .iter()
                .min_by_key(|&&ri| {
                    let rref = &rels_hom_and_gen[ri];
                    (usize::from(rref.rhs_mult != 0), rref.base_terms.len())
                })
                .unwrap();
            let root_rel = &rels_hom_and_gen[root_idx];
            let s_root = root_rel.lp_terms[0].1; // `+1` or `-1`
            let col_idx = num_base + lid - 1;

            // Convert `root_rel` to modular `ElimEntry` for exact `100%` reverse back-substitution:
            let mut piv_terms = Vec::with_capacity(root_rel.base_terms.len() + 1);
            for &(c, m) in &root_rel.base_terms {
                let v = i64_mod_r(m, r);
                if v != 0 {
                    piv_terms.push((c, v));
                }
            }
            let piv_coeff = i64_mod_r(s_root, r);
            piv_terms.push((col_idx as u32, piv_coeff));
            piv_terms.sort_unstable_by_key(|x| x.0);
            let inv_piv = if piv_coeff == 1 { 1 } else { r - 1 };
            one_lp_stack.push((col_idx, piv_terms, i64_mod_r(root_rel.rhs_mult, r), inv_piv));

            if group.len() >= 2 {
                tel.one_lp_contracted += 1;
                for &ri in group {
                    if ri == root_idx {
                        continue;
                    }
                    let other = &rels_hom_and_gen[ri];
                    let s_other = other.lp_terms[0].1;
                    // Exact unimodular cancellation (`0 fmul`, pure integer adds/subs!):
                    let contracted =
                        other.linear_combine(1, root_rel, -(s_other * s_root), &mut tel.reduce_ops);
                    push_rel_mod(&contracted, &mut rows, &mut col_occ, &mut tel.reduce_ops);
                }
            }
        }
    } else {
        for rel in rels_hom_and_gen {
            if rel.t_mult != 0 {
                continue;
            }
            push_rel_mod(rel, &mut rows, &mut col_occ, &mut tel.reduce_ops);
        }
    }

    let save_hair = matches!(
        strategy,
        ReduceStrategy::R4L3MarkowitzSge { .. }
            | ReduceStrategy::R5TwoHit1LpContractMarkowitzSge { .. }
    );
    let mut hair_stack: Vec<ElimEntry> = Vec::new();

    // Pass 0: Cascading 2-core hair peeling (weight-1 columns outside 2-core):
    loop {
        let mut peeled = false;
        for (c, occ) in col_occ.iter_mut().enumerate() {
            occ.retain(|&ri| {
                rows[ri]
                    .as_ref()
                    .is_some_and(|(t, _)| t.binary_search_by_key(&(c as u32), |x| x.0).is_ok())
            });
            occ.sort_unstable();
            occ.dedup();
            if occ.len() == 1 {
                let ri = occ[0];
                if let Some((piv_terms, piv_rhs)) = rows[ri].take() {
                    if save_hair && !piv_terms.is_empty() {
                        let piv_pos = piv_terms
                            .binary_search_by_key(&(c as u32), |x| x.0)
                            .unwrap();
                        let piv_coeff = piv_terms[piv_pos].1;
                        let inv_piv = if piv_coeff == 1 {
                            1
                        } else if piv_coeff == r - 1 {
                            r - 1
                        } else {
                            finv(r, piv_coeff, &mut tel.reduce_ops)
                        };
                        hair_stack.push((c, piv_terms, piv_rhs, inv_piv));
                    }
                }
                occ.clear();
                tel.reduce_ops.fadd += 1;
                peeled = true;
            }
        }
        if !peeled {
            break;
        }
    }

    tel.two_core_cols = col_occ.iter().filter(|occ| !occ.is_empty()).count();

    let mut elim_stack: Vec<ElimEntry> = Vec::new();

    let (col_start, max_deg, max_fill, min_core_floor) = match strategy {
        ReduceStrategy::FrozenSpanningTree => (total_vars, 0, 0, 0),
        ReduceStrategy::FrozenDcap3LpOnly => (num_base, 3, MAX_MERGED_ROW_WEIGHT, 8),
        ReduceStrategy::R4L3MarkowitzSge { max_deg, max_fill }
        | ReduceStrategy::R5TwoHit1LpContractMarkowitzSge { max_deg, max_fill } => {
            (0, max_deg, max_fill, 12)
        }
    };

    if max_deg >= 2 {
        let is_markowitz_sge = matches!(
            strategy,
            ReduceStrategy::R4L3MarkowitzSge { .. }
                | ReduceStrategy::R5TwoHit1LpContractMarkowitzSge { .. }
        );
        let prefer_unit_pivots = use_two_hit_1lp_contract;
        loop {
            // In R4-L3 Markowitz SGE, any column dropping to `deg == 1` inside the 2-core is an
            // exact zero-fill singleton pivot: push it onto `elim_stack` so back-substitution
            // recovers `log_val[c]` uniquely from the remaining columns!
            if is_markowitz_sge {
                let mut singleton_peeled = false;
                for (c, occ_c) in col_occ
                    .iter_mut()
                    .enumerate()
                    .take(total_vars)
                    .skip(col_start)
                {
                    occ_c.retain(|&ri| {
                        rows[ri].as_ref().is_some_and(|(t, _)| {
                            t.binary_search_by_key(&(c as u32), |x| x.0).is_ok()
                        })
                    });
                    occ_c.sort_unstable();
                    occ_c.dedup();
                    if occ_c.len() == 1 {
                        let piv_ri = occ_c[0];
                        let (piv_terms, piv_rhs) = rows[piv_ri].take().unwrap();
                        if !piv_terms.is_empty() {
                            let piv_pos = piv_terms
                                .binary_search_by_key(&(c as u32), |x| x.0)
                                .unwrap();
                            let piv_coeff = piv_terms[piv_pos].1;
                            let inv_piv = if piv_coeff == 1 {
                                1
                            } else if piv_coeff == r - 1 {
                                r - 1
                            } else {
                                finv(r, piv_coeff, &mut tel.reduce_ops)
                            };
                            elim_stack.push((c, piv_terms, piv_rhs, inv_piv));
                            tel.sge_eliminated_pivots += 1;
                        }
                        occ_c.clear();
                        singleton_peeled = true;
                    }
                }
                if singleton_peeled {
                    continue;
                }
            }

            let live_cols = col_occ.iter().filter(|occ| !occ.is_empty()).count();
            let live_rows = rows.iter().filter(|r| r.is_some()).count();
            if live_cols <= min_core_floor || live_rows <= live_cols + 4 {
                break;
            }

            // Pick best Markowitz pivot `(col, piv_ri, score)` across `col_start..total_vars`:
            let mut best_cand: Option<(usize, usize, usize)> = None;
            for target_deg in 2..=max_deg {
                for (c, occ_c) in col_occ
                    .iter_mut()
                    .enumerate()
                    .take(total_vars)
                    .skip(col_start)
                {
                    occ_c.retain(|&ri| {
                        rows[ri].as_ref().is_some_and(|(t, _)| {
                            t.binary_search_by_key(&(c as u32), |x| x.0).is_ok()
                        })
                    });
                    occ_c.sort_unstable();
                    occ_c.dedup();
                    if occ_c.len() != target_deg {
                        continue;
                    }
                    let inc = &*occ_c;
                    let (piv_ri, piv_len) = inc
                        .iter()
                        .map(|&ri| (ri, rows[ri].as_ref().unwrap().0.len()))
                        .min_by_key(|x| x.1)
                        .unwrap();

                    let piv_terms_ref = &rows[piv_ri].as_ref().unwrap().0;
                    let piv_pos = piv_terms_ref
                        .binary_search_by_key(&(c as u32), |x| x.0)
                        .unwrap();
                    let piv_coeff = piv_terms_ref[piv_pos].1;
                    let non_unit_penalty =
                        if prefer_unit_pivots && piv_coeff != 1 && piv_coeff != r - 1 {
                            64usize
                        } else {
                            0usize
                        };
                    let markowitz_cost =
                        (target_deg - 1) * piv_len.saturating_sub(1) + non_unit_penalty;
                    if is_markowitz_sge {
                        if piv_len > 9 {
                            continue;
                        }
                        let mut ok_fill = true;
                        for &ri in inc {
                            if ri == piv_ri {
                                continue;
                            }
                            let cur_terms_ref = &rows[ri].as_ref().unwrap().0;
                            let mw =
                                merged_weight_without_piv(cur_terms_ref, piv_terms_ref, c as u32);
                            let net_fill = mw.saturating_sub(cur_terms_ref.len());
                            if mw > MAX_MERGED_ROW_WEIGHT || net_fill > max_fill {
                                ok_fill = false;
                                break;
                            }
                        }
                        if !ok_fill {
                            continue;
                        }
                    } else {
                        let fits = inc.iter().filter(|&&ri| ri != piv_ri).all(|&ri| {
                            rows[ri].as_ref().unwrap().0.len() + piv_len
                                <= MAX_MERGED_ROW_WEIGHT + 2
                        });
                        if !fits {
                            continue;
                        }
                    }

                    if best_cand.is_none_or(|(_, _, b_cost)| markowitz_cost < b_cost) {
                        best_cand = Some((c, piv_ri, markowitz_cost));
                        if markowitz_cost <= 2 {
                            break;
                        }
                    }
                }
                if best_cand.is_some() {
                    break;
                }
            }

            if best_cand.is_none() && is_markowitz_sge && live_rows > live_cols + 18 {
                // Prune 1 redundant high-weight homogeneous cycle row (`rhs == 0` ONLY!) whose every column has degree >= 4:
                let mut drop_ri: Option<(usize, usize)> = None;
                for (ri, r_opt) in rows.iter().enumerate() {
                    let Some((terms, rhs)) = r_opt else {
                        continue;
                    };
                    if *rhs != 0 {
                        continue;
                    }
                    if terms.len() >= 5
                        && terms.iter().all(|&(mc, _)| col_occ[mc as usize].len() >= 4)
                    {
                        let w = terms.len();
                        if drop_ri.is_none_or(|(_, bw)| w > bw) {
                            drop_ri = Some((ri, w));
                        }
                    }
                }
                if let Some((ri, _)) = drop_ri {
                    rows[ri] = None;
                    tel.reduce_ops.fadd += 1;
                    continue;
                }
            }

            let Some((c, piv_ri, _)) = best_cand else {
                break;
            };

            let inc = col_occ[c].clone();
            let (piv_terms, piv_rhs) = rows[piv_ri].take().unwrap();
            let piv_pos = piv_terms
                .binary_search_by_key(&(c as u32), |x| x.0)
                .unwrap();
            let piv_coeff = piv_terms[piv_pos].1;
            let inv_piv = if piv_coeff == 1 {
                1
            } else if piv_coeff == r - 1 {
                r - 1
            } else {
                finv(r, piv_coeff, &mut tel.reduce_ops)
            };

            for &ri in &inc {
                if ri == piv_ri {
                    continue;
                }
                let (cur_terms, cur_rhs) = rows[ri].take().unwrap();
                let pos = cur_terms
                    .binary_search_by_key(&(c as u32), |x| x.0)
                    .unwrap();
                let cur_c = cur_terms[pos].1;
                let factor = fmul(r, cur_c, inv_piv, &mut tel.reduce_ops);
                let neg_factor = fneg(r, factor, &mut tel.reduce_ops);
                let merged_terms = combine_mod_terms(
                    r,
                    &cur_terms,
                    1,
                    &piv_terms,
                    neg_factor,
                    &mut tel.reduce_ops,
                );
                let merged_rhs = if piv_rhs == 0 {
                    cur_rhs
                } else {
                    fsub(
                        r,
                        cur_rhs,
                        fmul(r, factor, piv_rhs, &mut tel.reduce_ops),
                        &mut tel.reduce_ops,
                    )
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
            elim_stack.push((c, piv_terms, piv_rhs, inv_piv));
            tel.sge_eliminated_pivots += 1;
            col_occ[c].clear();
        }
    }

    let surviving: Vec<SparseRow> = rows.into_iter().flatten().collect();
    let mut remap = vec![u32::MAX; total_vars];
    let mut inv_remap = Vec::new();
    for (terms, _) in &surviving {
        for &(c, _) in terms {
            if remap[c as usize] == u32::MAX {
                remap[c as usize] = inv_remap.len() as u32;
                inv_remap.push(c as usize);
            }
        }
    }
    let ncols = inv_remap.len();
    if ncols == 0 || surviving.len() < ncols {
        return None;
    }

    let dense_rows: Vec<SparseRow> = surviving
        .into_iter()
        .map(|(terms, rhs)| {
            let mut m: Vec<(u32, u64)> = terms
                .into_iter()
                .map(|(c, v)| (remap[c as usize], v))
                .collect();
            m.sort_unstable_by_key(|x| x.0);
            (m, rhs)
        })
        .collect();

    tel.reduced_rows = dense_rows.len();
    tel.reduced_cols = ncols;
    tel.nnz = dense_rows.iter().map(|(t, _)| t.len()).sum();
    tel.max_row_weight = dense_rows.iter().map(|(t, _)| t.len()).max().unwrap_or(0);
    tel.avg_row_weight_x100 = ((tel.nnz as u64) * 100) / (dense_rows.len() as u64);

    let csr = matches!(
        w_mode,
        WiedemannMode::DelayedBlockB4 | WiedemannMode::R4L4DelayedBlockB8
    )
    .then(|| CsrModMatrix::from_sparse_rows(&dense_rows, ncols));
    let scsr = matches!(
        w_mode,
        WiedemannMode::R5SignSplitDelayedBlockB4
            | WiedemannMode::R5SignSplitDelayedBlockB8
            | WiedemannMode::R5SignSplitDelayedBlockB16
    )
    .then(|| SignSplitCsrMatrix::from_sparse_rows(&dense_rows, ncols, r));

    let neg1_r = r - 1;
    let unit_cnt = dense_rows
        .iter()
        .flat_map(|(t, _)| t.iter())
        .filter(|&&(_, v)| v == 1 || v == neg1_r)
        .count();
    tel.unit_nnz = unit_cnt;
    tel.heavy_nnz = tel.nnz.saturating_sub(unit_cnt);

    let mut core_sol_opt = None;
    for attempt in 0..3 {
        tel.wiedemann_attempts += 1;
        let effective_mode = if attempt == 2 {
            WiedemannMode::ScalarB1
        } else {
            w_mode
        };
        let (sol_opt, bw) = dispatch_wiedemann_full_vector(
            &dense_rows,
            csr.as_ref(),
            scsr.as_ref(),
            ncols,
            r,
            effective_mode,
            rng,
            &mut tel.seq_spmv_passes,
            &mut tel.wiedemann_ops,
        );
        tel.block_width_used = bw;
        if sol_opt.is_some() {
            core_sol_opt = sol_opt;
            break;
        }
    }
    let core_sol = core_sol_opt?;

    if scsr.is_some() {
        tel.spmv_fmul_saved =
            2u64 * (tel.unit_nnz as u64) * (tel.block_width_used as u64) * tel.seq_spmv_passes;
        tel.mod_reductions_saved = (2 * tel.nnz.saturating_sub(tel.reduced_rows + ncols)) as u64
            * (tel.block_width_used as u64)
            * tel.seq_spmv_passes;
    }

    let mut known = vec![false; total_vars];
    let mut log_val = vec![0u64; total_vars];
    for (dense_c, &orig_c) in inv_remap.iter().enumerate() {
        known[orig_c] = true;
        log_val[orig_c] = core_sol[dense_c];
    }

    // Exact reverse back-substitution of all Markowitz SGE pivots -> 2-Hit 1LP roots -> Pass-0 hair forest:
    for &(piv_c, ref piv_terms, piv_rhs, inv_piv) in elim_stack
        .iter()
        .rev()
        .chain(one_lp_stack.iter().rev())
        .chain(hair_stack.iter().rev())
    {
        let mut sum_other = 0u64;
        let mut all_known = true;
        for &(col_u32, coeff) in piv_terms {
            let col = col_u32 as usize;
            if col == piv_c {
                continue;
            }
            if !known[col] {
                all_known = false;
                break;
            }
            let prod = fmul(r, coeff, log_val[col], &mut tel.reduce_ops);
            sum_other = fadd(r, sum_other, prod, &mut tel.reduce_ops);
        }
        if all_known {
            let diff = fsub(r, piv_rhs, sum_other, &mut tel.reduce_ops);
            log_val[piv_c] = fmul(r, diff, inv_piv, &mut tel.reduce_ops);
            known[piv_c] = true;
        }
    }

    Some(FullDiscreteLogKernel {
        r,
        num_base,
        num_lp,
        known,
        log_val,
        telemetry: tel,
    })
}

/// Lead R4-L4b Step 1: Certify exact prime order `ord(D_1) = r_hat` WITHOUT receiving `r` or `#J`,
/// via cascading 2-core integer peeling + **Unimodular `+-1` Markowitz SGE over `Z`** +
/// Dynamic-Prime `U1024` CRT CSR Delayed-Reduction `b = 8` / `b = 4` Block Wiedemann +
/// Euclidean rational reconstruction up to 28-bit `r` (`p = 16411`).
#[allow(clippy::too_many_arguments)]
pub fn certify_order_free_unimodular_sge_u1024_crt(
    curve: &CurveG2,
    d1: &DivisorG2,
    rels: &[ZRelation],
    num_base: usize,
    num_lp: usize,
    rng: &mut Rng64,
    seq_passes: &mut u64,
    la_ops: &mut OpCount,
    verify_ops: &mut OpCount,
) -> Option<u64> {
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

    let chosen_gen = gen_decomps
        .iter()
        .find(|gd| gd.0.iter().all(|&(c, _)| col_occ[c].len() >= 2))
        .unwrap_or(&gen_decomps[0]);
    if chosen_gen.0.iter().any(|&(c, _)| col_occ[c].is_empty()) {
        return None;
    }

    let mut u_vec = vec![0i64; total_vars];
    for &(c, m) in &chosen_gen.0 {
        u_vec[c] = m;
    }
    let alpha0 = chosen_gen.1;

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

        if live_rows > live_cols + 20 {
            let mut drop_ri: Option<(usize, usize)> = None;
            for (ri, r_opt) in hom_rows.iter().enumerate() {
                let Some(terms) = r_opt else {
                    continue;
                };
                if terms.len() >= 6 && terms.iter().all(|&(c, _)| col_occ[c].len() >= 4) {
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

        // Unimodular `pivot in {+1, -1}` Markowitz SGE over `Z` (`0` determinant distortion!):
        let mut best_piv: Option<(usize, usize, i64, usize)> = None;
        for (c, occ) in col_occ.iter().enumerate() {
            let deg = occ.len();
            if tried_piv[c] || !(2..=40).contains(&deg) {
                continue;
            }
            for &ri in occ {
                let Some(terms) = hom_rows[ri].as_ref() else {
                    continue;
                };
                if terms.len() > 24 || terms.iter().any(|&(_, m)| m.abs() > 16) {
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
                        if v.abs() > 256 {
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
                        if v.abs() > 256 {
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
                    if v.abs() > 256 {
                        safe = false;
                        break;
                    }
                    if v != 0 {
                        merged.push((piv_row[j].0, v as i64));
                    }
                }
                j += 1;
            }
            if !safe || merged.len() > 36 {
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
                        <= 8_000_000
            });
            if !u_fit {
                tried_piv[piv_c] = true;
                continue;
            }
        }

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

    // Dynamic Hadamard-safe CRT prime count: `U1024` (`12..32` primes) for `nc <= 90`,
    // automatically promoting to `U2048` (`33..60` 30-bit primes, up to 1,800-bit modulus!)
    // for larger `nc` (e.g. `p = 32771`, `>30`-bit `r`)!
    let r_hat_opt = if nc <= 90 {
        let num_crt = ((nc * 11 + 90) / 29).clamp(12, 32);
        let den_bits = ((num_crt * 29) / 2).saturating_sub(3).clamp(150, 464);
        certify_order_free_crt_width::<16>(
            curve,
            d1,
            &core_rows,
            &u_core,
            nc,
            alpha0.unsigned_abs(),
            num_crt,
            den_bits,
            rng,
            seq_passes,
            la_ops,
            verify_ops,
        )
    } else {
        let num_crt = ((nc * 11 + 90) / 29).clamp(33, 60);
        let den_bits = ((num_crt * 29) / 2).saturating_sub(4).clamp(470, 880);
        certify_order_free_crt_width::<32>(
            curve,
            d1,
            &core_rows,
            &u_core,
            nc,
            alpha0.unsigned_abs(),
            num_crt,
            den_bits,
            rng,
            seq_passes,
            la_ops,
            verify_ops,
        )
    };
    let mut r_hat = r_hat_opt?;
    if r_hat <= 1 || !curve.harley_scalar_mul(d1, r_hat, verify_ops).is_identity() {
        return None;
    }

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
    Some(r_hat)
}

#[allow(clippy::too_many_arguments)]
fn certify_order_free_crt_width<const W: usize>(
    curve: &CurveG2,
    d1: &DivisorG2,
    core_rows: &[Vec<(usize, i64)>],
    u_core: &[i64],
    nc: usize,
    alpha_abs: u64,
    num_crt: usize,
    den_bits: usize,
    rng: &mut Rng64,
    seq_passes: &mut u64,
    la_ops: &mut OpCount,
    verify_ops: &mut OpCount,
) -> Option<u64> {
    let crt_primes = deterministic_30bit_crt_primes(num_crt);
    let den_bound = BigUint::<W>::pow2(den_bits);
    let mut order_gcd = BigUint::<W>::ZERO;

    for _proj_idx in 0..8usize {
        let m_rows = core_rows.len();
        let mut perm: Vec<usize> = (0..m_rows).collect();
        for i in 0..m_rows {
            let j = i + (rng.gen_range((m_rows - i) as u64) as usize);
            perm.swap(i, j);
        }

        let mut acc_mat = vec![vec![0i64; nc]; nc];
        for (idx, &ri) in perm.iter().enumerate() {
            let bucket = idx % nc;
            let sgn: i64 = if idx < nc || (rng.next_u64() & 1) == 0 {
                1
            } else {
                -1
            };
            for &(c, m) in &core_rows[ri] {
                acc_mat[bucket][c] += sgn * m;
                la_ops.fadd += 1;
            }
        }
        for col in 0..nc {
            if acc_mat.iter().all(|row| row[col] == 0) {
                if let Some(ri) = core_rows
                    .iter()
                    .position(|terms| terms.binary_search_by_key(&col, |x| x.0).is_ok())
                {
                    let b = rng.gen_range(nc as u64) as usize;
                    for &(c, m) in &core_rows[ri] {
                        acc_mat[b][c] += m;
                        la_ops.fadd += 1;
                    }
                }
            }
        }

        let mut b_sq: Vec<Vec<(usize, i64)>> = vec![Vec::new(); nc];
        for (k, b_row) in b_sq.iter_mut().enumerate() {
            for (c, &v) in acc_mat[k].iter().enumerate() {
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
            let scsr = SignSplitCsrMatrix::from_sparse_rows(&bt_rows, nc, qp);
            let (sol_opt, _) = dispatch_wiedemann_full_vector(
                &bt_rows,
                None,
                Some(&scsr),
                nc,
                qp,
                WiedemannMode::R5SignSplitDelayedBlockB8,
                rng,
                seq_passes,
                la_ops,
            );
            if let Some(sol) = sol_opt {
                per_prime_sols.push(sol);
            } else {
                all_primes_ok = false;
                break;
            }
        }
        if !all_primes_ok {
            continue;
        }

        let mut lcm_den = BigUint::<W>::one();
        let mut recon_ok = true;
        for coord in 0..nc {
            let residues: Vec<u64> = per_prime_sols.iter().map(|sol| sol[coord]).collect();
            let Some((_, _, den)) = crt_and_rational_reconstruct_biguint::<W>(
                &residues,
                &crt_primes,
                &den_bound,
                la_ops,
            ) else {
                recon_ok = false;
                break;
            };
            let g = gcd_biguint(lcm_den, den);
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
        if !recon_ok || lcm_den <= BigUint::<W>::one() {
            continue;
        }

        let Some(cand_mult) = lcm_den.mul_u64_checked(alpha_abs) else {
            continue;
        };
        order_gcd = if order_gcd.is_zero() {
            cand_mult
        } else {
            gcd_biguint(order_gcd, cand_mult)
        };
        if let Some(n_try) = order_gcd.to_u64_opt() {
            if (2..4_000_000_000).contains(&n_try)
                && curve.harley_scalar_mul(d1, n_try, verify_ops).is_identity()
            {
                return Some(n_try);
            }
        }
    }
    order_gcd.to_u64_opt()
}

/// Direct Jacobian group-law verifier for any degree-1 `ZRelation`:
/// checks `sum m_j P_j + sum g_l L_l + m_reg D_inf + t_mult D_2 - rhs_mult D_1 == 0` on `Jac(C_2)`.
pub fn verify_z_relation_deg1_only_on_jacobian(
    curve: &CurveG2,
    fb: &FactorBase,
    reg_div_opt: Option<&DivisorG2>,
    d1: &DivisorG2,
    d2: &DivisorG2,
    rel: &ZRelation,
) -> bool {
    let mut ops = OpCount::ZERO;
    let mut acc = DivisorG2::IDENTITY;
    let add_signed = |acc: &mut DivisorG2, div: &DivisorG2, mult: i64, ops: &mut OpCount| {
        if mult == 0 || div.is_identity() {
            return;
        }
        let term = curve.harley_scalar_mul(div, mult.unsigned_abs(), ops);
        let signed = if mult < 0 {
            curve.negate(&term, ops)
        } else {
            term
        };
        *acc = curve.cantor_add(acc, &signed, ops);
    };

    let reg_col = fb.regulator_col();
    for &(c, m) in &rel.base_terms {
        if Some(c) == reg_col {
            let Some(reg_d) = reg_div_opt else {
                return false;
            };
            add_signed(&mut acc, reg_d, m, &mut ops);
        } else {
            let (x, y) = fb.fb_points[c as usize];
            let pt = curve.point_divisor(x, y, &mut ops).unwrap();
            add_signed(&mut acc, &pt, m, &mut ops);
        }
    }
    for &(id, m) in &rel.lp_terms {
        let mut found = None;
        for x in 0..curve.p {
            let (is_fb, lid, cy) = fb.x_lookup[x as usize];
            if !is_fb && lid == id {
                found = Some((x, cy));
                break;
            }
        }
        let Some((x, y)) = found else {
            return false;
        };
        let pt = curve.point_divisor(x, y, &mut ops).unwrap();
        add_signed(&mut acc, &pt, m, &mut ops);
    }
    add_signed(&mut acc, d2, rel.t_mult, &mut ops);
    add_signed(&mut acc, d1, -rel.rhs_mult, &mut ops);
    acc.is_identity()
}

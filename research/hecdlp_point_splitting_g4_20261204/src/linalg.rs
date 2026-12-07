//! Sparse linear algebra modulo prime `r` (`u128`) for Genus-4 HECDLP:
//! - Unrestricted `Relation` (supports `2g + 1 = 9` FB entries + `2` LP vertices of degree 1 or 2,
//!   lifting the `REL_FB = 5` cap in `genus_ladder_sieve.rs`)
//! - Baseline Spanning-Tree GTTD cycle materialization + full Wiedemann
//! - Lead G4-L3 Implicit 2-Core (`[A_FB | B_LP]` unmaterialized operator + `nnz`-reducing
//!   degree-2 LP splice + single-pass Coordinate Wiedemann + Berlekamp-Massey over `Z/rZ`).

use crate::field::{ModR, OpCounter, Rng64};
use std::collections::VecDeque;

/// Canonical large-prime key: either an `F_p` abscissa (`Deg1`) or a canonical
/// irreducible-quadratic divisor (`Quad2`) for `Quad-1LP` (`(1,1,2)` cycle type).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum LpKey {
    Deg1(u32),
    Quad2 {
        q0: u32,
        q1: u32,
        vc0: u32,
        vc1: u32,
    },
}

/// One linear congruence modulo `r`:
/// `sum_{(c, w) in fb} w * x_FB[c] + sum_{(v, w) in lp} w * x_LP[v] + t_coef * d == rhs (mod r)`.
/// Note `lp` vertex IDs are `0`-indexed (`0..n_lp`).
#[derive(Clone, Debug)]
pub struct Relation {
    pub fb: Vec<(u32, u128)>,
    pub lp: Vec<(u32, u128)>,
    pub t_coef: u128,
    pub rhs: u128,
}

impl Relation {
    /// Normalize and sort duplicate column indices modulo `r`.
    pub fn canonicalize(
        mut fb: Vec<(u32, u128)>,
        mut lp: Vec<(u32, u128)>,
        t_coef: u128,
        rhs: u128,
        mr: &ModR,
        ops: &mut OpCounter,
    ) -> Self {
        merge_sparse_vec(&mut fb, mr, ops);
        merge_sparse_vec(&mut lp, mr, ops);
        Self {
            fb,
            lp,
            t_coef: t_coef % mr.r,
            rhs: rhs % mr.r,
        }
    }
}

pub fn merge_sparse_vec(v: &mut Vec<(u32, u128)>, mr: &ModR, ops: &mut OpCounter) {
    v.retain(|&(_, w)| w % mr.r != 0);
    if v.len() <= 1 {
        return;
    }
    v.sort_unstable_by_key(|&(c, _)| c);
    let mut out: Vec<(u32, u128)> = Vec::with_capacity(v.len());
    for &(c, w) in v.iter() {
        if let Some(last) = out.last_mut() {
            if last.0 == c {
                last.1 = mr.add(last.1, w, ops);
                if last.1 == 0 {
                    out.pop();
                }
                continue;
            }
        }
        out.push((c, w % mr.r));
    }
    *v = out;
}

/// Sparse linear row `(sorted (col, coeff_mod_r), rhs_mod_r)`.
pub type SparseRow = (Vec<(u32, u128)>, u128);

/// Combine `scale_a * a + scale_b * b` for sorted sparse vectors over `Z/rZ`.
pub fn combine_sparse(
    a: &[(u32, u128)],
    scale_a: u128,
    b: &[(u32, u128)],
    scale_b: u128,
    mr: &ModR,
    ops: &mut OpCounter,
) -> Vec<(u32, u128)> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let apply = |val: u128, sc: u128, ops: &mut OpCounter| -> u128 {
        if sc == 1 {
            val
        } else if sc == mr.r - 1 {
            mr.neg(val, ops)
        } else {
            mr.mul(val, sc, ops)
        }
    };
    let (mut i, mut j) = (0usize, 0usize);
    while i < a.len() || j < b.len() {
        if j == b.len() || (i < a.len() && a[i].0 < b[j].0) {
            let v = apply(a[i].1, scale_a, ops);
            if v != 0 {
                out.push((a[i].0, v));
            }
            i += 1;
        } else if i == a.len() || b[j].0 < a[i].0 {
            let v = apply(b[j].1, scale_b, ops);
            if v != 0 {
                out.push((b[j].0, v));
            }
            j += 1;
        } else {
            let va = apply(a[i].1, scale_a, ops);
            let vb = apply(b[j].1, scale_b, ops);
            let s = mr.add(va, vb, ops);
            if s != 0 {
                out.push((a[i].0, s));
            }
            i += 1;
            j += 1;
        }
    }
    out
}

/// Disjoint-set union tracking connected components and independent cycle count `E - V + 1`
/// of vertex `0` ("1", the `0LP` anchor).
#[derive(Clone, Debug)]
pub struct LpGraphDsu {
    parent: Vec<u32>,
    edges: Vec<u32>,
    verts: Vec<u32>,
}

impl LpGraphDsu {
    pub fn new() -> Self {
        Self {
            parent: vec![0],
            edges: vec![0],
            verts: vec![1],
        }
    }

    pub fn add_vertex(&mut self) -> u32 {
        let id = self.parent.len() as u32;
        self.parent.push(id);
        self.edges.push(0);
        self.verts.push(1);
        id
    }

    pub fn num_lp_vertices(&self) -> usize {
        self.parent.len() - 1
    }

    pub fn find(&mut self, mut x: u32) -> u32 {
        while self.parent[x as usize] != x {
            let gp = self.parent[self.parent[x as usize] as usize];
            self.parent[x as usize] = gp;
            x = gp;
        }
        x
    }

    /// Record a relation with `0`, `1` (`0 <-> v+1`), or `2` (`u+1 <-> v+1`) large primes.
    pub fn add_relation_lp(&mut self, lp: &[(u32, u128)]) {
        let (a, b) = match lp.len() {
            0 => (0u32, 0u32),
            1 => (0u32, lp[0].0 + 1),
            2 => (lp[0].0 + 1, lp[1].0 + 1),
            _ => return,
        };
        let (ra, rb) = (self.find(a), self.find(b));
        if ra == rb {
            self.edges[ra as usize] += 1;
        } else {
            self.parent[rb as usize] = ra;
            self.edges[ra as usize] += self.edges[rb as usize] + 1;
            self.verts[ra as usize] += self.verts[rb as usize];
        }
    }

    pub fn cycles_in_root_component(&mut self) -> i64 {
        let r0 = self.find(0) as usize;
        i64::from(self.edges[r0]) - i64::from(self.verts[r0]) + 1
    }

    pub fn in_root_component(&mut self, lp_idx: u32) -> bool {
        let r0 = self.find(0);
        self.find(lp_idx + 1) == r0
    }
}

impl Default for LpGraphDsu {
    fn default() -> Self {
        Self::new()
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LaMode {
    /// Baseline GTTD: BFS spanning-tree LP elimination + weight-1 peel + full `A^T D A` Wiedemann.
    SpanningTreeGttd,
    /// Lead G4-L3: Implicit 2-Core `[A_FB | B_LP]` peel + `nnz`-reducing deg-2 splice + single-pass Coordinate Wiedemann.
    Implicit2Core,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct LaStats {
    pub input_relations: usize,
    pub core_rows: usize,
    pub core_cols: usize,
    pub core_nnz: usize,
    pub mean_row_weight_x100: u64,
}

/// Build FB+target rows by eliminating LP columns along a BFS spanning tree rooted at `0`.
pub fn build_rows_spanning_tree(
    rels: &[Relation],
    n_fb: usize,
    n_lp: usize,
    mr: &ModR,
    ops: &mut OpCounter,
) -> Vec<SparseRow> {
    let tcol = n_fb as u32;
    let nverts = n_lp + 1; // 0 is root, 1..=n_lp are LP vertices

    let fb_and_t = |rel: &Relation| -> Vec<(u32, u128)> {
        let mut v = rel.fb.clone();
        if rel.t_coef != 0 {
            v.push((tcol, rel.t_coef));
        }
        v
    };

    if n_lp == 0 {
        return rels
            .iter()
            .filter(|rel| rel.lp.is_empty())
            .map(|rel| (fb_and_t(rel), rel.rhs))
            .collect();
    }

    let endpoints = |rel: &Relation| -> Option<(u32, u128, u32, u128)> {
        match rel.lp.len() {
            0 => Some((0, 0, 0, 0)),
            1 => Some((0, 0, rel.lp[0].0 + 1, rel.lp[0].1)),
            2 => Some((rel.lp[0].0 + 1, rel.lp[0].1, rel.lp[1].0 + 1, rel.lp[1].1)),
            _ => None,
        }
    };

    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); nverts];
    for (i, rel) in rels.iter().enumerate() {
        if let Some((a, _, b, _)) = endpoints(rel) {
            if a != b {
                adj[a as usize].push(i);
                adj[b as usize].push(i);
            }
        }
    }

    // beta[v] = Some((terms, c)) meaning: x_LP[v] = c - sum_{(col, w) in terms} w * x[col]
    let mut beta: Vec<Option<SparseRow>> = vec![None; nverts];
    beta[0] = Some((Vec::new(), 0));
    let mut is_tree = vec![false; rels.len()];
    let mut queue = VecDeque::new();
    queue.push_back(0u32);

    while let Some(u) = queue.pop_front() {
        for &ei in &adj[u as usize] {
            let rel = &rels[ei];
            let Some((a, wa, b, wb)) = endpoints(rel) else {
                continue;
            };
            let (v, wv, wu) = if a == u { (b, wb, wa) } else { (a, wa, wb) };
            if beta[v as usize].is_some() {
                continue;
            }
            is_tree[ei] = true;
            // Relation: F + wu * x_u + wv * x_v == rhs
            // Substitute x_u = c_u - B_u => F + wu * c_u - wu * B_u + wv * x_v == rhs
            // => x_v = wv^{-1} * (rhs - wu * c_u) - wv^{-1} * (F - wu * B_u)
            // So c_v = wv^{-1} * (rhs - wu * c_u), B_v = wv^{-1} * F + (-wv^{-1} * wu) * B_u!
            let inv_wv = if wv == 1 {
                1
            } else if wv == mr.r - 1 {
                mr.r - 1
            } else {
                mr.inv(wv, ops)
            };
            let (bu, cu) = beta[u as usize].clone().expect("tree parent visited");
            let fv = fb_and_t(rel);
            let wu_cu = if u == 0 { 0 } else { mr.mul(wu, cu, ops) };
            let c_v = mr.mul(inv_wv, mr.sub(rel.rhs, wu_cu, ops), ops);
            let scale_bu = if u == 0 {
                0
            } else {
                mr.neg(mr.mul(inv_wv, wu, ops), ops)
            };
            let b_v = if u == 0 {
                combine_sparse(&fv, inv_wv, &[], 0, mr, ops)
            } else {
                combine_sparse(&fv, inv_wv, &bu, scale_bu, mr, ops)
            };
            beta[v as usize] = Some((b_v, c_v));
            queue.push_back(v);
        }
    }

    let mut out = Vec::new();
    for (i, rel) in rels.iter().enumerate() {
        if is_tree[i] {
            continue;
        }
        let Some((a, wa, b, wb)) = endpoints(rel) else {
            continue;
        };
        if !rel.lp.is_empty() && (beta[a as usize].is_none() || beta[b as usize].is_none()) {
            continue;
        }
        // F + wa * (c_a - B_a) + wb * (c_b - B_b) == rhs
        // => F - wa * B_a - wb * B_b == rhs - wa * c_a - wb * c_b
        let mut terms = fb_and_t(rel);
        let mut rhs = rel.rhs;
        if a != 0 {
            let (ba, ca) = beta[a as usize].as_ref().expect("in tree");
            terms = combine_sparse(&terms, 1, ba, mr.neg(wa, ops), mr, ops);
            rhs = mr.sub(rhs, mr.mul(wa, *ca, ops), ops);
        }
        if b != 0 {
            let (bb, cb) = beta[b as usize].as_ref().expect("in tree");
            terms = combine_sparse(&terms, 1, bb, mr.neg(wb, ops), mr, ops);
            rhs = mr.sub(rhs, mr.mul(wb, *cb, ops), ops);
        }
        if !terms.is_empty() || rhs != 0 {
            out.push((terms, rhs));
        }
    }
    out
}

/// Iteratively peel columns of weight `<= 1` (`col != tcol`) and renumber surviving columns densely
/// with `tcol` placed at the last index `new_ncols - 1`.
pub fn peel_2core(
    rows: &[SparseRow],
    ncols: usize,
    tcol: u32,
    ops: &mut OpCounter,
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
    let mut stack: Vec<u32> = (0..ncols as u32)
        .filter(|&c| weight[c as usize] == 1 && c != tcol)
        .collect();

    while let Some(c) = stack.pop() {
        if weight[c as usize] != 1 {
            continue;
        }
        let Some(&ri) = col_rows[c as usize].iter().find(|&&r| alive[r as usize]) else {
            continue;
        };
        alive[ri as usize] = false;
        for &(cc, _) in &rows[ri as usize].0 {
            ops.fadd += 1;
            weight[cc as usize] -= 1;
            if weight[cc as usize] == 1 && cc != tcol {
                stack.push(cc);
            }
        }
    }

    let mut col_map = vec![u32::MAX; ncols];
    let mut next_col = 0u32;
    for c in 0..ncols {
        if (c as u32) != tcol && weight[c] > 0 {
            col_map[c] = next_col;
            next_col += 1;
        }
    }
    col_map[tcol as usize] = next_col;
    let new_tcol = next_col;
    let new_ncols = (next_col + 1) as usize;

    let mut out = Vec::new();
    for (ri, (terms, rhs)) in rows.iter().enumerate() {
        if alive[ri] && (!terms.is_empty() || *rhs != 0) {
            let mut nt: Vec<(u32, u128)> = terms
                .iter()
                .map(|&(c, v)| (col_map[c as usize], v))
                .collect();
            nt.sort_unstable_by_key(|&(c, _)| c);
            out.push((nt, *rhs));
        }
    }
    (out, new_ncols, new_tcol)
}

/// Build the Lead G4-L3 Implicit 2-Core `[A_FB | B_LP | tcol]` system:
/// 1. Assemble raw sparse rows `[FB (0..n_fb) | tcol (n_fb) | LP (n_fb+1 .. n_fb+1+n_lp)]`
/// 2. Peel all weight-`<= 1` columns (zero fill-in!)
/// 3. Splice LP columns of exact weight `2` (`nnz` strictly decreases by >= 2 per splice, while
///    leaving all degree-`>= 3` LP hubs unmaterialized so path fill never occurs!), then peel once more.
pub fn build_implicit_2core(
    rels: &[Relation],
    n_fb: usize,
    n_lp: usize,
    mr: &ModR,
    ops: &mut OpCounter,
) -> (Vec<SparseRow>, usize, u32) {
    let raw_tcol = n_fb as u32;
    let total_cols = n_fb + 1 + n_lp;
    let mut raw_rows: Vec<SparseRow> = Vec::with_capacity(rels.len());

    for rel in rels {
        let mut terms = Vec::with_capacity(rel.fb.len() + rel.lp.len() + 1);
        terms.extend_from_slice(&rel.fb);
        if rel.t_coef != 0 {
            terms.push((raw_tcol, rel.t_coef));
        }
        for &(lp_id, w) in &rel.lp {
            terms.push(((n_fb + 1) as u32 + lp_id, w));
        }
        terms.sort_unstable_by_key(|&(c, _)| c);
        if !terms.is_empty() || rel.rhs != 0 {
            raw_rows.push((terms, rel.rhs));
        }
    }

    // Peel weight-1 columns directly on raw_rows while preserving LP column range identification:
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); total_cols];
    let mut weight = vec![0u32; total_cols];
    for (ri, (terms, _)) in raw_rows.iter().enumerate() {
        for &(c, _) in terms {
            col_rows[c as usize].push(ri);
            weight[c as usize] += 1;
            ops.fadd += 1;
        }
    }

    let mut alive = vec![true; raw_rows.len()];
    let mut stack: Vec<u32> = (0..total_cols as u32)
        .filter(|&c| weight[c as usize] == 1 && c != raw_tcol)
        .collect();

    while let Some(c) = stack.pop() {
        if weight[c as usize] != 1 {
            continue;
        }
        let Some(&ri) = col_rows[c as usize].iter().find(|&&r| alive[r]) else {
            continue;
        };
        alive[ri] = false;
        for &(cc, _) in &raw_rows[ri].0 {
            ops.fadd += 1;
            weight[cc as usize] -= 1;
            if weight[cc as usize] == 1 && cc != raw_tcol {
                stack.push(cc);
            }
        }
    }

    // Splice LP columns (`c > raw_tcol`) of exact surviving weight 2 (strictly reduces nnz & dimension!):
    let lp_start = (n_fb + 1) as u32;
    for lp_col in lp_start..(total_cols as u32) {
        if weight[lp_col as usize] != 2 {
            continue;
        }
        let mut live_holders = col_rows[lp_col as usize]
            .iter()
            .copied()
            .filter(|&r| alive[r]);
        let Some(r1) = live_holders.next() else {
            continue;
        };
        let Some(r2) = live_holders.next() else {
            continue;
        };
        if r1 == r2 || live_holders.next().is_some() {
            continue;
        }
        // Avoid splicing if merged row would exceed bounded weight 8:
        if raw_rows[r1].0.len() + raw_rows[r2].0.len() > 10 {
            continue;
        }
        let w1 = raw_rows[r1]
            .0
            .iter()
            .find(|&&(c, _)| c == lp_col)
            .map(|&(_, w)| w)
            .unwrap_or(0);
        let w2 = raw_rows[r2]
            .0
            .iter()
            .find(|&&(c, _)| c == lp_col)
            .map(|&(_, w)| w)
            .unwrap_or(0);
        if w1 == 0 || w2 == 0 {
            continue;
        }
        // Eliminate lp_col: row_new = w2 * row1 - w1 * row2 (note for +-1 weights, zero multiplications!)
        let neg_w1 = mr.neg(w1, ops);
        let new_terms = combine_sparse(&raw_rows[r1].0, w2, &raw_rows[r2].0, neg_w1, mr, ops);
        let new_rhs = mr.add(
            mr.mul(w2, raw_rows[r1].1, ops),
            mr.mul(neg_w1, raw_rows[r2].1, ops),
            ops,
        );

        // Retire r1 and r2, append r_new:
        for &ri in &[r1, r2] {
            alive[ri] = false;
            for &(cc, _) in &raw_rows[ri].0 {
                weight[cc as usize] -= 1;
            }
        }
        if !new_terms.is_empty() || new_rhs != 0 {
            let r_new = raw_rows.len();
            for &(cc, _) in &new_terms {
                col_rows[cc as usize].push(r_new);
                weight[cc as usize] += 1;
            }
            raw_rows.push((new_terms, new_rhs));
            alive.push(true);
        }
    }

    let surviving: Vec<SparseRow> = raw_rows
        .into_iter()
        .zip(alive)
        .filter_map(|(r, ok)| if ok { Some(r) } else { None })
        .collect();
    peel_2core(&surviving, total_cols, raw_tcol, ops)
}

#[inline]
fn spmv(rows: &[SparseRow], x: &[u128], y: &mut [u128], mr: &ModR, ops: &mut OpCounter) {
    let neg1 = mr.r - 1;
    for (i, (terms, _)) in rows.iter().enumerate() {
        let mut acc = 0u128;
        for &(c, w) in terms {
            let xv = x[c as usize];
            if xv == 0 {
                continue;
            }
            if w == 1 {
                acc = mr.add(acc, xv, ops);
            } else if w == neg1 {
                acc = mr.sub(acc, xv, ops);
            } else {
                let prod = mr.mul(w, xv, ops);
                acc = mr.add(acc, prod, ops);
            }
        }
        y[i] = acc;
    }
}

#[inline]
fn spmv_t(rows: &[SparseRow], y: &[u128], z: &mut [u128], mr: &ModR, ops: &mut OpCounter) {
    z.fill(0);
    let neg1 = mr.r - 1;
    for (i, (terms, _)) in rows.iter().enumerate() {
        let yv = y[i];
        if yv == 0 {
            continue;
        }
        for &(c, w) in terms {
            let term = if w == 1 {
                yv
            } else if w == neg1 {
                mr.neg(yv, ops)
            } else {
                mr.mul(w, yv, ops)
            };
            z[c as usize] = mr.add(z[c as usize], term, ops);
        }
    }
}

#[inline]
fn apply_at_d_a(
    rows: &[SparseRow],
    diag: &[u128],
    v: &[u128],
    tmp: &mut [u128],
    out: &mut [u128],
    mr: &ModR,
    ops: &mut OpCounter,
) {
    spmv(rows, v, tmp, mr, ops);
    for (t, &di) in tmp.iter_mut().zip(diag.iter()) {
        *t = mr.mul(*t, di, ops);
    }
    spmv_t(rows, tmp, out, mr, ops);
}

/// Exact Berlekamp-Massey minimal linear recurrence over `Z/rZ`:
/// returns `c[0..=L]` with `c[0] = 1` and `sum_{i=0}^L c[i] s[n - i] == 0 (mod r)` for `n >= L`.
pub fn berlekamp_massey_mod_r(seq: &[u128], mr: &ModR, ops: &mut OpCounter) -> Vec<u128> {
    let mut c = vec![1u128];
    let mut b = vec![1u128];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_inv = 1u128;

    for n in 0..seq.len() {
        let mut d = seq[n];
        for i in 1..=l.min(c.len() - 1) {
            if c[i] != 0 && seq[n - i] != 0 {
                let prod = mr.mul(c[i], seq[n - i], ops);
                d = mr.add(d, prod, ops);
            }
        }
        if d == 0 {
            m += 1;
            continue;
        }
        let coef = mr.mul(d, b_inv, ops);
        let prev_c = c.clone();
        if c.len() < b.len() + m {
            c.resize(b.len() + m, 0);
        }
        for (i, &bv) in b.iter().enumerate() {
            if bv != 0 {
                let sub_t = mr.mul(coef, bv, ops);
                c[i + m] = mr.sub(c[i + m], sub_t, ops);
            }
        }
        if 2 * l <= n {
            l = n + 1 - l;
            b = prev_c;
            b_inv = mr.inv(d, ops);
            m = 1;
        } else {
            m += 1;
        }
    }
    c.truncate(l + 1);
    c
}

/// Baseline full-vector Sparse Wiedemann on `A^T D A x = A^T D b` (two Krylov passes + residual check).
pub fn wiedemann_full(
    rows: &[SparseRow],
    ncols: usize,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<Vec<u128>> {
    let nr = rows.len();
    if ncols == 0 || nr < ncols {
        return None;
    }
    if rows.iter().all(|(_, rhs)| *rhs == 0) {
        return None;
    }
    let diag: Vec<u128> = (0..nr).map(|_| 1 + rng.gen_range_u128(mr.r - 1)).collect();
    let mut tmp = vec![0u128; nr];
    for ((t, (_, rhs)), &di) in tmp.iter_mut().zip(rows.iter()).zip(diag.iter()) {
        *t = mr.mul(*rhs, di, ops);
    }
    let mut bp = vec![0u128; ncols];
    spmv_t(rows, &tmp, &mut bp, mr, ops);
    if bp.iter().all(|&x| x == 0) {
        return None;
    }

    let mut proj = Vec::new();
    if ncols <= 16 {
        for i in 0..ncols {
            proj.push((i, 1 + rng.gen_range_u128(mr.r - 1)));
        }
    } else {
        for _ in 0..16 {
            proj.push((
                rng.gen_range_u64(ncols as u64) as usize,
                1 + rng.gen_range_u128(mr.r - 1),
            ));
        }
    }

    let len = 2 * ncols + 2;
    let mut seq = Vec::with_capacity(len);
    let mut v = bp.clone();
    let mut w = vec![0u128; ncols];
    for _ in 0..len {
        let mut s = 0u128;
        for &(idx, wt) in &proj {
            let term = mr.mul(wt, v[idx], ops);
            s = mr.add(s, term, ops);
        }
        seq.push(s);
        apply_at_d_a(rows, &diag, &v, &mut tmp, &mut w, mr, ops);
        std::mem::swap(&mut v, &mut w);
    }

    let c = berlekamp_massey_mod_r(&seq, mr, ops);
    let l = c.len() - 1;
    if l == 0 || c[l] == 0 {
        return None;
    }

    let mut acc = vec![0u128; ncols];
    let mut v = bp;
    for j in 0..l {
        let coef = c[l - 1 - j];
        if coef != 0 {
            for (a, &vi) in acc.iter_mut().zip(v.iter()) {
                if vi != 0 {
                    let term = mr.mul(coef, vi, ops);
                    *a = mr.add(*a, term, ops);
                }
            }
        }
        if j + 1 < l {
            apply_at_d_a(rows, &diag, &v, &mut tmp, &mut w, mr, ops);
            std::mem::swap(&mut v, &mut w);
        }
    }

    let inv_cl = mr.neg(mr.inv(c[l], ops), ops);
    for a in acc.iter_mut() {
        *a = mr.mul(*a, inv_cl, ops);
    }

    let mut ax = vec![0u128; nr];
    spmv(rows, &acc, &mut ax, mr, ops);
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

/// Single-pass Coordinate Sparse Wiedemann extracting ONLY `x[target_col]` directly from
/// `s_k = e_{target_col}^T (A^T D A)^k (A^T D b)` (half the Krylov passes, zero vector Horner pass!).
pub fn wiedemann_target_coord(
    rows: &[SparseRow],
    ncols: usize,
    target_col: usize,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<u128> {
    let nr = rows.len();
    if ncols == 0 || nr < ncols || target_col >= ncols {
        return None;
    }
    let diag: Vec<u128> = (0..nr).map(|_| 1 + rng.gen_range_u128(mr.r - 1)).collect();
    let mut tmp = vec![0u128; nr];
    for ((t, (_, rhs)), &di) in tmp.iter_mut().zip(rows.iter()).zip(diag.iter()) {
        *t = mr.mul(*rhs, di, ops);
    }
    let mut v = vec![0u128; ncols];
    spmv_t(rows, &tmp, &mut v, mr, ops);
    if v.iter().all(|&x| x == 0) {
        return None;
    }

    let len = 2 * ncols + 2;
    let mut seq = Vec::with_capacity(len);
    let mut w = vec![0u128; ncols];
    for _ in 0..len {
        seq.push(v[target_col]);
        apply_at_d_a(rows, &diag, &v, &mut tmp, &mut w, mr, ops);
        std::mem::swap(&mut v, &mut w);
    }

    let c = berlekamp_massey_mod_r(&seq, mr, ops);
    let l = c.len() - 1;
    if l == 0 || c[l] == 0 {
        return None;
    }

    // x[target_col] = -c_L^{-1} * (s_{L-1} + c_1 s_{L-2} + ... + c_{L-1} s_0) mod r
    let mut sum = seq[l - 1];
    for i in 1..l {
        let term = mr.mul(c[i], seq[l - 1 - i], ops);
        sum = mr.add(sum, term, ops);
    }
    let inv_cl = mr.neg(mr.inv(c[l], ops), ops);
    Some(mr.mul(sum, inv_cl, ops))
}

/// Unified linear-algebra entry point returning `(Option<d_hat>, LaStats)`.
pub fn solve_target_dlog_la(
    rels: &[Relation],
    n_fb: usize,
    n_lp: usize,
    r: u128,
    mode: LaMode,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> (Option<u128>, LaStats) {
    let mr = ModR::new(r);
    let (core_rows_vec, ncols, tcol) = match mode {
        LaMode::SpanningTreeGttd => {
            let cyc_rows = build_rows_spanning_tree(rels, n_fb, n_lp, &mr, ops);
            peel_2core(&cyc_rows, n_fb + 1, n_fb as u32, ops)
        }
        LaMode::Implicit2Core => build_implicit_2core(rels, n_fb, n_lp, &mr, ops),
    };

    let core_rows = core_rows_vec.len();
    let core_nnz: usize = core_rows_vec.iter().map(|(t, _)| t.len()).sum();
    let mean_row_weight_x100 = if core_rows > 0 {
        ((core_nnz as u64) * 100) / (core_rows as u64)
    } else {
        0
    };
    let stats = LaStats {
        input_relations: rels.len(),
        core_rows,
        core_cols: ncols,
        core_nnz,
        mean_row_weight_x100,
    };

    if ncols == 0 || core_rows < ncols {
        return (None, stats);
    }
    let holds_target = core_rows_vec
        .iter()
        .any(|(t, _)| t.iter().any(|&(c, _)| c == tcol));
    if !holds_target {
        return (None, stats);
    }

    let d_opt = match mode {
        LaMode::SpanningTreeGttd => {
            wiedemann_full(&core_rows_vec, ncols, &mr, rng, ops).map(|sol| sol[tcol as usize])
        }
        LaMode::Implicit2Core => {
            wiedemann_target_coord(&core_rows_vec, ncols, tcol as usize, &mr, rng, ops).or_else(
                || {
                    wiedemann_full(&core_rows_vec, ncols, &mr, rng, ops)
                        .map(|sol| sol[tcol as usize])
                },
            )
        }
    };

    (d_opt, stats)
}

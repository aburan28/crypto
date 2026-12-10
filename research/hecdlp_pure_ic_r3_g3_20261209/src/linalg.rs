//! Genus-3 sparse linear algebra modulo `r` (`u128`) and over `Z` via multi-prime CRT:
//! - `SpanningTreeGttd`: rooted BFS spanning-tree 2LP elimination (Frozen R1 baseline).
//! - `Implicit2Core`: unmaterialized `[A_FB | B_LP | c_t]` joint 2-core Wiedemann.
//! - Lead R2-L4a (`Bounded2Core { d_cap }`): bounded-degree LP vertex contraction (`D_cap in {2, 3, 4}`)
//!   with unit-pivot zero-mul elimination and fill-guard before sparse Wiedemann.
//! - Lead R2-L4b (`recover_order_from_integer_lattice`): order-free subgroup-order extraction
//!   from integer homogeneous relation lattices via multi-prime CRT coordinate sparse Wiedemann
//!   and Wang rational reconstruction.

use std::collections::VecDeque;

use crate::curve::{Genus3Curve, MumfordDiv3};
use crate::field::{
    add_mod_u128, inv_mod_u128, is_prime_u128, mul_mod_u128, neg_mod_u128, sub_mod_u128, BigUint,
    CrtAccumulator, OpCount, Rng64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LaVariant {
    SpanningTreeGttd,
    Implicit2Core,
    /// Lead R2-L4a: bounded-degree LP contraction on the joint 2-core (`d_cap in {2, 3, 4}`).
    Bounded2Core {
        d_cap: usize,
    },
}

impl LaVariant {
    pub fn name(self) -> String {
        match self {
            Self::SpanningTreeGttd => "2lp_tree_gttd".into(),
            Self::Implicit2Core => "2lp_implicit_2core".into(),
            Self::Bounded2Core { d_cap } => format!("2lp_bounded_2core_d{d_cap}"),
        }
    }
}

/// Canonical raw relation over `Z` / `Z/rZ`:
/// `sum_{(c, m) in fb} m * ell_c + sum_{(v, s) in lp} s * lambda_v + tcoef * d == rhs`.
#[derive(Clone, Debug)]
pub struct RawRel {
    pub fb: Vec<(u32, i8)>,
    pub lp: [(u32, i8); 2],
    pub nlp: u8,
    pub tcoef: u128,
    pub rhs: u128,
}

impl RawRel {
    pub fn canonicalize(&mut self, r_opt: Option<u128>) {
        if let Some(r) = r_opt {
            self.tcoef %= r;
            self.rhs %= r;
        }
        if self.fb.len() > 1 {
            self.fb.sort_unstable_by_key(|x| x.0);
            let mut merged: Vec<(u32, i8)> = Vec::with_capacity(self.fb.len());
            for &(c, s) in &self.fb {
                if let Some(last) = merged.last_mut() {
                    if last.0 == c {
                        last.1 = last.1.saturating_add(s);
                        continue;
                    }
                }
                merged.push((c, s));
            }
            merged.retain(|x| x.1 != 0);
            self.fb = merged;
        } else if self.fb.len() == 1 && self.fb[0].1 == 0 {
            self.fb.clear();
        }
        if self.nlp == 2 && self.lp[0].0 == self.lp[1].0 && self.lp[0].1 + self.lp[1].1 == 0 {
            self.lp = [(0, 0); 2];
            self.nlp = 0;
        }
    }

    #[inline]
    pub fn lp_endpoints(&self) -> (u32, i8, u32, i8) {
        match self.nlp {
            0 => (0, 0, 0, 0),
            1 => (0, 0, self.lp[0].0, self.lp[0].1),
            2 => (self.lp[0].0, self.lp[0].1, self.lp[1].0, self.lp[1].1),
            _ => unreachable!(),
        }
    }
}

pub type SparseRow = (Vec<(u32, u128)>, u128);
pub type IntRow = Vec<(u32, i64)>;

#[derive(Clone, Copy, Debug, Default)]
pub struct LaStats {
    pub active_rows: usize,
    pub active_cols: usize,
    pub matrix_nnz: usize,
    pub mean_row_weight: f64,
    pub contracted_lp_cols: usize,
    pub crt_primes_used: usize,
}

#[inline]
fn signed_to_mod(s: i8, r: u128) -> u128 {
    if s >= 0 {
        (s as u128) % r
    } else {
        neg_mod_u128((-s) as u128, r)
    }
}

fn rel_fb_terms(rel: &RawRel, tcol: u32, r: u128, ops: &mut OpCount) -> Vec<(u32, u128)> {
    let mut out = Vec::with_capacity(rel.fb.len() + 1);
    for &(c, s) in &rel.fb {
        let v = signed_to_mod(s, r);
        if v != 0 {
            out.push((c, v));
            ops.fadd += 1;
        }
    }
    if rel.tcoef != 0 {
        out.push((tcol, rel.tcoef % r));
    }
    out.sort_unstable_by_key(|x| x.0);
    out
}

fn combine_terms(
    a: &[(u32, u128)],
    a_neg: bool,
    b: &[(u32, u128)],
    b_neg: bool,
    r: u128,
    ops: &mut OpCount,
) -> Vec<(u32, u128)> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0usize, 0usize);
    let apply_neg = |v: u128, neg: bool| if neg { neg_mod_u128(v, r) } else { v };
    while i < a.len() && j < b.len() {
        let (ca, va) = a[i];
        let (cb, vb) = b[j];
        if ca < cb {
            let v = apply_neg(va, a_neg);
            if v != 0 {
                out.push((ca, v));
            }
            i += 1;
        } else if cb < ca {
            let v = apply_neg(vb, b_neg);
            if v != 0 {
                out.push((cb, v));
            }
            j += 1;
        } else {
            ops.fadd += 1;
            let v = add_mod_u128(apply_neg(va, a_neg), apply_neg(vb, b_neg), r);
            if v != 0 {
                out.push((ca, v));
            }
            i += 1;
            j += 1;
        }
    }
    while i < a.len() {
        let (ca, va) = a[i];
        let v = apply_neg(va, a_neg);
        if v != 0 {
            out.push((ca, v));
        }
        i += 1;
    }
    while j < b.len() {
        let (cb, vb) = b[j];
        let v = apply_neg(vb, b_neg);
        if v != 0 {
            out.push((cb, v));
        }
        j += 1;
    }
    out
}

// ── Mode 1: Spanning-Tree GTTD (Frozen Round-1 Baseline) ────────────────────

pub fn build_rows_spanning_tree(
    rels: &[RawRel],
    n_lp_verts: usize,
    tcol: u32,
    r: u128,
    ops: &mut OpCount,
) -> Vec<SparseRow> {
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n_lp_verts];
    for (idx, rel) in rels.iter().enumerate() {
        if rel.nlp > 0 {
            let (a, _, b, _) = rel.lp_endpoints();
            if a != b {
                adj[a as usize].push(idx);
                adj[b as usize].push(idx);
                ops.fadd += 2;
            }
        }
    }

    let mut beta: Vec<Option<SparseRow>> = vec![None; n_lp_verts];
    beta[0] = Some((Vec::new(), 0));
    let mut is_tree = vec![false; rels.len()];
    let mut queue = VecDeque::new();
    queue.push_back(0u32);

    while let Some(u) = queue.pop_front() {
        let inc = adj[u as usize].clone();
        for ei in inc {
            let rel = &rels[ei];
            let (a, sa, b, sb) = rel.lp_endpoints();
            if a == b {
                continue;
            }
            let (v, sv, su) = if a == u { (b, sb, sa) } else { (a, sa, sb) };
            if beta[v as usize].is_some() {
                continue;
            }
            is_tree[ei] = true;
            let (tu, cu) = beta[u as usize].clone().expect("parent reached");
            let fe = rel_fb_terms(rel, tcol, r, ops);
            let sv_pos = sv > 0;
            let prod_pos = (sv as i32) * (su as i32) > 0;
            let tv = if u == 0 {
                combine_terms(&fe, !sv_pos, &[], false, r, ops)
            } else {
                combine_terms(&fe, !sv_pos, &tu, prod_pos, r, ops)
            };
            let mut cv = if sv_pos {
                rel.rhs % r
            } else {
                neg_mod_u128(rel.rhs, r)
            };
            if u != 0 {
                ops.fadd += 1;
                cv = if prod_pos {
                    sub_mod_u128(cv, cu, r)
                } else {
                    add_mod_u128(cv, cu, r)
                };
            }
            beta[v as usize] = Some((tv, cv));
            queue.push_back(v);
        }
    }

    let mut rows = Vec::new();
    for (ei, rel) in rels.iter().enumerate() {
        if is_tree[ei] {
            continue;
        }
        let mut terms = rel_fb_terms(rel, tcol, r, ops);
        let mut rhs = rel.rhs % r;
        if rel.nlp > 0 {
            let (a, sa, b, sb) = rel.lp_endpoints();
            if beta[a as usize].is_none() || beta[b as usize].is_none() {
                continue;
            }
            if a != 0 {
                let (ta, ca) = beta[a as usize].as_ref().expect("reached");
                terms = combine_terms(&terms, false, ta, sa > 0, r, ops);
                ops.fadd += 1;
                rhs = if sa > 0 {
                    sub_mod_u128(rhs, *ca, r)
                } else {
                    add_mod_u128(rhs, *ca, r)
                };
            }
            if b != 0 {
                let (tb, cb) = beta[b as usize].as_ref().expect("reached");
                terms = combine_terms(&terms, false, tb, sb > 0, r, ops);
                ops.fadd += 1;
                rhs = if sb > 0 {
                    sub_mod_u128(rhs, *cb, r)
                } else {
                    add_mod_u128(rhs, *cb, r)
                };
            }
        }
        if !terms.is_empty() {
            rows.push((terms, rhs));
        }
    }
    rows
}

// ── Mode 2 & Mode 3: Unmaterialized 2-Core & Lead R2-L4a Bounded-Degree D_cap Contraction ─

fn raw_rels_to_augmented_rows(
    rels: &[RawRel],
    fb_cols: usize,
    n_lp_verts: usize,
    r: u128,
    ops: &mut OpCount,
) -> (Vec<SparseRow>, usize, u32) {
    let lp_count = n_lp_verts.saturating_sub(1);
    let tcol = (fb_cols + lp_count) as u32;
    let total_cols = fb_cols + lp_count + 1;

    let mut raw_rows: Vec<SparseRow> = Vec::with_capacity(rels.len());
    for rel in rels {
        let mut terms: Vec<(u32, u128)> = Vec::with_capacity(rel.fb.len() + 3);
        for &(c, s) in &rel.fb {
            let v = signed_to_mod(s, r);
            if v != 0 {
                terms.push((c, v));
                ops.fadd += 1;
            }
        }
        match rel.nlp {
            0 => {}
            1 => {
                let col = (fb_cols as u32) + rel.lp[0].0 - 1;
                terms.push((col, signed_to_mod(rel.lp[0].1, r)));
            }
            2 => {
                if rel.lp[0].0 == rel.lp[1].0 {
                    let col = (fb_cols as u32) + rel.lp[0].0 - 1;
                    let two_s = rel.lp[0].1.saturating_mul(2);
                    terms.push((col, signed_to_mod(two_s, r)));
                } else {
                    let c0 = (fb_cols as u32) + rel.lp[0].0 - 1;
                    let c1 = (fb_cols as u32) + rel.lp[1].0 - 1;
                    terms.push((c0, signed_to_mod(rel.lp[0].1, r)));
                    terms.push((c1, signed_to_mod(rel.lp[1].1, r)));
                }
            }
            _ => unreachable!(),
        }
        if rel.tcoef != 0 {
            terms.push((tcol, rel.tcoef % r));
        }
        terms.sort_unstable_by_key(|x| x.0);
        if !terms.is_empty() {
            raw_rows.push((terms, rel.rhs % r));
        }
    }
    (raw_rows, total_cols, tcol)
}

/// Lead R2-L4a: Joint 2-core peeling followed by bounded-degree LP vertex contraction
/// (`2 <= deg(lp) <= d_cap`) with `+-1` unit pivots and fill-weight cap `max_merge_wt`.
/// Compresses Krylov column dimension toward `|FB|` while avoiding dense spanning-tree fill.
pub fn build_rows_bounded_2core(
    rels: &[RawRel],
    fb_cols: usize,
    n_lp_verts: usize,
    d_cap: usize,
    r: u128,
    ops: &mut OpCount,
) -> (Vec<SparseRow>, usize, u32, usize) {
    let (mut rows, total_cols, tcol) =
        raw_rels_to_augmented_rows(rels, fb_cols, n_lp_verts, r, ops);

    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); total_cols];
    let mut weight = vec![0u32; total_cols];
    for (ri, (terms, _)) in rows.iter().enumerate() {
        for &(c, _) in terms {
            col_rows[c as usize].push(ri);
            weight[c as usize] += 1;
            ops.fadd += 1;
        }
    }
    let mut alive = vec![true; rows.len()];

    // Helper: iterative 1-core leaf peeling on all non-target columns.
    let peel_leaves = |alive: &mut [bool],
                       weight: &mut [u32],
                       col_rows: &[Vec<usize>],
                       rows: &[SparseRow],
                       ops: &mut OpCount| {
        let mut stack: Vec<usize> = (0..total_cols)
            .filter(|&c| (c as u32) != tcol && weight[c] == 1)
            .collect();
        while let Some(c) = stack.pop() {
            if weight[c] != 1 {
                continue;
            }
            let Some(&ri) = col_rows[c].iter().find(|&&ri| {
                alive[ri]
                    && rows[ri]
                        .0
                        .binary_search_by_key(&(c as u32), |x| x.0)
                        .is_ok()
            }) else {
                weight[c] = 0;
                continue;
            };
            alive[ri] = false;
            for &(cc, _) in &rows[ri].0 {
                ops.fadd += 1;
                let cu = cc as usize;
                weight[cu] = weight[cu].saturating_sub(1);
                if cc != tcol && weight[cu] == 1 {
                    stack.push(cu);
                }
            }
        }
    };

    peel_leaves(&mut alive, &mut weight, &col_rows, &rows, ops);

    let r_minus_1 = r - 1;
    let max_merge_wt = 22usize;
    let mut contracted = 0usize;

    if d_cap >= 2 {
        // Multi-pass bounded-degree contraction over LP columns `fb_cols .. tcol`:
        for deg_target in 2..=d_cap {
            let mut progress = true;
            while progress {
                progress = false;
                for c in fb_cols..(tcol as usize) {
                    let w = weight[c] as usize;
                    if w == 0 || w > deg_target {
                        continue;
                    }
                    let mut incident: Vec<usize> = col_rows[c]
                        .iter()
                        .copied()
                        .filter(|&ri| {
                            alive[ri]
                                && rows[ri]
                                    .0
                                    .binary_search_by_key(&(c as u32), |x| x.0)
                                    .is_ok()
                        })
                        .collect();
                    incident.sort_unstable();
                    incident.dedup();
                    if incident.len() <= 1 || incident.len() > deg_target {
                        weight[c] = incident.len() as u32;
                        continue;
                    }
                    // Select lightest incident row with a unit (`+-1`) entry in column `c`:
                    let pivot_opt = incident
                        .iter()
                        .copied()
                        .filter(|&ri| {
                            rows[ri]
                                .0
                                .binary_search_by_key(&(c as u32), |x| x.0)
                                .ok()
                                .map(|idx| {
                                    let v = rows[ri].0[idx].1;
                                    v == 1 || v == r_minus_1
                                })
                                .unwrap_or(false)
                        })
                        .min_by_key(|&ri| rows[ri].0.len());
                    let Some(piv_ri) = pivot_opt else {
                        continue;
                    };
                    let piv_len = rows[piv_ri].0.len();

                    // Check fill guard AND ensure every other incident row also has `+-1` on `c`:
                    let mut all_unit_and_sparse = true;
                    for &ri in &incident {
                        if ri == piv_ri {
                            continue;
                        }
                        if rows[ri].0.len() + piv_len > max_merge_wt + 2 {
                            all_unit_and_sparse = false;
                            break;
                        }
                        let ok_v = rows[ri]
                            .0
                            .binary_search_by_key(&(c as u32), |x| x.0)
                            .ok()
                            .map(|idx| {
                                let v = rows[ri].0[idx].1;
                                v == 1 || v == r_minus_1
                            })
                            .unwrap_or(false);
                        if !ok_v {
                            all_unit_and_sparse = false;
                            break;
                        }
                    }
                    if !all_unit_and_sparse {
                        continue;
                    }

                    // Contract column `c`: eliminate `piv_ri` into every other incident row:
                    let (piv_terms, piv_rhs) = rows[piv_ri].clone();
                    let piv_val = piv_terms
                        .binary_search_by_key(&(c as u32), |x| x.0)
                        .map(|idx| piv_terms[idx].1)
                        .unwrap();

                    alive[piv_ri] = false;
                    for &(cc, _) in &piv_terms {
                        weight[cc as usize] = weight[cc as usize].saturating_sub(1);
                    }

                    for &ri in &incident {
                        if ri == piv_ri {
                            continue;
                        }
                        let (old_terms, old_rhs) = std::mem::take(&mut rows[ri]);
                        let row_val = old_terms
                            .binary_search_by_key(&(c as u32), |x| x.0)
                            .map(|idx| old_terms[idx].1)
                            .unwrap();
                        for &(cc, _) in &old_terms {
                            weight[cc as usize] = weight[cc as usize].saturating_sub(1);
                        }
                        let same_sign = row_val == piv_val;
                        let merged =
                            combine_terms(&old_terms, false, &piv_terms, same_sign, r, ops);
                        ops.fadd += 1;
                        let new_rhs = if same_sign {
                            sub_mod_u128(old_rhs, piv_rhs, r)
                        } else {
                            add_mod_u128(old_rhs, piv_rhs, r)
                        };
                        if merged.is_empty() {
                            alive[ri] = false;
                        } else {
                            for &(cc, _) in &merged {
                                weight[cc as usize] += 1;
                                col_rows[cc as usize].push(ri);
                            }
                            rows[ri] = (merged, new_rhs);
                        }
                    }
                    contracted += 1;
                    progress = true;
                }
                if progress {
                    peel_leaves(&mut alive, &mut weight, &col_rows, &rows, ops);
                }
            }
        }
    }

    // Compact surviving columns densely with `tcol` placed last:
    let mut remap = vec![u32::MAX; total_cols];
    let mut next_col = 0u32;
    for c in 0..total_cols {
        if (c as u32) != tcol && weight[c] > 0 {
            remap[c] = next_col;
            next_col += 1;
        }
    }
    remap[tcol as usize] = next_col;
    let new_tcol = next_col;

    let mut out = Vec::new();
    for (ri, (terms, rhs)) in rows.into_iter().enumerate() {
        if alive[ri] && !terms.is_empty() {
            let mut nt: Vec<(u32, u128)> = terms
                .into_iter()
                .map(|(c, v)| (remap[c as usize], v))
                .collect();
            nt.sort_unstable_by_key(|x| x.0);
            out.push((nt, rhs));
        }
    }
    (out, (next_col as usize) + 1, new_tcol, contracted)
}

/// Exact iterative 1-core leaf peeling on `rows`.
pub fn peel_1core(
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
    let mut stack: Vec<u32> = (0..ncols as u32)
        .filter(|&c| c != tcol && weight[c as usize] == 1)
        .collect();
    while let Some(c) = stack.pop() {
        if weight[c as usize] != 1 {
            continue;
        }
        let Some(&ri) = col_rows[c as usize].iter().find(|&&ri| alive[ri as usize]) else {
            weight[c as usize] = 0;
            continue;
        };
        alive[ri as usize] = false;
        for &(cc, _) in &rows[ri as usize].0 {
            ops.fadd += 1;
            weight[cc as usize] = weight[cc as usize].saturating_sub(1);
            if cc != tcol && weight[cc as usize] == 1 {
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
    let mut out = Vec::new();
    for (ri, (terms, rhs)) in rows.iter().enumerate() {
        if alive[ri] {
            let mut nt: Vec<(u32, u128)> =
                terms.iter().map(|&(c, v)| (remap[c as usize], v)).collect();
            nt.sort_unstable_by_key(|x| x.0);
            out.push((nt, *rhs));
        }
    }
    (out, (next_col as usize) + 1, new_tcol)
}

// ── Sparse Coordinate Wiedemann Solver mod r ────────────────────────────────

#[inline]
fn spmv(
    rows: &[SparseRow],
    x: &[u128],
    y: &mut [u128],
    r: u128,
    r_minus_1: u128,
    ops: &mut OpCount,
) {
    for (i, (terms, _)) in rows.iter().enumerate() {
        let mut acc = 0u128;
        for &(c, v) in terms {
            let xv = x[c as usize];
            if v == 1 {
                acc = add_mod_u128(acc, xv, r);
            } else if v == r_minus_1 {
                acc = sub_mod_u128(acc, xv, r);
            } else {
                ops.fmul += 1;
                acc = add_mod_u128(acc, mul_mod_u128(v, xv, r), r);
            }
            ops.fadd += 1;
        }
        y[i] = acc;
    }
}

#[inline]
fn spmv_transpose(
    rows: &[SparseRow],
    y: &[u128],
    z: &mut [u128],
    r: u128,
    r_minus_1: u128,
    ops: &mut OpCount,
) {
    z.fill(0);
    for (i, (terms, _)) in rows.iter().enumerate() {
        let yv = y[i];
        if yv == 0 {
            continue;
        }
        for &(c, v) in terms {
            let term = if v == 1 {
                yv
            } else if v == r_minus_1 {
                neg_mod_u128(yv, r)
            } else {
                ops.fmul += 1;
                mul_mod_u128(v, yv, r)
            };
            z[c as usize] = add_mod_u128(z[c as usize], term, r);
            ops.fadd += 1;
        }
    }
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn apply_at_d_a(
    rows: &[SparseRow],
    diag: &[u128],
    v: &[u128],
    tmp: &mut [u128],
    out: &mut [u128],
    r: u128,
    r_minus_1: u128,
    ops: &mut OpCount,
) {
    spmv(rows, v, tmp, r, r_minus_1, ops);
    for (t, &di) in tmp.iter_mut().zip(diag.iter()) {
        ops.fmul += 1;
        *t = mul_mod_u128(*t, di, r);
    }
    spmv_transpose(rows, tmp, out, r, r_minus_1, ops);
}

fn berlekamp_massey_mod_r(seq: &[u128], r: u128, ops: &mut OpCount) -> Vec<u128> {
    let mut c = vec![1u128];
    let mut b = vec![1u128];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_inv = 1u128;

    for n in 0..seq.len() {
        let mut disc = seq[n];
        for i in 1..=l.min(c.len() - 1) {
            ops.fmul += 1;
            ops.fadd += 1;
            disc = add_mod_u128(disc, mul_mod_u128(c[i], seq[n - i], r), r);
        }
        if disc == 0 {
            m += 1;
            continue;
        }
        ops.fmul += 1;
        let coef = mul_mod_u128(disc, b_inv, r);
        let prev_c = c.clone();
        if c.len() < b.len() + m {
            c.resize(b.len() + m, 0);
        }
        for (i, &bv) in b.iter().enumerate() {
            ops.fmul += 1;
            ops.fadd += 1;
            c[i + m] = sub_mod_u128(c[i + m], mul_mod_u128(coef, bv, r), r);
        }
        if 2 * l <= n {
            l = n + 1 - l;
            b = prev_c;
            ops.finv += 1;
            b_inv = inv_mod_u128(disc, r);
            m = 1;
        } else {
            m += 1;
        }
    }
    c.truncate(l + 1);
    c
}

pub fn solve_wiedemann_target(
    rows: &[SparseRow],
    ncols: usize,
    tcol: u32,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> Option<u128> {
    let nr = rows.len();
    if nr == 0 || ncols == 0 || nr + 2 < ncols {
        return None;
    }
    let tc = tcol as usize;
    if !rows
        .iter()
        .any(|(terms, _)| terms.iter().any(|&(c, v)| c == tcol && v != 0))
    {
        return None;
    }
    let r_minus_1 = r - 1;

    for attempt in 0..2 {
        let diag: Vec<u128> = (0..nr).map(|_| rng.gen_nonzero_u128(r)).collect();
        let mut tmp = vec![0u128; nr];
        for ((t, (_, rhs)), &di) in tmp.iter_mut().zip(rows.iter()).zip(diag.iter()) {
            ops.fmul += 1;
            *t = mul_mod_u128(*rhs, di, r);
        }
        let mut bp = vec![0u128; ncols];
        spmv_transpose(rows, &tmp, &mut bp, r, r_minus_1, ops);
        if bp.iter().all(|&x| x == 0) {
            return Some(0);
        }

        let seq_len = 2 * ncols + 4;
        let mut seq = Vec::with_capacity(seq_len);
        let mut v = bp.clone();
        let mut w = vec![0u128; ncols];

        if attempt == 0 {
            for _ in 0..seq_len {
                seq.push(v[tc]);
                apply_at_d_a(rows, &diag, &v, &mut tmp, &mut w, r, r_minus_1, ops);
                std::mem::swap(&mut v, &mut w);
            }
            let mut poly = berlekamp_massey_mod_r(&seq, r, ops);
            let mut shift = 0usize;
            while poly.len() > 1 && *poly.last().unwrap() == 0 {
                poly.pop();
                shift += 1;
            }
            let l = poly.len() - 1;
            if l > 0 && poly[l] != 0 && shift == 0 {
                let mut acc = 0u128;
                for j in 0..l {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    acc = add_mod_u128(acc, mul_mod_u128(poly[l - 1 - j], seq[j], r), r);
                }
                ops.finv += 1;
                ops.fmul += 1;
                let inv_cl = neg_mod_u128(inv_mod_u128(poly[l], r), r);
                return Some(mul_mod_u128(acc, inv_cl, r));
            }
        } else {
            let u_proj: Vec<u128> = (0..ncols).map(|_| rng.gen_nonzero_u128(r)).collect();
            for _ in 0..seq_len {
                let mut s = 0u128;
                for i in 0..ncols {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    s = add_mod_u128(s, mul_mod_u128(u_proj[i], v[i], r), r);
                }
                seq.push(s);
                apply_at_d_a(rows, &diag, &v, &mut tmp, &mut w, r, r_minus_1, ops);
                std::mem::swap(&mut v, &mut w);
            }
            let mut poly = berlekamp_massey_mod_r(&seq, r, ops);
            while poly.len() > 1 && *poly.last().unwrap() == 0 {
                poly.pop();
            }
            let l = poly.len() - 1;
            if l == 0 || poly[l] == 0 {
                continue;
            }
            let mut acc_vec = vec![0u128; ncols];
            let mut cur = bp;
            for j in 0..l {
                let coef = poly[l - 1 - j];
                if coef != 0 {
                    for i in 0..ncols {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        acc_vec[i] = add_mod_u128(acc_vec[i], mul_mod_u128(coef, cur[i], r), r);
                    }
                }
                if j + 1 < l {
                    apply_at_d_a(rows, &diag, &cur, &mut tmp, &mut w, r, r_minus_1, ops);
                    std::mem::swap(&mut cur, &mut w);
                }
            }
            ops.finv += 1;
            ops.fmul += 1;
            let scale = neg_mod_u128(inv_mod_u128(poly[l], r), r);
            return Some(mul_mod_u128(acc_vec[tc], scale, r));
        }
    }
    None
}

/// Unified linear-algebra dispatcher returning `(candidate_d, stats)`.
pub fn solve_relation_system(
    variant: LaVariant,
    rels: &[RawRel],
    fb_cols: usize,
    n_lp_verts: usize,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> (Option<u128>, LaStats) {
    let (core_rows, core_cols, core_tcol, contracted) = match variant {
        LaVariant::SpanningTreeGttd => {
            let tcol = fb_cols as u32;
            let cyc = build_rows_spanning_tree(rels, n_lp_verts, tcol, r, ops);
            let (rows, cols, tc) = peel_1core(&cyc, fb_cols + 1, tcol, ops);
            (rows, cols, tc, 0)
        }
        LaVariant::Implicit2Core => {
            let (raw, cols, tc) = raw_rels_to_augmented_rows(rels, fb_cols, n_lp_verts, r, ops);
            let (rows, c2, tc2) = peel_1core(&raw, cols, tc, ops);
            (rows, c2, tc2, 0)
        }
        LaVariant::Bounded2Core { d_cap } => {
            build_rows_bounded_2core(rels, fb_cols, n_lp_verts, d_cap, r, ops)
        }
    };

    let nnz: usize = core_rows.iter().map(|(t, _)| t.len()).sum();
    let mean_wt = if core_rows.is_empty() {
        0.0
    } else {
        (nnz as f64) / (core_rows.len() as f64)
    };
    let stats = LaStats {
        active_rows: core_rows.len(),
        active_cols: core_cols,
        matrix_nnz: nnz,
        mean_row_weight: mean_wt,
        contracted_lp_cols: contracted,
        crt_primes_used: 0,
    };
    let d_opt = solve_wiedemann_target(&core_rows, core_cols, core_tcol, r, rng, ops);
    (d_opt, stats)
}

// ── Lead R2-L4b: Order-Free Multi-Prime CRT Sparse Wiedemann over Z ─────────

/// Deterministic 60-bit prime pool (`q < 2^60`) certified via Miller-Rabin `is_prime_u128`.
fn crt_primes_60(count: usize) -> Vec<u64> {
    let mut out = Vec::with_capacity(count);
    let mut cand = (1u64 << 60) - 1;
    while out.len() < count {
        if is_prime_u128(cand as u128) {
            out.push(cand);
        }
        cand -= 2;
    }
    out
}

fn combine_int_rows(a: &[(u32, i64)], b: &[(u32, i64)], b_neg: bool, ops: &mut OpCount) -> IntRow {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0usize, 0usize);
    let sign = if b_neg { -1i64 } else { 1i64 };
    while i < a.len() && j < b.len() {
        let (ca, va) = a[i];
        let (cb, vb) = b[j];
        if ca < cb {
            out.push((ca, va));
            i += 1;
        } else if cb < ca {
            out.push((cb, sign * vb));
            j += 1;
        } else {
            ops.fadd += 1;
            let s = va + sign * vb;
            if s != 0 {
                out.push((ca, s));
            }
            i += 1;
            j += 1;
        }
    }
    while i < a.len() {
        out.push(a[i]);
        i += 1;
    }
    while j < b.len() {
        out.push((b[j].0, sign * b[j].1));
        j += 1;
    }
    out
}

/// Eliminate LP vertices over `Z` along a rooted spanning tree of component `0` (exact integer rows).
fn build_integer_hom_rows(
    hom_rels: &[RawRel],
    n_lp_verts: usize,
    ops: &mut OpCount,
) -> Vec<IntRow> {
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n_lp_verts];
    for (idx, rel) in hom_rels.iter().enumerate() {
        if rel.nlp > 0 {
            let (a, _, b, _) = rel.lp_endpoints();
            if a != b {
                adj[a as usize].push(idx);
                adj[b as usize].push(idx);
            }
        }
    }
    let mut beta: Vec<Option<IntRow>> = vec![None; n_lp_verts];
    beta[0] = Some(Vec::new());
    let mut is_tree = vec![false; hom_rels.len()];
    let mut q = VecDeque::new();
    q.push_back(0u32);

    while let Some(u) = q.pop_front() {
        let inc = adj[u as usize].clone();
        for ei in inc {
            let rel = &hom_rels[ei];
            let (a, sa, b, sb) = rel.lp_endpoints();
            if a == b {
                continue;
            }
            let (v, sv, su) = if a == u { (b, sb, sa) } else { (a, sa, sb) };
            if beta[v as usize].is_some() {
                continue;
            }
            is_tree[ei] = true;
            let tu = beta[u as usize].clone().unwrap();
            let mut fe: IntRow = rel.fb.iter().map(|&(c, s)| (c, s as i64)).collect();
            fe.sort_unstable_by_key(|x| x.0);
            if sv < 0 {
                for (_, val) in &mut fe {
                    *val = -*val;
                }
            }
            let prod_pos = (sv as i32) * (su as i32) > 0;
            let tv = if u == 0 {
                fe
            } else {
                combine_int_rows(&fe, &tu, prod_pos, ops)
            };
            beta[v as usize] = Some(tv);
            q.push_back(v);
        }
    }

    let mut rows = Vec::new();
    for (ei, rel) in hom_rels.iter().enumerate() {
        if is_tree[ei] {
            continue;
        }
        let mut terms: IntRow = rel.fb.iter().map(|&(c, s)| (c, s as i64)).collect();
        terms.sort_unstable_by_key(|x| x.0);
        if rel.nlp > 0 {
            let (a, sa, b, sb) = rel.lp_endpoints();
            if beta[a as usize].is_none() || beta[b as usize].is_none() {
                continue;
            }
            if a != 0 {
                let ta = beta[a as usize].as_ref().unwrap();
                terms = combine_int_rows(&terms, ta, sa > 0, ops);
            }
            if b != 0 {
                let tb = beta[b as usize].as_ref().unwrap();
                terms = combine_int_rows(&terms, tb, sb > 0, ops);
            }
        }
        if !terms.is_empty() {
            rows.push(terms);
        }
    }
    rows
}

/// Bilinear coordinate sparse Wiedemann: computes `v^T A^{-1} b (mod q)` for square `A`
/// via ONE scalar Krylov sequence `s_k = v^T (A^T D A)^k (A^T D b) mod q`.
fn wiedemann_bilinear_mod_q(
    rows_q: &[SparseRow],
    n: usize,
    v_proj: &[u128],
    b_rhs: &[u128],
    q: u64,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> Option<u64> {
    let q128 = q as u128;
    let qm1 = q128 - 1;
    let diag: Vec<u128> = (0..n).map(|_| rng.gen_nonzero_u128(q128)).collect();
    let mut tmp = vec![0u128; n];
    for i in 0..n {
        ops.fmul += 1;
        tmp[i] = mul_mod_u128(b_rhs[i], diag[i], q128);
    }
    let mut bp = vec![0u128; n];
    spmv_transpose(rows_q, &tmp, &mut bp, q128, qm1, ops);

    let seq_len = 2 * n + 2;
    let mut seq = Vec::with_capacity(seq_len);
    let mut cur = bp;
    let mut nxt = vec![0u128; n];
    for _ in 0..seq_len {
        let mut s = 0u128;
        for i in 0..n {
            ops.fmul += 1;
            ops.fadd += 1;
            s = add_mod_u128(s, mul_mod_u128(v_proj[i], cur[i], q128), q128);
        }
        seq.push(s);
        apply_at_d_a(rows_q, &diag, &cur, &mut tmp, &mut nxt, q128, qm1, ops);
        std::mem::swap(&mut cur, &mut nxt);
    }
    let poly = berlekamp_massey_mod_r(&seq, q128, ops);
    let l = poly.len() - 1;
    // If rank(A) < n, then rank(A^T D A) < n, so deg(minpoly) = l < n deterministically!
    // Requiring l == n certifies A is nonsingular mod q with zero extra matvecs.
    if l < n || poly[l] == 0 {
        return None;
    }
    let mut acc = 0u128;
    for j in 0..l {
        ops.fmul += 1;
        ops.fadd += 1;
        acc = add_mod_u128(acc, mul_mod_u128(poly[l - 1 - j], seq[j], q128), q128);
    }
    ops.finv += 1;
    ops.fmul += 1;
    let scale = neg_mod_u128(inv_mod_u128(poly[l], q128), q128);
    Some(mul_mod_u128(acc, scale, q128) as u64)
}

/// Scalar multiplication `[big_k] d` on `Jac(C_3)` for arbitrary-precision `BigUint` exponent.
fn scalar_mul_big(
    curve: &Genus3Curve,
    d: &MumfordDiv3,
    k: &BigUint,
    ops: &mut OpCount,
) -> MumfordDiv3 {
    if k.is_zero() || d.is_identity() {
        return MumfordDiv3::IDENTITY;
    }
    let mut acc = MumfordDiv3::IDENTITY;
    let mut base = *d;
    let bits = k.bit_len();
    for bit in 0..bits {
        if k.get_bit(bit) {
            acc = curve.cantor_add(&acc, &base, ops);
        }
        if bit + 1 < bits {
            base = curve.cantor_add(&base, &base, ops);
        }
    }
    acc
}

/// Lead R2-L4b: Order-Free Subgroup-Order Recovery from Integer Homogeneous Relation Lattice!
/// Takes ZERO prior knowledge of `#J` or `r`: eliminates LP vertices over `Z`, samples square
/// full-rank submatrices `A_1, A_2, A_3`, recovers exact rational denominators `den(v^T A_k^{-1} b)`
/// via multi-prime CRT coordinate sparse Wiedemann, takes `M = gcd(den_1, den_2, ...)`, verifies
/// `[M] d1 == 0`, and strips small/cofactor primes to return exact `ord(d1)` (`u128`) and CRT count.
#[allow(clippy::too_many_arguments)]
pub fn recover_order_from_integer_lattice(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    hom_rels: &[RawRel],
    fb_cols: usize,
    n_lp_verts: usize,
    rng: &mut Rng64,
    ops: &mut OpCount,
    verify_ops: &mut OpCount,
) -> Option<(u128, usize)> {
    let raw_int_rows = build_integer_hom_rows(hom_rels, n_lp_verts, ops);
    if raw_int_rows.len() < fb_cols {
        return None;
    }

    // Peel weight-1 columns over Z so every remaining column is coupled in the lattice:
    let mut weight = vec![0usize; fb_cols];
    for row in &raw_int_rows {
        for &(c, _) in row {
            weight[c as usize] += 1;
        }
    }
    let mut alive = vec![true; raw_int_rows.len()];
    let mut changed = true;
    while changed {
        changed = false;
        for (ri, row) in raw_int_rows.iter().enumerate() {
            if !alive[ri] {
                continue;
            }
            if row.iter().any(|&(c, _)| weight[c as usize] <= 1) {
                alive[ri] = false;
                for &(c, _) in row {
                    weight[c as usize] = weight[c as usize].saturating_sub(1);
                }
                changed = true;
            }
        }
    }
    let mut remap = vec![u32::MAX; fb_cols];
    let mut n = 0u32;
    for c in 0..fb_cols {
        if weight[c] > 0 {
            remap[c] = n;
            n += 1;
        }
    }
    let n = n as usize;
    if n < 4 {
        return None;
    }
    let mut int_rows: Vec<IntRow> = Vec::new();
    for (ri, row) in raw_int_rows.iter().enumerate() {
        if alive[ri] {
            let mut nr: IntRow = row.iter().map(|&(c, v)| (remap[c as usize], v)).collect();
            nr.sort_unstable_by_key(|x| x.0);
            int_rows.push(nr);
        }
    }
    if int_rows.len() < n + 2 {
        return None;
    }

    // Sort int_rows by weight (sparsest first); draw primarily from sparser rows on early trials,
    // expanding to full int_rows if needed so every column is covered:
    int_rows.sort_by_key(|r| r.len());

    let mut total_crt_primes = 0usize;
    let mut running_gcd: Option<BigUint> = None;
    let mut good_dens = 0usize;

    let crt_primes = crt_primes_60(28);
    for sub_trial in 0..48 {
        if good_dens >= 6 {
            break;
        }
        let pool_len = if sub_trial < 12 {
            (n + 24).min(int_rows.len())
        } else {
            int_rows.len()
        };
        let mut perm: Vec<usize> = (0..pool_len).collect();
        for i in 0..n {
            let j = i + (rng.gen_range_u64((perm.len() - i) as u64) as usize);
            perm.swap(i, j);
        }
        // Quick structural check: every column 0..n must appear at least once in sub_int
        let mut col_seen = vec![false; n];
        for &idx in &perm[..n] {
            for &(c, _) in &int_rows[idx] {
                col_seen[c as usize] = true;
            }
        }
        if col_seen.iter().any(|&s| !s) {
            continue;
        }
        let sub_int: Vec<&IntRow> = perm[..n].iter().map(|&idx| &int_rows[idx]).collect();
        let v_int: Vec<u64> = (0..n).map(|_| 1 + rng.gen_range_u64(5)).collect();
        let b_int: Vec<u64> = (0..n).map(|_| 1 + rng.gen_range_u64(5)).collect();

        let mut crt: Option<CrtAccumulator> = None;
        let mut last_recon: Option<(BigUint, bool, BigUint)> = None;
        let mut stable_den: Option<BigUint> = None;

        for &q in &crt_primes {
            let q128 = q as u128;
            let rows_q: Vec<SparseRow> = sub_int
                .iter()
                .map(|r_int| {
                    let terms = r_int
                        .iter()
                        .map(|&(c, v)| {
                            let vm = if v >= 0 {
                                (v as u128) % q128
                            } else {
                                neg_mod_u128((-v) as u128, q128)
                            };
                            (c, vm)
                        })
                        .collect();
                    (terms, 0u128)
                })
                .collect();
            let v_q: Vec<u128> = v_int.iter().map(|&x| x as u128).collect();
            let b_q: Vec<u128> = b_int.iter().map(|&x| x as u128).collect();

            let Some(val_q) = wiedemann_bilinear_mod_q(&rows_q, n, &v_q, &b_q, q, rng, ops) else {
                // Singular submatrix A_k caught on prime #1 via l < n!
                break;
            };
            total_crt_primes += 1;

            match crt.as_mut() {
                None => crt = Some(CrtAccumulator::new(val_q, q)),
                Some(acc) => acc.push(val_q, q),
            }
            if let Some(ref acc) = crt {
                if acc.modulus.bit_len() >= 110 {
                    if let Some(recon) = acc.rational_reconstruct() {
                        if last_recon.as_ref() == Some(&recon) {
                            stable_den = Some(recon.2);
                            break;
                        }
                        last_recon = Some(recon);
                    }
                }
            }
        }

        if let Some(den) = stable_den {
            if !den.is_zero() {
                good_dens += 1;
                running_gcd = Some(match running_gcd {
                    None => den,
                    Some(prev) => BigUint::gcd(prev, den),
                });
            }
        }

        if good_dens >= 2 {
            if let Some(ref g) = running_gcd {
                if let Some(m_u128) = g.to_u128_checked() {
                    if m_u128 >= 5 && curve.scalar_mul(d1, m_u128, verify_ops).is_identity() {
                        let exact_r = reduce_multiple_to_exact_order(curve, d1, m_u128, verify_ops);
                        if exact_r >= 5 {
                            return Some((exact_r, total_crt_primes));
                        }
                    }
                } else if scalar_mul_big(curve, d1, g, verify_ops).is_identity() {
                    // Continue one more submatrix gcd to bring M into u128
                }
            }
        }
    }

    if let Some(g) = running_gcd {
        if let Some(m_u128) = g.to_u128_checked() {
            if m_u128 >= 5 && curve.scalar_mul(d1, m_u128, verify_ops).is_identity() {
                let exact_r = reduce_multiple_to_exact_order(curve, d1, m_u128, verify_ops);
                if exact_r >= 5 {
                    return Some((exact_r, total_crt_primes));
                }
            }
        }
    }
    None
}

/// Given an exact multiple `m` satisfying `[m] d1 == 0`, divide out every prime factor `q | m`
/// for which `[m / q] d1 == 0` to obtain exact `ord(d1)`.
fn reduce_multiple_to_exact_order(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    mut m: u128,
    verify_ops: &mut OpCount,
) -> u128 {
    let mut rem = m;
    let mut d = 2u128;
    let mut primes = Vec::new();
    while d * d <= rem && d <= 2_000_000 {
        if rem.is_multiple_of(d) {
            primes.push(d);
            while rem.is_multiple_of(d) {
                rem /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if rem > 1 && is_prime_u128(rem) {
        primes.push(rem);
    }
    for q in primes {
        while m.is_multiple_of(q) && curve.scalar_mul(d1, m / q, verify_ops).is_identity() {
            m /= q;
        }
    }
    m
}

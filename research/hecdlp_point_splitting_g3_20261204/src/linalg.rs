//! Genus-3 sparse linear algebra modulo prime subgroup order `r` (`u128`), implementing
//! Lead G3-L4 head-to-head comparison:
//! - `SpanningTreeGttd` (`2LP-Tree`): standard rooted BFS spanning-tree path materialization.
//! - `ShortestCycleBfs` (`Lead G3-L4a`): iterative LP 2-core peeling + online gain-graph
//!   shortest-cycle BFS basis (including frustrated odd-gain cycle `2*lambda_u` pinning).
//! - `Implicit2Core` (`Lead G3-L4b`): joint FB+LP 2-core peeling + unmaterialized
//!   `[A_FB | B_LP | c_target]` zero-fill sparse operator coordinate Wiedemann mod `r`.

use std::collections::VecDeque;

use crate::field::{
    add_mod_u128, inv_mod_u128, mul_mod_u128, neg_mod_u128, sub_mod_u128, OpCount, Rng64,
};

/// Linear-algebra / 2LP-elimination strategy.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LaVariant {
    /// Baseline GTTD: single rooted BFS spanning tree from LP vertex `0` + peel + Wiedemann.
    SpanningTreeGttd,
    /// Lead G3-L4a: LP 2-core peel + gain-graph shortest-cycle BFS basis + peel + Wiedemann.
    ShortestCycleBfs,
    /// Lead G3-L4b: joint FB+LP 2-core peel + unmaterialized `[A_FB | B_LP | c_t]` Wiedemann.
    Implicit2Core,
}

impl LaVariant {
    pub fn name(self) -> &'static str {
        match self {
            Self::SpanningTreeGttd => "2lp_tree_gttd",
            Self::ShortestCycleBfs => "2lp_shortest_cycle_bfs",
            Self::Implicit2Core => "2lp_implicit_2core",
        }
    }
}

/// Canonical raw relation over `Z/rZ`:
/// `sum_{(c, m) in fb} m * ell_c + sum_{(v, s) in lp} s * lambda_v + tcoef * d == rhs (mod r)`.
/// At genus 3, a relation has at most `2g + 1 = 7` factor-base terms and at most `2` LP terms.
#[derive(Clone, Debug)]
pub struct RawRel {
    pub fb: Vec<(u32, i8)>,
    pub lp: [(u32, i8); 2],
    pub nlp: u8,
    pub tcoef: u128,
    pub rhs: u128,
}

impl RawRel {
    /// Canonicalize duplicate FB columns and cancel/merge duplicate LP vertices inside one relation.
    pub fn canonicalize(&mut self, r: u128) {
        self.tcoef %= r;
        self.rhs %= r;
        if self.fb.len() > 1 {
            self.fb.sort_unstable_by_key(|x| x.0);
            let mut merged: Vec<(u32, i8)> = Vec::with_capacity(self.fb.len());
            for &(c, s) in &self.fb {
                if let Some(last) = merged.last_mut() {
                    if last.0 == c {
                        last.1 += s;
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
            // Opposite-sign duplicate LP cancels into a 0LP relation!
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

/// Sparse linear equation `sum_{(col, val)} val * x[col] == rhs (mod r)` with sorted unique columns.
pub type SparseRow = (Vec<(u32, u128)>, u128);

/// Telemetry from a linear-algebra attempt.
#[derive(Clone, Copy, Debug, Default)]
pub struct LaStats {
    pub active_rows: usize,
    pub active_cols: usize,
    pub matrix_nnz: usize,
    pub mean_row_weight: f64,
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
        out.push((tcol, rel.tcoef));
    }
    out.sort_unstable_by_key(|x| x.0);
    out
}

/// Merge `a_sign * A + b_sign * B` (`a_sign, b_sign in {-1, +1}`) in sorted column order.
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

// ── Mode 1: Spanning-Tree GTTD (`2LP-Tree` Baseline) ────────────────────────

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

    // beta[v] = Some((T_v, c_v)) represents lambda_v == c_v - T_v(x) (mod r)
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
            // lambda_v = sv * rhs - sv*su * cu - (sv * F_e - sv*su * T_u)
            let sv_pos = sv > 0;
            let prod_pos = (sv as i32) * (su as i32) > 0;
            let tv = if u == 0 {
                combine_terms(&fe, !sv_pos, &[], false, r, ops)
            } else {
                combine_terms(&fe, !sv_pos, &tu, prod_pos, r, ops)
            };
            let mut cv = if sv_pos {
                rel.rhs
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
        let mut rhs = rel.rhs;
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

// ── Mode 2: Lead G3-L4a Gain-Graph Shortest-Cycle BFS Basis ─────────────────

#[derive(Clone)]
struct GraphEdge {
    u: u32,
    su: i8,
    v: u32,
    sv: i8,
    terms: Vec<(u32, u128)>,
    rhs: u128,
}

pub fn build_rows_shortest_cycle_bfs(
    rels: &[RawRel],
    n_lp_verts: usize,
    tcol: u32,
    r: u128,
    ops: &mut OpCount,
) -> Vec<SparseRow> {
    // Step 1: Iterative 2-core leaf peeling on LP vertices 1..n_lp_verts
    let mut alive_rel = vec![true; rels.len()];
    let mut lp_inc: Vec<Vec<usize>> = vec![Vec::new(); n_lp_verts];
    let mut lp_deg = vec![0u32; n_lp_verts];
    for (idx, rel) in rels.iter().enumerate() {
        match rel.nlp {
            0 => {}
            1 => {
                let v = rel.lp[0].0 as usize;
                lp_inc[v].push(idx);
                lp_deg[v] += 1;
                ops.fadd += 1;
            }
            2 => {
                let u = rel.lp[0].0 as usize;
                let v = rel.lp[1].0 as usize;
                lp_inc[u].push(idx);
                lp_deg[u] += 1;
                if u != v {
                    lp_inc[v].push(idx);
                    lp_deg[v] += 1;
                } else {
                    // Self-loop `(u, s), (u, s)` determines 2*lambda_u on its own -> +2 degree!
                    lp_deg[u] += 1;
                }
                ops.fadd += 2;
            }
            _ => unreachable!(),
        }
    }

    let mut stack: Vec<usize> = (1..n_lp_verts).filter(|&v| lp_deg[v] == 1).collect();
    while let Some(v) = stack.pop() {
        if lp_deg[v] != 1 {
            continue;
        }
        let Some(&ri) = lp_inc[v].iter().find(|&&ri| alive_rel[ri]) else {
            lp_deg[v] = 0;
            continue;
        };
        alive_rel[ri] = false;
        let rel = &rels[ri];
        match rel.nlp {
            1 => {
                lp_deg[v] = 0;
            }
            2 => {
                let a = rel.lp[0].0 as usize;
                let b = rel.lp[1].0 as usize;
                lp_deg[a] = lp_deg[a].saturating_sub(1);
                if a != b {
                    lp_deg[b] = lp_deg[b].saturating_sub(1);
                    let other = if a == v { b } else { a };
                    if other >= 1 && lp_deg[other] == 1 {
                        stack.push(other);
                    }
                }
            }
            _ => {}
        }
        ops.fadd += 1;
    }

    // Order surviving relations: 0LP first, then 1LP, then 2LP (lightest FB weight first).
    let mut order: Vec<usize> = (0..rels.len()).filter(|&i| alive_rel[i]).collect();
    order.sort_by_key(|&i| (rels[i].nlp, rels[i].fb.len()));

    let inv2 = inv_mod_u128(2, r);
    let mut rows: Vec<SparseRow> = Vec::new();
    let mut edges: Vec<GraphEdge> = Vec::new();
    let mut adj: Vec<Vec<(u32, usize)>> = vec![Vec::new(); n_lp_verts];

    // Scratch buffers for local shortest-path BFS
    let mut seen_stamp = vec![0u32; n_lp_verts];
    let mut parent_v = vec![0u32; n_lp_verts];
    let mut parent_e = vec![0usize; n_lp_verts];
    let mut cur_stamp = 1u32;

    for idx in order {
        let rel = &rels[idx];
        let terms_e = rel_fb_terms(rel, tcol, r, ops);
        let rhs_e = rel.rhs;

        if rel.nlp == 0 {
            if !terms_e.is_empty() {
                rows.push((terms_e, rhs_e));
            }
            continue;
        }

        let (u, su, v, sv) = rel.lp_endpoints();

        // Find shortest path from `u` to `v` in current graph `adj` via BFS:
        let found_path = if u == v {
            Some(Vec::new())
        } else {
            cur_stamp = cur_stamp.wrapping_add(1);
            if cur_stamp == 0 {
                seen_stamp.fill(0);
                cur_stamp = 1;
            }
            let mut q = VecDeque::new();
            seen_stamp[u as usize] = cur_stamp;
            q.push_back(u);
            let mut reached = false;
            'bfs: while let Some(curr) = q.pop_front() {
                for &(nxt, e_id) in &adj[curr as usize] {
                    ops.fadd += 1;
                    if seen_stamp[nxt as usize] != cur_stamp {
                        seen_stamp[nxt as usize] = cur_stamp;
                        parent_v[nxt as usize] = curr;
                        parent_e[nxt as usize] = e_id;
                        if nxt == v {
                            reached = true;
                            break 'bfs;
                        }
                        q.push_back(nxt);
                    }
                }
            }
            if reached {
                let mut path = Vec::new();
                let mut cur = v;
                while cur != u {
                    let pv = parent_v[cur as usize];
                    let pe = parent_e[cur as usize];
                    path.push((pv, cur, pe));
                    cur = pv;
                }
                path.reverse();
                Some(path)
            } else {
                None
            }
        };

        let Some(path) = found_path else {
            // Unreachable so far -> insert edge into graph (no cycle yet)
            let eid = edges.len();
            edges.push(GraphEdge {
                u,
                su,
                v,
                sv,
                terms: terms_e,
                rhs: rhs_e,
            });
            adj[u as usize].push((v, eid));
            adj[v as usize].push((u, eid));
            continue;
        };

        // Check whether vertex `0` appears along the shortest path `u = w_0 -> ... -> w_k = v`:
        let zero_pos = if u == 0 {
            Some(0usize)
        } else {
            path.iter().position(|&(_, nxt, _)| nxt == 0).map(|p| p + 1)
        };

        if let Some(z_idx) = zero_pos {
            // Path passes through vertex 0! Propagate 0 -> u and 0 -> v independently,
            // eliminating all LP unknowns along a cycle of length |path| + 1!
            let (tu, cu) = propagate_from_zero(&path[..z_idx], true, &edges, r, ops);
            let (tv, cv) = propagate_from_zero(&path[z_idx..], false, &edges, r, ops);
            let mut cyc_terms = terms_e.clone();
            let mut cyc_rhs = rhs_e;
            if u != 0 {
                cyc_terms = combine_terms(&cyc_terms, false, &tu, su > 0, r, ops);
                ops.fadd += 1;
                cyc_rhs = if su > 0 {
                    sub_mod_u128(cyc_rhs, cu, r)
                } else {
                    add_mod_u128(cyc_rhs, cu, r)
                };
            }
            if v != 0 {
                cyc_terms = combine_terms(&cyc_terms, false, &tv, sv > 0, r, ops);
                ops.fadd += 1;
                cyc_rhs = if sv > 0 {
                    sub_mod_u128(cyc_rhs, cv, r)
                } else {
                    add_mod_u128(cyc_rhs, cv, r)
                };
            }
            if !cyc_terms.is_empty() {
                rows.push((cyc_terms, cyc_rhs));
            }
            // Insert `e` into `adj` so later cycles can shortcut across `e`!
            let eid = edges.len();
            edges.push(GraphEdge {
                u,
                su,
                v,
                sv,
                terms: terms_e,
                rhs: rhs_e,
            });
            adj[u as usize].push((v, eid));
            adj[v as usize].push((u, eid));
        } else {
            // Path stays strictly inside LP vertices >= 1:
            // Maintain lambda_{w_j} = sigma * lambda_u + c_acc - T_acc(x)
            let mut sigma: i8 = 1;
            let mut c_acc: u128 = 0;
            let mut t_acc: Vec<(u32, u128)> = Vec::new();
            for &(prev_w, next_w, eid) in &path {
                let ge = &edges[eid];
                let (sa, sb) = if ge.u == prev_w && ge.v == next_w {
                    (ge.su, ge.sv)
                } else {
                    (ge.sv, ge.su)
                };
                // lambda_{next} = sb * (rhs_ge - T_ge - sa * (sigma * lambda_u + c_acc - T_acc))
                let sb_pos = sb > 0;
                let prod_pos = (sb as i32) * (sa as i32) > 0;
                sigma = if prod_pos { -sigma } else { sigma };
                t_acc = combine_terms(&ge.terms, !sb_pos, &t_acc, prod_pos, r, ops);
                let mut next_c = if sb_pos {
                    ge.rhs
                } else {
                    neg_mod_u128(ge.rhs, r)
                };
                ops.fadd += 1;
                next_c = if prod_pos {
                    sub_mod_u128(next_c, c_acc, r)
                } else {
                    add_mod_u128(next_c, c_acc, r)
                };
                c_acc = next_c;
            }

            // Closing edge `e`: terms_e + su * lambda_u + sv * (sigma * lambda_u + c_acc - t_acc) == rhs_e
            let lambda_u_coef = (su as i32) + (sv as i32) * (sigma as i32);
            let comb_terms = combine_terms(&terms_e, false, &t_acc, sv > 0, r, ops);
            ops.fadd += 1;
            let comb_rhs = if sv > 0 {
                sub_mod_u128(rhs_e, c_acc, r)
            } else {
                add_mod_u128(rhs_e, c_acc, r)
            };

            if lambda_u_coef == 0 {
                // Balanced (even-gain) cycle! lambda_u cancels identically!
                if !comb_terms.is_empty() {
                    rows.push((comb_terms, comb_rhs));
                }
                if u != v {
                    let eid = edges.len();
                    edges.push(GraphEdge {
                        u,
                        su,
                        v,
                        sv,
                        terms: terms_e,
                        rhs: rhs_e,
                    });
                    adj[u as usize].push((v, eid));
                    adj[v as usize].push((u, eid));
                }
            } else {
                // Frustrated (odd-gain) cycle: +-2 * lambda_u + comb_terms == comb_rhs (mod r).
                // Scale by (+-2)^{-1} mod r to create a virtual 1LP pinning edge (0 <-> u)!
                debug_assert!(lambda_u_coef == 2 || lambda_u_coef == -2);
                let scale = if lambda_u_coef == 2 {
                    inv2
                } else {
                    neg_mod_u128(inv2, r)
                };
                let mut pin_terms = Vec::with_capacity(comb_terms.len());
                for &(col, val) in &comb_terms {
                    ops.fmul += 1;
                    let sv_val = mul_mod_u128(val, scale, r);
                    if sv_val != 0 {
                        pin_terms.push((col, sv_val));
                    }
                }
                ops.fmul += 1;
                let pin_rhs = mul_mod_u128(comb_rhs, scale, r);
                if u != v {
                    let eid = edges.len();
                    edges.push(GraphEdge {
                        u,
                        su,
                        v,
                        sv,
                        terms: terms_e,
                        rhs: rhs_e,
                    });
                    adj[u as usize].push((v, eid));
                    adj[v as usize].push((u, eid));
                }
                let pin_id = edges.len();
                edges.push(GraphEdge {
                    u: 0,
                    su: 0,
                    v: u,
                    sv: 1,
                    terms: pin_terms,
                    rhs: pin_rhs,
                });
                adj[0].push((u, pin_id));
                adj[u as usize].push((0, pin_id));
            }
        }
    }
    rows
}

/// Propagate `lambda_w = c_w - T_w(x)` outward from vertex `0` along `seg`.
/// If `reverse` is true, `seg` goes `u -> ... -> 0`, so we walk `seg` in reverse `0 -> ... -> u`.
fn propagate_from_zero(
    seg: &[(u32, u32, usize)],
    reverse: bool,
    edges: &[GraphEdge],
    r: u128,
    ops: &mut OpCount,
) -> (Vec<(u32, u128)>, u128) {
    let mut t_acc: Vec<(u32, u128)> = Vec::new();
    let mut c_acc: u128 = 0;
    if reverse {
        for &(a, b, eid) in seg.iter().rev() {
            // Walking from `b` (closer to 0) to `a` (closer to u)
            step_from_known(b, a, &edges[eid], &mut t_acc, &mut c_acc, r, ops);
        }
    } else {
        for &(a, b, eid) in seg.iter() {
            // Walking from `a` (closer to 0) to `b` (closer to v)
            step_from_known(a, b, &edges[eid], &mut t_acc, &mut c_acc, r, ops);
        }
    }
    (t_acc, c_acc)
}

fn step_from_known(
    known_v: u32,
    next_v: u32,
    ge: &GraphEdge,
    t_acc: &mut Vec<(u32, u128)>,
    c_acc: &mut u128,
    r: u128,
    ops: &mut OpCount,
) {
    let (s_known, s_next) = if ge.u == known_v && ge.v == next_v {
        (ge.su, ge.sv)
    } else {
        (ge.sv, ge.su)
    };
    let next_pos = s_next > 0;
    let prod_pos = (s_next as i32) * (s_known as i32) > 0;
    *t_acc = if known_v == 0 {
        combine_terms(&ge.terms, !next_pos, &[], false, r, ops)
    } else {
        combine_terms(&ge.terms, !next_pos, t_acc, prod_pos, r, ops)
    };
    let mut nc = if next_pos {
        ge.rhs
    } else {
        neg_mod_u128(ge.rhs, r)
    };
    if known_v != 0 {
        ops.fadd += 1;
        nc = if prod_pos {
            sub_mod_u128(nc, *c_acc, r)
        } else {
            add_mod_u128(nc, *c_acc, r)
        };
    }
    *c_acc = nc;
}

// ── Mode 3: Lead G3-L4b Implicit 2-Core Unmaterialized `[A_FB | B_LP | c_t]` ─

pub fn build_rows_implicit_2core(
    rels: &[RawRel],
    fb_cols: usize,
    n_lp_verts: usize,
    r: u128,
    ops: &mut OpCount,
) -> (Vec<SparseRow>, usize, u32) {
    // Column layout before peeling:
    //   0 .. fb_cols                 -> factor-base columns
    //   fb_cols .. fb_cols+n_lp-1    -> LP vertices 1 .. n_lp_verts-1
    //   fb_cols + n_lp - 1           -> target column `d`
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
                    // Same-sign self-loop: 2 * s * lambda_v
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
            terms.push((tcol, rel.tcoef));
        }
        terms.sort_unstable_by_key(|x| x.0);
        if !terms.is_empty() {
            raw_rows.push((terms, rel.rhs));
        }
    }

    peel_1core(&raw_rows, total_cols, tcol, ops)
}

// ── Exact 1-Core Leaf Peeling & Sparse Wiedemann Solver mod r ───────────────

/// Iteratively remove all non-target columns of weight `<= 1` (exact joint 2-core reduction).
/// Renumbers surviving columns densely with `tcol` placed last.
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

/// Berlekamp-Massey minimal polynomial synthesis over `F_r` (`c[0] = 1`, `sum_{i=0}^L c[i] s[n-i] = 0`).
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

/// Solve `A x = rhs (mod r)` for the target coordinate `x[tcol]` via coordinate sparse Wiedemann
/// on `M = A^T D A`, `b' = A^T D rhs`, with full-vector reconstruction fallback if needed.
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
    // Ensure target column actually appears in at least one row!
    if !rows
        .iter()
        .any(|(terms, _)| terms.iter().any(|&(c, v)| c == tcol && v != 0))
    {
        return None;
    }

    let r_minus_1 = r - 1;

    // Try up to 2 random diagonal preconditioners D in F_r*:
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
            // Fast unit-vector target coordinate Wiedemann (`s_k = v[tc]`, zero reconstruction SpMVs!)
            for _ in 0..seq_len {
                seq.push(v[tc]);
                apply_at_d_a(rows, &diag, &v, &mut tmp, &mut w, r, r_minus_1, ops);
                std::mem::swap(&mut v, &mut w);
            }
            let mut poly = berlekamp_massey_mod_r(&seq, r, ops);
            // Strip any trailing zero coefficients if `M` had a harmless zero mode outside im(M):
            let mut shift = 0usize;
            while poly.len() > 1 && *poly.last().unwrap() == 0 {
                poly.pop();
                shift += 1;
            }
            let l = poly.len() - 1;
            if l > 0 && poly[l] != 0 && shift + l < seq.len() {
                let mut acc = 0u128;
                for j in 0..l {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    acc = add_mod_u128(acc, mul_mod_u128(poly[l - 1 - j], seq[shift + j], r), r);
                }
                if shift == 0 {
                    ops.finv += 1;
                    ops.fmul += 1;
                    let inv_cl = neg_mod_u128(inv_mod_u128(poly[l], r), r);
                    return Some(mul_mod_u128(acc, inv_cl, r));
                }
            }
        } else {
            // Dense random projection fallback + full vector Horner evaluation:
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

/// Top-level dispatcher executing `variant` on `rels` and returning `(candidate_d, stats)`.
pub fn solve_relation_system(
    variant: LaVariant,
    rels: &[RawRel],
    fb_cols: usize,
    n_lp_verts: usize,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> (Option<u128>, LaStats) {
    let (core_rows, core_cols, core_tcol) = match variant {
        LaVariant::SpanningTreeGttd => {
            let tcol = fb_cols as u32;
            let cyc = build_rows_spanning_tree(rels, n_lp_verts, tcol, r, ops);
            peel_1core(&cyc, fb_cols + 1, tcol, ops)
        }
        LaVariant::ShortestCycleBfs => {
            let tcol = fb_cols as u32;
            let cyc = build_rows_shortest_cycle_bfs(rels, n_lp_verts, tcol, r, ops);
            peel_1core(&cyc, fb_cols + 1, tcol, ops)
        }
        LaVariant::Implicit2Core => build_rows_implicit_2core(rels, fb_cols, n_lp_verts, r, ops),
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
    };
    let d_opt = solve_wiedemann_target(&core_rows, core_cols, core_tcol, r, rng, ops);
    (d_opt, stats)
}

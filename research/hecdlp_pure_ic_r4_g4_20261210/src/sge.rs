//! Pure Index Calculus sparse linear algebra over `Z/rZ` and `Z`:
//! - `0LP / 1LP / 2LP` large-prime component/cycle tracking (`LpGraphDsu`)
//! - Frozen-R1/R2 BFS spanning-tree fundamental-cycle path materialization (`build_rows_spanning_tree`)
//! - Bounded-degree `D_cap` (`d_cap in {0, 2, 3, 4}`) 2-core LP graph contraction (`build_bounded_2core`)
//!   with exact reverse-chronological LP back-substitution stack (`EliminatedLpRule`) for full-kernel
//!   multi-target discrete-log reconstruction
//! - Frozen-R2 Scalar Sparse Wiedemann + Berlekamp-Massey (`wiedemann_right_kernel_with_stats`,
//!   `wiedemann_target_ratio`, `wiedemann_full`)
//! - Division-free `+-1` integer cycle extraction + Multi-Prime CRT `Z`-relation lattice determinant
//!   `gcd` (`IntCycleExtractor`, `certify_lattice_multiple_crt`) for pure-IC `#J(C_4)(F_p)` certification
//!   and Order-Free HECDLP (`r_opt = None`).

use std::collections::{HashMap, VecDeque};

use crate::field::{is_prime_u64, BigUint, Fp, ModR, OpCounter, Rng64};

/// Canonical large-prime vertex key across odd/even hyperelliptic and plane-quintic models.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum LpKey {
    /// Canonical degree-1 affine prime divisor `(x, y_can)` (`0 < y_can <= (p-1)/2` or `y = 0`).
    Deg1(u32),
    /// Canonical irreducible-quadratic prime divisor `[x^2 + q1 x + q0, vc0 + vc1 x]`.
    Quad2 {
        q0: u32,
        q1: u32,
        vc0: u32,
        vc1: u32,
    },
    /// Canonical projective point `[X0 : X1 : X2]` on the Recillas-Smith plane quintic `D'_4`.
    PlanePt([u64; 3]),
}

/// Exact integer relation `sum_j fb[j] * [P_j] + sum_k lps[k] * [L_k] + alpha * D_1 + beta * D_2 = 0`
/// in `Jac(C_4)(F_p)` prior to modular reduction by subgroup order `r`.
#[derive(Clone, Debug)]
pub struct IntRelation {
    pub fb: Vec<(usize, i64)>,
    pub lps: Vec<(usize, i8)>,
    pub alpha: i128,
    pub beta: i128,
}

impl IntRelation {
    pub fn canonicalize(&mut self) {
        self.fb.sort_unstable_by_key(|&(c, _)| c);
        let mut merged_fb: Vec<(usize, i64)> = Vec::with_capacity(self.fb.len());
        for &(col, w) in &self.fb {
            if w == 0 {
                continue;
            }
            if let Some(last) = merged_fb.last_mut() {
                if last.0 == col {
                    last.1 += w;
                    if last.1 == 0 {
                        merged_fb.pop();
                    }
                    continue;
                }
            }
            merged_fb.push((col, w));
        }
        self.fb = merged_fb;

        self.lps.sort_unstable_by_key(|&(id, _)| id);
        let mut merged_lp: Vec<(usize, i8)> = Vec::with_capacity(self.lps.len());
        for &(id, s) in &self.lps {
            if s == 0 {
                continue;
            }
            if let Some(last) = merged_lp.last_mut() {
                if last.0 == id {
                    last.1 += s;
                    if last.1 == 0 {
                        merged_lp.pop();
                    }
                    continue;
                }
            }
            merged_lp.push((id, s));
        }
        self.lps = merged_lp;
    }

    pub fn to_mod_r(&self, mr: &ModR, ops: &mut OpCounter) -> Relation {
        let map_i128 = |v: i128, ops: &mut OpCounter| -> u128 {
            if v >= 0 {
                (v as u128) % mr.r
            } else {
                let abs_mod = v.unsigned_abs() % mr.r;
                mr.neg(abs_mod, ops)
            }
        };
        let mut fb_out = Vec::with_capacity(self.fb.len());
        for &(col, w) in &self.fb {
            let wm = map_i128(i128::from(w), ops);
            if wm != 0 {
                fb_out.push((col, wm));
            }
        }
        Relation {
            fb: fb_out,
            lps: self.lps.clone(),
            alpha: map_i128(self.alpha, ops),
            beta: map_i128(self.beta, ops),
        }
    }
}

/// Relation projected modulo `r`:
/// `sum_{(j, c)} c * x_j + sum_{(lp, s)} s * y_{lp} + alpha * log(D_1) + beta * log(D_2) == 0 (mod r)`.
#[derive(Clone, Debug)]
pub struct Relation {
    pub fb: Vec<(usize, u128)>,
    pub lps: Vec<(usize, i8)>,
    pub alpha: u128,
    pub beta: u128,
}

pub type SparseRow = Vec<(usize, u128)>;

/// Disjoint-set union tracking connected components and fundamental cycle count in the
/// `0LP / 1LP / 2LP` large-prime multigraph (virtual `ROOT` connects `0LP` and `1LP` edges).
pub struct LpGraphDsu {
    parent: Vec<usize>,
    root_id: usize,
    pub edges_in_forest: usize,
    pub cycles: usize,
}

impl LpGraphDsu {
    pub fn new() -> Self {
        Self {
            parent: vec![0],
            root_id: 0,
            edges_in_forest: 0,
            cycles: 0,
        }
    }

    fn ensure_lp(&mut self, lp: usize) -> usize {
        let node = lp + 1;
        while self.parent.len() <= node {
            let next = self.parent.len();
            self.parent.push(next);
        }
        node
    }

    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            let gp = self.parent[self.parent[x]];
            self.parent[x] = gp;
            x = gp;
        }
        x
    }

    /// Non-mutating check: returns `true` iff `lps` (`len <= 2`) already has all endpoints
    /// connected into the same component (or `ROOT` for `0LP`/`1LP`), so adding it forms a cycle.
    pub fn would_form_cycle(&mut self, lps: &[(usize, i8)]) -> bool {
        match lps.len() {
            0 => true,
            1 => {
                let node = lps[0].0 + 1;
                if node >= self.parent.len() {
                    return false;
                }
                self.find(node) == self.find(self.root_id)
            }
            2 => {
                let u = lps[0].0 + 1;
                let v = lps[1].0 + 1;
                if u >= self.parent.len() || v >= self.parent.len() {
                    return false;
                }
                self.find(u) == self.find(v)
            }
            _ => false,
        }
    }

    pub fn add_relation_lps(&mut self, lps: &[(usize, i8)]) -> bool {
        match lps.len() {
            0 => {
                self.cycles += 1;
                true
            }
            1 => {
                let u = self.ensure_lp(lps[0].0);
                let ru = self.find(u);
                let rr = self.find(self.root_id);
                if ru == rr {
                    self.cycles += 1;
                    true
                } else {
                    self.parent[ru] = rr;
                    self.edges_in_forest += 1;
                    false
                }
            }
            2 => {
                let u = self.ensure_lp(lps[0].0);
                let v = self.ensure_lp(lps[1].0);
                let ru = self.find(u);
                let rv = self.find(v);
                if ru == rv {
                    self.cycles += 1;
                    true
                } else {
                    self.parent[ru] = rv;
                    self.edges_in_forest += 1;
                    false
                }
            }
            _ => false,
        }
    }
}

impl Default for LpGraphDsu {
    fn default() -> Self {
        Self::new()
    }
}

pub fn merge_sparse_row(
    a: &SparseRow,
    b: &SparseRow,
    scale_b: u128,
    mr: &ModR,
    ops: &mut OpCounter,
) -> SparseRow {
    if scale_b == 0 || b.is_empty() {
        return a.clone();
    }
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut ia, mut ib) = (0usize, 0usize);
    while ia < a.len() && ib < b.len() {
        let (ca, va) = a[ia];
        let (cb, vb) = b[ib];
        if ca < cb {
            out.push((ca, va));
            ia += 1;
        } else if cb < ca {
            let term = mr.mul(scale_b, vb, ops);
            if term != 0 {
                out.push((cb, term));
            }
            ib += 1;
        } else {
            let term = mr.mul(scale_b, vb, ops);
            let sum = mr.add(va, term, ops);
            if sum != 0 {
                out.push((ca, sum));
            }
            ia += 1;
            ib += 1;
        }
    }
    while ia < a.len() {
        out.push(a[ia]);
        ia += 1;
    }
    while ib < b.len() {
        let (cb, vb) = b[ib];
        let term = mr.mul(scale_b, vb, ops);
        if term != 0 {
            out.push((cb, term));
        }
        ib += 1;
    }
    out
}

fn merge_int_vec(a: &[(usize, i64)], b: &[(usize, i64)], scale_b: i64) -> Vec<(usize, i64)> {
    if scale_b == 0 || b.is_empty() {
        return a.to_vec();
    }
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut ia, mut ib) = (0usize, 0usize);
    while ia < a.len() && ib < b.len() {
        let (ca, va) = a[ia];
        let (cb, vb) = b[ib];
        if ca < cb {
            out.push((ca, va));
            ia += 1;
        } else if cb < ca {
            let term = scale_b * vb;
            if term != 0 {
                out.push((cb, term));
            }
            ib += 1;
        } else {
            let sum = va + scale_b * vb;
            if sum != 0 {
                out.push((ca, sum));
            }
            ia += 1;
            ib += 1;
        }
    }
    while ia < a.len() {
        out.push(a[ia]);
        ia += 1;
    }
    while ib < b.len() {
        let (cb, vb) = b[ib];
        let term = scale_b * vb;
        if term != 0 {
            out.push((cb, term));
        }
        ib += 1;
    }
    out
}

pub fn relation_base_fb_row(
    rel: &Relation,
    n_fb: usize,
    include_d1_col: bool,
    include_d2_col: bool,
) -> SparseRow {
    let mut row = rel.fb.clone();
    if include_d1_col && rel.alpha != 0 {
        row.push((n_fb, rel.alpha));
    }
    if include_d2_col && rel.beta != 0 {
        let col = if include_d1_col { n_fb + 1 } else { n_fb };
        row.push((col, rel.beta));
    }
    row.sort_unstable_by_key(|&(c, _)| c);
    row
}

#[derive(Clone, Copy)]
struct TreeParentEdge {
    parent: usize,
    rel_idx: usize,
    sign_child: i8,
    sign_parent: i8,
}

/// Frozen-R1/R2 baseline: materialize pure-FB fundamental cycle rows via BFS spanning tree over `Z/rZ`.
pub fn build_rows_spanning_tree(
    rels: &[Relation],
    n_fb: usize,
    n_lp: usize,
    include_d1_col: bool,
    include_d2_col: bool,
    mr: &ModR,
    ops: &mut OpCounter,
) -> Vec<SparseRow> {
    let root = 0usize;
    let total_nodes = n_lp + 1;
    let mut adj: Vec<Vec<(usize, usize, i8, i8)>> = vec![Vec::new(); total_nodes];
    let mut rows = Vec::new();
    let mut non_zero_lp_rels = Vec::new();

    for (idx, rel) in rels.iter().enumerate() {
        match rel.lps.len() {
            0 => {
                let r = relation_base_fb_row(rel, n_fb, include_d1_col, include_d2_col);
                if !r.is_empty() {
                    rows.push(r);
                }
            }
            1 => {
                let (lp, s) = rel.lps[0];
                let u = lp + 1;
                adj[u].push((root, idx, s, 0));
                adj[root].push((u, idx, 0, s));
                non_zero_lp_rels.push(idx);
            }
            2 => {
                let (lp1, s1) = rel.lps[0];
                let (lp2, s2) = rel.lps[1];
                let u = lp1 + 1;
                let v = lp2 + 1;
                adj[u].push((v, idx, s1, s2));
                adj[v].push((u, idx, s2, s1));
                non_zero_lp_rels.push(idx);
            }
            _ => {}
        }
    }

    let mut visited = vec![false; total_nodes];
    let mut depth = vec![0usize; total_nodes];
    let mut comp = vec![usize::MAX; total_nodes];
    let mut parent: Vec<Option<TreeParentEdge>> = vec![None; total_nodes];
    let mut in_tree_rel = vec![false; rels.len()];

    for start in 0..total_nodes {
        if visited[start] || (start != root && adj[start].is_empty()) {
            continue;
        }
        visited[start] = true;
        comp[start] = start;
        let mut q = VecDeque::new();
        q.push_back(start);
        while let Some(curr) = q.pop_front() {
            for &(nbr, rel_idx, s_curr, s_nbr) in &adj[curr] {
                if !visited[nbr] {
                    visited[nbr] = true;
                    comp[nbr] = start;
                    depth[nbr] = depth[curr] + 1;
                    parent[nbr] = Some(TreeParentEdge {
                        parent: curr,
                        rel_idx,
                        sign_child: s_nbr,
                        sign_parent: s_curr,
                    });
                    in_tree_rel[rel_idx] = true;
                    q.push_back(nbr);
                }
            }
        }
    }

    let sign_to_mod = |s: i8, ops: &mut OpCounter| -> u128 {
        if s >= 0 {
            (s as u128) % mr.r
        } else {
            mr.neg((-s) as u128, ops)
        }
    };

    let mut root_expr_cache: HashMap<usize, SparseRow> = HashMap::new();
    for &idx in &non_zero_lp_rels {
        if in_tree_rel[idx] {
            continue;
        }
        let rel = &rels[idx];
        if rel.lps.len() == 1 {
            let (lp, s) = rel.lps[0];
            let u = lp + 1;
            if comp[u] != root {
                continue;
            }
            let expr_u = resolve_root_tree_expr(
                u,
                root,
                &parent,
                rels,
                n_fb,
                include_d1_col,
                include_d2_col,
                mr,
                &mut root_expr_cache,
                ops,
            );
            let base = relation_base_fb_row(rel, n_fb, include_d1_col, include_d2_col);
            let sc = sign_to_mod(s, ops);
            let cyc = merge_sparse_row(&base, &expr_u, sc, mr, ops);
            if !cyc.is_empty() {
                rows.push(cyc);
            }
        } else if rel.lps.len() == 2 {
            let (lp1, s1) = rel.lps[0];
            let (lp2, s2) = rel.lps[1];
            let u = lp1 + 1;
            let v = lp2 + 1;
            if comp[u] == root && comp[v] == root {
                let expr_u = resolve_root_tree_expr(
                    u,
                    root,
                    &parent,
                    rels,
                    n_fb,
                    include_d1_col,
                    include_d2_col,
                    mr,
                    &mut root_expr_cache,
                    ops,
                );
                let expr_v = resolve_root_tree_expr(
                    v,
                    root,
                    &parent,
                    rels,
                    n_fb,
                    include_d1_col,
                    include_d2_col,
                    mr,
                    &mut root_expr_cache,
                    ops,
                );
                let base = relation_base_fb_row(rel, n_fb, include_d1_col, include_d2_col);
                let sc1 = sign_to_mod(s1, ops);
                let sc2 = sign_to_mod(s2, ops);
                let tmp = merge_sparse_row(&base, &expr_u, sc1, mr, ops);
                let cyc = merge_sparse_row(&tmp, &expr_v, sc2, mr, ops);
                if !cyc.is_empty() {
                    rows.push(cyc);
                }
            } else if comp[u] == comp[v] && comp[u] != usize::MAX {
                let mut cu = u;
                let mut cv = v;
                let mut coef_u = sign_to_mod(s1, ops);
                let mut coef_v = sign_to_mod(s2, ops);
                let mut acc = relation_base_fb_row(rel, n_fb, include_d1_col, include_d2_col);

                while depth[cu] > depth[cv] {
                    let pe = parent[cu].expect("tree parent exists");
                    let sc_child = sign_to_mod(pe.sign_child, ops);
                    let inv_sc = if sc_child == 1 {
                        1
                    } else if sc_child == mr.r - 1 {
                        mr.r - 1
                    } else {
                        mr.inv(sc_child, ops)
                    };
                    let mult = mr.neg(mr.mul(coef_u, inv_sc, ops), ops);
                    let edge_fb = relation_base_fb_row(
                        &rels[pe.rel_idx],
                        n_fb,
                        include_d1_col,
                        include_d2_col,
                    );
                    acc = merge_sparse_row(&acc, &edge_fb, mult, mr, ops);
                    coef_u = mr.mul(mult, sign_to_mod(pe.sign_parent, ops), ops);
                    cu = pe.parent;
                }
                while depth[cv] > depth[cu] {
                    let pe = parent[cv].expect("tree parent exists");
                    let sc_child = sign_to_mod(pe.sign_child, ops);
                    let inv_sc = if sc_child == 1 {
                        1
                    } else if sc_child == mr.r - 1 {
                        mr.r - 1
                    } else {
                        mr.inv(sc_child, ops)
                    };
                    let mult = mr.neg(mr.mul(coef_v, inv_sc, ops), ops);
                    let edge_fb = relation_base_fb_row(
                        &rels[pe.rel_idx],
                        n_fb,
                        include_d1_col,
                        include_d2_col,
                    );
                    acc = merge_sparse_row(&acc, &edge_fb, mult, mr, ops);
                    coef_v = mr.mul(mult, sign_to_mod(pe.sign_parent, ops), ops);
                    cv = pe.parent;
                }
                while cu != cv {
                    let peu = parent[cu].expect("tree parent exists");
                    let sc_u = sign_to_mod(peu.sign_child, ops);
                    let inv_u = if sc_u == 1 {
                        1
                    } else if sc_u == mr.r - 1 {
                        mr.r - 1
                    } else {
                        mr.inv(sc_u, ops)
                    };
                    let mult_u = mr.neg(mr.mul(coef_u, inv_u, ops), ops);
                    let edge_u = relation_base_fb_row(
                        &rels[peu.rel_idx],
                        n_fb,
                        include_d1_col,
                        include_d2_col,
                    );
                    acc = merge_sparse_row(&acc, &edge_u, mult_u, mr, ops);
                    coef_u = mr.mul(mult_u, sign_to_mod(peu.sign_parent, ops), ops);
                    cu = peu.parent;

                    let pev = parent[cv].expect("tree parent exists");
                    let sc_v = sign_to_mod(pev.sign_child, ops);
                    let inv_v = if sc_v == 1 {
                        1
                    } else if sc_v == mr.r - 1 {
                        mr.r - 1
                    } else {
                        mr.inv(sc_v, ops)
                    };
                    let mult_v = mr.neg(mr.mul(coef_v, inv_v, ops), ops);
                    let edge_v = relation_base_fb_row(
                        &rels[pev.rel_idx],
                        n_fb,
                        include_d1_col,
                        include_d2_col,
                    );
                    acc = merge_sparse_row(&acc, &edge_v, mult_v, mr, ops);
                    coef_v = mr.mul(mult_v, sign_to_mod(pev.sign_parent, ops), ops);
                    cv = pev.parent;
                }
                if mr.add(coef_u, coef_v, ops) == 0 && !acc.is_empty() {
                    rows.push(acc);
                }
            }
        }
    }
    rows
}

#[allow(clippy::too_many_arguments)]
fn resolve_root_tree_expr(
    u: usize,
    root: usize,
    parent: &[Option<TreeParentEdge>],
    rels: &[Relation],
    n_fb: usize,
    include_d1_col: bool,
    include_d2_col: bool,
    mr: &ModR,
    cache: &mut HashMap<usize, SparseRow>,
    ops: &mut OpCounter,
) -> SparseRow {
    if u == root {
        return Vec::new();
    }
    if let Some(cached) = cache.get(&u) {
        return cached.clone();
    }
    let pe = parent[u].expect("node in root component has parent");
    let p_expr = resolve_root_tree_expr(
        pe.parent,
        root,
        parent,
        rels,
        n_fb,
        include_d1_col,
        include_d2_col,
        mr,
        cache,
        ops,
    );
    let sign_to_mod = |s: i8, ops: &mut OpCounter| -> u128 {
        if s >= 0 {
            (s as u128) % mr.r
        } else {
            mr.neg((-s) as u128, ops)
        }
    };
    let mut rhs = relation_base_fb_row(&rels[pe.rel_idx], n_fb, include_d1_col, include_d2_col);
    if pe.parent != root && pe.sign_parent != 0 {
        let sp = sign_to_mod(pe.sign_parent, ops);
        rhs = merge_sparse_row(&rhs, &p_expr, sp, mr, ops);
    }
    let sc = sign_to_mod(pe.sign_child, ops);
    let neg_inv = if sc == 1 {
        mr.r - 1
    } else if sc == mr.r - 1 {
        1
    } else {
        mr.neg(mr.inv(sc, ops), ops)
    };
    for slot in &mut rhs {
        slot.1 = mr.mul(slot.1, neg_inv, ops);
    }
    cache.insert(u, rhs.clone());
    rhs
}

/// Exact reverse-chronological LP back-substitution rule recorded whenever `lp_id` is eliminated
/// by singleton peeling or bounded-degree contraction (`c_piv * y[lp_id] + piv_fb + piv_other_lps == 0`).
#[derive(Clone, Debug)]
pub struct EliminatedLpRule {
    pub lp_id: usize,
    pub inv_piv: u128,
    pub piv_fb: SparseRow,
    pub piv_other_lps: Vec<(usize, u128)>,
}

/// Telemetry and compacted sparse matrix returned by bounded-degree `D_cap` 2-core LP graph contraction.
#[derive(Clone, Debug)]
pub struct Bounded2CoreSystem {
    pub rows: Vec<SparseRow>,
    pub total_cols: usize,
    pub base_cols: usize,
    pub d_cap: usize,
    pub initial_2core_rows: usize,
    pub initial_2core_lps: usize,
    pub final_rows: usize,
    pub final_active_lps: usize,
    pub contracted_lps: usize,
    pub total_nnz: usize,
    pub max_row_weight: usize,
    /// Original `lp_id` for each active LP column `base_cols + k` (`k = 0..final_active_lps`).
    pub active_lp_ids: Vec<usize>,
    /// Chronological LP elimination rules (walk in `.iter().rev()` to reconstruct all LP logs).
    pub eliminated_rules: Vec<EliminatedLpRule>,
}

impl Bounded2CoreSystem {
    /// Reconstruct all resolvable large-prime discrete logs `lp_logs[0..n_lp]` from a normalized
    /// full right-kernel vector `kernel_vec[0..total_cols]` (`kernel_vec[d1_col] == 1`).
    pub fn reconstruct_lp_logs(
        &self,
        kernel_vec: &[u128],
        n_lp: usize,
        mr: &ModR,
        ops: &mut OpCounter,
    ) -> Vec<Option<u128>> {
        assert_eq!(kernel_vec.len(), self.total_cols);
        let mut lp_logs = vec![None; n_lp];
        for (k, &lp_id) in self.active_lp_ids.iter().enumerate() {
            lp_logs[lp_id] = Some(kernel_vec[self.base_cols + k]);
        }
        for rule in self.eliminated_rules.iter().rev() {
            if !rule
                .piv_other_lps
                .iter()
                .all(|&(other_lp, _)| lp_logs[other_lp].is_some())
            {
                continue;
            }
            let mut sum = 0u128;
            for &(col, val) in &rule.piv_fb {
                let prod = mr.mul(val, kernel_vec[col], ops);
                sum = mr.add(sum, prod, ops);
            }
            for &(other_lp, val) in &rule.piv_other_lps {
                let prod = mr.mul(val, lp_logs[other_lp].unwrap(), ops);
                sum = mr.add(sum, prod, ops);
            }
            let resolved = mr.neg(mr.mul(sum, rule.inv_piv, ops), ops);
            lp_logs[rule.lp_id] = Some(resolved);
        }
        lp_logs
    }
}

/// Build the 2-core of `[A_FB | B_LP]` (`d_cap == 0` leaves the raw uncontracted 2-core;
/// `d_cap in {2, 3, 4}` iteratively contracts LP columns of active degree `2 <= deg <= d_cap`
/// subject to a row-weight cap `<= 28` to prevent fill-in, cascading weight-`<= 1` singleton peels).
#[allow(clippy::too_many_arguments)]
pub fn build_bounded_2core(
    rels: &[Relation],
    n_fb: usize,
    n_lp: usize,
    include_d1_col: bool,
    include_d2_col: bool,
    d_cap: usize,
    mr: &ModR,
    ops: &mut OpCounter,
) -> Bounded2CoreSystem {
    const MAX_MERGED_ROW_WEIGHT: usize = 28;
    let base_cols = n_fb + usize::from(include_d1_col) + usize::from(include_d2_col);

    let mut row_fb: Vec<SparseRow> = Vec::with_capacity(rels.len());
    let mut row_lp: Vec<Vec<(usize, u128)>> = Vec::with_capacity(rels.len());
    let mut active_row = vec![true; rels.len()];
    let mut lp_inc: Vec<Vec<usize>> = vec![Vec::new(); n_lp];
    let mut eliminated_rules: Vec<EliminatedLpRule> = Vec::new();

    for (r_idx, rel) in rels.iter().enumerate() {
        let fb = relation_base_fb_row(rel, n_fb, include_d1_col, include_d2_col);
        let mut lps = Vec::with_capacity(rel.lps.len());
        for &(lp_id, s) in &rel.lps {
            if s == 0 {
                continue;
            }
            let coeff = if s > 0 {
                (s as u128) % mr.r
            } else {
                mr.neg((-s) as u128, ops)
            };
            if coeff != 0 {
                lps.push((lp_id, coeff));
                lp_inc[lp_id].push(r_idx);
            }
        }
        lps.sort_unstable_by_key(|&(id, _)| id);
        if fb.is_empty() && lps.is_empty() {
            active_row[r_idx] = false;
        }
        row_fb.push(fb);
        row_lp.push(lps);
    }

    let active_lp_degree = |lp_id: usize,
                            lp_inc: &[Vec<usize>],
                            active_row: &[bool],
                            row_lp: &[Vec<(usize, u128)>]|
     -> usize {
        lp_inc[lp_id]
            .iter()
            .filter(|&&r| active_row[r] && row_lp[r].iter().any(|&(id, c)| id == lp_id && c != 0))
            .count()
    };

    let peel_singletons = |lp_inc: &mut [Vec<usize>],
                           active_row: &mut [bool],
                           row_fb: &[SparseRow],
                           row_lp: &[Vec<(usize, u128)>],
                           queue: &mut VecDeque<usize>,
                           rules: &mut Vec<EliminatedLpRule>,
                           ops: &mut OpCounter| {
        while let Some(lp_id) = queue.pop_front() {
            lp_inc[lp_id].retain(|&r| {
                active_row[r] && row_lp[r].iter().any(|&(id, c)| id == lp_id && c != 0)
            });
            if lp_inc[lp_id].len() == 1 {
                let r_kill = lp_inc[lp_id][0];
                let c_piv = row_lp[r_kill]
                    .iter()
                    .find(|&&(id, _)| id == lp_id)
                    .map(|&(_, c)| c)
                    .unwrap_or(0);
                if c_piv != 0 {
                    let inv_piv = if c_piv == 1 {
                        1
                    } else if c_piv == mr.r - 1 {
                        mr.r - 1
                    } else {
                        mr.inv(c_piv, ops)
                    };
                    let piv_other_lps: Vec<(usize, u128)> = row_lp[r_kill]
                        .iter()
                        .copied()
                        .filter(|&(id, c)| id != lp_id && c != 0)
                        .collect();
                    rules.push(EliminatedLpRule {
                        lp_id,
                        inv_piv,
                        piv_fb: row_fb[r_kill].clone(),
                        piv_other_lps,
                    });
                }
                active_row[r_kill] = false;
                lp_inc[lp_id].clear();
                for &(other_lp, _) in &row_lp[r_kill] {
                    if other_lp != lp_id {
                        queue.push_back(other_lp);
                    }
                }
            }
        }
    };

    let mut peel_q = VecDeque::new();
    for lp_id in 0..n_lp {
        if active_lp_degree(lp_id, &lp_inc, &active_row, &row_lp) == 1 {
            peel_q.push_back(lp_id);
        }
    }
    peel_singletons(
        &mut lp_inc,
        &mut active_row,
        &row_fb,
        &row_lp,
        &mut peel_q,
        &mut eliminated_rules,
        ops,
    );

    for (lp_id, inc_list) in lp_inc.iter_mut().enumerate() {
        inc_list
            .retain(|&r| active_row[r] && row_lp[r].iter().any(|&(id, c)| id == lp_id && c != 0));
    }

    let initial_2core_rows = active_row.iter().filter(|&&a| a).count();
    let initial_2core_lps = (0..n_lp).filter(|&lp| !lp_inc[lp].is_empty()).count();
    let mut contracted_lps = 0usize;

    if d_cap >= 2 {
        loop {
            let mut progressed = false;
            for target_deg in 2..=d_cap {
                for lp_id in 0..n_lp {
                    lp_inc[lp_id].retain(|&r| {
                        active_row[r] && row_lp[r].iter().any(|&(id, c)| id == lp_id && c != 0)
                    });
                    if lp_inc[lp_id].len() != target_deg {
                        continue;
                    }
                    let inc_rows = lp_inc[lp_id].clone();
                    let Some(&piv_r) = inc_rows
                        .iter()
                        .min_by_key(|&&r| row_fb[r].len() + row_lp[r].len())
                    else {
                        continue;
                    };
                    let piv_weight = row_fb[piv_r].len() + row_lp[piv_r].len();
                    let max_other = inc_rows
                        .iter()
                        .filter(|&&r| r != piv_r)
                        .map(|&r| row_fb[r].len() + row_lp[r].len())
                        .max()
                        .unwrap_or(0);
                    if piv_weight + max_other > MAX_MERGED_ROW_WEIGHT {
                        continue;
                    }

                    let c_piv = row_lp[piv_r]
                        .iter()
                        .find(|&&(id, _)| id == lp_id)
                        .map(|&(_, c)| c)
                        .unwrap_or(0);
                    if c_piv == 0 {
                        continue;
                    }
                    let inv_piv = if c_piv == 1 {
                        1
                    } else if c_piv == mr.r - 1 {
                        mr.r - 1
                    } else {
                        mr.inv(c_piv, ops)
                    };

                    active_row[piv_r] = false;
                    let piv_fb = row_fb[piv_r].clone();
                    let piv_lps = row_lp[piv_r].clone();
                    let piv_other_lps: Vec<(usize, u128)> = piv_lps
                        .iter()
                        .copied()
                        .filter(|&(id, c)| id != lp_id && c != 0)
                        .collect();
                    eliminated_rules.push(EliminatedLpRule {
                        lp_id,
                        inv_piv,
                        piv_fb: piv_fb.clone(),
                        piv_other_lps,
                    });

                    for &other_r in &inc_rows {
                        if other_r == piv_r || !active_row[other_r] {
                            continue;
                        }
                        let Some(c_other) = row_lp[other_r]
                            .iter()
                            .find(|&&(id, _)| id == lp_id)
                            .map(|&(_, c)| c)
                        else {
                            continue;
                        };
                        let mult = mr.neg(mr.mul(c_other, inv_piv, ops), ops);
                        row_fb[other_r] =
                            merge_sparse_row(&row_fb[other_r], &piv_fb, mult, mr, ops);
                        let merged_lp = merge_sparse_row(&row_lp[other_r], &piv_lps, mult, mr, ops);
                        for &(new_lp, _) in &merged_lp {
                            if new_lp != lp_id && !lp_inc[new_lp].contains(&other_r) {
                                lp_inc[new_lp].push(other_r);
                            }
                            peel_q.push_back(new_lp);
                        }
                        for &(old_lp, _) in &row_lp[other_r] {
                            if old_lp != lp_id {
                                peel_q.push_back(old_lp);
                            }
                        }
                        row_lp[other_r] = merged_lp;
                        if row_fb[other_r].is_empty() && row_lp[other_r].is_empty() {
                            active_row[other_r] = false;
                        }
                    }
                    for &(p_lp, _) in &piv_lps {
                        if p_lp != lp_id {
                            peel_q.push_back(p_lp);
                        }
                    }
                    lp_inc[lp_id].clear();
                    contracted_lps += 1;
                    peel_singletons(
                        &mut lp_inc,
                        &mut active_row,
                        &row_fb,
                        &row_lp,
                        &mut peel_q,
                        &mut eliminated_rules,
                        ops,
                    );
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
    }

    let mut lp_remap = vec![usize::MAX; n_lp];
    let mut active_lp_ids = Vec::new();
    for (r_idx, &is_act) in active_row.iter().enumerate() {
        if !is_act {
            continue;
        }
        for &(lp_id, c) in &row_lp[r_idx] {
            if c != 0 && lp_remap[lp_id] == usize::MAX {
                lp_remap[lp_id] = base_cols + active_lp_ids.len();
                active_lp_ids.push(lp_id);
            }
        }
    }
    let final_active_lps = active_lp_ids.len();

    let mut rows = Vec::with_capacity(initial_2core_rows);
    let mut total_nnz = 0usize;
    let mut max_row_weight = 0usize;
    for (r_idx, &is_act) in active_row.iter().enumerate() {
        if !is_act {
            continue;
        }
        let mut r = row_fb[r_idx].clone();
        for &(lp_id, c) in &row_lp[r_idx] {
            if c != 0 {
                r.push((lp_remap[lp_id], c));
            }
        }
        r.sort_unstable_by_key(|&(col, _)| col);
        if !r.is_empty() {
            total_nnz += r.len();
            max_row_weight = max_row_weight.max(r.len());
            rows.push(r);
        }
    }

    let final_rows = rows.len();
    Bounded2CoreSystem {
        rows,
        total_cols: base_cols + final_active_lps,
        base_cols,
        d_cap,
        initial_2core_rows,
        initial_2core_lps,
        final_rows,
        final_active_lps,
        contracted_lps,
        total_nnz,
        max_row_weight,
        active_lp_ids,
        eliminated_rules,
    }
}

pub fn spmv(rows: &[SparseRow], x: &[u128], out: &mut [u128], mr: &ModR, ops: &mut OpCounter) {
    assert_eq!(out.len(), rows.len());
    for (i, row) in rows.iter().enumerate() {
        let mut acc = 0u128;
        for &(col, val) in row {
            let prod = mr.mul(val, x[col], ops);
            acc = mr.add(acc, prod, ops);
        }
        out[i] = acc;
    }
}

/// Scalar Berlekamp-Massey minimal linear recurrence over `Z/rZ`.
pub fn berlekamp_massey(seq: &[u128], mr: &ModR, ops: &mut OpCounter) -> Vec<u128> {
    let n = seq.len();
    let mut c = vec![0u128; n + 1];
    let mut b = vec![0u128; n + 1];
    c[0] = 1;
    b[0] = 1;
    let (mut l, mut m, mut bb) = (0usize, 1usize, 1u128);

    for nn in 0..n {
        let mut d = seq[nn];
        for i in 1..=l {
            let prod = mr.mul(c[i], seq[nn - i], ops);
            d = mr.add(d, prod, ops);
        }
        if d == 0 {
            m += 1;
        } else if 2 * l <= nn {
            let t = c.clone();
            let coef = mr.mul(d, mr.inv(bb, ops), ops);
            for i in m..=n {
                if b[i - m] != 0 {
                    let sub = mr.mul(coef, b[i - m], ops);
                    c[i] = mr.sub(c[i], sub, ops);
                }
            }
            l = nn + 1 - l;
            b = t;
            bb = d;
            m = 1;
        } else {
            let coef = mr.mul(d, mr.inv(bb, ops), ops);
            for i in m..=n {
                if b[i - m] != 0 {
                    let sub = mr.mul(coef, b[i - m], ops);
                    c[i] = mr.sub(c[i], sub, ops);
                }
            }
            m += 1;
        }
    }
    c.truncate(l + 1);
    c
}

#[derive(Clone, Copy, Debug, Default)]
pub struct WiedemannKrylovStats {
    pub krylov_spmv_passes: usize,
    pub eval_spmv_passes: usize,
    pub total_spmv_passes: usize,
    pub generator_deg: usize,
}

/// Frozen-R2 Scalar Wiedemann right-kernel solver returning `(kernel_vector, stats)`.
pub fn wiedemann_right_kernel_with_stats(
    rows: &[SparseRow],
    n_cols: usize,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, WiedemannKrylovStats)> {
    if rows.is_empty() || n_cols == 0 {
        return None;
    }
    let m_rows = rows.len();
    let mut krylov_passes = 0usize;
    let mut eval_passes = 0usize;

    for _attempt in 0..8 {
        let mut c_rows: Vec<Vec<(usize, u128)>> = vec![Vec::with_capacity(4); n_cols];
        for ri in 0..m_rows {
            let tc = ri % n_cols;
            let w = 1 + rng.gen_range_u128(mr.r - 1);
            c_rows[tc].push((ri, w));
        }
        for crow in &mut c_rows {
            for _ in 0..2 {
                let r_rand = (rng.next_u64() as usize) % m_rows;
                if crow.iter().all(|&(r0, _)| r0 != r_rand) {
                    let w = 1 + rng.gen_range_u128(mr.r - 1);
                    crow.push((r_rand, w));
                }
            }
        }
        let d1: Vec<u128> = (0..n_cols)
            .map(|_| 1 + rng.gen_range_u128(mr.r - 1))
            .collect();
        let u_left: Vec<u128> = (0..n_cols).map(|_| rng.gen_range_u128(mr.r)).collect();
        let z: Vec<u128> = (0..n_cols)
            .map(|_| 1 + rng.gen_range_u128(mr.r - 1))
            .collect();

        let mut tmp_m = vec![0u128; m_rows];
        let mut scaled = vec![0u128; n_cols];
        let mut apply_b = |v: &[u128], out: &mut [u128], ops: &mut OpCounter| {
            for j in 0..n_cols {
                scaled[j] = mr.mul(d1[j], v[j], ops);
            }
            spmv(rows, &scaled, &mut tmp_m, mr, ops);
            for (i, crow) in c_rows.iter().enumerate() {
                let mut s = 0u128;
                for &(ri, wi) in crow {
                    let prod = mr.mul(wi, tmp_m[ri], ops);
                    s = mr.add(s, prod, ops);
                }
                out[i] = s;
            }
        };

        let seq_len = 2 * n_cols + 4;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = z.clone();
        let mut nxt = vec![0u128; n_cols];
        for step in 0..seq_len {
            let mut dot = 0u128;
            for j in 0..n_cols {
                let prod = mr.mul(u_left[j], cur[j], ops);
                dot = mr.add(dot, prod, ops);
            }
            seq.push(dot);
            if step + 1 < seq_len {
                apply_b(&cur, &mut nxt, ops);
                krylov_passes += 1;
                std::mem::swap(&mut cur, &mut nxt);
            }
        }

        let c_poly = berlekamp_massey(&seq, mr, ops);
        let l = c_poly.len() - 1;
        if l == 0 {
            continue;
        }
        let mut trail = 0usize;
        while trail <= l && c_poly[l - trail] == 0 {
            trail += 1;
        }
        if trail == 0 {
            continue;
        }
        let d_eff = l - trail;
        let mut w = vec![0u128; n_cols];
        let mut bk_z = z;
        for k in 0..=d_eff {
            let coef = c_poly[d_eff - k];
            if coef != 0 {
                for j in 0..n_cols {
                    let prod = mr.mul(coef, bk_z[j], ops);
                    w[j] = mr.add(w[j], prod, ops);
                }
            }
            if k < d_eff {
                apply_b(&bk_z, &mut nxt, ops);
                eval_passes += 1;
                std::mem::swap(&mut bk_z, &mut nxt);
            }
        }

        let mut check_m = vec![0u128; m_rows];
        let mut cand = w;
        for step_t in 0..trail {
            if cand.iter().all(|&x| x == 0) {
                break;
            }
            let mut v = vec![0u128; n_cols];
            for j in 0..n_cols {
                v[j] = mr.mul(d1[j], cand[j], ops);
            }
            spmv(rows, &v, &mut check_m, mr, ops);
            eval_passes += 1;
            if check_m.iter().all(|&val| val == 0) {
                let stats = WiedemannKrylovStats {
                    krylov_spmv_passes: krylov_passes,
                    eval_spmv_passes: eval_passes,
                    total_spmv_passes: krylov_passes + eval_passes,
                    generator_deg: l,
                };
                return Some((v, stats));
            }
            if step_t + 1 < trail {
                apply_b(&cand, &mut nxt, ops);
                eval_passes += 1;
                std::mem::swap(&mut cand, &mut nxt);
            }
        }
    }
    None
}

/// Strip 0-nnz unused columns before running a right-kernel solver, then expand the kernel vector
/// back to `total_cols` (with `0` on unused columns).
pub fn compact_and_solve_scalar_wiedemann(
    rows: &[SparseRow],
    total_cols: usize,
    required_nonzero_cols: &[usize],
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, WiedemannKrylovStats)> {
    let mut col_used = vec![false; total_cols];
    for row in rows {
        for &(c, val) in row {
            if c < total_cols && val != 0 {
                col_used[c] = true;
            }
        }
    }
    for &req in required_nonzero_cols {
        if req >= total_cols || !col_used[req] {
            return None;
        }
    }
    let mut remap = vec![usize::MAX; total_cols];
    let mut unmap = Vec::with_capacity(total_cols);
    for (c, &u) in col_used.iter().enumerate() {
        if u {
            remap[c] = unmap.len();
            unmap.push(c);
        }
    }
    let compact_cols = unmap.len();
    let work_rows: Vec<SparseRow> = if compact_cols == total_cols {
        rows.to_vec()
    } else {
        rows.iter()
            .map(|r| r.iter().map(|&(c, val)| (remap[c], val)).collect())
            .collect()
    };

    let mut acc_stats = WiedemannKrylovStats::default();
    for _ in 0..8 {
        let (v_comp, st) =
            wiedemann_right_kernel_with_stats(&work_rows, compact_cols, mr, rng, ops)?;
        acc_stats.krylov_spmv_passes += st.krylov_spmv_passes;
        acc_stats.eval_spmv_passes += st.eval_spmv_passes;
        acc_stats.total_spmv_passes += st.total_spmv_passes;
        acc_stats.generator_deg = st.generator_deg;
        if required_nonzero_cols
            .iter()
            .all(|&req| v_comp[remap[req]] != 0)
        {
            let mut full = vec![0u128; total_cols];
            for (ci, &orig_c) in unmap.iter().enumerate() {
                full[orig_c] = v_comp[ci];
            }
            return Some((full, acc_stats));
        }
    }
    None
}

/// Recover scalar `d_hat = v[d2_col] / v[d1_col] mod r` via Frozen-R2 Scalar Sparse Wiedemann.
pub fn wiedemann_target_ratio(
    rows: &[SparseRow],
    total_cols: usize,
    d1_col: usize,
    d2_col: usize,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<u128> {
    let mut col_used = vec![false; total_cols];
    for row in rows {
        for &(c, val) in row {
            if c < total_cols && val != 0 {
                col_used[c] = true;
            }
        }
    }
    if !col_used[d1_col] || !col_used[d2_col] {
        return None;
    }
    let mut remap = vec![usize::MAX; total_cols];
    let mut compact_cols = 0usize;
    for (c, &u) in col_used.iter().enumerate() {
        if u {
            remap[c] = compact_cols;
            compact_cols += 1;
        }
    }
    let c_d1 = remap[d1_col];
    let c_d2 = remap[d2_col];
    let work_rows: Vec<SparseRow> = if compact_cols == total_cols {
        rows.to_vec()
    } else {
        rows.iter()
            .map(|r| r.iter().map(|&(c, val)| (remap[c], val)).collect())
            .collect()
    };

    for _ in 0..8 {
        let (v, _) = wiedemann_right_kernel_with_stats(&work_rows, compact_cols, mr, rng, ops)?;
        if v[c_d1] == 0 {
            continue;
        }
        let inv_v1 = mr.inv(v[c_d1], ops);
        return Some(mr.mul(v[c_d2], inv_v1, ops));
    }
    None
}

/// Recover full normalized right-kernel vector `v[0..total_cols]` (`v[d1_col] == 1`) via Scalar Wiedemann.
pub fn wiedemann_full(
    rows: &[SparseRow],
    total_cols: usize,
    d1_col: usize,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, WiedemannKrylovStats)> {
    let (mut v, st) =
        compact_and_solve_scalar_wiedemann(rows, total_cols, &[d1_col], mr, rng, ops)?;
    let scale = mr.inv(v[d1_col], ops);
    for slot in &mut v {
        if *slot != 0 {
            *slot = mr.mul(*slot, scale, ops);
        }
    }
    Some((v, st))
}

#[derive(Clone)]
struct IntTreeEdge {
    parent: usize,
    fb: Vec<(usize, i64)>,
    alpha: i128,
    beta: i128,
    sign_child: i8,
    sign_parent: i8,
}

#[derive(Clone)]
struct PureIntFbRow {
    pub fb: Vec<(usize, i64)>,
    pub alpha: i128,
    pub beta: i128,
}

pub type ExtractedIntFbRow = (Vec<(usize, i64)>, i128, i128);

/// Division-free `+-1` integer cycle extractor over `0LP / 1LP / 2LP` relations.
pub struct IntCycleExtractor {
    root: usize,
    comp: Vec<usize>,
    parent: Vec<Option<IntTreeEdge>>,
    comp_members: Vec<Vec<usize>>,
    mobius_at_root: Vec<Option<(PureIntFbRow, i8)>>,
    pub pure_rows: Vec<ExtractedIntFbRow>,
}

impl IntCycleExtractor {
    pub fn new(n_lp_hint: usize) -> Self {
        let cap = n_lp_hint + 1;
        let mut comp = vec![usize::MAX; cap];
        comp[0] = 0;
        let mut comp_members = vec![Vec::new(); cap];
        comp_members[0].push(0);
        Self {
            root: 0,
            comp,
            parent: vec![None; cap],
            comp_members,
            mobius_at_root: vec![None; cap],
            pure_rows: Vec::new(),
        }
    }

    fn ensure_node(&mut self, node: usize) {
        while self.comp.len() <= node {
            self.comp.push(usize::MAX);
            self.parent.push(None);
            self.comp_members.push(Vec::new());
            self.mobius_at_root.push(None);
        }
        if self.comp[node] == usize::MAX {
            self.comp[node] = node;
            self.comp_members[node].push(node);
        }
    }

    fn walk_to_comp_root(&self, mut u: usize, init_sign: i8) -> (PureIntFbRow, i8) {
        let mut acc_fb: Vec<(usize, i64)> = Vec::new();
        let mut acc_alpha = 0i128;
        let mut acc_beta = 0i128;
        let mut cur_coef = init_sign;
        let r_c = self.comp[u];
        while u != r_c {
            let pe = self.parent[u].as_ref().expect("tree parent exists");
            let mult = -i64::from(cur_coef) * i64::from(pe.sign_child);
            acc_fb = merge_int_vec(&acc_fb, &pe.fb, mult);
            acc_alpha += i128::from(mult) * pe.alpha;
            acc_beta += i128::from(mult) * pe.beta;
            cur_coef = (mult as i8) * pe.sign_parent;
            u = pe.parent;
        }
        (
            PureIntFbRow {
                fb: acc_fb,
                alpha: acc_alpha,
                beta: acc_beta,
            },
            cur_coef,
        )
    }

    fn reroot_component(&mut self, new_root: usize) {
        let old_root = self.comp[new_root];
        debug_assert_ne!(old_root, self.root);
        let mut path_nodes = Vec::new();
        let mut path_edges = Vec::new();
        let mut cur = new_root;
        while cur != old_root {
            let pe = self.parent[cur].take().expect("path edge exists");
            let nxt = pe.parent;
            path_nodes.push(cur);
            path_edges.push(pe);
            cur = nxt;
        }
        path_nodes.push(old_root);
        for i in 0..path_edges.len() {
            let child_becomes_parent = path_nodes[i];
            let parent_becomes_child = path_nodes[i + 1];
            let pe = &path_edges[i];
            self.parent[parent_becomes_child] = Some(IntTreeEdge {
                parent: child_becomes_parent,
                fb: pe.fb.clone(),
                alpha: pe.alpha,
                beta: pe.beta,
                sign_child: pe.sign_parent,
                sign_parent: pe.sign_child,
            });
        }
        self.parent[new_root] = None;
        let members = std::mem::take(&mut self.comp_members[old_root]);
        for &m in &members {
            self.comp[m] = new_root;
        }
        self.comp_members[new_root] = members;
    }

    pub fn ingest(&mut self, mut rel: IntRelation) {
        rel.canonicalize();
        if rel.lps.is_empty() {
            if !rel.fb.is_empty() || rel.alpha != 0 || rel.beta != 0 {
                self.pure_rows.push((rel.fb, rel.alpha, rel.beta));
            }
            return;
        }
        if rel.lps.len() > 2 || rel.lps.iter().any(|&(_, s)| s.abs() != 1) {
            return;
        }

        let (u, su, v, sv) = if rel.lps.len() == 1 {
            let (lp, s) = rel.lps[0];
            (lp + 1, s, self.root, 0i8)
        } else {
            let (lp1, s1) = rel.lps[0];
            let (lp2, s2) = rel.lps[1];
            (lp1 + 1, s1, lp2 + 1, s2)
        };
        self.ensure_node(u);
        self.ensure_node(v);

        let mut cu = self.comp[u];
        let mut cv = self.comp[v];
        if cu != cv {
            let attach_u_to_v = if cu == self.root {
                false
            } else if cv == self.root {
                true
            } else {
                self.comp_members[cu].len() <= self.comp_members[cv].len()
            };
            if attach_u_to_v {
                if u != cu {
                    self.reroot_component(u);
                    cu = u;
                }
                self.parent[u] = Some(IntTreeEdge {
                    parent: v,
                    fb: rel.fb,
                    alpha: rel.alpha,
                    beta: rel.beta,
                    sign_child: su,
                    sign_parent: sv,
                });
                let moved = std::mem::take(&mut self.comp_members[cu]);
                for &m in &moved {
                    self.comp[m] = cv;
                }
                self.comp_members[cv].extend(moved);
            } else {
                if v != cv {
                    self.reroot_component(v);
                    cv = v;
                }
                self.parent[v] = Some(IntTreeEdge {
                    parent: u,
                    fb: rel.fb,
                    alpha: rel.alpha,
                    beta: rel.beta,
                    sign_child: sv,
                    sign_parent: su,
                });
                let moved = std::mem::take(&mut self.comp_members[cv]);
                for &m in &moved {
                    self.comp[m] = cu;
                }
                self.comp_members[cu].extend(moved);
            }
            return;
        }

        let (pu, coef_u_root) = self.walk_to_comp_root(u, su);
        let (pv, coef_v_root) = if v == self.root {
            (
                PureIntFbRow {
                    fb: Vec::new(),
                    alpha: 0,
                    beta: 0,
                },
                0i8,
            )
        } else {
            self.walk_to_comp_root(v, sv)
        };
        let mut cyc_fb = merge_int_vec(&rel.fb, &pu.fb, 1);
        cyc_fb = merge_int_vec(&cyc_fb, &pv.fb, 1);
        let cyc_alpha = rel.alpha + pu.alpha + pv.alpha;
        let cyc_beta = rel.beta + pu.beta + pv.beta;
        let root_sum = if cu == self.root {
            0i8
        } else {
            coef_u_root + coef_v_root
        };

        if root_sum == 0 {
            if (!cyc_fb.is_empty() || cyc_alpha != 0 || cyc_beta != 0)
                && cyc_fb.iter().all(|&(_, w)| w.abs() <= 4096)
            {
                self.pure_rows.push((cyc_fb, cyc_alpha, cyc_beta));
            }
        } else if root_sum.abs() == 2 {
            if let Some((prev, prev_s)) = &self.mobius_at_root[cu] {
                let scale = if *prev_s == root_sum { -1i64 } else { 1i64 };
                let comb_fb = merge_int_vec(&cyc_fb, &prev.fb, scale);
                let comb_alpha = cyc_alpha + i128::from(scale) * prev.alpha;
                let comb_beta = cyc_beta + i128::from(scale) * prev.beta;
                if (!comb_fb.is_empty() || comb_alpha != 0 || comb_beta != 0)
                    && comb_fb.iter().all(|&(_, w)| w.abs() <= 4096)
                {
                    self.pure_rows.push((comb_fb, comb_alpha, comb_beta));
                }
            } else {
                self.mobius_at_root[cu] = Some((
                    PureIntFbRow {
                        fb: cyc_fb,
                        alpha: cyc_alpha,
                        beta: cyc_beta,
                    },
                    root_sum,
                ));
            }
        }
    }
}

/// Generate `count` distinct 30-bit auxiliary primes (`< 2^30`) for exact Multi-Prime CRT.
pub fn auxiliary_crt_primes_30bit(count: usize) -> Vec<u64> {
    let mut out = Vec::with_capacity(count);
    let mut cand = (1u64 << 30) - 35;
    while out.len() < count {
        if is_prime_u64(cand) {
            out.push(cand);
        }
        cand -= 2;
    }
    out
}

fn det_mod_prime_u64(mat: &[Vec<(usize, i64)>], n: usize, q: u64, ops: &mut OpCounter) -> u64 {
    let fq = Fp::new(q);
    let mut a = vec![vec![0u64; n]; n];
    for (i, row) in mat.iter().enumerate() {
        for &(c, v) in row {
            let rem = v.rem_euclid(q as i64) as u64;
            a[i][c] = rem;
        }
    }
    let mut det = 1u64;
    for col in 0..n {
        let Some(piv) = (col..n).find(|&r| a[r][col] != 0) else {
            return 0;
        };
        if piv != col {
            a.swap(col, piv);
            det = fq.neg(det, ops);
        }
        let pval = a[col][col];
        det = fq.mul(det, pval, ops);
        let inv_p = fq.inv(pval, ops);
        for r in (col + 1)..n {
            let fac = a[r][col];
            if fac == 0 {
                continue;
            }
            let mult = fq.mul(fac, inv_p, ops);
            a[r][col] = 0;
            for c in (col + 1)..n {
                if a[col][c] != 0 {
                    let sub = fq.mul(mult, a[col][c], ops);
                    a[r][c] = fq.sub(a[r][c], sub, ops);
                }
            }
        }
    }
    det
}

fn select_independent_submatrix(
    rows: &[Vec<(usize, i64)>],
    n: usize,
    perm: &[usize],
    q0: u64,
    ops: &mut OpCounter,
) -> Option<Vec<Vec<(usize, i64)>>> {
    let fq = Fp::new(q0);
    let mut basis: Vec<Option<Vec<u64>>> = vec![None; n];
    let mut chosen: Vec<Vec<(usize, i64)>> = Vec::with_capacity(n);

    for &r_idx in perm {
        let mut vec_mod = vec![0u64; n];
        for &(c, v) in &rows[r_idx] {
            vec_mod[c] = v.rem_euclid(q0 as i64) as u64;
        }
        let mut inserted = false;
        for col in 0..n {
            if vec_mod[col] == 0 {
                continue;
            }
            if let Some(b_row) = &basis[col] {
                let fac = vec_mod[col];
                for k in col..n {
                    if b_row[k] != 0 {
                        let sub = fq.mul(fac, b_row[k], ops);
                        vec_mod[k] = fq.sub(vec_mod[k], sub, ops);
                    }
                }
            } else {
                let inv_lead = fq.inv(vec_mod[col], ops);
                for slot in vec_mod.iter_mut().skip(col) {
                    *slot = fq.mul(*slot, inv_lead, ops);
                }
                basis[col] = Some(vec_mod);
                inserted = true;
                break;
            }
        }
        if inserted {
            chosen.push(rows[r_idx].clone());
            if chosen.len() == n {
                return Some(chosen);
            }
        }
    }
    None
}

/// Reconstruct exact `|det_Z(M_k)|` (`BigUint`) across `num_submatrices` randomized full-rank `K x K`
/// submatrices via Multi-Prime CRT (`30`-bit primes + Garner mixed-radix) and return their exact
/// Stein `BigUint::gcd`, which is guaranteed by Smith Normal Form to be a positive integer multiple
/// of `|<P_0, ..., P_{K-1}>|`.
pub fn certify_lattice_multiple_crt(
    hom_rows: &[Vec<(usize, i64)>],
    n_cols: usize,
    num_submatrices: usize,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(BigUint, usize, usize)> {
    let mut col_used = vec![false; n_cols];
    for r in hom_rows {
        for &(c, w) in r {
            if c < n_cols && w != 0 {
                col_used[c] = true;
            }
        }
    }
    let mut remap = vec![usize::MAX; n_cols];
    let mut k_cols = 0usize;
    for c in 0..n_cols {
        if col_used[c] {
            remap[c] = k_cols;
            k_cols += 1;
        }
    }
    if k_cols < 4 || hom_rows.len() < k_cols {
        return None;
    }

    let compact_rows: Vec<Vec<(usize, i64)>> = hom_rows
        .iter()
        .filter_map(|r| {
            let v: Vec<(usize, i64)> = r
                .iter()
                .filter(|&&(c, w)| c < n_cols && w != 0)
                .map(|&(c, w)| (remap[c], w))
                .collect();
            if v.is_empty() {
                None
            } else {
                Some(v)
            }
        })
        .collect();
    if compact_rows.len() < k_cols {
        return None;
    }

    let mut max_row_l2_sq = 1.0f64;
    for r in &compact_rows {
        let mut s = 0.0f64;
        for &(_, w) in r {
            let wf = w as f64;
            s += wf * wf;
        }
        if s > max_row_l2_sq {
            max_row_l2_sq = s;
        }
    }
    let hadamard_bits = 0.5 * (k_cols as f64) * max_row_l2_sq.log2() + 24.0;
    let num_crt_primes = ((hadamard_bits / 29.5).ceil() as usize).max(4);
    let crt_primes = auxiliary_crt_primes_30bit(num_crt_primes);

    let m_rows = compact_rows.len();
    let mut perm: Vec<usize> = (0..m_rows).collect();
    let mut g_acc = BigUint::zero();
    let mut succeeded = 0usize;

    for _trial in 0..(num_submatrices * 3) {
        if succeeded >= num_submatrices {
            break;
        }
        for i in (1..m_rows).rev() {
            let j = (rng.next_u64() as usize) % (i + 1);
            perm.swap(i, j);
        }
        let Some(submat) =
            select_independent_submatrix(&compact_rows, k_cols, &perm, crt_primes[0], ops)
        else {
            continue;
        };
        let mut residues = Vec::with_capacity(num_crt_primes);
        for &q in &crt_primes {
            residues.push(det_mod_prime_u64(&submat, k_cols, q, ops));
        }
        let abs_det = BigUint::garner_abs_from_residues(&crt_primes, &residues, ops);
        if abs_det.is_zero() {
            continue;
        }
        g_acc = if g_acc.is_zero() {
            abs_det
        } else {
            BigUint::gcd(g_acc, abs_det)
        };
        succeeded += 1;
    }

    if g_acc.is_zero() {
        None
    } else {
        Some((g_acc, k_cols, num_crt_primes))
    }
}

/// Exact reverse-chronological back-substitution rule `v[elim_col] = sum_{(col, coeff)} coeff * v[col] mod r`
/// emitted by **Lead R4-L3** Markowitz Structured Gaussian Elimination over `Z/rZ`.
#[derive(Clone, Debug)]
pub struct SgeElimRule {
    pub elim_col: usize,
    pub terms: Vec<(usize, u128)>,
}

/// Telemetry for **Lead R4-L3** Markowitz Structured Gaussian Elimination over `Z/rZ`.
#[derive(Clone, Copy, Debug, Default)]
pub struct MarkowitzSgeStats {
    pub rows_before: usize,
    pub cols_before: usize,
    pub active_cols_before: usize,
    pub rows_after: usize,
    pub cols_after: usize,
    pub singleton_lp_peels: usize,
    pub singleton_fb_peels: usize,
    pub markowitz_pivots: usize,
    pub max_fill_used: usize,
    pub nnz_before: usize,
    pub nnz_after: usize,
    pub col_shrink_pct: f64,
}

/// Compressed `Z/rZ` core matrix + exact reverse back-substitution stack recovering `100%` of FB & LP logs.
#[derive(Clone, Debug)]
pub struct MarkowitzSgeSystem {
    pub total_cols: usize,
    pub core_rows: Vec<SparseRow>,
    pub core_to_orig_col: Vec<usize>,
    pub orig_to_core_col: Vec<usize>,
    pub elim_stack: Vec<SgeElimRule>,
    pub stats: MarkowitzSgeStats,
}

impl MarkowitzSgeSystem {
    /// Reconstruct the complete discrete-logarithm vector `full_v[0..total_cols]` from a right-kernel
    /// vector `core_v[0..cols_after]` of `self.core_rows` via reverse chronological replay of `elim_stack`.
    pub fn reconstruct_full_logs(
        &self,
        core_v: &[u128],
        mr: &ModR,
        ops: &mut OpCounter,
    ) -> Vec<u128> {
        assert_eq!(core_v.len(), self.core_to_orig_col.len());
        let mut full_v = vec![0u128; self.total_cols];
        for (ci, &orig_c) in self.core_to_orig_col.iter().enumerate() {
            full_v[orig_c] = core_v[ci];
        }
        for rule in self.elim_stack.iter().rev() {
            let mut acc = 0u128;
            for &(col, coeff) in &rule.terms {
                let vx = full_v[col];
                if vx == 0 || coeff == 0 {
                    continue;
                }
                let prod = if coeff == 1 {
                    vx
                } else if coeff == mr.r - 1 {
                    mr.neg(vx, ops)
                } else {
                    mr.mul(coeff, vx, ops)
                };
                acc = mr.add(acc, prod, ops);
            }
            full_v[rule.elim_col] = acc;
        }
        full_v
    }
}

/// Canonicalize a sparse row mod `r` (sort by column, merge duplicate columns, strip zeros).
fn canonicalize_sparse_row_mod_r(row: &mut SparseRow, mr: &ModR, ops: &mut OpCounter) {
    if row.len() <= 1 {
        if row.len() == 1 && row[0].1 == 0 {
            row.clear();
        }
        return;
    }
    row.sort_unstable_by_key(|&(c, _)| c);
    let mut out: SparseRow = Vec::with_capacity(row.len());
    for &(c, v) in row.iter() {
        let vm = v % mr.r;
        if vm == 0 {
            continue;
        }
        if let Some(last) = out.last_mut() {
            if last.0 == c {
                last.1 = mr.add(last.1, vm, ops);
                if last.1 == 0 {
                    out.pop();
                }
                continue;
            }
        }
        out.push((c, vm));
    }
    *row = out;
}

/// **Lead R4-L3**: Exact Reverse-Backsubstituted Markowitz Structured Gaussian Elimination over `Z/rZ`
/// (2-core singleton peeling + `weight <= 3` bounded-fill `max_fill <= 4` Markowitz elimination),
/// compressing `N -> N_core` (`30%..65%` shrink) while preserving an exact bijection on right-kernel
/// discrete logarithms (`100%` of FB and coupled LP logs recovered via `reconstruct_full_logs`).
#[allow(clippy::too_many_arguments)]
pub fn markowitz_sge_mod_r(
    rows: &[SparseRow],
    total_cols: usize,
    base_cols: usize,
    protected_cols: &[usize],
    max_fill: usize,
    min_core_cols: usize,
    mr: &ModR,
    ops: &mut OpCounter,
) -> MarkowitzSgeSystem {
    let mut is_protected = vec![false; total_cols];
    for &pc in protected_cols {
        if pc < total_cols {
            is_protected[pc] = true;
        }
    }

    let mut active_rows: Vec<Option<SparseRow>> = Vec::with_capacity(rows.len());
    let mut nnz_before = 0usize;
    let mut initially_used = vec![false; total_cols];
    for r in rows {
        let mut cr = r.clone();
        canonicalize_sparse_row_mod_r(&mut cr, mr, ops);
        if !cr.is_empty() {
            nnz_before += cr.len();
            for &(c, _) in &cr {
                if c < total_cols {
                    initially_used[c] = true;
                }
            }
            active_rows.push(Some(cr));
        }
    }
    let rows_before = active_rows.len();
    let active_cols_before = initially_used.iter().filter(|&&u| u).count();

    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); total_cols];
    for (ri, r_opt) in active_rows.iter().enumerate() {
        if let Some(r) = r_opt {
            for &(c, _) in r {
                col_rows[c].push(ri);
            }
        }
    }

    let mut col_eliminated = vec![false; total_cols];
    let mut elim_stack: Vec<SgeElimRule> = Vec::new();
    let mut singleton_lp_peels = 0usize;
    let mut singleton_fb_peels = 0usize;
    let mut markowitz_pivots = 0usize;
    let mut max_fill_observed = 0usize;

    let refresh_col_list =
        |c: usize, col_rows: &mut [Vec<usize>], active_rows: &[Option<SparseRow>]| {
            col_rows[c].retain(|&ri| {
                active_rows[ri]
                    .as_ref()
                    .is_some_and(|r| r.binary_search_by_key(&c, |&(rc, _)| rc).is_ok())
            });
            col_rows[c].sort_unstable();
            col_rows[c].dedup();
        };

    let count_live_cols = |col_rows: &[Vec<usize>], col_eliminated: &[bool]| -> usize {
        (0..total_cols)
            .filter(|&c| !col_eliminated[c] && !col_rows[c].is_empty())
            .count()
    };

    loop {
        // Step A: Exhaustively peel all `col_deg == 1` LP columns (`c >= base_cols`) first so no dead-end LP
        // ever causes an FB column to be peeled prematurely.
        let mut peeled_any = false;
        let mut lp_queue: VecDeque<usize> = VecDeque::new();
        for c in base_cols..total_cols {
            if !col_eliminated[c] && !is_protected[c] {
                refresh_col_list(c, &mut col_rows, &active_rows);
                if col_rows[c].len() == 1 {
                    lp_queue.push_back(c);
                }
            }
        }
        while let Some(c) = lp_queue.pop_front() {
            if col_eliminated[c] || is_protected[c] {
                continue;
            }
            refresh_col_list(c, &mut col_rows, &active_rows);
            if col_rows[c].len() != 1 {
                continue;
            }
            let ri = col_rows[c][0];
            let Some(piv_row) = active_rows[ri].take() else {
                continue;
            };
            let idx = piv_row
                .binary_search_by_key(&c, |&(rc, _)| rc)
                .expect("pivot col in row");
            let a_piv = piv_row[idx].1;
            let neg_inv_piv = mr.neg(mr.inv(a_piv, ops), ops);
            let mut terms = Vec::with_capacity(piv_row.len().saturating_sub(1));
            let mut touched_lps = Vec::new();
            for &(j, a_j) in &piv_row {
                if j == c {
                    continue;
                }
                let coeff = mr.mul(neg_inv_piv, a_j, ops);
                if coeff != 0 {
                    terms.push((j, coeff));
                }
                if j >= base_cols && !col_eliminated[j] && !is_protected[j] {
                    touched_lps.push(j);
                }
            }
            col_eliminated[c] = true;
            col_rows[c].clear();
            elim_stack.push(SgeElimRule { elim_col: c, terms });
            singleton_lp_peels += 1;
            peeled_any = true;
            for j in touched_lps {
                refresh_col_list(j, &mut col_rows, &active_rows);
                if col_rows[j].len() == 1 {
                    lp_queue.push_back(j);
                }
            }
        }
        if peeled_any {
            continue;
        }

        let live_cols = count_live_cols(&col_rows, &col_eliminated);
        if live_cols <= min_core_cols {
            break;
        }

        // Step B: Peel any non-protected `col_deg == 1` FB column (now guaranteed free of singleton LPs on its row).
        let mut peeled_fb = false;
        for c in 0..base_cols.min(total_cols) {
            if col_eliminated[c] || is_protected[c] {
                continue;
            }
            refresh_col_list(c, &mut col_rows, &active_rows);
            if col_rows[c].len() == 1 {
                let ri = col_rows[c][0];
                let Some(piv_row) = active_rows[ri].take() else {
                    continue;
                };
                let idx = piv_row
                    .binary_search_by_key(&c, |&(rc, _)| rc)
                    .expect("pivot col in row");
                let a_piv = piv_row[idx].1;
                let neg_inv_piv = mr.neg(mr.inv(a_piv, ops), ops);
                let mut terms = Vec::with_capacity(piv_row.len().saturating_sub(1));
                for &(j, a_j) in &piv_row {
                    if j == c {
                        continue;
                    }
                    let coeff = mr.mul(neg_inv_piv, a_j, ops);
                    if coeff != 0 {
                        terms.push((j, coeff));
                    }
                }
                col_eliminated[c] = true;
                col_rows[c].clear();
                elim_stack.push(SgeElimRule { elim_col: c, terms });
                singleton_fb_peels += 1;
                peeled_fb = true;
                break;
            }
        }
        if peeled_fb {
            continue;
        }

        // Step C: Minimum-cost bounded-net-fill Markowitz pivot `(ri, c)` with `col_deg >= 2`,
        // `row_weight <= 18`, `(row_weight - 2)*(col_deg - 2) <= max_fill` (`0` net fill for all `cdeg == 2`!),
        // and merged row weight `<= 30`.
        let mut best: Option<(usize, usize, usize, usize)> = None; // (fill, weight_sum, ri, col)
        for c in 0..total_cols {
            if col_eliminated[c] || is_protected[c] {
                continue;
            }
            refresh_col_list(c, &mut col_rows, &active_rows);
            let cdeg = col_rows[c].len();
            if cdeg < 2 || cdeg > max_fill + 2 {
                continue;
            }
            for &ri in &col_rows[c] {
                let Some(r) = active_rows[ri].as_ref() else {
                    continue;
                };
                let rlen = r.len();
                if rlen == 0 || rlen > 18 {
                    continue;
                }
                let fill = rlen.saturating_sub(2) * cdeg.saturating_sub(2);
                if fill > max_fill {
                    continue;
                }
                // Prefer unit (`+-1`) pivots slightly by weight_sum tie-break:
                let idx = r
                    .binary_search_by_key(&c, |&(rc, _)| rc)
                    .expect("col present");
                let a_piv = r[idx].1;
                let non_unit_penalty = usize::from(a_piv != 1 && a_piv != mr.r - 1);
                let score = (fill, rlen + cdeg + non_unit_penalty, ri, c);
                if best.is_none_or(|b| (score.0, score.1) < (b.0, b.1)) {
                    best = Some(score);
                    if score.0 == 0 && non_unit_penalty == 0 {
                        break;
                    }
                }
            }
        }

        let Some((fill_cost, _, piv_ri, piv_col)) = best else {
            break;
        };

        // Verify merged row weight bound (`<= 28`) before committing pivot:
        let piv_row_clone = active_rows[piv_ri].as_ref().expect("piv row").clone();
        let other_ris: Vec<usize> = col_rows[piv_col]
            .iter()
            .copied()
            .filter(|&ri| ri != piv_ri)
            .collect();
        let mut exceeds_cap = false;
        for &ori in &other_ris {
            if let Some(orow) = active_rows[ori].as_ref() {
                if orow.len() + piv_row_clone.len() > 30 {
                    exceeds_cap = true;
                    break;
                }
            }
        }
        if exceeds_cap {
            // Temporarily skip over-wide column by protecting it from further Markowitz merges:
            is_protected[piv_col] = true;
            continue;
        }

        let piv_row = active_rows[piv_ri].take().expect("piv row");
        let piv_idx = piv_row
            .binary_search_by_key(&piv_col, |&(rc, _)| rc)
            .expect("piv col");
        let a_piv = piv_row[piv_idx].1;
        let neg_inv_piv = mr.neg(mr.inv(a_piv, ops), ops);
        let mut terms: Vec<(usize, u128)> = Vec::with_capacity(piv_row.len().saturating_sub(1));
        for &(j, a_j) in &piv_row {
            if j == piv_col {
                continue;
            }
            let coeff = mr.mul(neg_inv_piv, a_j, ops);
            if coeff != 0 {
                terms.push((j, coeff));
            }
        }

        // Substitute `v[piv_col] = sum_{(j, coeff) in terms} coeff * v[j]` into every other row containing `piv_col`:
        for ori in other_ris {
            let Some(mut target_row) = active_rows[ori].take() else {
                continue;
            };
            if let Ok(pos) = target_row.binary_search_by_key(&piv_col, |&(rc, _)| rc) {
                let a_target = target_row[pos].1;
                target_row.remove(pos);
                for &(j, coeff) in &terms {
                    let delta = mr.mul(a_target, coeff, ops);
                    if delta != 0 {
                        target_row.push((j, delta));
                    }
                }
                canonicalize_sparse_row_mod_r(&mut target_row, mr, ops);
                if !target_row.is_empty() {
                    for &(j, _) in &target_row {
                        col_rows[j].push(ori);
                    }
                    active_rows[ori] = Some(target_row);
                }
            } else {
                active_rows[ori] = Some(target_row);
            }
        }

        col_eliminated[piv_col] = true;
        col_rows[piv_col].clear();
        elim_stack.push(SgeElimRule {
            elim_col: piv_col,
            terms,
        });
        markowitz_pivots += 1;
        if fill_cost > max_fill_observed {
            max_fill_observed = fill_cost;
        }
    }

    // Compact remaining active columns and non-empty rows:
    let mut col_used = vec![false; total_cols];
    for &c in protected_cols {
        if c < total_cols && !col_eliminated[c] {
            let _ = c;
        }
    }
    let mut surviving_orig_rows: Vec<SparseRow> = Vec::new();
    for mut r in active_rows.into_iter().flatten() {
        canonicalize_sparse_row_mod_r(&mut r, mr, ops);
        if !r.is_empty() {
            for &(c, _) in &r {
                col_used[c] = true;
            }
            surviving_orig_rows.push(r);
        }
    }

    let mut orig_to_core_col = vec![usize::MAX; total_cols];
    let mut core_to_orig_col = Vec::new();
    for (c, &u) in col_used.iter().enumerate() {
        if u {
            orig_to_core_col[c] = core_to_orig_col.len();
            core_to_orig_col.push(c);
        }
    }

    let mut nnz_after = 0usize;
    let core_rows: Vec<SparseRow> = surviving_orig_rows
        .into_iter()
        .map(|r| {
            nnz_after += r.len();
            r.into_iter()
                .map(|(c, v)| (orig_to_core_col[c], v))
                .collect()
        })
        .collect();

    let rows_after = core_rows.len();
    let cols_after = core_to_orig_col.len();
    let col_shrink_pct = if active_cols_before > 0 && cols_after <= active_cols_before {
        100.0 * ((active_cols_before - cols_after) as f64) / (active_cols_before as f64)
    } else {
        0.0
    };

    MarkowitzSgeSystem {
        total_cols,
        core_rows,
        core_to_orig_col,
        orig_to_core_col,
        elim_stack,
        stats: MarkowitzSgeStats {
            rows_before,
            cols_before: total_cols,
            active_cols_before,
            rows_after,
            cols_after,
            singleton_lp_peels,
            singleton_fb_peels,
            markowitz_pivots,
            max_fill_used: max_fill_observed,
            nnz_before,
            nnz_after,
            col_shrink_pct,
        },
    }
}

/// Exact unimodular integer substitution rule `x[elim_col] = sum_{(col, coeff)} coeff * x[col]` over `Z`
/// (`det = +-1` in `GL_N(Z)`, requiring zero knowledge of subgroup order `r`).
#[derive(Clone, Debug)]
pub struct IntSgeElimRule {
    pub elim_col: usize,
    pub terms: Vec<(usize, i64)>,
}

/// Telemetry for **Lead R4-L3 & R4-L4** Unimodular `pivot in {+-1}` Markowitz SGE over `Z`.
#[derive(Clone, Copy, Debug, Default)]
pub struct UnimodularIntSgeStats {
    pub rows_before: usize,
    pub cols_before: usize,
    pub active_cols_before: usize,
    pub rows_after: usize,
    pub cols_after: usize,
    pub unimodular_singletons: usize,
    pub unimodular_markowitz_pivots: usize,
    pub max_fill_used: usize,
    pub nnz_before: usize,
    pub nnz_after: usize,
    pub col_shrink_pct: f64,
}

/// Compressed integer relation core over `Z` preserving exact Smith Normal Form / integer lattice
/// determinant `gcd` (`det(U) = +-1`), plus reverse back-substitution rules over `Z`.
#[derive(Clone, Debug)]
pub struct UnimodularIntSgeSystem {
    pub total_cols: usize,
    pub core_rows: Vec<Vec<(usize, i64)>>,
    pub core_to_orig_col: Vec<usize>,
    pub orig_to_core_col: Vec<usize>,
    pub elim_stack: Vec<IntSgeElimRule>,
    pub stats: UnimodularIntSgeStats,
}

impl UnimodularIntSgeSystem {
    /// Map an integer relation vector `full_v` back from a right-kernel vector `core_v` modulo a certified
    /// prime order `r` via reverse chronological replay of unimodular `Z`-elimination rules.
    pub fn reconstruct_full_logs_mod_r(
        &self,
        core_v: &[u128],
        mr: &ModR,
        ops: &mut OpCounter,
    ) -> Vec<u128> {
        assert_eq!(core_v.len(), self.core_to_orig_col.len());
        let mut full_v = vec![0u128; self.total_cols];
        for (ci, &orig_c) in self.core_to_orig_col.iter().enumerate() {
            full_v[orig_c] = core_v[ci];
        }
        for rule in self.elim_stack.iter().rev() {
            let mut acc = 0u128;
            for &(col, w) in &rule.terms {
                let vx = full_v[col];
                if vx == 0 || w == 0 {
                    continue;
                }
                let term = if w == 1 {
                    vx
                } else if w == -1 {
                    mr.neg(vx, ops)
                } else if w > 0 {
                    mr.mul((w as u128) % mr.r, vx, ops)
                } else {
                    let pos = mr.mul((w.unsigned_abs() as u128) % mr.r, vx, ops);
                    mr.neg(pos, ops)
                };
                acc = mr.add(acc, term, ops);
            }
            full_v[rule.elim_col] = acc;
        }
        full_v
    }
}

fn canonicalize_int_row(row: &mut Vec<(usize, i64)>) {
    if row.len() <= 1 {
        if row.len() == 1 && row[0].1 == 0 {
            row.clear();
        }
        return;
    }
    row.sort_unstable_by_key(|&(c, _)| c);
    let mut out: Vec<(usize, i64)> = Vec::with_capacity(row.len());
    for &(c, w) in row.iter() {
        if w == 0 {
            continue;
        }
        if let Some(last) = out.last_mut() {
            if last.0 == c {
                last.1 = last.1.saturating_add(w);
                if last.1 == 0 {
                    out.pop();
                }
                continue;
            }
        }
        out.push((c, w));
    }
    *row = out;
}

/// **Lead R4-L3 & R4-L4**: Exact Unimodular `pivot in {+-1}` Markowitz SGE over `Z` (with `r = None`).
/// Restricts strictly to `a_piv in {-1, +1}` pivots so every elimination step is unimodular in `GL_N(Z)`,
/// preserving the exact Smith Normal Form invariants and determinant lattice over `Z` prior to Multi-Prime CRT.
pub fn unimodular_sge_int(
    hom_rows: &[Vec<(usize, i64)>],
    total_cols: usize,
    protected_cols: &[usize],
    max_fill: usize,
    min_core_cols: usize,
) -> UnimodularIntSgeSystem {
    let mut is_protected = vec![false; total_cols];
    for &pc in protected_cols {
        if pc < total_cols {
            is_protected[pc] = true;
        }
    }

    let mut active_rows: Vec<Option<Vec<(usize, i64)>>> = Vec::with_capacity(hom_rows.len());
    let mut nnz_before = 0usize;
    let mut initially_used = vec![false; total_cols];
    for r in hom_rows {
        let mut cr = r.clone();
        canonicalize_int_row(&mut cr);
        if !cr.is_empty() {
            nnz_before += cr.len();
            for &(c, _) in &cr {
                if c < total_cols {
                    initially_used[c] = true;
                }
            }
            active_rows.push(Some(cr));
        }
    }
    let rows_before = active_rows.len();
    let active_cols_before = initially_used.iter().filter(|&&u| u).count();

    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); total_cols];
    for (ri, r_opt) in active_rows.iter().enumerate() {
        if let Some(r) = r_opt {
            for &(c, _) in r {
                col_rows[c].push(ri);
            }
        }
    }

    let mut col_eliminated = vec![false; total_cols];
    let mut elim_stack: Vec<IntSgeElimRule> = Vec::new();
    let mut unimodular_singletons = 0usize;
    let mut unimodular_markowitz_pivots = 0usize;
    let mut max_fill_observed = 0usize;

    let refresh_col_list =
        |c: usize, col_rows: &mut [Vec<usize>], active_rows: &[Option<Vec<(usize, i64)>>]| {
            col_rows[c].retain(|&ri| {
                active_rows[ri]
                    .as_ref()
                    .is_some_and(|r| r.binary_search_by_key(&c, |&(rc, _)| rc).is_ok())
            });
            col_rows[c].sort_unstable();
            col_rows[c].dedup();
        };

    loop {
        let live_cols = (0..total_cols)
            .filter(|&c| !col_eliminated[c] && !col_rows[c].is_empty())
            .count();
        if live_cols <= min_core_cols {
            break;
        }

        // Step A: Unimodular singleton (`col_deg == 1` with `a_piv in {-1, +1}`):
        let mut peeled_singleton = false;
        for c in 0..total_cols {
            if col_eliminated[c] || is_protected[c] {
                continue;
            }
            refresh_col_list(c, &mut col_rows, &active_rows);
            if col_rows[c].len() == 1 {
                let ri = col_rows[c][0];
                let Some(r_ref) = active_rows[ri].as_ref() else {
                    continue;
                };
                let idx = r_ref
                    .binary_search_by_key(&c, |&(rc, _)| rc)
                    .expect("col in row");
                let a_piv = r_ref[idx].1;
                if a_piv.abs() != 1 {
                    continue;
                }
                let piv_row = active_rows[ri].take().expect("piv row");
                let neg_piv = -a_piv;
                let mut terms = Vec::with_capacity(piv_row.len().saturating_sub(1));
                for &(j, w_j) in &piv_row {
                    if j != c && w_j != 0 {
                        terms.push((j, neg_piv * w_j));
                    }
                }
                col_eliminated[c] = true;
                col_rows[c].clear();
                elim_stack.push(IntSgeElimRule { elim_col: c, terms });
                unimodular_singletons += 1;
                peeled_singleton = true;
                break;
            }
        }
        if peeled_singleton {
            continue;
        }

        // Step B: Minimum-net-fill Unimodular (`a_piv in {-1, +1}`) Markowitz pivot `(ri, c)`:
        let mut best: Option<(usize, usize, usize, usize)> = None;
        for c in 0..total_cols {
            if col_eliminated[c] || is_protected[c] {
                continue;
            }
            refresh_col_list(c, &mut col_rows, &active_rows);
            let cdeg = col_rows[c].len();
            if cdeg < 2 || cdeg > max_fill + 2 {
                continue;
            }
            for &ri in &col_rows[c] {
                let Some(r) = active_rows[ri].as_ref() else {
                    continue;
                };
                let rlen = r.len();
                if rlen == 0 || rlen > 18 {
                    continue;
                }
                let idx = r
                    .binary_search_by_key(&c, |&(rc, _)| rc)
                    .expect("col in row");
                let a_piv = r[idx].1;
                if a_piv.abs() != 1 {
                    continue;
                }
                let fill = rlen.saturating_sub(2) * cdeg.saturating_sub(2);
                if fill > max_fill {
                    continue;
                }
                let max_abs = r.iter().map(|&(_, w)| w.unsigned_abs()).max().unwrap_or(0);
                if max_abs > 64 {
                    continue;
                }
                let score = (fill, rlen + cdeg, ri, c);
                if best.is_none_or(|b| (score.0, score.1) < (b.0, b.1)) {
                    best = Some(score);
                    if score.0 == 0 {
                        break;
                    }
                }
            }
        }

        let Some((fill_cost, _, piv_ri, piv_col)) = best else {
            break;
        };

        let piv_row_ref = active_rows[piv_ri].as_ref().expect("piv row");
        let piv_idx = piv_row_ref
            .binary_search_by_key(&piv_col, |&(rc, _)| rc)
            .expect("piv col");
        let a_piv = piv_row_ref[piv_idx].1;
        debug_assert_eq!(a_piv.abs(), 1);
        let neg_piv = -a_piv;
        let terms: Vec<(usize, i64)> = piv_row_ref
            .iter()
            .filter(|&&(j, w)| j != piv_col && w != 0)
            .map(|&(j, w)| (j, neg_piv * w))
            .collect();

        let other_ris: Vec<usize> = col_rows[piv_col]
            .iter()
            .copied()
            .filter(|&ri| ri != piv_ri)
            .collect();

        // Pre-validate that every merged integer row stays sparse (`<= 24` nnz) and coefficient-bounded (`<= 4096`):
        let mut valid_merge = true;
        let mut candidate_merges: Vec<(usize, Vec<(usize, i64)>)> =
            Vec::with_capacity(other_ris.len());
        for &ori in &other_ris {
            let Some(orow) = active_rows[ori].as_ref() else {
                continue;
            };
            let Ok(pos) = orow.binary_search_by_key(&piv_col, |&(rc, _)| rc) else {
                continue;
            };
            let a_target = orow[pos].1;
            let mut merged: Vec<(usize, i64)> = Vec::with_capacity(orow.len() + terms.len());
            for (k, &(j, w)) in orow.iter().enumerate() {
                if k != pos {
                    merged.push((j, w));
                }
            }
            for &(j, c_term) in &terms {
                let Some(prod) = a_target.checked_mul(c_term) else {
                    valid_merge = false;
                    break;
                };
                merged.push((j, prod));
            }
            if !valid_merge {
                break;
            }
            canonicalize_int_row(&mut merged);
            if merged.len() > 24 || merged.iter().any(|&(_, w)| w.abs() > 4096) {
                valid_merge = false;
                break;
            }
            candidate_merges.push((ori, merged));
        }
        if !valid_merge {
            is_protected[piv_col] = true;
            continue;
        }

        // Commit unimodular elimination step:
        let _ = active_rows[piv_ri].take();
        for (ori, merged) in candidate_merges {
            if merged.is_empty() {
                active_rows[ori] = None;
            } else {
                for &(j, _) in &merged {
                    col_rows[j].push(ori);
                }
                active_rows[ori] = Some(merged);
            }
        }
        col_eliminated[piv_col] = true;
        col_rows[piv_col].clear();
        elim_stack.push(IntSgeElimRule {
            elim_col: piv_col,
            terms,
        });
        unimodular_markowitz_pivots += 1;
        if fill_cost > max_fill_observed {
            max_fill_observed = fill_cost;
        }
    }

    let mut col_used = vec![false; total_cols];
    let mut surviving_rows: Vec<Vec<(usize, i64)>> = Vec::new();
    for mut r in active_rows.into_iter().flatten() {
        canonicalize_int_row(&mut r);
        if !r.is_empty() {
            for &(c, _) in &r {
                col_used[c] = true;
            }
            surviving_rows.push(r);
        }
    }

    let mut orig_to_core_col = vec![usize::MAX; total_cols];
    let mut core_to_orig_col = Vec::new();
    for (c, &u) in col_used.iter().enumerate() {
        if u {
            orig_to_core_col[c] = core_to_orig_col.len();
            core_to_orig_col.push(c);
        }
    }

    let mut nnz_after = 0usize;
    let core_rows: Vec<Vec<(usize, i64)>> = surviving_rows
        .into_iter()
        .map(|r| {
            nnz_after += r.len();
            r.into_iter()
                .map(|(c, w)| (orig_to_core_col[c], w))
                .collect()
        })
        .collect();

    let rows_after = core_rows.len();
    let cols_after = core_to_orig_col.len();
    let col_shrink_pct = if active_cols_before > 0 && cols_after <= active_cols_before {
        100.0 * ((active_cols_before - cols_after) as f64) / (active_cols_before as f64)
    } else {
        0.0
    };

    UnimodularIntSgeSystem {
        total_cols,
        core_rows,
        core_to_orig_col,
        orig_to_core_col,
        elim_stack,
        stats: UnimodularIntSgeStats {
            rows_before,
            cols_before: total_cols,
            active_cols_before,
            rows_after,
            cols_after,
            unimodular_singletons,
            unimodular_markowitz_pivots,
            max_fill_used: max_fill_observed,
            nnz_before,
            nnz_after,
            col_shrink_pct,
        },
    }
}

/// Build the exact `ROOT`-connected sparse integer relation matrix `[A_FB | B_LP]` over `Z`
/// directly from `int_rels` (`0LP / 1LP / 2LP` relations with `alpha == 0 && beta == 0`), ready for
/// **Unimodular `pivot in {+-1}` Markowitz SGE** (`unimodular_sge_int`) without dense path materialization.
pub fn build_root_connected_z_rows(
    int_rels: &[IntRelation],
    n_fb: usize,
    n_lp: usize,
) -> (Vec<Vec<(usize, i64)>>, usize) {
    let mut dsu = LpGraphDsu::new();
    for rel in int_rels {
        if rel.alpha == 0 && rel.beta == 0 && rel.lps.len() <= 2 {
            dsu.add_relation_lps(&rel.lps);
        }
    }
    let total_cols = n_fb + n_lp;
    let mut z_rows: Vec<Vec<(usize, i64)>> = Vec::with_capacity(int_rels.len());
    for rel in int_rels {
        if rel.alpha != 0 || rel.beta != 0 || rel.lps.len() > 2 {
            continue;
        }
        let all_in_root = rel
            .lps
            .iter()
            .all(|&(lp_id, _)| dsu.would_form_cycle(&[(lp_id, 1)]));
        if !all_in_root {
            continue;
        }
        let mut row: Vec<(usize, i64)> = Vec::with_capacity(rel.fb.len() + rel.lps.len());
        for &(c, w) in &rel.fb {
            if c < n_fb && w != 0 {
                row.push((c, w));
            }
        }
        for &(lp_id, s) in &rel.lps {
            if lp_id < n_lp && s != 0 {
                row.push((n_fb + lp_id, i64::from(s)));
            }
        }
        canonicalize_int_row(&mut row);
        if !row.is_empty() {
            z_rows.push(row);
        }
    }
    (z_rows, total_cols)
}

/// **Lead R4-L3 & R4-L4**: Unimodular-SGE-accelerated Multi-Prime CRT lattice determinant `gcd`
/// over `Z` (`r = None`): first compresses `hom_rows` via exact unimodular `pivot in {+-1}` Markowitz
/// SGE (`det = +-1`), then computes exact Multi-Prime CRT determinants + Stein `BigUint::gcd` across
/// `num_submatrices` full-rank `N_core x N_core` integer submatrices.
pub fn certify_lattice_multiple_crt_sge(
    hom_rows: &[Vec<(usize, i64)>],
    n_cols: usize,
    num_submatrices: usize,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(BigUint, UnimodularIntSgeSystem, usize)> {
    let sge = unimodular_sge_int(hom_rows, n_cols, &[], 16, 8);
    if sge.stats.cols_after < 4 || sge.core_rows.len() < sge.stats.cols_after {
        let (g, _k, np) =
            certify_lattice_multiple_crt(hom_rows, n_cols, num_submatrices, rng, ops)?;
        return Some((g, sge, np));
    }
    let (g, _k, np) = certify_lattice_multiple_crt(
        &sge.core_rows,
        sge.stats.cols_after,
        num_submatrices,
        rng,
        ops,
    )?;
    Some((g, sge, np))
}

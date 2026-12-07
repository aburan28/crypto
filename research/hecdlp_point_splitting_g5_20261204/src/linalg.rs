//! Relation-graph cycle extraction (Path-Materialized Spanning Tree vs. Implicit Unmaterialized
//! 2-Core) and counted Sparse Wiedemann modulo `r` (`u128` prime subgroup) for Genus-5 HECDLP.

use std::collections::VecDeque;

use crate::field::{mod_r_add, mod_r_inv, mod_r_mul, mod_r_neg, mod_r_sub, OpCounter, SplitMix64};

/// One relation over dense/base columns (`0..n_base_cols`, including `target_col`) and up to two
/// large-prime vertices (`lp_id >= 1`, representing either degree-1 LPs or canonicalized
/// irreducible-quadratic LPs `[Q_2, +-V_0]`):
///
/// `sum_{(col, coef)} coef * x[col] + sum_{(lp_id, sign)} sign * z[lp_id] == rhs (mod r)`.
#[derive(Clone, Debug)]
pub struct RelRow {
    /// Base-column entries `(col, residue_mod_r)` (`1 <= residue_mod_r < r`).
    pub base: Vec<(u32, u128)>,
    /// Up to 2 large-prime vertices `(lp_id, sign)` (`lp_id >= 1`, `sign in {-1, +1}`).
    pub lp: [(u32, i8); 2],
    pub nlp: u8,
    pub rhs: u128,
}

#[inline]
pub fn i64_to_mod_r(w: i64, r: u128) -> u128 {
    let mag = (w.unsigned_abs() as u128) % r;
    if mag == 0 {
        0
    } else if w > 0 {
        mag
    } else {
        r - mag
    }
}

impl RelRow {
    pub fn normalized(
        mut raw_base: Vec<(u32, u128)>,
        mut raw_lp: Vec<(u32, i8)>,
        rhs: u128,
        r: u128,
    ) -> Option<Self> {
        raw_base.sort_unstable_by_key(|&(c, _)| c);
        let mut base: Vec<(u32, u128)> = Vec::with_capacity(raw_base.len());
        for (c, w_raw) in raw_base {
            let w = w_raw % r;
            if w == 0 {
                continue;
            }
            if let Some(last) = base.last_mut() {
                if last.0 == c {
                    let diff = r - w;
                    last.1 = if last.1 >= diff {
                        last.1 - diff
                    } else {
                        last.1 + w
                    };
                    continue;
                }
            }
            base.push((c, w));
        }
        base.retain(|&(_, w)| w != 0);

        raw_lp.sort_unstable_by_key(|&(v, _)| v);
        let mut merged_lp: Vec<(u32, i16)> = Vec::with_capacity(raw_lp.len());
        for (v, s) in raw_lp {
            if v == 0 || s == 0 {
                continue;
            }
            if let Some(last) = merged_lp.last_mut() {
                if last.0 == v {
                    last.1 += i16::from(s);
                    continue;
                }
            }
            merged_lp.push((v, i16::from(s)));
        }
        merged_lp.retain(|&(_, s)| s != 0);
        // Reject rare repeated-LP self-edges (`2 * z_v`) cleanly so LP signs stay in {-1, +1}.
        if merged_lp.len() > 2 || merged_lp.iter().any(|&(_, s)| s.abs() != 1) {
            return None;
        }
        let mut lp = [(0u32, 0i8); 2];
        for (idx, &(v, s)) in merged_lp.iter().enumerate() {
            lp[idx] = (v, s as i8);
        }
        if base.is_empty() && merged_lp.is_empty() && rhs.is_multiple_of(r) {
            return None;
        }
        Some(Self {
            base,
            lp,
            nlp: merged_lp.len() as u8,
            rhs: rhs % r,
        })
    }

    #[inline]
    pub fn endpoints(&self) -> (u32, i8, u32, i8) {
        match self.nlp {
            0 => (0, 0, 0, 0),
            1 => (0, 0, self.lp[0].0, self.lp[0].1),
            _ => (self.lp[0].0, self.lp[0].1, self.lp[1].0, self.lp[1].1),
        }
    }
}

/// Disjoint-set union tracking connected components and cycle excess in the component of `0`.
#[derive(Clone, Debug)]
pub struct LpUnionFind {
    parent: Vec<u32>,
    edges: Vec<u32>,
    verts: Vec<u32>,
}

impl Default for LpUnionFind {
    fn default() -> Self {
        Self::new()
    }
}

impl LpUnionFind {
    pub fn new() -> Self {
        Self {
            parent: vec![0],
            edges: vec![0],
            verts: vec![1],
        }
    }

    pub fn ensure_vertex(&mut self, v: u32) {
        while self.parent.len() <= v as usize {
            let id = self.parent.len() as u32;
            self.parent.push(id);
            self.edges.push(0);
            self.verts.push(1);
        }
    }

    pub fn find(&mut self, mut x: u32) -> u32 {
        while self.parent[x as usize] != x {
            let gp = self.parent[self.parent[x as usize] as usize];
            self.parent[x as usize] = gp;
            x = gp;
        }
        x
    }

    pub fn add_edge(&mut self, a: u32, b: u32) {
        self.ensure_vertex(a.max(b));
        let ra = self.find(a);
        let rb = self.find(b);
        if ra == rb {
            self.edges[ra as usize] += 1;
        } else {
            self.parent[rb as usize] = ra;
            self.edges[ra as usize] += self.edges[rb as usize] + 1;
            self.verts[ra as usize] += self.verts[rb as usize];
        }
    }

    /// Number of independent LP cycles connected to the root vertex `0`.
    pub fn cycles_in_root_component(&mut self) -> usize {
        let r0 = self.find(0) as usize;
        (self.edges[r0] + 1).saturating_sub(self.verts[r0]) as usize
    }

    /// Total excess `sum_comp (E_comp - V_comp)` + `1` for the rooted component `0` (counts
    /// cycles inside disconnected LP components as well, which Implicit 2-Core preserves!).
    pub fn total_cycle_rank_upper_bound(&mut self) -> usize {
        let n = self.parent.len();
        let mut r0 = 0usize;
        if n > 0 {
            r0 = self.find(0) as usize;
        }
        let mut total = 0usize;
        for v in 0..n {
            if self.parent[v] as usize == v {
                let extra = if v == r0 { 1 } else { 0 };
                total += (self.edges[v] as usize + extra).saturating_sub(self.verts[v] as usize);
            }
        }
        total
    }

    pub fn num_vertices(&self) -> usize {
        self.parent.len()
    }
}

/// Sparse matrix over `Z/rZ`: each row is `(sorted Vec<(col, residue_mod_r)>, rhs_mod_r)`.
#[derive(Clone, Debug)]
pub struct SparseSystem {
    pub rows: Vec<(Vec<(u32, u128)>, u128)>,
    pub ncols: usize,
    pub target_col: usize,
    pub nnz: usize,
}

fn combine_sparse_vecs(
    a: &[(u32, u128)],
    scale_a_neg: bool,
    b: &[(u32, u128)],
    scale_b_neg: bool,
    r: u128,
    ops: &mut OpCounter,
) -> Vec<(u32, u128)> {
    let apply = |v: u128, neg: bool, ops: &mut OpCounter| -> u128 {
        if neg {
            mod_r_neg(r, v, ops)
        } else {
            v
        }
    };
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0usize, 0usize);
    while i < a.len() || j < b.len() {
        if j == b.len() || (i < a.len() && a[i].0 < b[j].0) {
            let v = apply(a[i].1, scale_a_neg, ops);
            if v != 0 {
                out.push((a[i].0, v));
            }
            i += 1;
        } else if i == a.len() || b[j].0 < a[i].0 {
            let v = apply(b[j].1, scale_b_neg, ops);
            if v != 0 {
                out.push((b[j].0, v));
            }
            j += 1;
        } else {
            let va = apply(a[i].1, scale_a_neg, ops);
            let vb = apply(b[j].1, scale_b_neg, ops);
            let s = mod_r_add(r, va, vb, ops);
            if s != 0 {
                out.push((a[i].0, s));
            }
            i += 1;
            j += 1;
        }
    }
    out
}

/// Baseline GTTD Spanning-Tree 2LP Eliminator:
/// Eliminates LP columns along a BFS spanning tree from root vertex `0` by substituting
/// full root-to-vertex paths `z_u = <beta_u, x> + gamma_u` into every non-tree edge, then peels
/// weight-1 non-target FB columns. Records the path-materialized `nnz`!
pub fn build_tree_cycle_system(
    rels: &[RelRow],
    n_base_cols: usize,
    target_col: usize,
    n_lp_verts: usize,
    r: u128,
    ops: &mut OpCounter,
) -> SparseSystem {
    let to_base_vec = |rel: &RelRow| -> Vec<(u32, u128)> { rel.base.clone() };

    let nverts = n_lp_verts.max(1);
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); nverts];
    for (idx, rel) in rels.iter().enumerate() {
        if rel.nlp > 0 {
            let (u, _, v, _) = rel.endpoints();
            if (u as usize) < nverts && (v as usize) < nverts {
                adj[u as usize].push(idx);
                if u != v {
                    adj[v as usize].push(idx);
                }
                ops.fadd += 2;
            }
        }
    }

    // z_u = <beta_u, x> + gamma_u (mod r)
    type TreeExpr = (Vec<(u32, u128)>, u128);
    let mut tree_expr: Vec<Option<TreeExpr>> = vec![None; nverts];
    tree_expr[0] = Some((Vec::new(), 0));
    let mut is_tree_edge = vec![false; rels.len()];
    let mut queue = VecDeque::new();
    queue.push_back(0u32);

    while let Some(u) = queue.pop_front() {
        let inc = adj[u as usize].clone();
        for ei in inc {
            let rel = &rels[ei];
            let (a, sa, b, sb) = rel.endpoints();
            let (v, sv, su) = if a == u { (b, sb, sa) } else { (a, sa, sb) };
            if tree_expr[v as usize].is_some() {
                continue;
            }
            is_tree_edge[ei] = true;
            let (beta_u, gamma_u) = tree_expr[u as usize].clone().expect("parent visited");
            // base(x) + su*z_u + sv*z_v == rhs => z_v = sv*(rhs - base(x) - su*z_u)
            // = (-sv)*base(x) + (-sv*su)*beta_u + (sv*rhs - sv*su*gamma_u)
            let base_v = to_base_vec(rel);
            let neg_base = sv > 0;
            let neg_beta = (i32::from(sv) * i32::from(su)) > 0;
            let beta_v = combine_sparse_vecs(&base_v, neg_base, &beta_u, neg_beta, r, ops);
            let rhs_term = if sv > 0 {
                rel.rhs
            } else {
                mod_r_neg(r, rel.rhs, ops)
            };
            let gu_term = if neg_beta {
                mod_r_neg(r, gamma_u, ops)
            } else {
                gamma_u
            };
            let gamma_v = mod_r_add(r, rhs_term, gu_term, ops);
            tree_expr[v as usize] = Some((beta_v, gamma_v));
            queue.push_back(v);
        }
    }

    let mut raw_rows = Vec::new();
    for (ei, rel) in rels.iter().enumerate() {
        if is_tree_edge[ei] {
            continue;
        }
        if rel.nlp == 0 {
            let bv = to_base_vec(rel);
            if !bv.is_empty() || rel.rhs != 0 {
                raw_rows.push((bv, rel.rhs));
            }
            continue;
        }
        let (a, sa, b, sb) = rel.endpoints();
        let (Some((beta_a, gamma_a)), Some((beta_b, gamma_b))) = (
            tree_expr.get(a as usize).and_then(|x| x.as_ref()),
            tree_expr.get(b as usize).and_then(|x| x.as_ref()),
        ) else {
            continue;
        };
        // base(x) + sa*z_a + sb*z_b == rhs
        // => base(x) + sa*beta_a + sb*beta_b == rhs - sa*gamma_a - sb*gamma_b
        let mut terms = to_base_vec(rel);
        let mut rhs = rel.rhs;
        if a != 0 {
            terms = combine_sparse_vecs(&terms, false, beta_a, sa < 0, r, ops);
            rhs = if sa > 0 {
                mod_r_sub(r, rhs, *gamma_a, ops)
            } else {
                mod_r_add(r, rhs, *gamma_a, ops)
            };
        }
        if b != 0 {
            terms = combine_sparse_vecs(&terms, false, beta_b, sb < 0, r, ops);
            rhs = if sb > 0 {
                mod_r_sub(r, rhs, *gamma_b, ops)
            } else {
                mod_r_add(r, rhs, *gamma_b, ops)
            };
        }
        if !terms.is_empty() || rhs != 0 {
            raw_rows.push((terms, rhs));
        }
    }

    peel_non_target_singletons(raw_rows, n_base_cols, target_col, ops)
}

/// Lead G5-L4: Implicit Unmaterialized 2-Core System Builder (`[A_base | B_LP_2core]`).
/// Prunes LP singletons in `O(M)` queue operations WITHOUT substituting spanning-tree paths,
/// preserving exact ultra-sparse row weight (`<= g + 3` nonzeros per row, ZERO fill-in!) and also
/// retaining closed cycles inside any LP component!
pub fn build_implicit_2core_system(
    rels: &[RelRow],
    n_base_cols: usize,
    target_col: usize,
    n_lp_verts: usize,
    r: u128,
    ops: &mut OpCounter,
) -> SparseSystem {
    let nverts = n_lp_verts.max(1);
    let mut alive = vec![true; rels.len()];
    let mut lp_inc: Vec<Vec<usize>> = vec![Vec::new(); nverts];
    let mut lp_deg: Vec<u32> = vec![0; nverts];

    for (ri, rel) in rels.iter().enumerate() {
        for &(v_raw, _) in rel.lp.iter().take(rel.nlp as usize) {
            let v = v_raw as usize;
            if v >= 1 && v < nverts {
                lp_inc[v].push(ri);
                lp_deg[v] += 1;
                ops.fadd += 1;
            }
        }
    }

    let mut queue = VecDeque::new();
    for (v, &deg_v) in lp_deg.iter().enumerate().take(nverts).skip(1) {
        if deg_v == 1 {
            queue.push_back(v);
        }
    }

    while let Some(v) = queue.pop_front() {
        if lp_deg[v] != 1 {
            continue;
        }
        let Some(&ri) = lp_inc[v].iter().find(|&&ri| alive[ri]) else {
            lp_deg[v] = 0;
            continue;
        };
        alive[ri] = false;
        let rel = &rels[ri];
        for &(w_raw, _) in rel.lp.iter().take(rel.nlp as usize) {
            let w = w_raw as usize;
            if w >= 1 && w < nverts && lp_deg[w] > 0 {
                lp_deg[w] -= 1;
                ops.fadd += 1;
                if lp_deg[w] == 1 {
                    queue.push_back(w);
                }
            }
        }
    }

    // Assign compact column IDs above `n_base_cols` to surviving 2-core LP vertices (`lp_deg >= 2`).
    let mut lp_col_map = vec![u32::MAX; nverts];
    let mut total_cols = n_base_cols;
    for (v, &deg_v) in lp_deg.iter().enumerate().take(nverts).skip(1) {
        if deg_v >= 2 {
            lp_col_map[v] = total_cols as u32;
            total_cols += 1;
        }
    }

    let mut rows = Vec::new();
    for (ri, rel) in rels.iter().enumerate() {
        if !alive[ri] {
            continue;
        }
        let mut terms: Vec<(u32, u128)> = rel.base.clone();
        for &(v, s) in rel.lp.iter().take(rel.nlp as usize) {
            let col = lp_col_map[v as usize];
            debug_assert_ne!(col, u32::MAX, "alive row LP must have deg >= 2");
            let val = if s > 0 { 1 } else { r - 1 };
            terms.push((col, val));
        }
        terms.sort_unstable_by_key(|&(c, _)| c);
        if !terms.is_empty() || rel.rhs != 0 {
            rows.push((terms, rel.rhs));
        }
    }

    peel_non_target_singletons(rows, total_cols, target_col, ops)
}

fn peel_non_target_singletons(
    rows: Vec<(Vec<(u32, u128)>, u128)>,
    ncols: usize,
    target_col: usize,
    ops: &mut OpCounter,
) -> SparseSystem {
    let mut alive = vec![true; rows.len()];
    let mut col_inc: Vec<Vec<usize>> = vec![Vec::new(); ncols];
    let mut col_deg: Vec<u32> = vec![0; ncols];
    for (ri, (terms, _)) in rows.iter().enumerate() {
        for &(c, _) in terms {
            col_inc[c as usize].push(ri);
            col_deg[c as usize] += 1;
            ops.fadd += 1;
        }
    }
    let mut queue = VecDeque::new();
    for (c, &d) in col_deg.iter().enumerate() {
        if c != target_col && d == 1 {
            queue.push_back(c);
        }
    }
    while let Some(c) = queue.pop_front() {
        if c == target_col || col_deg[c] != 1 {
            continue;
        }
        let Some(&ri) = col_inc[c].iter().find(|&&ri| alive[ri]) else {
            col_deg[c] = 0;
            continue;
        };
        // Do NOT peel a row if it is the sole remaining holder of `target_col`!
        let holds_sole_target = rows[ri]
            .0
            .iter()
            .any(|&(col, _)| col as usize == target_col && col_deg[target_col] <= 1);
        if holds_sole_target {
            continue;
        }
        alive[ri] = false;
        for &(w, _) in &rows[ri].0 {
            let wu = w as usize;
            if col_deg[wu] > 0 {
                col_deg[wu] -= 1;
                ops.fadd += 1;
                if wu != target_col && col_deg[wu] == 1 {
                    queue.push_back(wu);
                }
            }
        }
    }

    // Compact active columns (`col_deg > 0` or `c == target_col`).
    let mut remap = vec![u32::MAX; ncols];
    let mut new_ncols = 0usize;
    for c in 0..ncols {
        if col_deg[c] > 0 || c == target_col {
            remap[c] = new_ncols as u32;
            new_ncols += 1;
        }
    }
    let new_target = remap[target_col] as usize;
    let mut out_rows = Vec::new();
    let mut nnz = 0usize;
    for (ri, (terms, rhs)) in rows.into_iter().enumerate() {
        if !alive[ri] {
            continue;
        }
        let mapped: Vec<(u32, u128)> = terms
            .into_iter()
            .map(|(c, v)| (remap[c as usize], v))
            .collect();
        nnz += mapped.len();
        out_rows.push((mapped, rhs));
    }
    SparseSystem {
        rows: out_rows,
        ncols: new_ncols,
        target_col: new_target,
        nnz,
    }
}

/// Two-pass Randomized Sparse Wiedemann solver over `Z/rZ` (`r` prime `u128`) solving `A x == b (mod r)`
/// via `M x = c` (`M = A^T D A`, `c = A^T D b`) and Berlekamp-Massey minimal-polynomial extraction,
/// returning `x[sys.target_col]` when a consistent solution exists.
pub fn sparse_wiedemann_solve(
    sys: &SparseSystem,
    r: u128,
    rng: &mut SplitMix64,
    ops: &mut OpCounter,
) -> Option<u128> {
    let m = sys.rows.len();
    let n = sys.ncols;
    if m == 0 || n == 0 || sys.target_col >= n {
        return None;
    }
    let target_present = sys
        .rows
        .iter()
        .any(|(terms, _)| terms.iter().any(|&(c, _)| c as usize == sys.target_col));
    if !target_present {
        return None;
    }

    let apply_a = |v: &[u128], out: &mut [u128], ops: &mut OpCounter| {
        for (ri, (terms, _)) in sys.rows.iter().enumerate() {
            let mut acc = 0u128;
            for &(col, coef) in terms {
                let x = v[col as usize];
                if x == 0 {
                    continue;
                }
                if coef == 1 {
                    acc = mod_r_add(r, acc, x, ops);
                } else if coef == r - 1 {
                    acc = mod_r_sub(r, acc, x, ops);
                } else {
                    let prod = mod_r_mul(r, coef, x, ops);
                    acc = mod_r_add(r, acc, prod, ops);
                }
            }
            out[ri] = acc;
        }
    };

    let apply_at = |w: &[u128], out: &mut [u128], ops: &mut OpCounter| {
        out.fill(0);
        for (ri, (terms, _)) in sys.rows.iter().enumerate() {
            let wi = w[ri];
            if wi == 0 {
                continue;
            }
            for &(col, coef) in terms {
                let cu = col as usize;
                if coef == 1 {
                    out[cu] = mod_r_add(r, out[cu], wi, ops);
                } else if coef == r - 1 {
                    out[cu] = mod_r_sub(r, out[cu], wi, ops);
                } else {
                    let prod = mod_r_mul(r, coef, wi, ops);
                    out[cu] = mod_r_add(r, out[cu], prod, ops);
                }
            }
        }
    };

    let apply_m =
        |v: &[u128], diag: &[u128], tmp_m: &mut [u128], out_n: &mut [u128], ops: &mut OpCounter| {
            apply_a(v, tmp_m, ops);
            for i in 0..m {
                tmp_m[i] = mod_r_mul(r, tmp_m[i], diag[i], ops);
            }
            apply_at(tmp_m, out_n, ops);
        };

    // Up to 2 random preconditioner draws in case a small-r diagonal hits an isotropic vector.
    for _attempt in 0..2 {
        let diag: Vec<u128> = (0..m).map(|_| rng.gen_nonzero_mod_r(r)).collect();
        let u_proj: Vec<u128> = (0..n).map(|_| rng.gen_nonzero_mod_r(r)).collect();

        // c = A^T * D * b
        let mut db = vec![0u128; m];
        for (ri, &(_, rhs)) in sys.rows.iter().enumerate() {
            if rhs != 0 {
                db[ri] = mod_r_mul(r, diag[ri], rhs, ops);
            }
        }
        let mut c_vec = vec![0u128; n];
        apply_at(&db, &mut c_vec, ops);
        if c_vec.iter().all(|&x| x == 0) {
            if sys.rows.iter().all(|&(_, rhs)| rhs == 0) {
                return Some(0);
            }
            continue;
        }

        // Pass 1: generate 2*n + 4 Krylov projections s_k = <u_proj, M^k c_vec> mod r.
        let seq_len = 2 * n + 4;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = c_vec.clone();
        let mut next = vec![0u128; n];
        let mut tmp_m = vec![0u128; m];

        for step in 0..seq_len {
            let mut dot = 0u128;
            for j in 0..n {
                if cur[j] != 0 {
                    let prod = mod_r_mul(r, u_proj[j], cur[j], ops);
                    dot = mod_r_add(r, dot, prod, ops);
                }
            }
            seq.push(dot);
            if step + 1 < seq_len {
                apply_m(&cur, &diag, &mut tmp_m, &mut next, ops);
                std::mem::swap(&mut cur, &mut next);
            }
        }

        let poly = berlekamp_massey_mod_r(&seq, r, ops);
        // Strip trailing zero coefficients (if lambda^s divides the connection polynomial).
        let mut l_eff = poly.len() - 1;
        while l_eff > 0 && poly[l_eff] == 0 {
            l_eff -= 1;
        }
        if l_eff == 0 {
            continue;
        }
        let Some(inv_cl) = mod_r_inv(r, poly[l_eff], ops) else {
            continue;
        };
        let neg_inv_cl = mod_r_neg(r, inv_cl, ops);

        // Pass 2: accumulate x = -poly[l_eff]^{-1} * sum_{i=0}^{l_eff - 1} poly[l_eff - 1 - i] M^i c_vec
        let mut x_sol = vec![0u128; n];
        cur.copy_from_slice(&c_vec);
        for i in 0..l_eff {
            let coef = poly[l_eff - 1 - i];
            if coef != 0 {
                let w = mod_r_mul(r, neg_inv_cl, coef, ops);
                for j in 0..n {
                    if cur[j] != 0 {
                        let term = mod_r_mul(r, w, cur[j], ops);
                        x_sol[j] = mod_r_add(r, x_sol[j], term, ops);
                    }
                }
            }
            if i + 1 < l_eff {
                apply_m(&cur, &diag, &mut tmp_m, &mut next, ops);
                std::mem::swap(&mut cur, &mut next);
            }
        }

        // Verify A * x_sol == b (mod r) directly!
        apply_a(&x_sol, &mut tmp_m, ops);
        let residual_ok = sys
            .rows
            .iter()
            .enumerate()
            .all(|(ri, &(_, rhs))| tmp_m[ri] == rhs);
        if residual_ok {
            return Some(x_sol[sys.target_col]);
        }
    }
    None
}

/// Berlekamp-Massey over `F_r` returning `C[0..=L]` (`C[0] = 1`) such that
/// `sum_{j=0}^L C[j] * s[k - j] == 0 (mod r)` for all `k >= L`.
fn berlekamp_massey_mod_r(s: &[u128], r: u128, ops: &mut OpCounter) -> Vec<u128> {
    let mut c = vec![1u128];
    let mut b = vec![1u128];
    let mut l = 0usize;
    let mut m_shift = 1usize;
    let mut b_prev = 1u128;

    for (k, &sk) in s.iter().enumerate() {
        let mut d = sk;
        for j in 1..=l {
            if c[j] != 0 && s[k - j] != 0 {
                let prod = mod_r_mul(r, c[j], s[k - j], ops);
                d = mod_r_add(r, d, prod, ops);
            }
        }
        if d == 0 {
            m_shift += 1;
            continue;
        }
        let t_copy = c.clone();
        let inv_b = mod_r_inv(r, b_prev, ops).expect("r is prime and b_prev != 0");
        let coef = mod_r_mul(r, d, inv_b, ops);
        if c.len() < b.len() + m_shift {
            c.resize(b.len() + m_shift, 0);
        }
        for (i, &bi) in b.iter().enumerate() {
            if bi != 0 {
                let term = mod_r_mul(r, coef, bi, ops);
                c[i + m_shift] = mod_r_sub(r, c[i + m_shift], term, ops);
            }
        }
        if 2 * l <= k {
            l = k + 1 - l;
            b = t_copy;
            b_prev = d;
            m_shift = 1;
        } else {
            m_shift += 1;
        }
    }
    c.truncate(l + 1);
    c
}

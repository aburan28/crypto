//! Signed / gain-graph `1LP` & `2LP` cycle elimination and `u128` modular linear algebra
//! (both Sparse Wiedemann + Berlekamp-Massey and exact RREF nullspace over `Z/rZ`).

use crate::field::{r_add, r_inv, r_mul, r_neg, r_sub, OpCounter, Rng64};
use std::collections::{BTreeMap, VecDeque};

#[derive(Clone, Debug)]
struct TreeEdge {
    to: usize,
    cu: u128,
    cv: u128,
    fb: Vec<(usize, u128)>,
}

enum CycleOutcome {
    FullRow(Vec<(usize, u128)>),
    Anchor {
        vertex: usize,
        coeff: u128,
        fb: Vec<(usize, u128)>,
    },
    None,
}

/// Incremental `0LP` / `1LP` / `2LP` gain-graph harvester over `Z/rZ` (`r: u128` odd prime).
/// Supports arbitrary nonzero vertex gains `cu, cv in (Z/rZ)^*` (including `+-1` signed quadratic LPs
/// and `zeta_13`-equivariant gains), handling both balanced cycles (direct `0LP` rows) and unbalanced
/// / odd-sign cycles (anchoring an entire tree component to `STAR = 0`).
pub struct GainGraph2Lp {
    pub n_cols: usize,
    pub r: u128,
    star: usize,
    uf_parent: Vec<usize>,
    adj: Vec<Vec<TreeEdge>>,
    seen_epoch: Vec<u32>,
    prev_node: Vec<(usize, usize)>,
    cur_epoch: u32,
    pub full_rows: Vec<Vec<(usize, u128)>>,
    pub count_0lp: u64,
    pub count_1lp: u64,
    pub count_2lp: u64,
}

impl GainGraph2Lp {
    pub fn new(n_cols: usize, r: u128) -> Self {
        // Vertex 0 is the virtual STAR vertex with fixed log 0.
        Self {
            n_cols,
            r,
            star: 0,
            uf_parent: vec![0],
            adj: vec![Vec::new()],
            seen_epoch: vec![0],
            prev_node: vec![(0, 0)],
            cur_epoch: 0,
            full_rows: Vec::new(),
            count_0lp: 0,
            count_1lp: 0,
            count_2lp: 0,
        }
    }

    pub fn num_lp_vertices(&self) -> usize {
        self.adj.len().saturating_sub(1)
    }

    /// Allocate a fresh LP vertex ID (`>= 1`).
    pub fn alloc_lp_vertex(&mut self) -> usize {
        let id = self.adj.len();
        self.uf_parent.push(id);
        self.adj.push(Vec::new());
        self.seen_epoch.push(0);
        self.prev_node.push((0, 0));
        id
    }

    fn uf_find(&mut self, mut x: usize) -> usize {
        while self.uf_parent[x] != x {
            let gp = self.uf_parent[self.uf_parent[x]];
            self.uf_parent[x] = gp;
            x = gp;
        }
        x
    }

    /// Insert a relation `sum_{(c, v) in fb} v * X_c + sum_{(lp_id, coeff) in lps} coeff * L_{lp_id} == 0 (mod r)`.
    /// `lps` may contain at most 2 distinct LP vertices after combining duplicates.
    pub fn insert_relation(
        &mut self,
        fb_terms: &[(usize, u128)],
        lp_terms: &[(usize, u128)],
        ops: &mut OpCounter,
    ) -> bool {
        let r = self.r;
        let mut fb_map: BTreeMap<usize, u128> = BTreeMap::new();
        for &(c, v) in fb_terms {
            let vm = v % r;
            if vm != 0 {
                let entry = fb_map.entry(c).or_insert(0);
                *entry = r_add(*entry, vm, r, ops);
            }
        }
        let fb_clean: Vec<(usize, u128)> =
            fb_map.into_iter().filter(|&(_, v)| v % r != 0).collect();

        let mut lp_map: BTreeMap<usize, u128> = BTreeMap::new();
        for &(id, coeff) in lp_terms {
            assert!(id >= 1 && id < self.adj.len(), "invalid LP vertex id");
            let cm = coeff % r;
            if cm != 0 {
                let entry = lp_map.entry(id).or_insert(0);
                *entry = r_add(*entry, cm, r, ops);
            }
        }
        let lp_clean: Vec<(usize, u128)> =
            lp_map.into_iter().filter(|&(_, v)| v % r != 0).collect();

        if lp_clean.len() > 2 {
            return false;
        }
        let prev_rows = self.full_rows.len();

        match lp_clean.len() {
            0 => {
                if !fb_clean.is_empty() {
                    self.count_0lp += 1;
                    self.full_rows.push(fb_clean);
                }
            }
            1 => {
                self.count_1lp += 1;
                let (u, cu) = lp_clean[0];
                self.insert_edge_or_cycle(u, self.star, cu, 1, fb_clean, ops);
            }
            2 => {
                self.count_2lp += 1;
                let (u, cu) = lp_clean[0];
                let (v, cv) = lp_clean[1];
                self.insert_edge_or_cycle(u, v, cu, cv, fb_clean, ops);
            }
            _ => unreachable!(),
        }

        self.full_rows.len() > prev_rows
    }

    fn insert_edge_or_cycle(
        &mut self,
        u: usize,
        v: usize,
        cu: u128,
        cv: u128,
        fb_clean: Vec<(usize, u128)>,
        ops: &mut OpCounter,
    ) {
        let ru = self.uf_find(u);
        let rv = self.uf_find(v);
        if ru != rv {
            // Keep STAR (0) as component root whenever involved.
            if ru == self.star {
                self.uf_parent[rv] = ru;
            } else {
                self.uf_parent[ru] = rv;
            }
            self.adj[u].push(TreeEdge {
                to: v,
                cu,
                cv,
                fb: fb_clean.clone(),
            });
            self.adj[v].push(TreeEdge {
                to: u,
                cu: cv,
                cv: cu,
                fb: fb_clean,
            });
            return;
        }

        match self.reduce_cycle(u, v, cu, cv, &fb_clean, ops) {
            CycleOutcome::FullRow(row) => {
                if !row.is_empty() {
                    self.full_rows.push(row);
                }
            }
            CycleOutcome::Anchor { vertex, coeff, fb } => {
                let rw = self.uf_find(vertex);
                let rs = self.uf_find(self.star);
                if rw != rs {
                    self.uf_parent[rw] = rs;
                    self.adj[vertex].push(TreeEdge {
                        to: self.star,
                        cu: coeff,
                        cv: 1,
                        fb: fb.clone(),
                    });
                    self.adj[self.star].push(TreeEdge {
                        to: vertex,
                        cu: 1,
                        cv: coeff,
                        fb,
                    });
                } else if let CycleOutcome::FullRow(row) =
                    self.reduce_cycle(vertex, self.star, coeff, 1, &fb, ops)
                {
                    if !row.is_empty() {
                        self.full_rows.push(row);
                    }
                }
            }
            CycleOutcome::None => {}
        }
    }

    fn bfs_tree_path(&mut self, u: usize, v: usize) -> Option<Vec<(usize, usize)>> {
        if u == v {
            return Some(Vec::new());
        }
        self.cur_epoch = self.cur_epoch.wrapping_add(1);
        if self.cur_epoch == 0 {
            self.seen_epoch.fill(0);
            self.cur_epoch = 1;
        }
        let ep = self.cur_epoch;
        let mut q = VecDeque::new();
        self.seen_epoch[u] = ep;
        q.push_back(u);
        let mut found = false;
        while let Some(x) = q.pop_front() {
            if x == v {
                found = true;
                break;
            }
            for (ei, e) in self.adj[x].iter().enumerate() {
                if self.seen_epoch[e.to] != ep {
                    self.seen_epoch[e.to] = ep;
                    self.prev_node[e.to] = (x, ei);
                    q.push_back(e.to);
                }
            }
        }
        if !found {
            return None;
        }
        let mut path = Vec::new();
        let mut cur = v;
        while cur != u {
            let (px, ei) = self.prev_node[cur];
            path.push((px, ei));
            cur = px;
        }
        path.reverse();
        Some(path)
    }

    fn reduce_cycle(
        &mut self,
        u: usize,
        v: usize,
        cu: u128,
        cv: u128,
        fb_new: &[(usize, u128)],
        ops: &mut OpCounter,
    ) -> CycleOutcome {
        let Some(path) = self.bfs_tree_path(u, v) else {
            return CycleOutcome::None;
        };
        let r = self.r;
        let star = self.star;

        // Place `u` last among LP variables so if LP variables have full rank (odd gain cycle),
        // the last pivot isolates `u` (`Anchor`)!
        let mut lp_vars: Vec<usize> = Vec::new();
        let mut var_map: BTreeMap<usize, usize> = BTreeMap::new();
        let mut push_var = |w: usize| {
            if w != star && !var_map.contains_key(&w) {
                let id = lp_vars.len();
                var_map.insert(w, id);
                lp_vars.push(w);
            }
        };
        if v != u {
            push_var(v);
        }
        for &(x, ei) in &path {
            if x != u {
                push_var(x);
            }
            let y = self.adj[x][ei].to;
            if y != u {
                push_var(y);
            }
        }
        push_var(u);

        let k_lp = lp_vars.len();
        let m_eq = path.len() + 1;

        // Compress only active FB columns appearing on this cycle for O(path_len) speed!
        let mut fb_cols: Vec<usize> = Vec::new();
        let mut fb_col_map: BTreeMap<usize, usize> = BTreeMap::new();
        let mut reg_col = |c: usize| -> usize {
            if let Some(&idx) = fb_col_map.get(&c) {
                idx
            } else {
                let idx = fb_cols.len();
                fb_col_map.insert(c, idx);
                fb_cols.push(c);
                idx
            }
        };
        for &(c, _) in fb_new {
            reg_col(c);
        }
        for &(x, ei) in &path {
            for &(c, _) in &self.adj[x][ei].fb {
                reg_col(c);
            }
        }
        let n_fb_active = fb_cols.len();
        let tot_w = k_lp + n_fb_active;
        let mut sys = vec![vec![0u128; tot_w]; m_eq];

        if u != star {
            let idx = var_map[&u];
            sys[0][idx] = r_add(sys[0][idx], cu, r, ops);
        }
        if v != star {
            let idx = var_map[&v];
            sys[0][idx] = r_add(sys[0][idx], cv, r, ops);
        }
        for &(c, val) in fb_new {
            let ci = k_lp + fb_col_map[&c];
            sys[0][ci] = r_add(sys[0][ci], val, r, ops);
        }

        for (ie, &(x, ei)) in path.iter().enumerate() {
            let e = &self.adj[x][ei];
            let y = e.to;
            if x != star {
                let idx = var_map[&x];
                sys[ie + 1][idx] = r_add(sys[ie + 1][idx], e.cu, r, ops);
            }
            if y != star {
                let idx = var_map[&y];
                sys[ie + 1][idx] = r_add(sys[ie + 1][idx], e.cv, r, ops);
            }
            for &(c, val) in &e.fb {
                let ci = k_lp + fb_col_map[&c];
                sys[ie + 1][ci] = r_add(sys[ie + 1][ci], val, r, ops);
            }
        }

        // Row-reduce on the k_lp LP columns.
        let mut row_piv = 0usize;
        for col in 0..k_lp {
            let Some(pr) = (row_piv..m_eq).find(|&rr| sys[rr][col] != 0) else {
                continue;
            };
            sys.swap(row_piv, pr);
            let inv = r_inv(sys[row_piv][col], r, ops);
            for cell in sys[row_piv].iter_mut().take(tot_w).skip(col) {
                if *cell != 0 {
                    *cell = r_mul(*cell, inv, r, ops);
                }
            }
            for rr in 0..m_eq {
                if rr != row_piv && sys[rr][col] != 0 {
                    let f = sys[rr][col];
                    sys[rr][col] = 0;
                    for cc in (col + 1)..tot_w {
                        if sys[row_piv][cc] != 0 {
                            let sub = r_mul(f, sys[row_piv][cc], r, ops);
                            sys[rr][cc] = r_sub(sys[rr][cc], sub, r, ops);
                        }
                    }
                }
            }
            row_piv += 1;
            if row_piv == m_eq {
                break;
            }
        }

        // 1. Check for a pure FB row (all k_lp LP entries == 0).
        for row in sys.iter().skip(row_piv) {
            if row[..k_lp].iter().all(|&z| z == 0) {
                let mut out = Vec::new();
                for (j, &val) in row[k_lp..].iter().enumerate() {
                    if val != 0 {
                        out.push((fb_cols[j], val));
                    }
                }
                if !out.is_empty() {
                    out.sort_unstable_by_key(|e| e.0);
                    return CycleOutcome::FullRow(out);
                }
            }
        }

        // 2. Otherwise check if `u` (at column `k_lp - 1`) is isolated (`Anchor` from odd gain cycle).
        if k_lp > 0 && u != star {
            for row in &sys {
                if row[..(k_lp - 1)].iter().all(|&z| z == 0) && row[k_lp - 1] != 0 {
                    let coeff = row[k_lp - 1];
                    let mut out = Vec::new();
                    for (j, &val) in row[k_lp..].iter().enumerate() {
                        if val != 0 {
                            out.push((fb_cols[j], val));
                        }
                    }
                    out.sort_unstable_by_key(|e| e.0);
                    return CycleOutcome::Anchor {
                        vertex: u,
                        coeff,
                        fb: out,
                    };
                }
            }
        }

        CycleOutcome::None
    }

    /// Propagate known factor-base logs `fb_logs` (`0..n_cols`) through all STAR-connected LP tree edges.
    pub fn propagate_lp_logs(&self, fb_logs: &[u128], ops: &mut OpCounter) -> Vec<Option<u128>> {
        let n = self.adj.len();
        let r = self.r;
        let mut lp_logs = vec![None; n];
        lp_logs[self.star] = Some(0);
        let mut q = VecDeque::new();
        q.push_back(self.star);
        while let Some(cur) = q.pop_front() {
            let l_cur = lp_logs[cur].unwrap();
            for e in &self.adj[cur] {
                if lp_logs[e.to].is_none() {
                    // e.cu * L_cur + e.cv * L_{e.to} + sum fb == 0 (mod r)
                    let mut rhs = r_mul(e.cu, l_cur, r, ops);
                    for &(c, v) in &e.fb {
                        if c < fb_logs.len() {
                            let term = r_mul(v, fb_logs[c], r, ops);
                            rhs = r_add(rhs, term, r, ops);
                        }
                    }
                    let neg_rhs = r_neg(rhs, r, ops);
                    let val = r_mul(neg_rhs, r_inv(e.cv, r, ops), r, ops);
                    lp_logs[e.to] = Some(val);
                    q.push_back(e.to);
                }
            }
        }
        lp_logs
    }
}

/// Exact right-nullspace basis of sparse rows (`m x cols`) over `Z/rZ` (`r: u128` prime).
pub fn nullspace_sparse_mod_r(
    sparse_rows: &[Vec<(usize, u128)>],
    cols: usize,
    r: u128,
    ops: &mut OpCounter,
) -> Vec<Vec<u128>> {
    let mut dense = vec![vec![0u128; cols]; sparse_rows.len()];
    for (i, row) in sparse_rows.iter().enumerate() {
        for &(c, v) in row {
            if c < cols {
                dense[i][c] = r_add(dense[i][c], v, r, ops);
            }
        }
    }
    nullspace_dense_mod_r(dense, cols, r, ops)
}

pub fn nullspace_dense_mod_r(
    mut m: Vec<Vec<u128>>,
    cols: usize,
    r: u128,
    ops: &mut OpCounter,
) -> Vec<Vec<u128>> {
    let rows = m.len();
    let mut piv_cols = Vec::new();
    let mut r_idx = 0usize;
    for c in 0..cols {
        let Some(pr) = (r_idx..rows).find(|&rr| m[rr][c] != 0) else {
            continue;
        };
        m.swap(r_idx, pr);
        let inv = r_inv(m[r_idx][c], r, ops);
        for cell in m[r_idx].iter_mut().take(cols).skip(c) {
            if *cell != 0 {
                *cell = r_mul(*cell, inv, r, ops);
            }
        }
        for rr in 0..rows {
            if rr != r_idx && m[rr][c] != 0 {
                let f = m[rr][c];
                m[rr][c] = 0;
                for cc in (c + 1)..cols {
                    if m[r_idx][cc] != 0 {
                        let sub = r_mul(f, m[r_idx][cc], r, ops);
                        m[rr][cc] = r_sub(m[rr][cc], sub, r, ops);
                    }
                }
            }
        }
        piv_cols.push(c);
        r_idx += 1;
        if r_idx == rows {
            break;
        }
    }
    let mut basis = Vec::new();
    for free_c in 0..cols {
        if piv_cols.contains(&free_c) {
            continue;
        }
        let mut v = vec![0u128; cols];
        v[free_c] = 1;
        for (ri, &pc) in piv_cols.iter().enumerate() {
            v[pc] = r_neg(m[ri][free_c], r, ops);
        }
        basis.push(v);
    }
    basis
}

// ── Genuine Sparse Wiedemann + Berlekamp-Massey over Z/rZ (`u128`) ───────

#[inline]
fn spmv_a(rows: &[Vec<(usize, u128)>], x: &[u128], r: u128, ops: &mut OpCounter) -> Vec<u128> {
    let mut y = vec![0u128; rows.len()];
    for (i, row) in rows.iter().enumerate() {
        let mut acc = 0u128;
        for &(c, v) in row {
            let prod = r_mul(v, x[c], r, ops);
            acc = r_add(acc, prod, r, ops);
        }
        y[i] = acc;
    }
    y
}

#[inline]
fn spmv_at(
    rows: &[Vec<(usize, u128)>],
    cols: usize,
    y: &[u128],
    r: u128,
    ops: &mut OpCounter,
) -> Vec<u128> {
    let mut z = vec![0u128; cols];
    for (i, row) in rows.iter().enumerate() {
        let yi = y[i];
        if yi == 0 {
            continue;
        }
        for &(c, v) in row {
            let prod = r_mul(v, yi, r, ops);
            z[c] = r_add(z[c], prod, r, ops);
        }
    }
    z
}

/// Berlekamp-Massey minimal polynomial `C(z) = 1 + c_1 z + ... + c_L z^L` of sequence `seq` mod `r`,
/// such that `sum_{j=0}^L c_j * seq[n - j] == 0 (mod r)` for all `n >= L`.
pub fn berlekamp_massey_mod_r(seq: &[u128], r: u128, ops: &mut OpCounter) -> Vec<u128> {
    let n = seq.len();
    let mut c = vec![0u128; n + 1];
    let mut b = vec![0u128; n + 1];
    c[0] = 1;
    b[0] = 1;
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u128;

    for idx in 0..n {
        let mut d = seq[idx];
        for i in 1..=l {
            let term = r_mul(c[i], seq[idx - i], r, ops);
            d = r_add(d, term, r, ops);
        }
        if d == 0 {
            m += 1;
        } else if 2 * l <= idx {
            let t = c.clone();
            let coef = r_mul(d, r_inv(bb, r, ops), r, ops);
            for i in m..=n {
                if b[i - m] != 0 {
                    let sub = r_mul(coef, b[i - m], r, ops);
                    c[i] = r_sub(c[i], sub, r, ops);
                }
            }
            l = idx + 1 - l;
            b = t;
            bb = d;
            m = 1;
        } else {
            let coef = r_mul(d, r_inv(bb, r, ops), r, ops);
            for i in m..=n {
                if b[i - m] != 0 {
                    let sub = r_mul(coef, b[i - m], r, ops);
                    c[i] = r_sub(c[i], sub, r, ops);
                }
            }
            m += 1;
        }
    }
    c.truncate(l + 1);
    c
}

/// Sparse Wiedemann right-nullvector finder for `A * x == 0 (mod r)` using `M = D_1 * A^T * D_2 * A`.
pub fn sparse_wiedemann_nullvector(
    rows: &[Vec<(usize, u128)>],
    cols: usize,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<Vec<u128>> {
    if rows.is_empty() || cols == 0 {
        return None;
    }
    let m_rows = rows.len();
    for _attempt in 0..6 {
        let d1: Vec<u128> = (0..cols).map(|_| rng.nonzero_mod_r(r)).collect();
        let d2: Vec<u128> = (0..m_rows).map(|_| rng.nonzero_mod_r(r)).collect();
        let u_proj: Vec<u128> = (0..cols).map(|_| rng.nonzero_mod_r(r)).collect();
        let b_vec: Vec<u128> = (0..cols).map(|_| rng.nonzero_mod_r(r)).collect();

        let apply_m = |v: &[u128], ops: &mut OpCounter| -> Vec<u128> {
            let mut av = spmv_a(rows, v, r, ops);
            for i in 0..m_rows {
                av[i] = r_mul(d2[i], av[i], r, ops);
            }
            let mut atv = spmv_at(rows, cols, &av, r, ops);
            for j in 0..cols {
                atv[j] = r_mul(d1[j], atv[j], r, ops);
            }
            atv
        };

        // Sequence s_k = <u_proj, M^k * b_vec> for k = 0 .. 2*cols + 2 (starting from M * b_vec if singular)
        // Standard singular Wiedemann: let z_0 = b_vec; if M * z_0 == 0 we are done; otherwise find minpoly of {M^k b_vec}.
        let len_seq = 2 * cols + 2;
        let mut seq = Vec::with_capacity(len_seq);
        let mut cur = b_vec.clone();
        for _ in 0..len_seq {
            let mut dot = 0u128;
            for j in 0..cols {
                let prod = r_mul(u_proj[j], cur[j], r, ops);
                dot = r_add(dot, prod, r, ops);
            }
            seq.push(dot);
            cur = apply_m(&cur, ops);
        }

        // Reciprocal polynomial f(T) = T^L + c_1 T^{L-1} + ... + c_L annihilates b_vec under M:
        // f(M) * b_vec == 0. Strip powers of T until f(0) != 0 so w = g(M) * b_vec != 0 while M * w == 0,
        // then check A * w == 0 (for isotropic check mod r).
        let c_bm = berlekamp_massey_mod_r(&seq, r, ops);
        let l_deg = c_bm.len() - 1;
        if l_deg == 0 {
            continue;
        }
        // Minimal polynomial of M on b_vec is P(T) = sum_{i=0}^L c_bm[L - i] * T^i (with c_bm[0] = 1).
        let mut low = 0usize;
        while low <= l_deg && c_bm[l_deg - low] == 0 {
            low += 1;
        }
        if low == 0 || low > l_deg {
            continue;
        }
        // Q(T) = P(T) / T^low = sum_{j=0}^{L - low} c_bm[L - low - j] * T^j satisfies Q(0) != 0 and T^low * Q(M) * b_vec == 0.
        let q_deg = l_deg - low;
        let mut w = vec![0u128; cols];
        let mut mk_b = b_vec;
        for j in 0..=q_deg {
            let coef = c_bm[q_deg - j];
            if coef != 0 {
                for c in 0..cols {
                    let term = r_mul(coef, mk_b[c], r, ops);
                    w[c] = r_add(w[c], term, r, ops);
                }
            }
            if j < q_deg {
                mk_b = apply_m(&mk_b, ops);
            }
        }
        // Advance up to `low - 1` applications of M until A * w == 0 and w != 0.
        for _ in 0..low {
            if w.iter().any(|&x| x != 0) {
                let aw = spmv_a(rows, &w, r, ops);
                if aw.iter().all(|&x| x == 0) {
                    return Some(w);
                }
            }
            w = apply_m(&w, ops);
        }
    }
    None
}

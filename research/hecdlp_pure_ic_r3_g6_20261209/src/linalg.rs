//! Sparse modular linear algebra (`u128`):
//! 1. Round-1 baseline spanning-forest `GainGraph2Lp` (for frozen R1 baselines).
//! 2. **R2-L4** Bounded-degree `D_cap` 2-core graph contraction (`D_cap in {2, 3, 4}`)
//!    compressing active Krylov dimension & `nnz` without tree fill-in.
//! 3. Exact `u128` Sparse Wiedemann + Berlekamp-Massey (nullvector & linear solve `A^T u = b`).
//! 4. **R2-L4** Order-Free Multi-Prime CRT Sparse Wiedemann + rational reconstruction
//!    recovering `ord(D_1)` directly from the sparse integer relation lattice!

use crate::curve::{Div6, HypCurve6};
use crate::field::{
    crt_combine_u64, factor_u128, mod_u128_inv_raw, r_add, r_inv, r_mul, r_neg, r_sub,
    rational_reconstruct, BigUint, OpCounter, Rng64,
};
use std::collections::{BTreeMap, VecDeque};

// ── Spanning-Forest 2LP Gain Graph (Frozen-R1 Baseline) ────────────────

#[derive(Clone, Debug)]
struct GainEdge {
    to: usize,
    cu: u128,
    cv: u128,
    fb: Vec<(usize, u128)>,
}

#[derive(Clone, Debug)]
pub struct GainGraph2Lp {
    pub r: u128,
    pub star: usize,
    adj: Vec<Vec<GainEdge>>,
    pub full_rows: Vec<Vec<(usize, u128)>>,
    pub raw_0lp: u64,
    pub raw_1lp: u64,
    pub raw_2lp: u64,
    parent: Vec<usize>,
    parent_edge: Vec<usize>,
    visit_mark: Vec<u32>,
    epoch: u32,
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

impl GainGraph2Lp {
    pub fn new(_n_fb: usize, r: u128) -> Self {
        Self {
            r,
            star: 0,
            adj: vec![Vec::new()],
            full_rows: Vec::new(),
            raw_0lp: 0,
            raw_1lp: 0,
            raw_2lp: 0,
            parent: vec![0],
            parent_edge: vec![0],
            visit_mark: vec![0],
            epoch: 0,
        }
    }

    pub fn alloc_lp_vertex(&mut self) -> usize {
        let id = self.adj.len();
        self.adj.push(Vec::new());
        self.parent.push(0);
        self.parent_edge.push(0);
        self.visit_mark.push(0);
        id
    }

    pub fn add_0lp(&mut self, fb: Vec<(usize, u128)>) {
        if !fb.is_empty() {
            self.raw_0lp += 1;
            self.full_rows.push(fb);
        }
    }

    pub fn add_1lp(&mut self, lp: usize, c_lp: u128, fb: Vec<(usize, u128)>, ops: &mut OpCounter) {
        self.raw_1lp += 1;
        let star = self.star;
        self.add_edge_internal(star, 0, lp, c_lp, fb, ops);
    }

    pub fn add_2lp(
        &mut self,
        lp1: usize,
        c1: u128,
        lp2: usize,
        c2: u128,
        fb: Vec<(usize, u128)>,
        ops: &mut OpCounter,
    ) {
        self.raw_2lp += 1;
        if lp1 == lp2 {
            let sum_c = r_add(c1, c2, self.r, ops);
            if sum_c == 0 {
                if !fb.is_empty() {
                    self.full_rows.push(fb);
                }
            } else {
                let star = self.star;
                self.add_edge_internal(star, 0, lp1, sum_c, fb, ops);
            }
            return;
        }
        self.add_edge_internal(lp1, c1, lp2, c2, fb, ops);
    }

    fn add_edge_internal(
        &mut self,
        u: usize,
        cu: u128,
        v: usize,
        cv: u128,
        fb: Vec<(usize, u128)>,
        ops: &mut OpCounter,
    ) {
        let cu = cu % self.r;
        let cv = cv % self.r;
        if let Some(path) = self.find_path(u, v) {
            match self.eliminate_cycle(u, cu, v, cv, &fb, &path, ops) {
                CycleOutcome::FullRow(row) => {
                    if !row.is_empty() {
                        self.full_rows.push(row);
                    }
                }
                CycleOutcome::Anchor {
                    vertex,
                    coeff,
                    fb: anchor_fb,
                } => {
                    let star = self.star;
                    if let Some(p_star) = self.find_path(star, vertex) {
                        if let CycleOutcome::FullRow(row) =
                            self.eliminate_cycle(star, 0, vertex, coeff, &anchor_fb, &p_star, ops)
                        {
                            if !row.is_empty() {
                                self.full_rows.push(row);
                            }
                        }
                    } else {
                        self.adj[star].push(GainEdge {
                            to: vertex,
                            cu: 0,
                            cv: coeff,
                            fb: anchor_fb.clone(),
                        });
                        self.adj[vertex].push(GainEdge {
                            to: star,
                            cu: coeff,
                            cv: 0,
                            fb: anchor_fb,
                        });
                    }
                }
                CycleOutcome::None => {}
            }
        } else {
            self.adj[u].push(GainEdge {
                to: v,
                cu,
                cv,
                fb: fb.clone(),
            });
            self.adj[v].push(GainEdge {
                to: u,
                cu: cv,
                cv: cu,
                fb,
            });
        }
    }

    fn find_path(&mut self, src: usize, dst: usize) -> Option<Vec<(usize, usize)>> {
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.visit_mark.fill(0);
            self.epoch = 1;
        }
        let mark = self.epoch;
        let mut q = VecDeque::new();
        self.visit_mark[src] = mark;
        q.push_back(src);
        while let Some(cur) = q.pop_front() {
            if cur == dst {
                let mut path = Vec::new();
                let mut node = dst;
                while node != src {
                    let p = self.parent[node];
                    let ei = self.parent_edge[node];
                    path.push((p, ei));
                    node = p;
                }
                path.reverse();
                return Some(path);
            }
            for (ei, e) in self.adj[cur].iter().enumerate() {
                if self.visit_mark[e.to] != mark {
                    self.visit_mark[e.to] = mark;
                    self.parent[e.to] = cur;
                    self.parent_edge[e.to] = ei;
                    q.push_back(e.to);
                }
            }
        }
        None
    }

    #[allow(clippy::too_many_arguments)]
    fn eliminate_cycle(
        &self,
        u: usize,
        cu: u128,
        v: usize,
        cv: u128,
        new_fb: &[(usize, u128)],
        path: &[(usize, usize)],
        ops: &mut OpCounter,
    ) -> CycleOutcome {
        let r = self.r;
        let star = self.star;
        #[allow(clippy::type_complexity)]
        let mut eqs: Vec<(Vec<(usize, u128)>, Vec<(usize, u128)>)> =
            Vec::with_capacity(path.len() + 1);
        for &(from, ei) in path {
            let e = &self.adj[from][ei];
            let mut lps = Vec::new();
            if from != star && e.cu != 0 {
                lps.push((from, e.cu));
            }
            if e.to != star && e.cv != 0 {
                lps.push((e.to, e.cv));
            }
            eqs.push((lps, e.fb.clone()));
        }
        let mut new_lps = Vec::new();
        if u != star && cu != 0 {
            new_lps.push((u, cu));
        }
        if v != star && cv != 0 {
            new_lps.push((v, cv));
        }
        eqs.push((new_lps, new_fb.to_vec()));

        let mut lp_verts: Vec<usize> = Vec::new();
        let mut fb_cols: Vec<usize> = Vec::new();
        for (lps, fbs) in &eqs {
            for &(lv, _) in lps {
                if !lp_verts.contains(&lv) {
                    lp_verts.push(lv);
                }
            }
            for &(fc, _) in fbs {
                if !fb_cols.contains(&fc) {
                    fb_cols.push(fc);
                }
            }
        }
        if let Some(pos) = lp_verts.iter().position(|&x| x == u) {
            let last = lp_verts.len() - 1;
            lp_verts.swap(pos, last);
        }
        let k_lp = lp_verts.len();
        let k_fb = fb_cols.len();
        let tot_w = k_lp + k_fb;
        let m_eq = eqs.len();
        let mut sys = vec![vec![0u128; tot_w]; m_eq];
        for (ri, (lps, fbs)) in eqs.iter().enumerate() {
            for &(lv, c) in lps {
                let ci = lp_verts.iter().position(|&x| x == lv).unwrap();
                sys[ri][ci] = r_add(sys[ri][ci], c, r, ops);
            }
            for &(fc, c) in fbs {
                let ci = fb_cols.iter().position(|&x| x == fc).unwrap();
                sys[ri][k_lp + ci] = r_add(sys[ri][k_lp + ci], c, r, ops);
            }
        }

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
                    let mut rhs = r_mul(e.cu, l_cur, r, ops);
                    for &(c, v) in &e.fb {
                        if c < fb_logs.len() {
                            rhs = r_add(rhs, r_mul(v, fb_logs[c], r, ops), r, ops);
                        }
                    }
                    let val = r_mul(r_neg(rhs, r, ops), r_inv(e.cv, r, ops), r, ops);
                    lp_logs[e.to] = Some(val);
                    q.push_back(e.to);
                }
            }
        }
        lp_logs
    }
}

// ── R2-L4: Bounded-Degree D_cap 2-Core Graph Contraction ───────────────

#[derive(Clone, Debug)]
pub struct BackSubStep {
    pub col: usize,
    pub coeff: u128,
    pub row: Vec<(usize, u128)>,
}

#[derive(Clone, Debug)]
pub struct ContractionResult {
    pub active_rows: Vec<Vec<(usize, u128)>>,
    pub active_cols: Vec<usize>,
    pub total_orig_cols: usize,
    pub n_fb: usize,
    pub d_cap: usize,
    pub initial_lp_cols: usize,
    pub remaining_lp_cols: usize,
    pub initial_nnz: usize,
    pub active_nnz: usize,
    pub max_row_weight: usize,
    pub backsub_stack: Vec<BackSubStep>,
}

fn combine_sparse_rows(
    row: &[(usize, u128)],
    piv: &[(usize, u128)],
    scale_piv: u128,
    r: u128,
    ops: &mut OpCounter,
) -> Vec<(usize, u128)> {
    let mut map: BTreeMap<usize, u128> = BTreeMap::new();
    for &(c, v) in row {
        let e = map.entry(c).or_insert(0);
        *e = r_add(*e, v, r, ops);
    }
    for &(c, v) in piv {
        let sub = r_mul(scale_piv, v, r, ops);
        let e = map.entry(c).or_insert(0);
        *e = r_sub(*e, sub, r, ops);
    }
    map.into_iter().filter(|&(_, v)| v % r != 0).collect()
}

/// R2-L4: Prune degree-1 singletons and contract LP columns (`col >= n_fb`) of degree `<= d_cap`
/// (`d_cap in {2, 3, 4}`), capping row fill-in (`max_weight`) to keep sparse Wiedemann fast.
/// Re-indexes surviving columns tightly to `0..active_cols.len()` and preserves a back-substitution
/// stack so all eliminated LP logarithms are recovered exactly in `O(nnz)` after solving the core.
pub fn contract_2core_dcap(
    raw_rows: &[Vec<(usize, u128)>],
    n_fb: usize,
    total_cols: usize,
    d_cap: usize,
    max_weight: usize,
    r: u128,
    ops: &mut OpCounter,
) -> ContractionResult {
    let mut rows: Vec<Option<Vec<(usize, u128)>>> = raw_rows
        .iter()
        .map(|rw| {
            let mut m: BTreeMap<usize, u128> = BTreeMap::new();
            for &(c, v) in rw {
                let e = m.entry(c).or_insert(0);
                *e = r_add(*e, v % r, r, ops);
            }
            let clean: Vec<(usize, u128)> = m.into_iter().filter(|&(_, v)| v != 0).collect();
            if clean.is_empty() {
                None
            } else {
                Some(clean)
            }
        })
        .collect();

    let initial_nnz: usize = rows
        .iter()
        .filter_map(|x| x.as_ref())
        .map(|rw| rw.len())
        .sum();
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); total_cols];
    for (ri, opt) in rows.iter().enumerate() {
        if let Some(rw) = opt {
            for &(c, _) in rw {
                if c < total_cols {
                    col_rows[c].push(ri);
                }
            }
        }
    }
    let initial_lp_cols = (n_fb..total_cols)
        .filter(|&c| !col_rows[c].is_empty())
        .count();

    let mut eliminated = vec![false; total_cols];
    let mut backsub_stack: Vec<BackSubStep> = Vec::new();

    // Helper: clean dead row indices for column c
    let live_incidents = |c: usize,
                          col_rows: &mut [Vec<usize>],
                          rows: &[Option<Vec<(usize, u128)>>]|
     -> Vec<usize> {
        col_rows[c].retain(|&ri| {
            rows[ri]
                .as_ref()
                .is_some_and(|rw| rw.binary_search_by_key(&c, |e| e.0).is_ok())
        });
        col_rows[c].sort_unstable();
        col_rows[c].dedup();
        col_rows[c].clone()
    };

    // Pass 1 + Pass 2 interleaved until fixed point:
    // Always prune degree-1 LP singletons first, then contract min-degree LP <= d_cap.
    loop {
        let mut progressed = false;

        // 1. Prune degree-1 LP vertices (2-core)
        for (c, elim) in eliminated
            .iter_mut()
            .enumerate()
            .take(total_cols)
            .skip(n_fb)
        {
            if *elim {
                continue;
            }
            let inc = live_incidents(c, &mut col_rows, &rows);
            if inc.is_empty() {
                *elim = true;
            } else if inc.len() == 1 {
                let ri = inc[0];
                if let Some(rw) = rows[ri].take() {
                    if let Ok(pos) = rw.binary_search_by_key(&c, |e| e.0) {
                        let coeff = rw[pos].1;
                        backsub_stack.push(BackSubStep {
                            col: c,
                            coeff,
                            row: rw,
                        });
                        *elim = true;
                        progressed = true;
                    }
                }
            }
        }
        if progressed {
            continue;
        }

        // 2. Contract LP vertices of degree 2..=d_cap (lightest pivot row, bounded weight)
        let mut best_cand: Option<(usize, usize, Vec<usize>)> = None;
        for (c, &elim) in eliminated.iter().enumerate().take(total_cols).skip(n_fb) {
            if elim {
                continue;
            }
            let inc = live_incidents(c, &mut col_rows, &rows);
            let deg = inc.len();
            if deg >= 2 && deg <= d_cap {
                let min_w = inc
                    .iter()
                    .filter_map(|&ri| rows[ri].as_ref().map(|rw| rw.len()))
                    .min()
                    .unwrap_or(usize::MAX);
                let score = deg * 100 + min_w;
                if best_cand.as_ref().is_none_or(|b| score < b.0) {
                    best_cand = Some((score, c, inc));
                }
            }
        }

        let Some((_, c, inc)) = best_cand else {
            break;
        };
        // Pick lightest row incident to c as pivot
        let piv_ri = *inc
            .iter()
            .min_by_key(|&&ri| rows[ri].as_ref().map_or(usize::MAX, |rw| rw.len()))
            .unwrap();
        let piv_len = rows[piv_ri].as_ref().unwrap().len();
        // Check weight cap before contracting
        let would_exceed = inc.iter().any(|&ri| {
            ri != piv_ri
                && rows[ri]
                    .as_ref()
                    .is_some_and(|rw| rw.len() + piv_len > max_weight + 2)
        });
        if would_exceed {
            eliminated[c] = true; // mark skipped from further contraction (still active in matrix!)
            continue;
        }
        let piv_row = rows[piv_ri].take().unwrap();
        let piv_pos = piv_row.binary_search_by_key(&c, |e| e.0).unwrap();
        let piv_c = piv_row[piv_pos].1;
        let inv_piv_c = r_inv(piv_c, r, ops);

        for &ri in &inc {
            if ri == piv_ri {
                continue;
            }
            if let Some(target_row) = rows[ri].take() {
                if let Ok(pos) = target_row.binary_search_by_key(&c, |e| e.0) {
                    let tc = target_row[pos].1;
                    let scale = r_mul(tc, inv_piv_c, r, ops);
                    let merged = combine_sparse_rows(&target_row, &piv_row, scale, r, ops);
                    if !merged.is_empty() {
                        for &(mc, _) in &merged {
                            if mc >= n_fb && mc < total_cols {
                                col_rows[mc].push(ri);
                            }
                        }
                        rows[ri] = Some(merged);
                    }
                } else {
                    rows[ri] = Some(target_row);
                }
            }
        }

        backsub_stack.push(BackSubStep {
            col: c,
            coeff: piv_c,
            row: piv_row,
        });
        eliminated[c] = true;
    }

    // Collect surviving rows and re-index active columns tightly
    let mut used = vec![false; total_cols];
    for flag in used.iter_mut().take(n_fb.min(total_cols)) {
        *flag = true;
    }
    for rw in rows.iter().flatten() {
        for &(c, _) in rw {
            if c < total_cols {
                used[c] = true;
            }
        }
    }
    let mut active_cols = Vec::new();
    let mut col_remap = vec![usize::MAX; total_cols];
    for (c, &is_used) in used.iter().enumerate() {
        if is_used {
            col_remap[c] = active_cols.len();
            active_cols.push(c);
        }
    }
    let remaining_lp_cols = active_cols.iter().filter(|&&c| c >= n_fb).count();

    let mut active_rows = Vec::new();
    let mut active_nnz = 0usize;
    let mut max_row_weight = 0usize;
    for rw in rows.into_iter().flatten() {
        let mut mapped: Vec<(usize, u128)> = rw
            .into_iter()
            .filter_map(|(c, v)| {
                let nc = col_remap[c];
                if nc != usize::MAX && v % r != 0 {
                    Some((nc, v % r))
                } else {
                    None
                }
            })
            .collect();
        mapped.sort_unstable_by_key(|e| e.0);
        if !mapped.is_empty() {
            active_nnz += mapped.len();
            max_row_weight = max_row_weight.max(mapped.len());
            active_rows.push(mapped);
        }
    }

    ContractionResult {
        active_rows,
        active_cols,
        total_orig_cols: total_cols,
        n_fb,
        d_cap,
        initial_lp_cols,
        remaining_lp_cols,
        initial_nnz,
        active_nnz,
        max_row_weight,
        backsub_stack,
    }
}

/// Reconstruct full logarithm vector (both FB and all contracted/pruned LP columns) from the
/// active-core solution vector `core_sol` via exact back-substitution in reverse stack order.
pub fn backsubstitute_contracted_logs(
    res: &ContractionResult,
    core_sol: &[u128],
    r: u128,
    ops: &mut OpCounter,
) -> Vec<Option<u128>> {
    let mut full = vec![None; res.total_orig_cols];
    for (idx, &orig_c) in res.active_cols.iter().enumerate() {
        if idx < core_sol.len() {
            full[orig_c] = Some(core_sol[idx] % r);
        }
    }
    for step in res.backsub_stack.iter().rev() {
        let mut rhs = 0u128;
        let mut all_known = true;
        for &(c, v) in &step.row {
            if c == step.col {
                continue;
            }
            if let Some(val) = full[c] {
                rhs = r_add(rhs, r_mul(v, val, r, ops), r, ops);
            } else {
                all_known = false;
                break;
            }
        }
        if all_known {
            let sol = r_mul(r_neg(rhs, r, ops), r_inv(step.coeff, r, ops), r, ops);
            full[step.col] = Some(sol);
        }
    }
    full
}

// ── Exact Dense/Sparse Nullspace & Native u128 Sparse Wiedemann ────────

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
                dense[i][c] = r_add(dense[i][c], v % r, r, ops);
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
    let mut is_piv = vec![false; cols];
    for &c in &piv_cols {
        is_piv[c] = true;
    }
    let mut basis = Vec::new();
    for free_c in 0..cols {
        if !is_piv[free_c] {
            let mut vec = vec![0u128; cols];
            vec[free_c] = 1;
            for (row_i, &pc) in piv_cols.iter().enumerate() {
                if m[row_i][free_c] != 0 {
                    vec[pc] = r_neg(m[row_i][free_c], r, ops);
                }
            }
            basis.push(vec);
        }
    }
    basis
}

/// Berlekamp-Massey over `Z/rZ` (`r: u128` prime), returning connection polynomial `C(x) = sum c_i x^i`
/// with `c_0 = 1` and `sum_{i=0}^L c_i s_{k - i} == 0 (mod r)` for all `k >= L`.
pub fn berlekamp_massey_mod_r(seq: &[u128], r: u128, ops: &mut OpCounter) -> Vec<u128> {
    let mut c = vec![1u128];
    let mut b = vec![1u128];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_disc = 1u128;

    for n in 0..seq.len() {
        let mut d = seq[n] % r;
        for i in 1..=l {
            if i < c.len() && c[i] != 0 && seq[n - i] != 0 {
                d = r_add(d, r_mul(c[i], seq[n - i], r, ops), r, ops);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let coef = r_mul(d, r_inv(b_disc, r, ops), r, ops);
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for (i, &bi) in b.iter().enumerate() {
                if bi != 0 {
                    let sub = r_mul(coef, bi, r, ops);
                    c[i + m] = r_sub(c[i + m], sub, r, ops);
                }
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                b_disc = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    c.truncate(l + 1);
    c
}

#[inline]
fn sparse_matvec(
    rows: &[Vec<(usize, u128)>],
    x: &[u128],
    r: u128,
    ops: &mut OpCounter,
) -> Vec<u128> {
    let mut y = vec![0u128; rows.len()];
    for (i, row) in rows.iter().enumerate() {
        let mut acc = 0u128;
        for &(c, v) in row {
            let xc = x[c];
            if xc != 0 && v != 0 {
                acc = r_add(acc, r_mul(v, xc, r, ops), r, ops);
            }
        }
        y[i] = acc;
    }
    y
}

#[inline]
fn sparse_matvec_t(
    rows: &[Vec<(usize, u128)>],
    y: &[u128],
    cols: usize,
    r: u128,
    ops: &mut OpCounter,
) -> Vec<u128> {
    let mut x = vec![0u128; cols];
    for (i, row) in rows.iter().enumerate() {
        let yi = y[i];
        if yi == 0 {
            continue;
        }
        for &(c, v) in row {
            if v != 0 {
                x[c] = r_add(x[c], r_mul(v, yi, r, ops), r, ops);
            }
        }
    }
    x
}

/// Native `u128` Sparse Wiedemann nullvector solver for sparse `M` (`rows x cols`) over `Z/rZ`.
/// Forms symmetric Gram operator `G = M^T * D_rand * M` (`cols x cols`) without materializing dense entries
/// so `M x == 0` iff `G x == 0` with overwhelming probability, and extracts `x` via Berlekamp-Massey.
pub fn sparse_wiedemann_nullvector(
    rows: &[Vec<(usize, u128)>],
    cols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<Vec<u128>> {
    if cols == 0 || rows.is_empty() {
        return None;
    }
    let mut rng = Rng64::new(seed ^ 0x51ED_E3A1_1234_5678);
    let m = rows.len();

    for _attempt in 0..8 {
        let d_diag: Vec<u128> = (0..m).map(|_| rng.nonzero_mod_r(r)).collect();
        let u_vec: Vec<u128> = (0..cols).map(|_| rng.nonzero_mod_r(r)).collect();
        let mut b_vec: Vec<u128> = (0..cols).map(|_| rng.nonzero_mod_r(r)).collect();
        let b0 = b_vec.clone();

        let apply_g = |v: &[u128], ops: &mut OpCounter| -> Vec<u128> {
            let mut mv = sparse_matvec(rows, v, r, ops);
            for (yi, &di) in mv.iter_mut().zip(&d_diag) {
                if *yi != 0 {
                    *yi = r_mul(*yi, di, r, ops);
                }
            }
            sparse_matvec_t(rows, &mv, cols, r, ops)
        };

        let seq_len = 2 * cols + 4;
        let mut seq = Vec::with_capacity(seq_len);
        for _ in 0..seq_len {
            let mut dot = 0u128;
            for j in 0..cols {
                if b_vec[j] != 0 {
                    dot = r_add(dot, r_mul(u_vec[j], b_vec[j], r, ops), r, ops);
                }
            }
            seq.push(dot);
            b_vec = apply_g(&b_vec, ops);
        }

        let conn = berlekamp_massey_mod_r(&seq, r, ops);
        let deg = conn.len() - 1;
        if deg == 0 {
            continue;
        }
        // Minimal polynomial p(t) = sum_{i=0}^deg conn[i] * t^{deg - i}.
        // Since M has a nontrivial kernel, G is singular so p(0) = conn[deg] == 0.
        let mut trim_deg = deg;
        while trim_deg > 0 && conn[trim_deg] == 0 {
            trim_deg -= 1;
        }
        if trim_deg == deg {
            continue; // G appears nonsingular
        }
        // Evaluate q(G) b0 where p(t) = t^{deg - trim_deg} * q(t), q(t) = sum_{i=0}^{trim_deg} conn[i] t^{trim_deg - i}
        let mut v = vec![0u128; cols];
        let mut g_pow = b0;
        for step in 0..=trim_deg {
            let coeff = conn[trim_deg - step];
            if coeff != 0 {
                for j in 0..cols {
                    if g_pow[j] != 0 {
                        v[j] = r_add(v[j], r_mul(coeff, g_pow[j], r, ops), r, ops);
                    }
                }
            }
            if step < trim_deg {
                g_pow = apply_g(&g_pow, ops);
            }
        }
        // Repeatedly apply G up to (deg - trim_deg) times until M * v == 0 while v != 0
        for _ in 0..=(deg - trim_deg) {
            if v.iter().all(|&x| x == 0) {
                break;
            }
            let mv = sparse_matvec(rows, &v, r, ops);
            if mv.iter().all(|&x| x == 0) {
                return Some(v);
            }
            v = apply_g(&v, ops);
        }
    }
    None
}

/// Sparse Wiedemann linear system solver `A^T u == b (mod q)` for a nonsingular square sparse
/// matrix `A` (`n x n`) over prime `q` (`u128`), via Krylov minimal polynomial `p(A^T) b = 0`:
/// `A^{-T} b = -p(0)^{-1} * ((p(A^T) - p(0) I) / A^T) b (mod q)`.
pub fn sparse_wiedemann_solve_transpose(
    a_rows: &[Vec<(usize, u128)>],
    rhs: &[u128],
    q: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<Vec<u128>> {
    let n = a_rows.len();
    if n == 0 || rhs.len() != n {
        return None;
    }
    let mut rng = Rng64::new(seed ^ 0xCAFE_BABE_9988_7766);

    for _attempt in 0..4 {
        let u_proj: Vec<u128> = (0..n).map(|_| rng.nonzero_mod_r(q)).collect();
        let mut cur: Vec<u128> = rhs.iter().map(|&v| v % q).collect();
        let seq_len = 2 * n + 2;
        let mut seq = Vec::with_capacity(seq_len);
        for _ in 0..seq_len {
            let mut dot = 0u128;
            for j in 0..n {
                if cur[j] != 0 {
                    dot = r_add(dot, r_mul(u_proj[j], cur[j], q, ops), q, ops);
                }
            }
            seq.push(dot);
            cur = sparse_matvec_t(a_rows, &cur, n, q, ops);
        }
        let conn = berlekamp_massey_mod_r(&seq, q, ops);
        let deg = conn.len() - 1;
        if deg == 0 || conn[deg] == 0 {
            continue;
        }
        // p(t) = sum_{i=0}^deg conn[i] t^{deg - i}, p(0) = conn[deg] != 0.
        // u = -p(0)^{-1} * sum_{k=0}^{deg - 1} conn[deg - 1 - k] (A^T)^k rhs
        let neg_inv_c0 = r_neg(r_inv(conn[deg], q, ops), q, ops);
        let mut acc = vec![0u128; n];
        let mut at_pow: Vec<u128> = rhs.iter().map(|&v| v % q).collect();
        for k in 0..deg {
            let coef = conn[deg - 1 - k];
            if coef != 0 {
                for j in 0..n {
                    if at_pow[j] != 0 {
                        acc[j] = r_add(acc[j], r_mul(coef, at_pow[j], q, ops), q, ops);
                    }
                }
            }
            if k + 1 < deg {
                at_pow = sparse_matvec_t(a_rows, &at_pow, n, q, ops);
            }
        }
        for v in &mut acc {
            *v = r_mul(*v, neg_inv_c0, q, ops);
        }
        // Exact verification: A^T * acc == rhs (mod q)
        let check = sparse_matvec_t(a_rows, &acc, n, q, ops);
        if check.iter().zip(rhs.iter()).all(|(&a, &b)| a % q == b % q) {
            return Some(acc);
        }
    }
    None
}

// ── R2-L4: Order-Free Multi-Prime CRT Sparse Wiedemann ─────────────────

/// Generate `count` distinct descending 61-bit primes `< 2^61` deterministically via `is_prime_u128`.
fn generate_crt_primes(count: usize) -> Vec<u64> {
    let mut primes = Vec::with_capacity(count);
    let mut cand = (1u64 << 61) - 1;
    while primes.len() < count {
        if crate::field::is_prime_u128(cand as u128) {
            primes.push(cand);
        }
        cand -= 2;
    }
    primes
}

/// Convert a signed integer sparse row `Vec<(usize, i64)>` to mod `q` (`u128`).
fn signed_row_mod_q(row: &[(usize, i64)], q: u128) -> Vec<(usize, u128)> {
    let mut out = Vec::with_capacity(row.len());
    for &(c, v) in row {
        let vm = if v >= 0 {
            (v as u128) % q
        } else {
            let av = (v.unsigned_abs() as u128) % q;
            if av == 0 {
                0
            } else {
                q - av
            }
        };
        if vm != 0 {
            out.push((c, vm));
        }
    }
    out
}

/// Select `n` linearly independent integer rows mod `q0` from `pool` (`>= n` rows) to form a
/// nonsingular square `n x n` sparse submatrix `A` over `Q`.
fn select_nonsingular_submatrix(
    pool: &[Vec<(usize, i64)>],
    n: usize,
    q0: u128,
    skip_first: usize,
    ops: &mut OpCounter,
) -> Option<Vec<usize>> {
    // Incremental row echelon over F_{q0} just to pick `n` independent row indices
    let mut piv_rows: Vec<(usize, Vec<u128>)> = Vec::with_capacity(n);
    let mut chosen = Vec::with_capacity(n);
    let order: Vec<usize> = (skip_first..pool.len()).chain(0..skip_first).collect();

    for ri in order {
        let mut dense = vec![0u128; n];
        for &(c, v) in &pool[ri] {
            if c < n {
                let vm = if v >= 0 {
                    (v as u128) % q0
                } else {
                    let av = (v.unsigned_abs() as u128) % q0;
                    if av == 0 {
                        0
                    } else {
                        q0 - av
                    }
                };
                dense[c] = r_add(dense[c], vm, q0, ops);
            }
        }
        for &(pc, ref pr) in &piv_rows {
            let f = dense[pc];
            if f != 0 {
                dense[pc] = 0;
                for cc in (pc + 1)..n {
                    if pr[cc] != 0 {
                        let sub = r_mul(f, pr[cc], q0, ops);
                        dense[cc] = r_sub(dense[cc], sub, q0, ops);
                    }
                }
            }
        }
        if let Some(new_pc) = dense.iter().position(|&v| v != 0) {
            let inv = r_inv(dense[new_pc], q0, ops);
            for cell in dense.iter_mut().skip(new_pc) {
                if *cell != 0 {
                    *cell = r_mul(*cell, inv, q0, ops);
                }
            }
            piv_rows.push((new_pc, dense));
            chosen.push(ri);
            if chosen.len() == n {
                return Some(chosen);
            }
        }
    }
    None
}

fn scalar_mul_biguint(curve: &HypCurve6, k: &BigUint, d: &Div6, ops: &mut OpCounter) -> Div6 {
    let nbits = k.bit_len();
    if nbits == 0 {
        return curve.zero();
    }
    let mut acc = curve.zero();
    for bit in (0..nbits).rev() {
        if !curve.is_zero(&acc) {
            acc = curve.double(&acc, ops);
        }
        if ((k.limbs[bit / 64] >> (bit % 64)) & 1) != 0 {
            acc = curve.add(&acc, d, ops);
        }
    }
    acc
}

/// R2-L4 Order-Free Lattice Order Recovery via Multi-Prime CRT Sparse Wiedemann:
/// Given ONLY sparse integer factor-base relations `int_fb_rows` (`sum_j M_{i,j} P_j == O`)
/// and an integer target expression `target_d1_vec` (`D_1 == sum_j c_j P_j` in `Jac(C_6)`),
/// solves `A^T u = c` over `Q` across multiple 61-bit CRT primes via Sparse Wiedemann +
/// Wang rational reconstruction, obtaining `Delta` such that `[Delta] D_1 == O` on `Jac(C_6)`
/// (taking GCD across independent submatrices if `det(A_1) >= 2^128`), then strips prime
/// divisors algebraically to return the **exact order `r = ord(D_1)`**!
pub fn recover_order_free_crt_wiedemann(
    curve: &HypCurve6,
    d1: &Div6,
    int_fb_rows: &[Vec<(usize, i64)>],
    target_d1_vec: &[i64],
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(u128, usize)> {
    let n = target_d1_vec.len();
    if int_fb_rows.len() < n {
        return None;
    }

    let crt_primes = generate_crt_primes(14);
    let q0 = crt_primes[0] as u128;
    let mut total_crt_primes = 0usize;
    let mut acc_mult: Option<BigUint> = None;

    for (sub_idx, &skip_off) in [0usize, 5, 11, 17].iter().enumerate() {
        let skip = skip_off % int_fb_rows.len();
        let Some(sub_rows) = select_nonsingular_submatrix(int_fb_rows, n, q0, skip, ops) else {
            continue;
        };
        let a_int: Vec<Vec<(usize, i64)>> =
            sub_rows.iter().map(|&i| int_fb_rows[i].clone()).collect();
        let mut sols_per_prime: Vec<(u64, Vec<u64>)> = Vec::new();

        for (l_idx, &ql) in crt_primes.iter().enumerate() {
            let ql_u128 = ql as u128;
            let a_mod: Vec<Vec<(usize, u128)>> = a_int
                .iter()
                .map(|rw| signed_row_mod_q(rw, ql_u128))
                .collect();
            let rhs_mod: Vec<u128> = target_d1_vec
                .iter()
                .map(|&v| {
                    if v >= 0 {
                        (v as u128) % ql_u128
                    } else {
                        let av = (v.unsigned_abs() as u128) % ql_u128;
                        if av == 0 {
                            0
                        } else {
                            ql_u128 - av
                        }
                    }
                })
                .collect();
            let Some(u_sol) = sparse_wiedemann_solve_transpose(
                &a_mod,
                &rhs_mod,
                ql_u128,
                seed + (sub_idx as u64) * 31 + l_idx as u64,
                ops,
            ) else {
                continue;
            };
            sols_per_prime.push((ql, u_sol.into_iter().map(|v| v as u64).collect()));
            total_crt_primes += 1;

            if sols_per_prime.len() < 2 {
                continue;
            }
            let mut lcm_den = BigUint::one();
            let mut all_ok = true;
            for j in 0..n {
                let pairs: Vec<(u64, u64)> = sols_per_prime
                    .iter()
                    .map(|(p_i, vec_i)| (vec_i[j], *p_i))
                    .collect();
                let (crt_val, crt_mod) = crt_combine_u64(&pairs);
                if crt_val.is_zero() {
                    continue;
                }
                if let Some((_num, den)) = rational_reconstruct(&crt_val, &crt_mod) {
                    lcm_den = lcm_den.lcm(&den);
                } else {
                    all_ok = false;
                    break;
                }
            }
            if !all_ok || lcm_den.is_zero() {
                continue;
            }
            // Verify `[lcm_den] d1 == O` directly on Jac(C_6) (works for arbitrary BigUint size!)
            if curve.is_zero(&scalar_mul_biguint(curve, &lcm_den, d1, ops)) {
                acc_mult = Some(match acc_mult {
                    Some(prev) => prev.gcd(&lcm_den),
                    None => lcm_den,
                });
                break;
            }
        }

        if let Some(ref g) = acc_mult {
            if let Some(mut mult) = g.to_u128() {
                let facs = factor_u128(mult);
                for (q_fac, exp) in facs {
                    for _ in 0..exp {
                        let cand = mult / q_fac;
                        if curve.is_zero(&curve.scalar_mul(cand, d1, ops)) {
                            mult = cand;
                        } else {
                            break;
                        }
                    }
                }
                if mult > 1 && curve.is_zero(&curve.scalar_mul(mult, d1, ops)) {
                    return Some((mult, total_crt_primes));
                }
            }
        }
    }

    let _ = mod_u128_inv_raw(crt_primes[0] as u128, crt_primes[1] as u128);
    None
}

/// Telemetry comparing Scalar (`b = 1`) vs Block (`b = 4`) Wiedemann Krylov solvers.
#[derive(Clone, Debug)]
pub struct WiedemannStats {
    pub block_size: usize,
    pub cols: usize,
    pub nnz: usize,
    pub seq_len: usize,
    pub spmv_passes_seq: usize,
    pub spmv_passes_eval: usize,
    pub total_spmv_passes: usize,
    pub fpm: u64,
    pub la_fmul: u64,
}

/// Scalar (`b = 1`) Sparse Wiedemann returning both the nullvector and exact pass/FPM stats
/// (`Frozen-R2-ScalarWiedemann-Dcap`).
pub fn sparse_wiedemann_nullvector_with_stats(
    rows: &[Vec<(usize, u128)>],
    cols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, WiedemannStats)> {
    let fpm_before = ops.fpm();
    let la_before = ops.la_fmul;
    let nnz: usize = rows.iter().map(|rw| rw.len()).sum();
    if cols == 0 || rows.is_empty() {
        return None;
    }
    let mut rng = Rng64::new(seed ^ 0x51ED_E3A1_1234_5678);
    let m = rows.len();

    for _attempt in 0..8 {
        let d_diag: Vec<u128> = (0..m).map(|_| rng.nonzero_mod_r(r)).collect();
        let u_vec: Vec<u128> = (0..cols).map(|_| rng.nonzero_mod_r(r)).collect();
        let mut b_vec: Vec<u128> = (0..cols).map(|_| rng.nonzero_mod_r(r)).collect();
        let b0 = b_vec.clone();

        let apply_g = |v: &[u128], ops: &mut OpCounter| -> Vec<u128> {
            let mut mv = sparse_matvec(rows, v, r, ops);
            for (yi, &di) in mv.iter_mut().zip(&d_diag) {
                if *yi != 0 {
                    *yi = r_mul(*yi, di, r, ops);
                }
            }
            sparse_matvec_t(rows, &mv, cols, r, ops)
        };

        let seq_len = 2 * cols + 4;
        let mut seq = Vec::with_capacity(seq_len);
        for _ in 0..seq_len {
            let mut dot = 0u128;
            for j in 0..cols {
                if b_vec[j] != 0 {
                    dot = r_add(dot, r_mul(u_vec[j], b_vec[j], r, ops), r, ops);
                }
            }
            seq.push(dot);
            b_vec = apply_g(&b_vec, ops);
        }

        let conn = berlekamp_massey_mod_r(&seq, r, ops);
        let deg = conn.len() - 1;
        if deg == 0 {
            continue;
        }
        let mut trim_deg = deg;
        while trim_deg > 0 && conn[trim_deg] == 0 {
            trim_deg -= 1;
        }
        if trim_deg == deg {
            continue;
        }
        let mut v = vec![0u128; cols];
        let mut g_pow = b0;
        for step in 0..=trim_deg {
            let coeff = conn[trim_deg - step];
            if coeff != 0 {
                for j in 0..cols {
                    if g_pow[j] != 0 {
                        v[j] = r_add(v[j], r_mul(coeff, g_pow[j], r, ops), r, ops);
                    }
                }
            }
            if step < trim_deg {
                g_pow = apply_g(&g_pow, ops);
            }
        }
        for extra in 0..=(deg - trim_deg) {
            if v.iter().all(|&x| x == 0) {
                break;
            }
            let mv = sparse_matvec(rows, &v, r, ops);
            if mv.iter().all(|&x| x == 0) {
                let stats = WiedemannStats {
                    block_size: 1,
                    cols,
                    nnz,
                    seq_len,
                    spmv_passes_seq: seq_len,
                    spmv_passes_eval: trim_deg + extra,
                    total_spmv_passes: seq_len + trim_deg + extra,
                    fpm: ops.fpm() - fpm_before,
                    la_fmul: ops.la_fmul - la_before,
                };
                return Some((v, stats));
            }
            v = apply_g(&v, ops);
        }
    }
    None
}

/// Apply `G = M^T * D_rand * M` to a `cols x 4` block in ONE sparse pass over `M` and ONE over `M^T`.
#[inline]
fn apply_g_block4(
    rows: &[Vec<(usize, u128)>],
    d_diag: &[u128],
    v_blk: &[[u128; 4]],
    cols: usize,
    r: u128,
    ops: &mut OpCounter,
) -> Vec<[u128; 4]> {
    let m = rows.len();
    let mut mv = vec![[0u128; 4]; m];
    for (i, row) in rows.iter().enumerate() {
        let mut acc = [0u128; 4];
        for &(c, val) in row {
            if val != 0 {
                let vc = &v_blk[c];
                for lane in 0..4 {
                    if vc[lane] != 0 {
                        acc[lane] = r_add(acc[lane], r_mul(val, vc[lane], r, ops), r, ops);
                    }
                }
            }
        }
        let di = d_diag[i];
        for slot in &mut acc {
            if *slot != 0 {
                *slot = r_mul(*slot, di, r, ops);
            }
        }
        mv[i] = acc;
    }
    let mut out = vec![[0u128; 4]; cols];
    for (i, row) in rows.iter().enumerate() {
        let yi = &mv[i];
        if yi[0] == 0 && yi[1] == 0 && yi[2] == 0 && yi[3] == 0 {
            continue;
        }
        for &(c, val) in row {
            if val != 0 {
                for lane in 0..4 {
                    if yi[lane] != 0 {
                        out[c][lane] = r_add(out[c][lane], r_mul(val, yi[lane], r, ops), r, ops);
                    }
                }
            }
        }
    }
    out
}

/// Iterative Beckermann-Labahn `sigma`-basis Matrix Berlekamp-Massey over `F_r^{4 x 4}[z]`.
/// Given `S_0, ..., S_{L-1} in F_r^{4 x 4}`, returns minimal right polynomial generators
/// `U_c(z) = sum_{j=0}^d u_j z^j` (`u_j in F_r^4`) sorted by increasing defect degree `delta[c]`
/// satisfying `S(z) * U_c(z) == V_c(z) (mod z^L)` with `deg(V_c) <= delta[c]`.
fn matrix_berlekamp_massey_b4(
    seq: &[[[u128; 4]; 4]],
    r: u128,
    ops: &mut OpCounter,
) -> Vec<(usize, Vec<[u128; 4]>)> {
    let l_len = seq.len();
    // 8 basis columns: (u_poly[c], v_poly[c]), initialized to I_8
    let mut u_polys: Vec<Vec<[u128; 4]>> = Vec::with_capacity(8);
    let mut v_polys: Vec<Vec<[u128; 4]>> = Vec::with_capacity(8);
    let mut delta = [0usize; 8];
    for c in 0..8 {
        let mut u0 = [0u128; 4];
        let mut v0 = [0u128; 4];
        if c < 4 {
            u0[c] = 1;
        } else {
            v0[c - 4] = 1;
        }
        u_polys.push(vec![u0]);
        v_polys.push(vec![v0]);
    }

    for k in 0..l_len {
        // Compute order-k discrepancy res[c] = [z^k](S(z) U_c(z) - V_c(z)) in F_r^4
        let mut res = [[0u128; 4]; 8];
        for c in 0..8 {
            let mut acc = [0u128; 4];
            let max_j = k.min(u_polys[c].len().saturating_sub(1));
            for j in 0..=max_j {
                let uj = &u_polys[c][j];
                if uj[0] == 0 && uj[1] == 0 && uj[2] == 0 && uj[3] == 0 {
                    continue;
                }
                let s_mat = &seq[k - j];
                for row_i in 0..4 {
                    for col_j in 0..4 {
                        if uj[col_j] != 0 && s_mat[row_i][col_j] != 0 {
                            acc[row_i] = r_add(
                                acc[row_i],
                                r_mul(s_mat[row_i][col_j], uj[col_j], r, ops),
                                r,
                                ops,
                            );
                        }
                    }
                }
            }
            if k < v_polys[c].len() {
                for row_i in 0..4 {
                    if v_polys[c][k][row_i] != 0 {
                        acc[row_i] = r_sub(acc[row_i], v_polys[c][k][row_i], r, ops);
                    }
                }
            }
            res[c] = acc;
        }

        // Order columns by increasing defect degree delta[c]
        let mut order: [usize; 8] = [0, 1, 2, 3, 4, 5, 6, 7];
        order.sort_by_key(|&c| (delta[c], c));

        let mut is_pivot = [false; 8];
        for row_i in 0..4 {
            let mut piv_pos = None;
            for (pos, &c) in order.iter().enumerate() {
                if !is_pivot[c] && res[c][row_i] != 0 {
                    piv_pos = Some((pos, c));
                    break;
                }
            }
            let Some((p_pos, piv_c)) = piv_pos else {
                continue;
            };
            is_pivot[piv_c] = true;
            let inv_piv = r_inv(res[piv_c][row_i], r, ops);

            for &c in order.iter().skip(p_pos + 1) {
                if is_pivot[c] || res[c][row_i] == 0 {
                    continue;
                }
                let alpha = r_mul(res[c][row_i], inv_piv, r, ops);
                // Update discrepancy vector res[c] -= alpha * res[piv_c]
                for rr in row_i..4 {
                    if res[piv_c][rr] != 0 {
                        let sub = r_mul(alpha, res[piv_c][rr], r, ops);
                        res[c][rr] = r_sub(res[c][rr], sub, r, ops);
                    }
                }
                // Update U_c -= alpha * U_piv and V_c -= alpha * V_piv
                let piv_ulen = u_polys[piv_c].len();
                if u_polys[c].len() < piv_ulen {
                    u_polys[c].resize(piv_ulen, [0u128; 4]);
                }
                for j in 0..piv_ulen {
                    let pv = u_polys[piv_c][j];
                    for lane in 0..4 {
                        if pv[lane] != 0 {
                            let sub = r_mul(alpha, pv[lane], r, ops);
                            u_polys[c][j][lane] = r_sub(u_polys[c][j][lane], sub, r, ops);
                        }
                    }
                }
                let piv_vlen = v_polys[piv_c].len();
                if v_polys[c].len() < piv_vlen {
                    v_polys[c].resize(piv_vlen, [0u128; 4]);
                }
                for j in 0..piv_vlen {
                    let pv = v_polys[piv_c][j];
                    for lane in 0..4 {
                        if pv[lane] != 0 {
                            let sub = r_mul(alpha, pv[lane], r, ops);
                            v_polys[c][j][lane] = r_sub(v_polys[c][j][lane], sub, r, ops);
                        }
                    }
                }
            }
        }

        // Shift every pivot column by z and increment delta[piv]
        for c in 0..8 {
            if is_pivot[c] {
                u_polys[c].insert(0, [0u128; 4]);
                v_polys[c].insert(0, [0u128; 4]);
                delta[c] += 1;
            }
        }
    }

    let mut out: Vec<(usize, Vec<[u128; 4]>)> = (0..8)
        .map(|c| {
            let mut u = u_polys[c].clone();
            while u.len() > 1 && u.last().unwrap().iter().all(|&x| x == 0) {
                u.pop();
            }
            (delta[c], u)
        })
        .collect();
    out.sort_by_key(|(d, _)| *d);
    out
}

/// R3-L4 Pure-Rust Block Wiedemann (`b = 4`) nullvector solver over `u128` using
/// iterative Beckermann-Labahn `sigma`-basis Matrix Berlekamp-Massey over `F_r^{4 x 4}[x]`.
/// Cuts sequential `SpMV` passes by `~4x` and total evaluation work by `~4x` vs scalar Wiedemann!
pub fn block_wiedemann_nullvector(
    rows: &[Vec<(usize, u128)>],
    cols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, WiedemannStats)> {
    let fpm_before = ops.fpm();
    let la_before = ops.la_fmul;
    let nnz: usize = rows.iter().map(|rw| rw.len()).sum();
    if cols == 0 || rows.is_empty() {
        return None;
    }
    if cols < 8 {
        return sparse_wiedemann_nullvector_with_stats(rows, cols, r, seed, ops);
    }

    let mut rng = Rng64::new(seed ^ 0xB10C_4EED_9876_5432);
    let m = rows.len();

    for _attempt in 0..6 {
        let d_diag: Vec<u128> = (0..m).map(|_| rng.nonzero_mod_r(r)).collect();
        // Random X in F_r^{4 x cols} and random Z in F_r^{cols x 4}
        let mut x_blk = vec![[0u128; 4]; cols];
        let mut z_blk = vec![[0u128; 4]; cols];
        for j in 0..cols {
            for lane in 0..4 {
                x_blk[j][lane] = rng.nonzero_mod_r(r);
                z_blk[j][lane] = rng.nonzero_mod_r(r);
            }
        }
        // Y = G * Z so any minimal right recurrence U(z) of S_k = X * G^k * Y yields G * w = 0!
        let mut cur_blk = apply_g_block4(rows, &d_diag, &z_blk, cols, r, ops);

        let seq_len = 2 * cols.div_ceil(4) + 12;
        let mut seq = Vec::with_capacity(seq_len);
        for step in 0..seq_len {
            let mut s_mat = [[0u128; 4]; 4];
            for j in 0..cols {
                let xj = &x_blk[j];
                let cj = &cur_blk[j];
                for ri in 0..4 {
                    if xj[ri] != 0 {
                        for ci in 0..4 {
                            if cj[ci] != 0 {
                                s_mat[ri][ci] =
                                    r_add(s_mat[ri][ci], r_mul(xj[ri], cj[ci], r, ops), r, ops);
                            }
                        }
                    }
                }
            }
            seq.push(s_mat);
            if step + 1 < seq_len {
                cur_blk = apply_g_block4(rows, &d_diag, &cur_blk, cols, r, ops);
            }
        }

        let generators = matrix_berlekamp_massey_b4(&seq, r, ops);
        let apply_g_single = |v: &[u128], ops: &mut OpCounter| -> Vec<u128> {
            let mut mv = sparse_matvec(rows, v, r, ops);
            for (yi, &di) in mv.iter_mut().zip(&d_diag) {
                if *yi != 0 {
                    *yi = r_mul(*yi, di, r, ops);
                }
            }
            sparse_matvec_t(rows, &mv, cols, r, ops)
        };

        let mut eval_passes = 0usize;
        for (deg_bound, u_poly) in generators {
            if deg_bound == 0 || deg_bound > cols.div_ceil(4) + 8 {
                continue;
            }
            // Strip leading z^s factor so w_coeffs[0] != 0
            let first_nz = match u_poly.iter().position(|v| v.iter().any(|&x| x != 0)) {
                Some(idx) => idx,
                None => continue,
            };
            let w_coeffs = &u_poly[first_nz..];
            let d_prime = w_coeffs.len() - 1;
            if d_prime == 0 {
                continue;
            }

            // Horner evaluation: w = sum_{j=0}^{d_prime} G^{d_prime - j} (Z * w_coeffs[j])
            let mut w = vec![0u128; cols];
            for j in 0..cols {
                let mut acc = 0u128;
                for lane in 0..4 {
                    if w_coeffs[0][lane] != 0 {
                        acc = r_add(
                            acc,
                            r_mul(z_blk[j][lane], w_coeffs[0][lane], r, ops),
                            r,
                            ops,
                        );
                    }
                }
                w[j] = acc;
            }
            for coeff_j in w_coeffs.iter().skip(1) {
                w = apply_g_single(&w, ops);
                eval_passes += 1;
                for j in 0..cols {
                    let mut acc = w[j];
                    for lane in 0..4 {
                        if coeff_j[lane] != 0 {
                            acc = r_add(acc, r_mul(z_blk[j][lane], coeff_j[lane], r, ops), r, ops);
                        }
                    }
                    w[j] = acc;
                }
            }

            // Check M * w == 0 (and up to 3 extra G applications in case of a tiny nilpotent shift)
            for _ in 0..4 {
                if w.iter().all(|&x| x == 0) {
                    break;
                }
                let mv = sparse_matvec(rows, &w, r, ops);
                if mv.iter().all(|&x| x == 0) {
                    let stats = WiedemannStats {
                        block_size: 4,
                        cols,
                        nnz,
                        seq_len,
                        spmv_passes_seq: seq_len, // 1 block pass for Y = G*Z + (seq_len - 1) steps
                        spmv_passes_eval: eval_passes,
                        total_spmv_passes: seq_len + eval_passes,
                        fpm: ops.fpm() - fpm_before,
                        la_fmul: ops.la_fmul - la_before,
                    };
                    return Some((w, stats));
                }
                w = apply_g_single(&w, ops);
                eval_passes += 1;
            }
        }
    }
    None
}

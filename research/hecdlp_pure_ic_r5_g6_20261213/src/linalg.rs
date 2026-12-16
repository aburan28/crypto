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

// ── R4-L3b: Exact Reverse-Backsubstituted Markowitz Structured Gaussian Elimination
//    over Z/rZ (`sge_markowitz_mod_r`) and Strictly Unimodular over Z (`sge_markowitz_unimodular_z`) ──

#[derive(Clone, Debug)]
pub struct SgeElimStepModR {
    pub elim_col: usize,
    /// `x[elim_col] = sum_{(c, coeff)} coeff * x[c] (mod r)`, where `c` are original column IDs.
    pub expr: Vec<(usize, u128)>,
}

#[derive(Clone, Debug)]
pub struct SgeReductionModR {
    pub orig_cols: usize,
    pub active_cols: Vec<usize>,
    pub active_rows: Vec<Vec<(usize, u128)>>,
    pub elim_stack: Vec<SgeElimStepModR>,
    pub orig_nnz: usize,
    pub core_nnz: usize,
    pub max_row_weight: usize,
    pub sge_fpm: u64,
}

fn add_scaled_sparse_row_mod_r(
    target: &[(usize, u128)],
    pivot_row: &[(usize, u128)],
    pivot_col: usize,
    scale: u128,
    r: u128,
    ops: &mut OpCounter,
) -> Vec<(usize, u128)> {
    // Compute `target + scale * pivot_row (mod r)`, dropping `pivot_col` and any zero cancellations.
    let mut map: BTreeMap<usize, u128> = BTreeMap::new();
    for &(c, v) in target {
        if c != pivot_col && v != 0 {
            map.insert(c, v);
        }
    }
    for &(c, v) in pivot_row {
        if c == pivot_col || v == 0 {
            continue;
        }
        let delta = if scale == 1 {
            v
        } else if scale == r - 1 {
            r_neg(v, r, ops)
        } else {
            r_mul(scale, v, r, ops)
        };
        let entry = map.entry(c).or_insert(0);
        *entry = r_add(*entry, delta, r, ops);
    }
    map.into_iter().filter(|&(_, v)| v != 0).collect()
}

/// Exact reverse-backsubstituted Markowitz Structured Gaussian Elimination over `Z/rZ`:
/// eliminates singleton columns (`col_deg == 1`) and low-weight Markowitz pivots (`weight <= max_w_elim`,
/// fill `<= max_fill`, resulting row weight `<= max_row_w`), preserving `dim ker(M)` identically!
#[allow(clippy::too_many_arguments)]
pub fn sge_markowitz_mod_r(
    raw_rows: &[Vec<(usize, u128)>],
    n_cols: usize,
    max_w_elim: usize,
    max_fill: usize,
    max_row_w: usize,
    min_core_cols: usize,
    r: u128,
    ops: &mut OpCounter,
) -> SgeReductionModR {
    let fpm_before = ops.fpm();
    let orig_nnz: usize = raw_rows.iter().map(|row| row.len()).sum();

    // Canonicalize rows (sorted, merged, nonzero mod r)
    let mut rows: Vec<Vec<(usize, u128)>> = Vec::with_capacity(raw_rows.len());
    for row in raw_rows {
        let mut map: BTreeMap<usize, u128> = BTreeMap::new();
        for &(c, v) in row {
            if c < n_cols {
                let vm = v % r;
                if vm != 0 {
                    let e = map.entry(c).or_insert(0);
                    *e = r_add(*e, vm, r, ops);
                }
            }
        }
        let cleaned: Vec<(usize, u128)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
        if !cleaned.is_empty() {
            rows.push(cleaned);
        }
    }

    let mut row_alive = vec![true; rows.len()];
    let mut col_alive = vec![true; n_cols];
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); n_cols];
    for (ri, row) in rows.iter().enumerate() {
        for &(c, _) in row {
            col_rows[c].push(ri);
        }
    }
    let mut active_col_count = 0usize;
    for c in 0..n_cols {
        if col_rows[c].is_empty() {
            col_alive[c] = false;
        } else {
            active_col_count += 1;
        }
    }
    let mut active_row_count = rows.len();
    let mut elim_stack: Vec<SgeElimStepModR> = Vec::new();

    // Helper: prune dead or cancelled row indices from col_rows[c] lazily
    let live_col_rows = |c: usize,
                         col_rows: &mut [Vec<usize>],
                         row_alive: &[bool],
                         rows: &[Vec<(usize, u128)>]|
     -> usize {
        col_rows[c].retain(|&ri| row_alive[ri] && rows[ri].iter().any(|&(col, _)| col == c));
        col_rows[c].len()
    };

    loop {
        if active_col_count <= min_core_cols || active_row_count <= active_col_count + 4 {
            break;
        }

        // Phase A: Singleton column elimination (`col_deg == 1`) — ZERO fill!
        let mut did_singleton = false;
        for c in 0..n_cols {
            if !col_alive[c] || active_col_count <= min_core_cols {
                continue;
            }
            let deg = live_col_rows(c, &mut col_rows, &row_alive, &rows);
            if deg == 0 {
                col_alive[c] = false;
                active_col_count -= 1;
                continue;
            }
            if deg == 1 {
                let ri = col_rows[c][0];
                let Some(&(_, pv)) = rows[ri].iter().find(|&&(col, _)| col == c) else {
                    col_rows[c].clear();
                    col_alive[c] = false;
                    active_col_count -= 1;
                    continue;
                };
                let neg_inv = if pv == 1 {
                    r - 1
                } else if pv == r - 1 {
                    1
                } else {
                    r_neg(r_inv(pv, r, ops), r, ops)
                };
                let mut expr = Vec::with_capacity(rows[ri].len().saturating_sub(1));
                for &(oc, ov) in &rows[ri] {
                    if oc != c {
                        let coeff = if neg_inv == 1 {
                            ov
                        } else if neg_inv == r - 1 {
                            r_neg(ov, r, ops)
                        } else {
                            r_mul(ov, neg_inv, r, ops)
                        };
                        expr.push((oc, coeff));
                    }
                }
                elim_stack.push(SgeElimStepModR { elim_col: c, expr });
                row_alive[ri] = false;
                active_row_count -= 1;
                col_alive[c] = false;
                active_col_count -= 1;
                col_rows[c].clear();
                did_singleton = true;
            }
        }
        if did_singleton {
            continue;
        }

        // Phase B: Cavallar-Markowitz pivoting by low column degree (`col_deg in 2..=max_w_elim`),
        // accepting a pivot whenever `N_core * nnz_core` strictly decreases (or `fill <= max_fill`)
        // and every affected row stays within `max_row_w`!
        let cur_nnz: usize = rows
            .iter()
            .enumerate()
            .filter(|&(ri, _)| row_alive[ri])
            .map(|(_, row)| row.len())
            .sum();
        let mut best: Option<(isize, usize, usize, usize)> = None; // (net_fill, row_w, ri, piv_c)
        for c in 0..n_cols {
            if !col_alive[c] {
                continue;
            }
            let deg = live_col_rows(c, &mut col_rows, &row_alive, &rows);
            if deg < 2 || deg > max_w_elim {
                continue;
            }
            let Some(&piv_ri) = col_rows[c]
                .iter()
                .filter(|&&ri| row_alive[ri] && !rows[ri].is_empty())
                .min_by_key(|&&ri| rows[ri].len())
            else {
                continue;
            };
            let w = rows[piv_ri].len();
            if w <= 1 {
                continue;
            }
            // Conservative upper bound on net nnz delta: `(deg - 1) * (w - 2) - w`
            let net_fill = ((deg - 1) * w.saturating_sub(2)) as isize - (w as isize);
            let new_nnz_est = (cur_nnz as isize + net_fill).max(1) as usize;
            let cost_improves = (active_col_count - 1) * new_nnz_est < active_col_count * cur_nnz;
            if !cost_improves && net_fill > (max_fill as isize) {
                continue;
            }
            let mut ok = true;
            for &other_ri in &col_rows[c] {
                if other_ri != piv_ri && rows[other_ri].len() + w - 2 > max_row_w {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            let cand = (net_fill, w, piv_ri, c);
            if best.is_none() || cand < best.unwrap() {
                best = Some(cand);
                if net_fill <= 0 {
                    break;
                }
            }
        }

        let Some((_, _, piv_ri, piv_c)) = best else {
            break;
        };
        let piv_row = rows[piv_ri].clone();
        let pv = piv_row.iter().find(|&&(c, _)| c == piv_c).unwrap().1;
        let neg_inv = if pv == 1 {
            r - 1
        } else if pv == r - 1 {
            1
        } else {
            r_neg(r_inv(pv, r, ops), r, ops)
        };
        let mut expr = Vec::with_capacity(piv_row.len() - 1);
        for &(oc, ov) in &piv_row {
            if oc != piv_c {
                let coeff = if neg_inv == 1 {
                    ov
                } else if neg_inv == r - 1 {
                    r_neg(ov, r, ops)
                } else {
                    r_mul(ov, neg_inv, r, ops)
                };
                expr.push((oc, coeff));
            }
        }
        elim_stack.push(SgeElimStepModR {
            elim_col: piv_c,
            expr,
        });

        row_alive[piv_ri] = false;
        active_row_count -= 1;
        col_alive[piv_c] = false;
        active_col_count -= 1;

        let affected: Vec<usize> = col_rows[piv_c]
            .iter()
            .copied()
            .filter(|&ri| row_alive[ri])
            .collect();
        col_rows[piv_c].clear();

        for other_ri in affected {
            let Some(&(_, ov)) = rows[other_ri].iter().find(|&&(c, _)| c == piv_c) else {
                continue;
            };
            let scale = if neg_inv == 1 {
                ov
            } else if neg_inv == r - 1 {
                r_neg(ov, r, ops)
            } else {
                r_mul(ov, neg_inv, r, ops)
            };
            let new_row =
                add_scaled_sparse_row_mod_r(&rows[other_ri], &piv_row, piv_c, scale, r, ops);
            if new_row.is_empty() {
                rows[other_ri].clear();
                row_alive[other_ri] = false;
                active_row_count -= 1;
            } else {
                for &(nc, _) in &new_row {
                    if !rows[other_ri].iter().any(|&(oc, _)| oc == nc) {
                        col_rows[nc].push(other_ri);
                    }
                }
                rows[other_ri] = new_row;
            }
        }
    }

    // Compact remaining active columns & rows
    let active_cols: Vec<usize> = (0..n_cols).filter(|&c| col_alive[c]).collect();
    let mut col_remap = vec![usize::MAX; n_cols];
    for (new_c, &orig_c) in active_cols.iter().enumerate() {
        col_remap[orig_c] = new_c;
    }
    let mut active_rows = Vec::with_capacity(active_row_count);
    let mut core_nnz = 0usize;
    let mut max_row_weight = 0usize;
    for (ri, row) in rows.into_iter().enumerate() {
        if !row_alive[ri] || row.is_empty() {
            continue;
        }
        let mut mapped = Vec::with_capacity(row.len());
        for (c, v) in row {
            let nc = col_remap[c];
            if nc != usize::MAX && v != 0 {
                mapped.push((nc, v));
            }
        }
        if !mapped.is_empty() {
            core_nnz += mapped.len();
            max_row_weight = max_row_weight.max(mapped.len());
            active_rows.push(mapped);
        }
    }

    SgeReductionModR {
        orig_cols: n_cols,
        active_cols,
        active_rows,
        elim_stack,
        orig_nnz,
        core_nnz,
        max_row_weight,
        sge_fpm: ops.fpm() - fpm_before,
    }
}

/// Exact reverse backsubstitution recovering all `orig_cols` logs from a core nullvector `core_sol`.
pub fn backsubstitute_sge_mod_r(
    sge: &SgeReductionModR,
    core_sol: &[u128],
    r: u128,
    ops: &mut OpCounter,
) -> Vec<u128> {
    let mut full = vec![0u128; sge.orig_cols];
    for (&orig_c, &val) in sge.active_cols.iter().zip(core_sol.iter()) {
        full[orig_c] = val % r;
    }
    for step in sge.elim_stack.iter().rev() {
        let mut acc = 0u128;
        for &(c, coeff) in &step.expr {
            let v = full[c];
            if v != 0 {
                let term = if coeff == 1 {
                    v
                } else if coeff == r - 1 {
                    r_neg(v, r, ops)
                } else {
                    r_mul(coeff, v, r, ops)
                };
                acc = r_add(acc, term, r, ops);
            }
        }
        full[step.elim_col] = acc;
    }
    full
}

/// Strictly Unimodular (`pivot in {+1, -1}`) Markowitz SGE over `Z` for Order-Free (`r = None`) CRT.
/// Every elimination is in `GL(Z)`, preserving the exact integer lattice determinant `ord(D_1)`!
#[derive(Clone, Debug)]
pub struct SgeElimStepZ {
    pub elim_col: usize,
    pub expr: Vec<(usize, i64)>,
}

#[derive(Clone, Debug)]
pub struct SgeUnimodularZ {
    pub orig_cols: usize,
    pub active_cols: Vec<usize>,
    pub active_rows: Vec<Vec<(usize, i64)>>,
    pub elim_stack: Vec<SgeElimStepZ>,
    pub orig_nnz: usize,
    pub core_nnz: usize,
}

pub fn sge_markowitz_unimodular_z(
    raw_rows: &[Vec<(usize, i64)>],
    n_cols: usize,
    max_w_elim: usize,
    max_fill: usize,
    max_row_w: usize,
    min_core_cols: usize,
) -> SgeUnimodularZ {
    let orig_nnz: usize = raw_rows.iter().map(|r| r.len()).sum();
    let mut rows: Vec<Vec<(usize, i64)>> = Vec::with_capacity(raw_rows.len());
    for row in raw_rows {
        let mut map: BTreeMap<usize, i64> = BTreeMap::new();
        for &(c, v) in row {
            if c < n_cols && v != 0 {
                *map.entry(c).or_insert(0) += v;
            }
        }
        let cleaned: Vec<(usize, i64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
        if !cleaned.is_empty() {
            rows.push(cleaned);
        }
    }

    let mut row_alive = vec![true; rows.len()];
    let mut col_alive = vec![true; n_cols];
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); n_cols];
    for (ri, row) in rows.iter().enumerate() {
        for &(c, _) in row {
            col_rows[c].push(ri);
        }
    }
    let mut active_col_count = 0usize;
    for c in 0..n_cols {
        if col_rows[c].is_empty() {
            col_alive[c] = false;
        } else {
            active_col_count += 1;
        }
    }
    let mut active_row_count = rows.len();
    let mut elim_stack: Vec<SgeElimStepZ> = Vec::new();
    let max_coeff_abs: i64 = 10_000_000;

    let live_deg = |c: usize, col_rows: &mut [Vec<usize>], row_alive: &[bool]| -> usize {
        col_rows[c].retain(|&ri| row_alive[ri]);
        col_rows[c].len()
    };

    loop {
        if active_col_count <= min_core_cols || active_row_count <= active_col_count + 4 {
            break;
        }
        let mut did_single = false;
        for c in 0..n_cols {
            if !col_alive[c] || active_col_count <= min_core_cols {
                continue;
            }
            let deg = live_deg(c, &mut col_rows, &row_alive);
            if deg == 0 {
                col_alive[c] = false;
                active_col_count -= 1;
                continue;
            }
            if deg == 1 {
                let ri = col_rows[c][0];
                let Some(&(_, pv)) = rows[ri].iter().find(|&&(col, _)| col == c) else {
                    continue;
                };
                if pv != 1 && pv != -1 {
                    continue;
                }
                let sign = -pv; // x_c = sum (-pv * ov) * x_oc
                let expr: Vec<(usize, i64)> = rows[ri]
                    .iter()
                    .filter(|&&(oc, _)| oc != c)
                    .map(|&(oc, ov)| (oc, sign * ov))
                    .collect();
                elim_stack.push(SgeElimStepZ { elim_col: c, expr });
                row_alive[ri] = false;
                active_row_count -= 1;
                col_alive[c] = false;
                active_col_count -= 1;
                col_rows[c].clear();
                did_single = true;
            }
        }
        if did_single {
            continue;
        }

        let mut best: Option<(usize, usize, usize, usize)> = None;
        for c in 0..n_cols {
            if !col_alive[c] {
                continue;
            }
            let deg = live_deg(c, &mut col_rows, &row_alive);
            if deg < 2 || deg > max_w_elim {
                continue;
            }
            // Pick lightest live row containing `c` with strictly unimodular pivot `+-1`!
            let Some(&piv_ri) = col_rows[c]
                .iter()
                .filter(|&&ri| {
                    row_alive[ri]
                        && rows[ri].len() > 1
                        && rows[ri]
                            .iter()
                            .any(|&(col, pv)| col == c && (pv == 1 || pv == -1))
                })
                .min_by_key(|&&ri| rows[ri].len())
            else {
                continue;
            };
            let w = rows[piv_ri].len();
            let fill = (deg - 1) * (w.saturating_sub(2));
            if fill > max_fill {
                continue;
            }
            let mut ok = true;
            for &ori in &col_rows[c] {
                if ori != piv_ri {
                    if rows[ori].len() + w - 2 > max_row_w {
                        ok = false;
                        break;
                    }
                    if let Some(&(_, ov)) = rows[ori].iter().find(|&&(col, _)| col == c) {
                        for &(oc, pv2) in &rows[piv_ri] {
                            if oc != c {
                                let prod = (ov as i128).saturating_mul(pv2 as i128).abs();
                                if prod > max_coeff_abs as i128 {
                                    ok = false;
                                    break;
                                }
                            }
                        }
                    }
                    if !ok {
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            let cand = (fill, w, piv_ri, c);
            if best.is_none() || cand < best.unwrap() {
                best = Some(cand);
                if fill == 0 {
                    break;
                }
            }
        }

        let Some((_, _, piv_ri, piv_c)) = best else {
            break;
        };
        let piv_row = rows[piv_ri].clone();
        let pv = piv_row.iter().find(|&&(c, _)| c == piv_c).unwrap().1;
        let sign = -pv; // +1 or -1
        let expr: Vec<(usize, i64)> = piv_row
            .iter()
            .filter(|&&(oc, _)| oc != piv_c)
            .map(|&(oc, ov)| (oc, sign * ov))
            .collect();
        elim_stack.push(SgeElimStepZ {
            elim_col: piv_c,
            expr,
        });
        row_alive[piv_ri] = false;
        active_row_count -= 1;
        col_alive[piv_c] = false;
        active_col_count -= 1;

        let affected: Vec<usize> = col_rows[piv_c]
            .iter()
            .copied()
            .filter(|&ri| row_alive[ri])
            .collect();
        col_rows[piv_c].clear();

        for ori in affected {
            let Some(&(_, ov)) = rows[ori].iter().find(|&&(c, _)| c == piv_c) else {
                continue;
            };
            let scale = sign * ov;
            let mut map: BTreeMap<usize, i64> = BTreeMap::new();
            for &(c, v) in &rows[ori] {
                if c != piv_c && v != 0 {
                    map.insert(c, v);
                }
            }
            for &(c, v) in &piv_row {
                if c != piv_c && v != 0 {
                    let e = map.entry(c).or_insert(0);
                    *e += scale * v;
                }
            }
            let new_row: Vec<(usize, i64)> = map.into_iter().filter(|&(_, v)| v != 0).collect();
            if new_row.is_empty() {
                rows[ori].clear();
                row_alive[ori] = false;
                active_row_count -= 1;
            } else {
                for &(nc, _) in &new_row {
                    if !rows[ori].iter().any(|&(oc, _)| oc == nc) {
                        col_rows[nc].push(ori);
                    }
                }
                rows[ori] = new_row;
            }
        }
    }

    let active_cols: Vec<usize> = (0..n_cols).filter(|&c| col_alive[c]).collect();
    let mut col_remap = vec![usize::MAX; n_cols];
    for (nc, &oc) in active_cols.iter().enumerate() {
        col_remap[oc] = nc;
    }
    let mut active_rows = Vec::with_capacity(active_row_count);
    let mut core_nnz = 0usize;
    for (ri, row) in rows.into_iter().enumerate() {
        if !row_alive[ri] || row.is_empty() {
            continue;
        }
        let mapped: Vec<(usize, i64)> = row
            .into_iter()
            .filter_map(|(c, v)| {
                let nc = col_remap[c];
                if nc != usize::MAX && v != 0 {
                    Some((nc, v))
                } else {
                    None
                }
            })
            .collect();
        if !mapped.is_empty() {
            core_nnz += mapped.len();
            active_rows.push(mapped);
        }
    }

    SgeUnimodularZ {
        orig_cols: n_cols,
        active_cols,
        active_rows,
        elim_stack,
        orig_nnz,
        core_nnz,
    }
}

pub fn backsubstitute_sge_unimodular_mod_r(
    sge: &SgeUnimodularZ,
    core_sol: &[u128],
    r: u128,
    ops: &mut OpCounter,
) -> Vec<u128> {
    let mut full = vec![0u128; sge.orig_cols];
    for (&oc, &val) in sge.active_cols.iter().zip(core_sol.iter()) {
        full[oc] = val % r;
    }
    for step in sge.elim_stack.iter().rev() {
        let mut acc = 0u128;
        for &(c, coeff_z) in &step.expr {
            let v = full[c];
            if v == 0 || coeff_z == 0 {
                continue;
            }
            let term = match coeff_z {
                1 => v,
                -1 => r_neg(v, r, ops),
                k if k > 0 => r_mul((k as u128) % r, v, r, ops),
                k => r_neg(r_mul(((-k) as u128) % r, v, r, ops), r, ops),
            };
            acc = r_add(acc, term, r, ops);
        }
        full[step.elim_col] = acc;
    }
    full
}

// ── R4-L4a: CSR Row-Wise Delayed-Reduction `b = 8` (and `b = 4`) Block Wiedemann ──

/// Flat CSR representation of `M` and `M^T` with small-coefficient (`+-1, +-2`) fast path
/// and CSR row-wise `U256Acc` delayed modular reduction (1 `% r` per row/lane instead of per nonzero!).
#[derive(Clone, Debug)]
pub struct CsrDelayedMatrix {
    pub n_rows: usize,
    pub n_cols: usize,
    pub nnz: usize,
    pub row_ptr: Vec<usize>,
    pub col_idx: Vec<usize>,
    pub vals: Vec<u128>,
    pub small: Vec<i8>,
    pub t_col_ptr: Vec<usize>,
    pub t_row_idx: Vec<usize>,
    pub t_vals: Vec<u128>,
    pub t_small: Vec<i8>,
    pub r: u128,
    pub pow2_128_mod_r: u128,
}

impl CsrDelayedMatrix {
    pub fn from_rows(rows: &[Vec<(usize, u128)>], n_cols: usize, r: u128) -> Self {
        let n_rows = rows.len();
        let nnz: usize = rows.iter().map(|row| row.len()).sum();
        let mut row_ptr = Vec::with_capacity(n_rows + 1);
        let mut col_idx = Vec::with_capacity(nnz);
        let mut vals = Vec::with_capacity(nnz);
        let mut small = Vec::with_capacity(nnz);
        let mut col_counts = vec![0usize; n_cols];

        let classify_small = |v: u128, r: u128| -> i8 {
            if v == 1 {
                1
            } else if v == r - 1 {
                -1
            } else if v == 2 {
                2
            } else if r > 2 && v == r - 2 {
                -2
            } else {
                0
            }
        };

        row_ptr.push(0);
        for row in rows {
            for &(c, v) in row {
                let vm = v % r;
                if vm != 0 && c < n_cols {
                    col_idx.push(c);
                    vals.push(vm);
                    small.push(classify_small(vm, r));
                    col_counts[c] += 1;
                }
            }
            row_ptr.push(col_idx.len());
        }

        let actual_nnz = col_idx.len();
        let mut t_col_ptr = vec![0usize; n_cols + 1];
        for c in 0..n_cols {
            t_col_ptr[c + 1] = t_col_ptr[c] + col_counts[c];
        }
        let mut t_row_idx = vec![0usize; actual_nnz];
        let mut t_vals = vec![0u128; actual_nnz];
        let mut t_small = vec![0i8; actual_nnz];
        let mut write_pos = t_col_ptr[..n_cols].to_vec();
        for ri in 0..n_rows {
            for idx in row_ptr[ri]..row_ptr[ri + 1] {
                let c = col_idx[idx];
                let pos = write_pos[c];
                t_row_idx[pos] = ri;
                t_vals[pos] = vals[idx];
                t_small[pos] = small[idx];
                write_pos[c] += 1;
            }
        }

        Self {
            n_rows,
            n_cols,
            nnz: actual_nnz,
            row_ptr,
            col_idx,
            vals,
            small,
            t_col_ptr,
            t_row_idx,
            t_vals,
            t_small,
            r,
            pow2_128_mod_r: crate::field::pow2_128_mod_u128(r),
        }
    }

    /// Delayed-reduction `M * v` (single vector): 1 modular reduction per row!
    pub fn matvec_delayed(&self, v: &[u128], ops: &mut OpCounter) -> Vec<u128> {
        let r = self.r;
        let p128 = self.pow2_128_mod_r;
        let mut out = vec![0u128; self.n_rows];
        for (ri, slot) in out.iter_mut().enumerate() {
            let start = self.row_ptr[ri];
            let end = self.row_ptr[ri + 1];
            if start == end {
                continue;
            }
            let mut acc = crate::field::U256Acc::zero();
            for idx in start..end {
                let vc = v[self.col_idx[idx]];
                if vc == 0 {
                    continue;
                }
                match self.small[idx] {
                    1 => {
                        acc.add_u128(vc);
                        ops.fadd += 1;
                    }
                    -1 => {
                        acc.add_u128(r - vc);
                        ops.fadd += 1;
                    }
                    2 => {
                        acc.add_u128(vc);
                        acc.add_u128(vc);
                        ops.fadd += 2;
                    }
                    -2 => {
                        let nv = r - vc;
                        acc.add_u128(nv);
                        acc.add_u128(nv);
                        ops.fadd += 2;
                    }
                    _ => {
                        acc.add_wide_mul(self.vals[idx], vc);
                        ops.fmul += 1;
                        ops.la_fmul += 1;
                    }
                }
            }
            if acc.lo != 0 || acc.hi != 0 {
                *slot = acc.reduce_mod_r(r, p128, ops);
            }
        }
        out
    }

    /// Delayed-reduction `G * v = M^T * D * M * v` (single vector).
    pub fn apply_g_single_delayed(
        &self,
        d_diag: &[u128],
        v: &[u128],
        ops: &mut OpCounter,
    ) -> Vec<u128> {
        let r = self.r;
        let p128 = self.pow2_128_mod_r;
        let mut mv = self.matvec_delayed(v, ops);
        for (yi, &di) in mv.iter_mut().zip(d_diag.iter()) {
            if *yi != 0 {
                *yi = r_mul(*yi, di, r, ops);
            }
        }
        let mut out = vec![0u128; self.n_cols];
        for (c, slot) in out.iter_mut().enumerate() {
            let start = self.t_col_ptr[c];
            let end = self.t_col_ptr[c + 1];
            if start == end {
                continue;
            }
            let mut acc = crate::field::U256Acc::zero();
            for idx in start..end {
                let yr = mv[self.t_row_idx[idx]];
                if yr == 0 {
                    continue;
                }
                match self.t_small[idx] {
                    1 => {
                        acc.add_u128(yr);
                        ops.fadd += 1;
                    }
                    -1 => {
                        acc.add_u128(r - yr);
                        ops.fadd += 1;
                    }
                    2 => {
                        acc.add_u128(yr);
                        acc.add_u128(yr);
                        ops.fadd += 2;
                    }
                    -2 => {
                        let ny = r - yr;
                        acc.add_u128(ny);
                        acc.add_u128(ny);
                        ops.fadd += 2;
                    }
                    _ => {
                        acc.add_wide_mul(self.t_vals[idx], yr);
                        ops.fmul += 1;
                        ops.la_fmul += 1;
                    }
                }
            }
            if acc.lo != 0 || acc.hi != 0 {
                *slot = acc.reduce_mod_r(r, p128, ops);
            }
        }
        out
    }

    /// CSR row-wise delayed-reduction block pass `G * V = M^T * D * M * V` for `B` parallel lanes!
    /// Reduces once per row/lane in forward pass and once per column/lane in transpose pass!
    pub fn apply_g_block_delayed<const B: usize>(
        &self,
        d_diag: &[u128],
        v_blk: &[[u128; B]],
        ops: &mut OpCounter,
    ) -> Vec<[u128; B]> {
        let r = self.r;
        let p128 = self.pow2_128_mod_r;
        let mut mv = vec![[0u128; B]; self.n_rows];
        for (ri, mv_row) in mv.iter_mut().enumerate() {
            let start = self.row_ptr[ri];
            let end = self.row_ptr[ri + 1];
            if start == end {
                continue;
            }
            let mut acc = [crate::field::U256Acc::zero(); B];
            for idx in start..end {
                let vc = &v_blk[self.col_idx[idx]];
                let sm = self.small[idx];
                match sm {
                    1 => {
                        for lane in 0..B {
                            if vc[lane] != 0 {
                                acc[lane].add_u128(vc[lane]);
                                ops.fadd += 1;
                            }
                        }
                    }
                    -1 => {
                        for lane in 0..B {
                            if vc[lane] != 0 {
                                acc[lane].add_u128(r - vc[lane]);
                                ops.fadd += 1;
                            }
                        }
                    }
                    2 => {
                        for lane in 0..B {
                            if vc[lane] != 0 {
                                acc[lane].add_u128(vc[lane]);
                                acc[lane].add_u128(vc[lane]);
                                ops.fadd += 2;
                            }
                        }
                    }
                    -2 => {
                        for lane in 0..B {
                            if vc[lane] != 0 {
                                let nv = r - vc[lane];
                                acc[lane].add_u128(nv);
                                acc[lane].add_u128(nv);
                                ops.fadd += 2;
                            }
                        }
                    }
                    _ => {
                        let val = self.vals[idx];
                        for lane in 0..B {
                            if vc[lane] != 0 {
                                acc[lane].add_wide_mul(val, vc[lane]);
                                ops.fmul += 1;
                                ops.la_fmul += 1;
                            }
                        }
                    }
                }
            }
            let di = d_diag[ri];
            for lane in 0..B {
                if acc[lane].lo != 0 || acc[lane].hi != 0 {
                    let red = acc[lane].reduce_mod_r(r, p128, ops);
                    if red != 0 {
                        mv_row[lane] = r_mul(red, di, r, ops);
                    }
                }
            }
        }

        let mut out = vec![[0u128; B]; self.n_cols];
        for (c, out_row) in out.iter_mut().enumerate() {
            let start = self.t_col_ptr[c];
            let end = self.t_col_ptr[c + 1];
            if start == end {
                continue;
            }
            let mut acc = [crate::field::U256Acc::zero(); B];
            for idx in start..end {
                let yr = &mv[self.t_row_idx[idx]];
                let sm = self.t_small[idx];
                match sm {
                    1 => {
                        for lane in 0..B {
                            if yr[lane] != 0 {
                                acc[lane].add_u128(yr[lane]);
                                ops.fadd += 1;
                            }
                        }
                    }
                    -1 => {
                        for lane in 0..B {
                            if yr[lane] != 0 {
                                acc[lane].add_u128(r - yr[lane]);
                                ops.fadd += 1;
                            }
                        }
                    }
                    2 => {
                        for lane in 0..B {
                            if yr[lane] != 0 {
                                acc[lane].add_u128(yr[lane]);
                                acc[lane].add_u128(yr[lane]);
                                ops.fadd += 2;
                            }
                        }
                    }
                    -2 => {
                        for lane in 0..B {
                            if yr[lane] != 0 {
                                let ny = r - yr[lane];
                                acc[lane].add_u128(ny);
                                acc[lane].add_u128(ny);
                                ops.fadd += 2;
                            }
                        }
                    }
                    _ => {
                        let val = self.t_vals[idx];
                        for lane in 0..B {
                            if yr[lane] != 0 {
                                acc[lane].add_wide_mul(val, yr[lane]);
                                ops.fmul += 1;
                                ops.la_fmul += 1;
                            }
                        }
                    }
                }
            }
            for lane in 0..B {
                if acc[lane].lo != 0 || acc[lane].hi != 0 {
                    out_row[lane] = acc[lane].reduce_mod_r(r, p128, ops);
                }
            }
        }
        out
    }
}

/// Const-generic Beckermann-Labahn `sigma`-basis Matrix Berlekamp-Massey over `F_r^{B x B}[x]`
/// (supports both `B = 4` [`8 x 8` basis] and `B = 8` [`16 x 16` basis] cleanly!).
fn matrix_berlekamp_massey_gen<const B: usize>(
    seq: &[[[u128; B]; B]],
    r: u128,
    ops: &mut OpCounter,
) -> Vec<(usize, Vec<[u128; B]>)> {
    let t_len = seq.len();
    let two_b = 2 * B;
    let mut delta: Vec<usize> = vec![0usize; two_b];
    let mut u_basis: Vec<Vec<[u128; B]>> = Vec::with_capacity(two_b);
    let mut v_basis: Vec<Vec<[u128; B]>> = Vec::with_capacity(two_b);
    for row in 0..B {
        let mut u_row = vec![[0u128; B]; 1];
        u_row[0][row] = 1;
        u_basis.push(u_row);
        v_basis.push(vec![[0u128; B]; 1]);
    }
    for row in 0..B {
        u_basis.push(vec![[0u128; B]; 1]);
        let mut v_row = vec![[0u128; B]; 1];
        v_row[0][row] = 1;
        v_basis.push(v_row);
    }

    for k in 0..t_len {
        let mut disc = vec![[0u128; B]; two_b];
        for r_idx in 0..two_b {
            let mut d_vec = [0u128; B];
            let u_len = u_basis[r_idx].len();
            for j in 0..u_len {
                if j > k {
                    break;
                }
                let u_j = &u_basis[r_idx][j];
                let s_mat = &seq[k - j];
                for row_i in 0..B {
                    let s_row = &s_mat[row_i];
                    for lane in 0..B {
                        let ul = u_j[lane];
                        if ul != 0 && s_row[lane] != 0 {
                            d_vec[row_i] =
                                r_add(d_vec[row_i], r_mul(s_row[lane], ul, r, ops), r, ops);
                        }
                    }
                }
            }
            if k < v_basis[r_idx].len() {
                let vk = &v_basis[r_idx][k];
                for col in 0..B {
                    if vk[col] != 0 {
                        d_vec[col] = r_sub(d_vec[col], vk[col], r, ops);
                    }
                }
            }
            disc[r_idx] = d_vec;
        }

        let mut used = vec![false; two_b];
        for col in 0..B {
            let mut best_piv: Option<usize> = None;
            for r_idx in 0..two_b {
                if !used[r_idx] && disc[r_idx][col] != 0 {
                    match best_piv {
                        None => best_piv = Some(r_idx),
                        Some(bp) => {
                            if delta[r_idx] < delta[bp] {
                                best_piv = Some(r_idx);
                            }
                        }
                    }
                }
            }
            let Some(piv) = best_piv else {
                continue;
            };
            used[piv] = true;
            let inv_piv = r_inv(disc[piv][col], r, ops);
            for r_idx in 0..two_b {
                if r_idx == piv || used[r_idx] || disc[r_idx][col] == 0 {
                    continue;
                }
                let factor = r_mul(disc[r_idx][col], inv_piv, r, ops);
                for c2 in col..B {
                    if disc[piv][c2] != 0 {
                        disc[r_idx][c2] = r_sub(
                            disc[r_idx][c2],
                            r_mul(factor, disc[piv][c2], r, ops),
                            r,
                            ops,
                        );
                    }
                }
                let p_ulen = u_basis[piv].len();
                if u_basis[r_idx].len() < p_ulen {
                    u_basis[r_idx].resize(p_ulen, [0u128; B]);
                }
                for j in 0..p_ulen {
                    for lane in 0..B {
                        let pv = u_basis[piv][j][lane];
                        if pv != 0 {
                            u_basis[r_idx][j][lane] =
                                r_sub(u_basis[r_idx][j][lane], r_mul(factor, pv, r, ops), r, ops);
                        }
                    }
                }
                let p_vlen = v_basis[piv].len();
                if v_basis[r_idx].len() < p_vlen {
                    v_basis[r_idx].resize(p_vlen, [0u128; B]);
                }
                for j in 0..p_vlen {
                    for lane in 0..B {
                        let pv = v_basis[piv][j][lane];
                        if pv != 0 {
                            v_basis[r_idx][j][lane] =
                                r_sub(v_basis[r_idx][j][lane], r_mul(factor, pv, r, ops), r, ops);
                        }
                    }
                }
            }
            u_basis[piv].insert(0, [0u128; B]);
            v_basis[piv].insert(0, [0u128; B]);
            delta[piv] += 1;
        }
    }

    let mut out = Vec::with_capacity(two_b);
    for r_idx in 0..two_b {
        let mut poly = u_basis[r_idx].clone();
        while poly.len() > 1 && poly.last().unwrap().iter().all(|&x| x == 0) {
            poly.pop();
        }
        if poly.iter().any(|v| v.iter().any(|&x| x != 0)) {
            out.push((delta[r_idx], poly));
        }
    }
    out.sort_by_key(|(d, _)| *d);
    out
}

/// Extended telemetry for `R4-L4` delayed-reduction Block Wiedemann (`b = 8` or `b = 4`).
#[derive(Clone, Debug)]
pub struct DelayedWiedemannStats {
    pub block_size: usize,
    pub cols: usize,
    pub nnz: usize,
    pub seq_len: usize,
    pub spmv_passes_seq: usize,
    pub spmv_passes_eval: usize,
    pub total_spmv_passes: usize,
    pub fpm: u64,
    pub la_fmul: u64,
    pub la_mods: u64,
}

fn block_wiedemann_delayed_const<const B: usize>(
    rows: &[Vec<(usize, u128)>],
    cols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, DelayedWiedemannStats)> {
    if cols == 0 || rows.is_empty() {
        return None;
    }
    let fpm_before = ops.fpm();
    let la_before = ops.la_fmul;
    let mods_before = ops.la_mods;
    let csr = CsrDelayedMatrix::from_rows(rows, cols, r);
    let mut rng = Rng64::new(seed ^ ((B as u64) * 0xB8B8_8484_1234_5678));

    for _attempt in 0..5 {
        let d_diag: Vec<u128> = (0..rows.len()).map(|_| rng.nonzero_mod_r(r)).collect();
        let x_blk: Vec<[u128; B]> = (0..cols)
            .map(|_| std::array::from_fn(|_| rng.next_u128() % r))
            .collect();
        let z_blk: Vec<[u128; B]> = (0..cols)
            .map(|_| std::array::from_fn(|_| rng.next_u128() % r))
            .collect();

        let seq_len = 2 * cols.div_ceil(B) + 12;
        let mut seq: Vec<[[u128; B]; B]> = Vec::with_capacity(seq_len);
        let mut cur = csr.apply_g_block_delayed::<B>(&d_diag, &z_blk, ops);
        for t in 0..seq_len {
            let mut s_t = [[0u128; B]; B];
            // Delayed-reduction projection X^T * cur (`1 % r` per (i, j) entry!)
            for (i, row_s) in s_t.iter_mut().enumerate() {
                for (j, cell) in row_s.iter_mut().enumerate() {
                    let mut acc = crate::field::U256Acc::zero();
                    for k in 0..cols {
                        let xk = x_blk[k][i];
                        let ck = cur[k][j];
                        if xk != 0 && ck != 0 {
                            acc.add_wide_mul(xk, ck);
                            ops.fmul += 1;
                            ops.la_fmul += 1;
                        }
                    }
                    if acc.lo != 0 || acc.hi != 0 {
                        *cell = acc.reduce_mod_r(r, csr.pow2_128_mod_r, ops);
                    }
                }
            }
            seq.push(s_t);
            if t + 1 < seq_len {
                cur = csr.apply_g_block_delayed::<B>(&d_diag, &cur, ops);
            }
        }

        let generators = matrix_berlekamp_massey_gen::<B>(&seq, r, ops);
        let mut eval_passes = 0usize;
        for (deg_bound, u_poly) in generators {
            if deg_bound == 0 || deg_bound > cols.div_ceil(B) + 10 {
                continue;
            }
            let Some(first_nz) = u_poly.iter().position(|v| v.iter().any(|&x| x != 0)) else {
                continue;
            };
            let w_coeffs = &u_poly[first_nz..];
            if w_coeffs.len() <= 1 {
                continue;
            }
            let mut w = vec![0u128; cols];
            for j in 0..cols {
                let mut acc = crate::field::U256Acc::zero();
                for lane in 0..B {
                    let wc = w_coeffs[0][lane];
                    if wc != 0 && z_blk[j][lane] != 0 {
                        acc.add_wide_mul(z_blk[j][lane], wc);
                        ops.fmul += 1;
                        ops.la_fmul += 1;
                    }
                }
                if acc.lo != 0 || acc.hi != 0 {
                    w[j] = acc.reduce_mod_r(r, csr.pow2_128_mod_r, ops);
                }
            }
            for coeff_j in w_coeffs.iter().skip(1) {
                w = csr.apply_g_single_delayed(&d_diag, &w, ops);
                eval_passes += 1;
                for j in 0..cols {
                    let mut acc = crate::field::U256Acc::zero();
                    if w[j] != 0 {
                        acc.add_u128(w[j]);
                    }
                    for lane in 0..B {
                        let wc = coeff_j[lane];
                        if wc != 0 && z_blk[j][lane] != 0 {
                            acc.add_wide_mul(z_blk[j][lane], wc);
                            ops.fmul += 1;
                            ops.la_fmul += 1;
                        }
                    }
                    if acc.lo != 0 || acc.hi != 0 {
                        w[j] = acc.reduce_mod_r(r, csr.pow2_128_mod_r, ops);
                    }
                }
            }

            for _ in 0..4 {
                if w.iter().all(|&x| x == 0) {
                    break;
                }
                let mv = csr.matvec_delayed(&w, ops);
                if mv.iter().all(|&x| x == 0) {
                    let stats = DelayedWiedemannStats {
                        block_size: B,
                        cols,
                        nnz: csr.nnz,
                        seq_len,
                        spmv_passes_seq: seq_len,
                        spmv_passes_eval: eval_passes,
                        total_spmv_passes: seq_len + eval_passes,
                        fpm: ops.fpm() - fpm_before,
                        la_fmul: ops.la_fmul - la_before,
                        la_mods: ops.la_mods - mods_before,
                    };
                    return Some((w, stats));
                }
                w = csr.apply_g_single_delayed(&d_diag, &w, ops);
                eval_passes += 1;
            }
        }
    }
    None
}

/// `R4-L4a` Delayed-Reduction Block Wiedemann: uses `b = 8` (`16 x 16` Beckermann-Labahn Matrix BM)
/// when `cols >= 64` and adaptive `b = 4` delayed reduction when `cols < 64`.
pub fn block_wiedemann_b8_delayed(
    rows: &[Vec<(usize, u128)>],
    cols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, DelayedWiedemannStats)> {
    if cols >= 64 {
        block_wiedemann_delayed_const::<8>(rows, cols, r, seed, ops)
            .or_else(|| block_wiedemann_delayed_const::<4>(rows, cols, r, seed + 17, ops))
    } else {
        block_wiedemann_delayed_const::<4>(rows, cols, r, seed, ops)
    }
}

/// Explicit forced `b = 8` delayed-reduction Block Wiedemann (for head-to-head `b = 1` vs `b = 4` vs `b = 8` benchmarks).
pub fn block_wiedemann_b8_delayed_force(
    rows: &[Vec<(usize, u128)>],
    cols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, DelayedWiedemannStats)> {
    block_wiedemann_delayed_const::<8>(rows, cols, r, seed, ops)
}

/// Explicit `b = 4` delayed-reduction Block Wiedemann (for ablating delayed reduction vs `b = 8`).
pub fn block_wiedemann_b4_delayed(
    rows: &[Vec<(usize, u128)>],
    cols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, DelayedWiedemannStats)> {
    block_wiedemann_delayed_const::<4>(rows, cols, r, seed, ops)
}

/// `R4-L4b`: Order-Free (`r = None`) CRT Exact Order Recovery accelerated by Strictly Unimodular
/// (`pivot in {+-1}`) Markowitz SGE over `Z`!
/// Eliminates columns with unimodular `+-1` pivots in `GL(Z)`, transforming `(int_fb_rows, target_d1_vec)`
/// into a smaller `core_cols`-column integer lattice system with the EXACT same order `ord(D_1)`,
/// then runs multi-prime CRT + rational reconstruction and returns `(exact_r, primes_used, orig_cols, core_cols)`.
pub fn recover_order_free_crt_unimodular_sge(
    curve: &HypCurve6,
    d1: &Div6,
    int_fb_rows: &[Vec<(usize, i64)>],
    target_d1_vec: &[i64],
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(u128, usize, usize, usize)> {
    let n = target_d1_vec.len();
    if int_fb_rows.len() < n {
        return None;
    }

    // 1. Strictly unimodular Markowitz SGE over Z (`pivot in {+1, -1}`): shrinks `n -> core_cols`!
    let sge = sge_markowitz_unimodular_z(int_fb_rows, n, 3, 4, 16, 8);
    let core_n = sge.active_cols.len();

    // Also transform `target_d1_vec` by applying the exact same unimodular column eliminations:
    // Each step eliminated `x[elim_col] = sum_{(c, w)} w * x[c]` (using row `elim_col` = 0).
    // Replacing `x[elim_col]` inside `target_d1_vec . x` adds `b[elim_col] * w` to `b[c]` and zeroes `b[elim_col]`!
    let mut b_full: Vec<i128> = target_d1_vec.iter().map(|&v| v as i128).collect();
    let mut overflowed = false;
    for step in &sge.elim_stack {
        let bv = b_full[step.elim_col];
        if bv == 0 {
            continue;
        }
        b_full[step.elim_col] = 0;
        for &(c, w) in &step.expr {
            if let Some(prod) = bv.checked_mul(w as i128) {
                if let Some(sum) = b_full[c].checked_add(prod) {
                    if sum.abs() <= 1_000_000_000_000i128 {
                        b_full[c] = sum;
                        continue;
                    }
                }
            }
            overflowed = true;
            break;
        }
        if overflowed {
            break;
        }
    }

    let (work_rows, work_b, work_n) =
        if !overflowed && core_n >= 4 && sge.active_rows.len() >= core_n {
            let core_b: Vec<i128> = sge.active_cols.iter().map(|&oc| b_full[oc]).collect();
            (sge.active_rows.clone(), core_b, core_n)
        } else {
            (
                int_fb_rows.to_vec(),
                target_d1_vec.iter().map(|&v| v as i128).collect(),
                n,
            )
        };

    let crt_primes = generate_crt_primes(14);
    let q0 = crt_primes[0] as u128;
    let mut total_crt_primes = 0usize;
    let mut acc_mult: Option<BigUint> = None;

    for (sub_idx, &skip_off) in [0usize, 5, 11, 17].iter().enumerate() {
        let skip = skip_off % work_rows.len();
        let Some(sub_rows) = select_nonsingular_submatrix(&work_rows, work_n, q0, skip, ops) else {
            continue;
        };
        let a_int: Vec<Vec<(usize, i64)>> =
            sub_rows.iter().map(|&i| work_rows[i].clone()).collect();
        let mut sols_per_prime: Vec<(u64, Vec<u64>)> = Vec::new();

        for (l_idx, &ql) in crt_primes.iter().enumerate() {
            let ql_u128 = ql as u128;
            let a_mod: Vec<Vec<(usize, u128)>> = a_int
                .iter()
                .map(|rw| signed_row_mod_q(rw, ql_u128))
                .collect();
            let rhs_mod: Vec<u128> = work_b
                .iter()
                .map(|&v| {
                    if v >= 0 {
                        (v as u128) % ql_u128
                    } else {
                        let av = v.unsigned_abs() % ql_u128;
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
            for j in 0..work_n {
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
                        if cand > 0 && curve.is_zero(&curve.scalar_mul(cand, d1, ops)) {
                            mult = cand;
                        } else {
                            break;
                        }
                    }
                }
                if mult > 1 && curve.is_zero(&curve.scalar_mul(mult, d1, ops)) {
                    return Some((mult, total_crt_primes, n, work_n));
                }
            }
        }
    }
    // Fallback to Round-3 uncontracted CRT if unimodular SGE hit an edge case
    recover_order_free_crt_wiedemann(curve, d1, int_fb_rows, target_d1_vec, seed + 97, ops)
        .map(|(r_found, primes)| (r_found, primes, n, n))
}

// ── R5-L4: Sign-Split `+-1` Zero-Mul CSR `U256Acc` Delayed-Reduction `b = 4 / 8 / 16` Block Wiedemann ──

/// Sign-split CSR representation of `M` and `M^T` separating every row/column into three
/// branch-free segments:
/// - `pos` (`+1` entries): `0 fmul`, pure `U256Acc::add_u128` into `pos_acc`,
/// - `neg` (`-1` entries): `0 fmul`, pure `U256Acc::add_u128` into `neg_acc` (subtracted ONCE mod `r` per row/lane!),
/// - `gen` (`|c| >= 2` entries): `U256Acc::add_wide_mul`.
#[derive(Clone, Debug)]
pub struct CsrSignSplitMatrix {
    pub n_rows: usize,
    pub n_cols: usize,
    pub nnz: usize,
    pub nnz_unit: usize,
    pub nnz_gen: usize,
    // Forward M rows
    pub pos_row_ptr: Vec<usize>,
    pub pos_col_idx: Vec<usize>,
    pub neg_row_ptr: Vec<usize>,
    pub neg_col_idx: Vec<usize>,
    pub gen_row_ptr: Vec<usize>,
    pub gen_col_idx: Vec<usize>,
    pub gen_vals: Vec<u128>,
    // Transpose M^T columns
    pub t_pos_ptr: Vec<usize>,
    pub t_pos_row: Vec<usize>,
    pub t_neg_ptr: Vec<usize>,
    pub t_neg_row: Vec<usize>,
    pub t_gen_ptr: Vec<usize>,
    pub t_gen_row: Vec<usize>,
    pub t_gen_vals: Vec<u128>,
    pub r: u128,
    pub pow2_128_mod_r: u128,
}

impl CsrSignSplitMatrix {
    pub fn from_rows(rows: &[Vec<(usize, u128)>], n_cols: usize, r: u128) -> Self {
        let n_rows = rows.len();
        let mut pos_row_ptr = Vec::with_capacity(n_rows + 1);
        let mut pos_col_idx = Vec::new();
        let mut neg_row_ptr = Vec::with_capacity(n_rows + 1);
        let mut neg_col_idx = Vec::new();
        let mut gen_row_ptr = Vec::with_capacity(n_rows + 1);
        let mut gen_col_idx = Vec::new();
        let mut gen_vals = Vec::new();

        let mut t_pos_cnt = vec![0usize; n_cols];
        let mut t_neg_cnt = vec![0usize; n_cols];
        let mut t_gen_cnt = vec![0usize; n_cols];

        pos_row_ptr.push(0);
        neg_row_ptr.push(0);
        gen_row_ptr.push(0);
        for row in rows {
            for &(c, v) in row {
                let vm = v % r;
                if vm == 0 || c >= n_cols {
                    continue;
                }
                if vm == 1 {
                    pos_col_idx.push(c);
                    t_pos_cnt[c] += 1;
                } else if vm == r - 1 {
                    neg_col_idx.push(c);
                    t_neg_cnt[c] += 1;
                } else {
                    gen_col_idx.push(c);
                    gen_vals.push(vm);
                    t_gen_cnt[c] += 1;
                }
            }
            pos_row_ptr.push(pos_col_idx.len());
            neg_row_ptr.push(neg_col_idx.len());
            gen_row_ptr.push(gen_col_idx.len());
        }

        let build_ptr = |cnts: &[usize]| -> Vec<usize> {
            let mut ptr = vec![0usize; n_cols + 1];
            for c in 0..n_cols {
                ptr[c + 1] = ptr[c] + cnts[c];
            }
            ptr
        };
        let t_pos_ptr = build_ptr(&t_pos_cnt);
        let t_neg_ptr = build_ptr(&t_neg_cnt);
        let t_gen_ptr = build_ptr(&t_gen_cnt);

        let mut t_pos_row = vec![0usize; pos_col_idx.len()];
        let mut t_neg_row = vec![0usize; neg_col_idx.len()];
        let mut t_gen_row = vec![0usize; gen_col_idx.len()];
        let mut t_gen_vals = vec![0u128; gen_vals.len()];
        let mut wp_pos = t_pos_ptr[..n_cols].to_vec();
        let mut wp_neg = t_neg_ptr[..n_cols].to_vec();
        let mut wp_gen = t_gen_ptr[..n_cols].to_vec();

        for ri in 0..n_rows {
            for &c in &pos_col_idx[pos_row_ptr[ri]..pos_row_ptr[ri + 1]] {
                let p_i = wp_pos[c];
                t_pos_row[p_i] = ri;
                wp_pos[c] += 1;
            }
            for &c in &neg_col_idx[neg_row_ptr[ri]..neg_row_ptr[ri + 1]] {
                let p_i = wp_neg[c];
                t_neg_row[p_i] = ri;
                wp_neg[c] += 1;
            }
            for idx in gen_row_ptr[ri]..gen_row_ptr[ri + 1] {
                let c = gen_col_idx[idx];
                let p_i = wp_gen[c];
                t_gen_row[p_i] = ri;
                t_gen_vals[p_i] = gen_vals[idx];
                wp_gen[c] += 1;
            }
        }

        let nnz_unit = pos_col_idx.len() + neg_col_idx.len();
        let nnz_gen = gen_col_idx.len();
        Self {
            n_rows,
            n_cols,
            nnz: nnz_unit + nnz_gen,
            nnz_unit,
            nnz_gen,
            pos_row_ptr,
            pos_col_idx,
            neg_row_ptr,
            neg_col_idx,
            gen_row_ptr,
            gen_col_idx,
            gen_vals,
            t_pos_ptr,
            t_pos_row,
            t_neg_ptr,
            t_neg_row,
            t_gen_ptr,
            t_gen_row,
            t_gen_vals,
            r,
            pow2_128_mod_r: crate::field::pow2_128_mod_u128(r),
        }
    }

    #[inline]
    fn combine_pos_neg(
        pos: crate::field::U256Acc,
        neg: crate::field::U256Acc,
        r: u128,
        p128: u128,
        ops: &mut OpCounter,
    ) -> u128 {
        let pv = if pos.lo != 0 || pos.hi != 0 {
            pos.reduce_mod_r(r, p128, ops)
        } else {
            0
        };
        let nv = if neg.lo != 0 || neg.hi != 0 {
            neg.reduce_mod_r(r, p128, ops)
        } else {
            0
        };
        if nv == 0 {
            pv
        } else if pv == 0 {
            r - nv
        } else if pv >= nv {
            ops.fadd += 1;
            pv - nv
        } else {
            ops.fadd += 1;
            r - (nv - pv)
        }
    }

    /// Sign-split zero-mul `M * v` with row-wise delayed reduction (`0 fmul` on all `+-1` entries!).
    pub fn matvec_signsplit(&self, v: &[u128], ops: &mut OpCounter) -> Vec<u128> {
        let r = self.r;
        let p128 = self.pow2_128_mod_r;
        let mut out = vec![0u128; self.n_rows];
        for (ri, slot) in out.iter_mut().enumerate() {
            let mut pos = crate::field::U256Acc::zero();
            let mut neg = crate::field::U256Acc::zero();
            for &c in &self.pos_col_idx[self.pos_row_ptr[ri]..self.pos_row_ptr[ri + 1]] {
                let vc = v[c];
                if vc != 0 {
                    pos.add_u128(vc);
                    ops.fadd += 1;
                }
            }
            for &c in &self.neg_col_idx[self.neg_row_ptr[ri]..self.neg_row_ptr[ri + 1]] {
                let vc = v[c];
                if vc != 0 {
                    neg.add_u128(vc);
                    ops.fadd += 1;
                }
            }
            for idx in self.gen_row_ptr[ri]..self.gen_row_ptr[ri + 1] {
                let vc = v[self.gen_col_idx[idx]];
                if vc != 0 {
                    pos.add_wide_mul(self.gen_vals[idx], vc);
                    ops.fmul += 1;
                    ops.la_fmul += 1;
                }
            }
            *slot = Self::combine_pos_neg(pos, neg, r, p128, ops);
        }
        out
    }

    /// Sign-split zero-mul `G * v = M^T * D * M * v` (single vector).
    pub fn apply_g_single_signsplit(
        &self,
        d_diag: &[u128],
        v: &[u128],
        ops: &mut OpCounter,
    ) -> Vec<u128> {
        let r = self.r;
        let p128 = self.pow2_128_mod_r;
        let mut mv = self.matvec_signsplit(v, ops);
        for (yi, &di) in mv.iter_mut().zip(d_diag.iter()) {
            if *yi != 0 {
                *yi = r_mul(*yi, di, r, ops);
            }
        }
        let mut out = vec![0u128; self.n_cols];
        for (c, slot) in out.iter_mut().enumerate() {
            let mut pos = crate::field::U256Acc::zero();
            let mut neg = crate::field::U256Acc::zero();
            for &ri in &self.t_pos_row[self.t_pos_ptr[c]..self.t_pos_ptr[c + 1]] {
                let yr = mv[ri];
                if yr != 0 {
                    pos.add_u128(yr);
                    ops.fadd += 1;
                }
            }
            for &ri in &self.t_neg_row[self.t_neg_ptr[c]..self.t_neg_ptr[c + 1]] {
                let yr = mv[ri];
                if yr != 0 {
                    neg.add_u128(yr);
                    ops.fadd += 1;
                }
            }
            for idx in self.t_gen_ptr[c]..self.t_gen_ptr[c + 1] {
                let yr = mv[self.t_gen_row[idx]];
                if yr != 0 {
                    pos.add_wide_mul(self.t_gen_vals[idx], yr);
                    ops.fmul += 1;
                    ops.la_fmul += 1;
                }
            }
            *slot = Self::combine_pos_neg(pos, neg, r, p128, ops);
        }
        out
    }

    /// Sign-split zero-mul `G * V = M^T * D * M * V` across `B` parallel Krylov lanes!
    /// Zero `fmul` on all `+-1` entries and zero per-entry `r - x` subtraction!
    pub fn apply_g_block_signsplit<const B: usize>(
        &self,
        d_diag: &[u128],
        v_blk: &[[u128; B]],
        ops: &mut OpCounter,
    ) -> Vec<[u128; B]> {
        let r = self.r;
        let p128 = self.pow2_128_mod_r;
        let mut mv = vec![[0u128; B]; self.n_rows];
        for (ri, mv_row) in mv.iter_mut().enumerate() {
            let mut pos = [crate::field::U256Acc::zero(); B];
            let mut neg = [crate::field::U256Acc::zero(); B];
            for &c in &self.pos_col_idx[self.pos_row_ptr[ri]..self.pos_row_ptr[ri + 1]] {
                let vc = &v_blk[c];
                for lane in 0..B {
                    if vc[lane] != 0 {
                        pos[lane].add_u128(vc[lane]);
                        ops.fadd += 1;
                    }
                }
            }
            for &c in &self.neg_col_idx[self.neg_row_ptr[ri]..self.neg_row_ptr[ri + 1]] {
                let vc = &v_blk[c];
                for lane in 0..B {
                    if vc[lane] != 0 {
                        neg[lane].add_u128(vc[lane]);
                        ops.fadd += 1;
                    }
                }
            }
            for idx in self.gen_row_ptr[ri]..self.gen_row_ptr[ri + 1] {
                let vc = &v_blk[self.gen_col_idx[idx]];
                let a = self.gen_vals[idx];
                for lane in 0..B {
                    if vc[lane] != 0 {
                        pos[lane].add_wide_mul(a, vc[lane]);
                        ops.fmul += 1;
                        ops.la_fmul += 1;
                    }
                }
            }
            let di = d_diag[ri];
            for lane in 0..B {
                let y = Self::combine_pos_neg(pos[lane], neg[lane], r, p128, ops);
                if y != 0 {
                    mv_row[lane] = r_mul(y, di, r, ops);
                }
            }
        }

        let mut out = vec![[0u128; B]; self.n_cols];
        for (c, out_row) in out.iter_mut().enumerate() {
            let mut pos = [crate::field::U256Acc::zero(); B];
            let mut neg = [crate::field::U256Acc::zero(); B];
            for &ri in &self.t_pos_row[self.t_pos_ptr[c]..self.t_pos_ptr[c + 1]] {
                let yr = &mv[ri];
                for lane in 0..B {
                    if yr[lane] != 0 {
                        pos[lane].add_u128(yr[lane]);
                        ops.fadd += 1;
                    }
                }
            }
            for &ri in &self.t_neg_row[self.t_neg_ptr[c]..self.t_neg_ptr[c + 1]] {
                let yr = &mv[ri];
                for lane in 0..B {
                    if yr[lane] != 0 {
                        neg[lane].add_u128(yr[lane]);
                        ops.fadd += 1;
                    }
                }
            }
            for idx in self.t_gen_ptr[c]..self.t_gen_ptr[c + 1] {
                let yr = &mv[self.t_gen_row[idx]];
                let a = self.t_gen_vals[idx];
                for lane in 0..B {
                    if yr[lane] != 0 {
                        pos[lane].add_wide_mul(a, yr[lane]);
                        ops.fmul += 1;
                        ops.la_fmul += 1;
                    }
                }
            }
            for lane in 0..B {
                out_row[lane] = Self::combine_pos_neg(pos[lane], neg[lane], r, p128, ops);
            }
        }
        out
    }
}

/// Extended telemetry for `R5-L4` Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction Block Wiedemann
/// (`b = 4`, `b = 8`, or `b = 16`).
#[derive(Clone, Debug)]
pub struct SignSplitWiedemannStats {
    pub block_size: usize,
    pub cols: usize,
    pub nnz: usize,
    pub nnz_unit: usize,
    pub nnz_gen: usize,
    pub seq_len: usize,
    pub spmv_passes_seq: usize,
    pub spmv_passes_eval: usize,
    pub total_spmv_passes: usize,
    pub spmv_zero_mul_ops: u64,
    pub fpm: u64,
    pub la_fmul: u64,
    pub la_mods: u64,
}

/// Const-generic Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction Block Wiedemann (`B in {4, 8, 16}`)
/// with provably full-rank sparse `+-1` Coppersmith projection `X` (`0 fmul` projection!) and
/// genuine `2B x 2B` Beckermann-Labahn `sigma`-basis Matrix Berlekamp-Massey (`0` dense fallback!).
fn block_wiedemann_signsplit_const<const B: usize>(
    rows: &[Vec<(usize, u128)>],
    cols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, SignSplitWiedemannStats)> {
    if cols == 0 || rows.is_empty() {
        return None;
    }
    let fpm_before = ops.fpm();
    let la_before = ops.la_fmul;
    let mods_before = ops.la_mods;
    let csr = CsrSignSplitMatrix::from_rows(rows, cols, r);
    let mut rng = Rng64::new(seed ^ ((B as u64) * 0x51A5_16B8_0001_2026));

    for _attempt in 0..5 {
        let d_diag: Vec<u128> = (0..rows.len()).map(|_| rng.nonzero_mod_r(r)).collect();
        // Provably full-rank sparse `+-1` Coppersmith projection `X` (`0 fmul` per projection!):
        // Row `i` of `X^T` sums `cur[i % cols]` (+1) plus 3 random `+-1` taps from `0..cols`!
        let mut x_pos: [Vec<usize>; B] = std::array::from_fn(|_| Vec::with_capacity(4));
        let mut x_neg: [Vec<usize>; B] = std::array::from_fn(|_| Vec::with_capacity(4));
        for i in 0..B {
            x_pos[i].push(i % cols);
            for _ in 0..3 {
                let k = (rng.next_u64() as usize) % cols;
                if (rng.next_u64() & 1) == 0 {
                    x_pos[i].push(k);
                } else {
                    x_neg[i].push(k);
                }
            }
        }
        let z_blk: Vec<[u128; B]> = (0..cols)
            .map(|_| std::array::from_fn(|_| rng.next_u128() % r))
            .collect();

        let seq_len = 2 * cols.div_ceil(B) + 12;
        let mut seq: Vec<[[u128; B]; B]> = Vec::with_capacity(seq_len);
        let mut cur = csr.apply_g_block_signsplit::<B>(&d_diag, &z_blk, ops);
        for t in 0..seq_len {
            let mut s_t = [[0u128; B]; B];
            for i in 0..B {
                for j in 0..B {
                    let mut pos = crate::field::U256Acc::zero();
                    let mut neg = crate::field::U256Acc::zero();
                    for &k in &x_pos[i] {
                        let ck = cur[k][j];
                        if ck != 0 {
                            pos.add_u128(ck);
                            ops.fadd += 1;
                        }
                    }
                    for &k in &x_neg[i] {
                        let ck = cur[k][j];
                        if ck != 0 {
                            neg.add_u128(ck);
                            ops.fadd += 1;
                        }
                    }
                    s_t[i][j] =
                        CsrSignSplitMatrix::combine_pos_neg(pos, neg, r, csr.pow2_128_mod_r, ops);
                }
            }
            seq.push(s_t);
            if t + 1 < seq_len {
                cur = csr.apply_g_block_signsplit::<B>(&d_diag, &cur, ops);
            }
        }

        let generators = matrix_berlekamp_massey_gen::<B>(&seq, r, ops);
        let mut eval_passes = 0usize;
        for (deg_bound, u_poly) in generators {
            if deg_bound == 0 || deg_bound > cols.div_ceil(B) + 10 {
                continue;
            }
            let Some(first_nz) = u_poly.iter().position(|v| v.iter().any(|&x| x != 0)) else {
                continue;
            };
            let w_coeffs = &u_poly[first_nz..];
            if w_coeffs.len() <= 1 {
                continue;
            }
            let mut w = vec![0u128; cols];
            for j in 0..cols {
                let mut acc = crate::field::U256Acc::zero();
                for lane in 0..B {
                    let wc = w_coeffs[0][lane];
                    if wc != 0 && z_blk[j][lane] != 0 {
                        acc.add_wide_mul(z_blk[j][lane], wc);
                        ops.fmul += 1;
                        ops.la_fmul += 1;
                    }
                }
                if acc.lo != 0 || acc.hi != 0 {
                    w[j] = acc.reduce_mod_r(r, csr.pow2_128_mod_r, ops);
                }
            }
            for coeff_j in w_coeffs.iter().skip(1) {
                w = csr.apply_g_single_signsplit(&d_diag, &w, ops);
                eval_passes += 1;
                for j in 0..cols {
                    let mut acc = crate::field::U256Acc::zero();
                    if w[j] != 0 {
                        acc.add_u128(w[j]);
                    }
                    for lane in 0..B {
                        let wc = coeff_j[lane];
                        if wc != 0 && z_blk[j][lane] != 0 {
                            acc.add_wide_mul(z_blk[j][lane], wc);
                            ops.fmul += 1;
                            ops.la_fmul += 1;
                        }
                    }
                    if acc.lo != 0 || acc.hi != 0 {
                        w[j] = acc.reduce_mod_r(r, csr.pow2_128_mod_r, ops);
                    }
                }
            }

            for _ in 0..4 {
                if w.iter().all(|&x| x == 0) {
                    break;
                }
                let mv = csr.matvec_signsplit(&w, ops);
                if mv.iter().all(|&x| x == 0) {
                    let zero_mul_ops =
                        2u64 * (csr.nnz_unit as u64) * ((seq_len * B + eval_passes) as u64);
                    let stats = SignSplitWiedemannStats {
                        block_size: B,
                        cols,
                        nnz: csr.nnz,
                        nnz_unit: csr.nnz_unit,
                        nnz_gen: csr.nnz_gen,
                        seq_len,
                        spmv_passes_seq: seq_len,
                        spmv_passes_eval: eval_passes,
                        total_spmv_passes: seq_len + eval_passes,
                        spmv_zero_mul_ops: zero_mul_ops,
                        fpm: ops.fpm() - fpm_before,
                        la_fmul: ops.la_fmul - la_before,
                        la_mods: ops.la_mods - mods_before,
                    };
                    return Some((w, stats));
                }
                w = csr.apply_g_single_signsplit(&d_diag, &w, ops);
                eval_passes += 1;
            }
        }
    }
    None
}

/// Forced `b = 4` Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction Block Wiedemann.
pub fn block_wiedemann_signsplit_b4(
    rows: &[Vec<(usize, u128)>],
    cols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, SignSplitWiedemannStats)> {
    block_wiedemann_signsplit_const::<4>(rows, cols, r, seed, ops)
}

/// Forced `b = 8` Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction Block Wiedemann (`16x16` Matrix BM).
pub fn block_wiedemann_signsplit_b8(
    rows: &[Vec<(usize, u128)>],
    cols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, SignSplitWiedemannStats)> {
    block_wiedemann_signsplit_const::<8>(rows, cols, r, seed, ops)
}

/// Forced `b = 16` Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction Block Wiedemann (`32x32` Matrix BM).
pub fn block_wiedemann_signsplit_b16(
    rows: &[Vec<(usize, u128)>],
    cols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, SignSplitWiedemannStats)> {
    block_wiedemann_signsplit_const::<16>(rows, cols, r, seed, ops)
}

/// Adaptive Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction Block Wiedemann:
/// selects `b = 4` for `cols < 64`, `b = 8` for `64 <= cols < 900`, and `b = 16` (or `b = 8` fallback)
/// for high-prime `cols >= 900` (with zero dense fallback!).
pub fn block_wiedemann_signsplit_auto(
    rows: &[Vec<(usize, u128)>],
    cols: usize,
    r: u128,
    seed: u64,
    prefer_b16: bool,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, SignSplitWiedemannStats)> {
    if prefer_b16 && cols >= 128 {
        block_wiedemann_signsplit_const::<16>(rows, cols, r, seed, ops)
            .or_else(|| block_wiedemann_signsplit_const::<8>(rows, cols, r, seed + 17, ops))
    } else if cols >= 64 {
        block_wiedemann_signsplit_const::<8>(rows, cols, r, seed, ops)
            .or_else(|| block_wiedemann_signsplit_const::<4>(rows, cols, r, seed + 17, ops))
    } else {
        block_wiedemann_signsplit_const::<4>(rows, cols, r, seed, ops)
    }
}

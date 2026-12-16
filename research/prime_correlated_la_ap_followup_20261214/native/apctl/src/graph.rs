//! Signed-graph structure of a weight-2 relation matrix.
//!
//! A row `s_i e_i + s_j e_j` is a signed edge `{i, j}`. A *switching* is a map `sigma : V -> {+1,-1}`
//! acting by `e_v -> sigma(v) e_v`; a component is **balanced** when some switching turns every one of its
//! edges into a `(+1,-1)` pair, i.e. into an ordinary graph incidence row. Over a field of characteristic
//! != 2 this gives (identity I of PROTOCOL.md):
//!
//! ```text
//! rank = (# non-isolated columns) - (# balanced components containing at least one edge)
//! ```
//!
//! because a balanced component of `k` columns contributes `k-1` independent rows (a tree's worth) and an
//! unbalanced one contributes `k`. `rank_uf` below computes the right-hand side; `crate::linalg::rank_fp`
//! computes the left-hand side by exact elimination over `F_r`, and the run driver asserts they agree.
use crate::harvest::Row;
use std::collections::HashSet;

/// Union-find over columns carrying the switching parity relative to the component root.
pub struct Switching {
    parent: Vec<usize>,
    rank: Vec<u32>,
    /// parity[v] = sigma(v) * sigma(root(v)), in {+1,-1}
    parity: Vec<i8>,
    unbalanced: Vec<bool>,
}

impl Switching {
    pub fn new(n: usize) -> Switching {
        Switching {
            parent: (0..n).collect(),
            rank: vec![0; n],
            parity: vec![1; n],
            unbalanced: vec![false; n],
        }
    }
    /// Returns (root, parity of v relative to that root).
    pub fn find(&mut self, v: usize) -> (usize, i8) {
        if self.parent[v] == v {
            return (v, 1);
        }
        let (root, pp) = self.find(self.parent[v]);
        self.parent[v] = root;
        self.parity[v] *= pp;
        (root, self.parity[v])
    }
    /// Add the signed edge; `w = -s_i * s_j` is the required `sigma(j)/sigma(i)`.
    pub fn add_edge(&mut self, i: usize, j: usize, si: i8, sj: i8) {
        let w = -si * sj;
        let (ri, pi) = self.find(i);
        let (rj, pj) = self.find(j);
        if ri == rj {
            // consistency: sigma(j) = w sigma(i)  <=>  pj = w * pi (both relative to the same root)
            if pj != w * pi {
                self.unbalanced[ri] = true;
            }
            return;
        }
        // Attach the shallower root under the deeper one. With sigma(v) = parity[v] * sigma(root(v)), the
        // edge constraint sigma(j) = w sigma(i) gives sigma(root j) / sigma(root i) = w * pi * pj, and since
        // every parity is its own inverse the new parity of whichever root is attached is w * pi * pj either
        // way.
        let factor = w * pi * pj;
        let (lo, hi) = if self.rank[ri] < self.rank[rj] { (ri, rj) } else { (rj, ri) };
        self.parent[lo] = hi;
        self.parity[lo] = factor;
        if self.rank[lo] == self.rank[hi] {
            self.rank[hi] += 1;
        }
        if self.unbalanced[lo] {
            self.unbalanced[hi] = true;
        }
        self.unbalanced[lo] = false;
    }
    pub fn is_unbalanced_root(&self, root: usize) -> bool {
        self.unbalanced[root]
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GraphStats {
    pub cols_touched: usize,
    pub components: usize,
    pub balanced: usize,
    pub tree_components: usize,
    pub giant: usize,
    pub rank_uf: usize,
    pub distinct_pairs: usize,
    pub core_rows: usize,
    pub sge_muls: u64,
    pub peak_nnz: usize,
}

/// All exact graph statistics of a weight-2 relation matrix.
pub fn graph_stats(rows: &[Row], n_cols: usize) -> GraphStats {
    let mut deg = vec![0usize; n_cols];
    let mut pairs: HashSet<(usize, usize)> = HashSet::with_capacity(rows.len());
    let mut uf = Switching::new(n_cols);
    for row in rows {
        assert_eq!(row.len(), 2, "graph_stats needs weight-2 rows");
        let (i, si) = row[0];
        let (j, sj) = row[1];
        deg[i] += 1;
        deg[j] += 1;
        pairs.insert((i.min(j), i.max(j)));
        uf.add_edge(i, j, si, sj);
    }
    let cols_touched = deg.iter().filter(|&&d| d > 0).count();
    let (sge_muls, peak_nnz) = markowitz_sge(rows, n_cols);
    // component sizes and edge counts, keyed by root
    let mut size: Vec<usize> = vec![0; n_cols];
    let mut roots: Vec<usize> = Vec::new();
    for (v, &dv) in deg.iter().enumerate() {
        if dv == 0 {
            continue;
        }
        let (r, _) = uf.find(v);
        if size[r] == 0 {
            roots.push(r);
        }
        size[r] += 1;
    }
    let mut edges: Vec<usize> = vec![0; n_cols];
    for &(i, _) in pairs.iter() {
        let (r, _) = uf.find(i);
        edges[r] += 1;
    }
    let components = roots.len();
    let mut balanced = 0usize;
    let mut tree_components = 0usize;
    let mut giant = 0usize;
    for &r in &roots {
        if !uf.is_unbalanced_root(r) {
            balanced += 1;
        }
        if edges[r] + 1 == size[r] {
            tree_components += 1;
        }
        giant = giant.max(size[r]);
    }
    GraphStats {
        cols_touched,
        components,
        balanced,
        tree_components,
        giant,
        rank_uf: cols_touched - balanced,
        distinct_pairs: pairs.len(),
        core_rows: core_rows(rows, n_cols),
        sge_muls,
        peak_nnz,
    }
}

/// Post-hoc mechanism diagnostic (chosen after the frozen panels were read, and labelled as such).
///
/// For each connected component containing at least one edge, returns `(size, span)` where `size` is the
/// number of columns in it and `span = max_col - min_col + 1`. A component whose columns form a contiguous
/// run of factor-base indices has `span == size`; one spread uniformly over the base has `span` close to
/// `n_cols`. The ratio `span / size` therefore separates "the edges are confined to blocks of neighbouring
/// x-coordinates" from "the edges are spread and the graph merely happens to be sparse".
pub fn component_spans(rows: &[Row], n_cols: usize) -> Vec<(usize, usize)> {
    let mut uf = Switching::new(n_cols);
    let mut deg = vec![0usize; n_cols];
    for row in rows {
        let (i, si) = row[0];
        let (j, sj) = row[1];
        deg[i] += 1;
        deg[j] += 1;
        uf.add_edge(i, j, si, sj);
    }
    let mut acc: std::collections::BTreeMap<usize, (usize, usize, usize)> = std::collections::BTreeMap::new();
    for (v, &dv) in deg.iter().enumerate() {
        if dv == 0 {
            continue;
        }
        let (r, _) = uf.find(v);
        let e = acc.entry(r).or_insert((0, usize::MAX, 0));
        e.0 += 1;
        e.1 = e.1.min(v);
        e.2 = e.2.max(v);
    }
    acc.values().map(|&(size, lo, hi)| (size, hi - lo + 1)).collect()
}

/// Exact structured Gaussian elimination with Markowitz pivoting, as isogeny-labs/crypto#8148 defines it:
/// pivot = argmin `(row_len - 1)(col_deg - 1)` over the nonzero entries of unused rows, ties broken towards
/// the smallest `(row, column)`; `sge_muls` = total multiply-subtract updates = the sum, over the rows
/// eliminated at each step, of the pivot row's length; `peak_nnz` = the largest total nonzero count reached.
///
/// This is an **independent re-implementation of the same definition**, written from the statistic's
/// description rather than from that crate's code, so its `iid` values can be read against the published
/// ones. Only the sparsity pattern matters for both counters, so the elimination is tracked on supports.
pub fn markowitz_sge(rows: &[Row], n_cols: usize) -> (u64, usize) {
    let mut supp: Vec<Vec<usize>> = rows
        .iter()
        .map(|r| {
            let mut v: Vec<usize> = r.iter().map(|&(c, _)| c).collect();
            v.sort_unstable();
            v
        })
        .collect();
    // deg[c] = number of *unused* rows whose current support contains c, maintained incrementally.
    let mut deg = vec![0usize; n_cols];
    let mut incident: Vec<Vec<usize>> = vec![Vec::new(); n_cols];
    for (ri, r) in supp.iter().enumerate() {
        for &c in r {
            deg[c] += 1;
            incident[c].push(ri);
        }
    }
    let mut used = vec![false; rows.len()];
    let mut nnz: usize = supp.iter().map(|r| r.len()).sum();
    let mut peak = nnz;
    let mut muls: u64 = 0;
    loop {
        // Pivot = argmin (row_len - 1)(col_deg - 1), ties to the smallest (row, column). Rows are scanned
        // in increasing order and columns within a row in increasing order, so the first entry attaining
        // the minimum score is already the tie-break winner; score 0 is minimal, so finding one ends the
        // scan immediately. That keeps the common case linear instead of quadratic.
        let mut best: Option<(usize, usize, usize)> = None; // (score, row, col)
        'scan: for (ri, r) in supp.iter().enumerate() {
            if used[ri] || r.is_empty() {
                continue;
            }
            for &c in r {
                let score = (r.len() - 1) * deg[c].saturating_sub(1);
                let better = match best {
                    Some((s, _, _)) => score < s,
                    None => true,
                };
                if better {
                    best = Some((score, ri, c));
                    if score == 0 {
                        break 'scan;
                    }
                }
            }
        }
        let (_, pr, pc) = match best {
            Some(b) => b,
            None => break,
        };
        let plen = supp[pr].len();
        let targets: Vec<usize> = incident[pc]
            .iter()
            .copied()
            .filter(|&q| q != pr && !used[q] && supp[q].binary_search(&pc).is_ok())
            .collect();
        for q in targets {
            muls += plen as u64;
            // Generic sparsity pattern of row_q <- row_q - f * row_pivot: the symmetric-difference-style
            // merge of the two supports with the pivot column cancelled. No other cancellation is assumed,
            // which is the same convention the published statistic uses.
            let old = std::mem::take(&mut supp[q]);
            let before = old.len();
            let mut merged: Vec<usize> = Vec::with_capacity(before + plen);
            let (mut i, mut j) = (0usize, 0usize);
            while i < old.len() || j < plen {
                let a = old.get(i).copied();
                let b = supp[pr].get(j).copied();
                match (a, b) {
                    (Some(x), Some(y)) if x == y => {
                        if x != pc {
                            merged.push(x);
                        }
                        i += 1;
                        j += 1;
                    }
                    (Some(x), Some(y)) if x < y => {
                        merged.push(x);
                        i += 1;
                    }
                    (Some(_), Some(y)) => {
                        merged.push(y);
                        j += 1;
                    }
                    (Some(x), None) => {
                        merged.push(x);
                        i += 1;
                    }
                    (None, Some(y)) => {
                        merged.push(y);
                        j += 1;
                    }
                    (None, None) => break,
                }
            }
            // degree bookkeeping for the columns this row gained or lost
            for &c in &old {
                if merged.binary_search(&c).is_err() {
                    deg[c] -= 1;
                }
            }
            for &c in &merged {
                if old.binary_search(&c).is_err() {
                    deg[c] += 1;
                    incident[c].push(q);
                }
            }
            nnz = nnz + merged.len() - before;
            peak = peak.max(nnz);
            supp[q] = merged;
        }
        used[pr] = true;
        for &c in &supp[pr] {
            deg[c] -= 1;
        }
        nnz -= plen;
    }
    (muls, peak)
}

/// 2-core: peel columns of degree <= 1 together with their rows, iterated to a fixpoint.
/// Returns the number of surviving rows.
pub fn core_rows(rows: &[Row], n_cols: usize) -> usize {
    let mut alive = vec![true; rows.len()];
    let mut deg = vec![0usize; n_cols];
    let mut incident: Vec<Vec<usize>> = vec![Vec::new(); n_cols];
    for (ri, row) in rows.iter().enumerate() {
        for &(c, _) in row {
            deg[c] += 1;
            incident[c].push(ri);
        }
    }
    let mut queue: Vec<usize> = (0..n_cols).filter(|&c| deg[c] == 1).collect();
    while let Some(c) = queue.pop() {
        if deg[c] != 1 {
            continue;
        }
        let ri = match incident[c].iter().copied().find(|&r| alive[r]) {
            Some(r) => r,
            None => continue,
        };
        alive[ri] = false;
        for &(cc, _) in &rows[ri] {
            deg[cc] -= 1;
            if deg[cc] == 1 {
                queue.push(cc);
            }
        }
    }
    alive.iter().filter(|&&a| a).count()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::harvest::normalize;

    fn r(i: usize, si: i8, j: usize, sj: i8) -> Row {
        normalize(vec![(i, si), (j, sj)])
    }

    #[test]
    fn a_path_is_one_balanced_tree() {
        // 0-1-2-3 with ordinary incidence signs
        let rows = vec![r(0, 1, 1, -1), r(1, 1, 2, -1), r(2, 1, 3, -1)];
        let s = graph_stats(&rows, 10);
        assert_eq!(s.cols_touched, 4);
        assert_eq!(s.components, 1);
        assert_eq!(s.balanced, 1);
        assert_eq!(s.tree_components, 1);
        assert_eq!(s.giant, 4);
        assert_eq!(s.rank_uf, 3);
        assert_eq!(s.core_rows, 0, "a forest peels away completely");
    }

    #[test]
    fn all_plus_signs_are_still_balanced_after_switching() {
        // every edge (+1,+1): switch alternate vertices; a path is always balanced
        let rows = vec![r(0, 1, 1, 1), r(1, 1, 2, 1), r(2, 1, 3, 1)];
        let s = graph_stats(&rows, 10);
        assert_eq!((s.components, s.balanced, s.rank_uf), (1, 1, 3));
    }

    #[test]
    fn parallel_edges_with_different_signs_are_unbalanced() {
        // rows (+1,+1) and (+1,-1) on the same pair: 2-cycle with sign product -1
        let rows = vec![r(0, 1, 1, 1), r(0, 1, 1, -1)];
        let s = graph_stats(&rows, 10);
        assert_eq!(s.cols_touched, 2);
        assert_eq!(s.components, 1);
        assert_eq!(s.balanced, 0, "must be unbalanced");
        assert_eq!(s.rank_uf, 2);
        assert_eq!(s.distinct_pairs, 1);
        assert_eq!(s.core_rows, 2, "a 2-cycle is its own 2-core");
    }

    #[test]
    fn odd_unbalanced_triangle() {
        // triangle with switching-invariant sign product making it unbalanced
        let rows = vec![r(0, 1, 1, 1), r(1, 1, 2, 1), r(0, 1, 2, 1)];
        let s = graph_stats(&rows, 5);
        assert_eq!((s.cols_touched, s.components, s.balanced, s.rank_uf), (3, 1, 0, 3));
        // the balanced triangle, by contrast, has rank 2
        let rows2 = vec![r(0, 1, 1, -1), r(1, 1, 2, -1), r(0, 1, 2, -1)];
        let s2 = graph_stats(&rows2, 5);
        assert_eq!((s2.balanced, s2.rank_uf), (1, 2));
    }

    #[test]
    fn two_components_are_counted_separately() {
        let rows = vec![r(0, 1, 1, -1), r(2, 1, 3, 1), r(2, 1, 3, -1)];
        let s = graph_stats(&rows, 8);
        assert_eq!(s.components, 2);
        assert_eq!(s.balanced, 1);
        assert_eq!(s.cols_touched, 4);
        assert_eq!(s.rank_uf, 3);
        assert_eq!(s.giant, 2);
    }

    #[test]
    fn isolated_columns_do_not_count() {
        let rows = vec![r(0, 1, 1, -1)];
        let s = graph_stats(&rows, 1000);
        assert_eq!((s.cols_touched, s.components, s.rank_uf, s.giant), (2, 1, 1, 2));
    }
}

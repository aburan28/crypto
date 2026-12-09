//! Sparse linear algebra over `Z/rZ` (`u128`) and over `Z` (Order-Free Multi-Prime CRT):
//! - Round-1 Implicit 2-Core (`D_cap = 0`)
//! - Lead R2-L4 (Part A): Bounded-Degree `D_cap` 2-Core Graph Contraction (`D_cap in {2, 3, 4}`)
//!   using Markowitz minimum-degree / minimum-weight pivoting with fill-in guard
//! - Two-pass randomized Sparse Wiedemann over `u128` mod prime `r`
//! - Lead R2-L4 (Part B): Order-Free HECDLP via Multi-Prime CRT Sparse Wiedemann (`u^T A^{-T} v`
//!   extracted directly from first-pass Krylov minimal polynomial!) + Wang Rational Reconstruction
//!   + Determinant-Denominator GCD recovering BOTH `r = ord(D_1)` and `d_hat` with `r = None`!

use std::collections::HashMap;

use crate::curve::{Div5, HyperCurve5};
use crate::field::{
    factor_u128, inv_mod_u64_uncounted, is_prime_u128, mod_r_add, mod_r_inv, mod_r_mul, mod_r_neg,
    mod_r_sub, rational_reconstruct, BigUint, OpCounter, SplitMix64,
};

/// Sparse relation row modulo `r`: sorted unique `(col_idx, coeff_mod_r)` entries.
#[derive(Clone, Debug, Default)]
pub struct RelRow {
    pub entries: Vec<(u32, u128)>,
}

/// Exact signed integer relation row (for Order-Free Multi-Prime CRT Wiedemann!).
#[derive(Clone, Debug, Default)]
pub struct IntRelRow {
    pub entries: Vec<(u32, i64)>,
}

#[inline]
pub fn i64_to_mod_r(v: i64, r: u128) -> u128 {
    if v >= 0 {
        (v as u128) % r
    } else {
        let mag = (v.unsigned_abs() as u128) % r;
        if mag == 0 {
            0
        } else {
            r - mag
        }
    }
}

impl RelRow {
    pub fn from_signed(pairs: &[(u32, i64)], r: u128) -> Self {
        let mut sorted: Vec<(u32, i64)> = pairs.to_vec();
        sorted.sort_unstable_by_key(|&(c, _)| c);
        let mut out = Vec::with_capacity(sorted.len());
        let mut i = 0;
        while i < sorted.len() {
            let col = sorted[i].0;
            let mut sum = 0i128;
            while i < sorted.len() && sorted[i].0 == col {
                sum += sorted[i].1 as i128;
                i += 1;
            }
            let val = if sum >= 0 {
                (sum as u128) % r
            } else {
                let mag = (sum.unsigned_abs()) % r;
                if mag == 0 {
                    0
                } else {
                    r - mag
                }
            };
            if val != 0 {
                out.push((col, val));
            }
        }
        Self { entries: out }
    }

    pub fn from_int_row(row: &IntRelRow, r: u128) -> Self {
        Self::from_signed(&row.entries, r)
    }
}

impl IntRelRow {
    pub fn from_signed(pairs: &[(u32, i64)]) -> Self {
        let mut sorted: Vec<(u32, i64)> = pairs.to_vec();
        sorted.sort_unstable_by_key(|&(c, _)| c);
        let mut out = Vec::with_capacity(sorted.len());
        let mut i = 0;
        while i < sorted.len() {
            let col = sorted[i].0;
            let mut sum = 0i64;
            while i < sorted.len() && sorted[i].0 == col {
                sum += sorted[i].1;
                i += 1;
            }
            if sum != 0 {
                out.push((col, sum));
            }
        }
        Self { entries: out }
    }
}

/// Union-Find tracker over LP vertices estimating total cycle-rank surplus during relation collection.
#[derive(Clone, Debug, Default)]
pub struct LpUnionFind {
    parent: Vec<u32>,
    edges: usize,
    components: usize,
}

impl LpUnionFind {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn ensure_vertex(&mut self, v: u32) {
        let target = v as usize + 1;
        if self.parent.len() < target {
            let old = self.parent.len();
            self.parent.reserve(target - old);
            for i in old..target {
                self.parent.push(i as u32);
                self.components += 1;
            }
        }
    }

    fn find(&mut self, mut x: u32) -> u32 {
        while self.parent[x as usize] != x {
            let p = self.parent[x as usize];
            self.parent[x as usize] = self.parent[p as usize];
            x = p;
        }
        x
    }

    pub fn add_edge(&mut self, u: u32, v: u32) -> bool {
        self.ensure_vertex(u.max(v));
        self.edges += 1;
        let ru = self.find(u);
        let rv = self.find(v);
        if ru == rv {
            true
        } else {
            self.parent[ru as usize] = rv;
            self.components -= 1;
            false
        }
    }

    pub fn total_cycle_rank_upper_bound(&self) -> usize {
        self.edges
            .saturating_sub(self.parent.len().saturating_sub(self.components))
    }
}

/// Summary of 2-core peeling and bounded-degree `D_cap` contraction.
#[derive(Clone, Debug, Default)]
pub struct ContractionResult {
    pub rows: Vec<RelRow>,
    pub n_cols: usize,
    pub target_col_mapped: usize,
    pub d_cap: usize,
    pub orig_rows: usize,
    pub orig_cols: usize,
    pub orig_nnz: usize,
    pub core_rows: usize,
    pub core_cols: usize,
    pub core_nnz: usize,
    pub contracted_lp_cols: usize,
}

/// Helper: subtract `scale * pivot` from `dst` mod `r` on sorted sparse rows.
fn sparse_row_sub_scaled(
    dst: &[(u32, u128)],
    pivot: &[(u32, u128)],
    scale: u128,
    r: u128,
    ops: &mut OpCounter,
) -> Vec<(u32, u128)> {
    let mut out = Vec::with_capacity(dst.len() + pivot.len());
    let mut i = 0;
    let mut j = 0;
    while i < dst.len() && j < pivot.len() {
        let (ci, vi) = dst[i];
        let (cj, vj) = pivot[j];
        if ci < cj {
            out.push((ci, vi));
            i += 1;
        } else if cj < ci {
            ops.fmul += 1;
            let prod = mod_r_mul(r, scale, vj);
            let neg = mod_r_neg(r, prod);
            if neg != 0 {
                out.push((cj, neg));
            }
            j += 1;
        } else {
            ops.fmul += 1;
            ops.fadd += 1;
            let prod = mod_r_mul(r, scale, vj);
            let diff = mod_r_sub(r, vi, prod);
            if diff != 0 {
                out.push((ci, diff));
            }
            i += 1;
            j += 1;
        }
    }
    while i < dst.len() {
        out.push(dst[i]);
        i += 1;
    }
    while j < pivot.len() {
        ops.fmul += 1;
        let prod = mod_r_mul(r, scale, pivot[j].1);
        let neg = mod_r_neg(r, prod);
        if neg != 0 {
            out.push((pivot[j].0, neg));
        }
        j += 1;
    }
    out
}

/// Lead R2-L4 (Part A): Iterative degree-1 peeling + Bounded-Degree `D_cap` 2-Core Graph
/// Contraction (`d_cap == 0` is Round-1 Implicit 2-Core; `d_cap in {2, 3, 4}` contracts LP
/// columns `>= n_base_cols` of degree `<= d_cap` with Markowitz pivoting and fill guard `max_row_nnz`).
pub fn contract_2core_dcap(
    raw_rows: &[RelRow],
    n_base_cols: usize,
    target_col: usize,
    d_cap: usize,
    max_row_nnz: usize,
    r: u128,
    ops: &mut OpCounter,
) -> ContractionResult {
    let mut rows: Vec<Vec<(u32, u128)>> = raw_rows.iter().map(|rr| rr.entries.clone()).collect();
    let mut row_alive = vec![true; rows.len()];
    let mut row_is_target = vec![false; rows.len()];
    let mut max_col = n_base_cols;
    for (ri, row) in rows.iter().enumerate() {
        for &(c, _) in row {
            if c as usize == target_col {
                row_is_target[ri] = true;
            }
            if c as usize + 1 > max_col {
                max_col = c as usize + 1;
            }
        }
    }

    // Build column -> incident row list.
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); max_col];
    for (ri, row) in rows.iter().enumerate() {
        for &(c, _) in row {
            col_rows[c as usize].push(ri);
        }
    }

    // Phase 1: Pure 2-core iterative peeling of degree-1 non-target columns (LP columns >= n_base_cols
    // AND dead base FB singletons != target_col!).
    let mut queue: Vec<usize> = Vec::new();
    let mut col_deg: Vec<usize> = col_rows.iter().map(|v| v.len()).collect();
    for (c, &d) in col_deg.iter().enumerate() {
        if c != target_col && d == 1 {
            queue.push(c);
        }
    }
    while let Some(c) = queue.pop() {
        if col_deg[c] != 1 {
            continue;
        }
        let Some(&ri) = col_rows[c].iter().find(|&&r_idx| row_alive[r_idx]) else {
            col_deg[c] = 0;
            continue;
        };
        if row_is_target[ri] && c < n_base_cols {
            continue;
        }
        row_alive[ri] = false;
        for &(col_k, _) in &rows[ri] {
            let ck = col_k as usize;
            col_deg[ck] = col_deg[ck].saturating_sub(1);
            if ck != target_col && col_deg[ck] == 1 {
                queue.push(ck);
            }
        }
    }

    // Measure pre-contraction 2-core stats.
    let mut orig_rows = 0usize;
    let mut orig_nnz = 0usize;
    let mut orig_col_seen = vec![false; max_col];
    for (ri, row) in rows.iter().enumerate() {
        if row_alive[ri] && !row.is_empty() {
            orig_rows += 1;
            orig_nnz += row.len();
            for &(c, _) in row {
                orig_col_seen[c as usize] = true;
            }
        }
    }
    let orig_cols = orig_col_seen.iter().filter(|&&b| b).count();

    // Phase 2: Bounded-degree `D_cap` LP vertex contraction (only LP columns `c >= n_base_cols`).
    let mut contracted_lp_cols = 0usize;
    if d_cap >= 2 && max_col > n_base_cols {
        // Refresh exact active incidence lists for LP columns.
        let mut lp_inc: Vec<Vec<usize>> = vec![Vec::new(); max_col - n_base_cols];
        for (ri, row) in rows.iter().enumerate() {
            if !row_alive[ri] {
                continue;
            }
            for &(c, _) in row {
                let cu = c as usize;
                if cu >= n_base_cols {
                    lp_inc[cu - n_base_cols].push(ri);
                }
            }
        }
        let mut lp_eliminated = vec![false; max_col - n_base_cols];

        loop {
            // Peel any LP singletons first.
            let mut peeled_any = false;
            for lp_off in 0..lp_inc.len() {
                if lp_eliminated[lp_off] {
                    continue;
                }
                lp_inc[lp_off].retain(|&ri| row_alive[ri]);
                if lp_inc[lp_off].is_empty() {
                    lp_eliminated[lp_off] = true;
                } else if lp_inc[lp_off].len() == 1 {
                    let ri = lp_inc[lp_off][0];
                    if !row_is_target[ri] {
                        row_alive[ri] = false;
                        lp_eliminated[lp_off] = true;
                        peeled_any = true;
                    }
                }
            }
            if peeled_any {
                continue;
            }

            // Markowitz greedy pick: LP column with smallest degree `2 <= deg <= d_cap`,
            // breaking ties by sparsest pivot row!
            let mut best: Option<(usize, usize, usize, usize)> = None; // (deg, piv_nnz, lp_off, piv_ri)
            for (lp_off, inc) in lp_inc.iter().enumerate() {
                if lp_eliminated[lp_off] {
                    continue;
                }
                let deg = inc.len();
                if deg < 2 || deg > d_cap {
                    continue;
                }
                let mut best_piv: Option<(usize, usize)> = None;
                for &ri in inc {
                    if row_is_target[ri] {
                        continue;
                    }
                    let nnz = rows[ri].len();
                    if best_piv.is_none_or(|(bn, _)| nnz < bn) {
                        best_piv = Some((nnz, ri));
                    }
                }
                let Some((piv_nnz, piv_ri)) = best_piv else {
                    continue;
                };
                // Check fill guard: every merged row must stay <= max_row_nnz.
                let mut fill_ok = true;
                for &rj in inc {
                    if rj != piv_ri && rows[rj].len() + piv_nnz > max_row_nnz + 2 {
                        fill_ok = false;
                        break;
                    }
                }
                if !fill_ok {
                    continue;
                }
                let cand = (deg, piv_nnz, lp_off, piv_ri);
                if best.is_none_or(|b| (cand.0, cand.1) < (b.0, b.1)) {
                    best = Some(cand);
                    if deg == 2 && piv_nnz <= 8 {
                        break;
                    }
                }
            }

            let Some((_deg, _piv_nnz, lp_off, piv_ri)) = best else {
                break;
            };
            let piv_col = (n_base_cols + lp_off) as u32;
            let piv_row = rows[piv_ri].clone();
            let Some(&(_, piv_val)) = piv_row.iter().find(|&&(c, _)| c == piv_col) else {
                lp_eliminated[lp_off] = true;
                continue;
            };
            let Some(inv_piv) = mod_r_inv(r, piv_val) else {
                lp_eliminated[lp_off] = true;
                continue;
            };
            ops.finv += 1;

            let targets: Vec<usize> = lp_inc[lp_off]
                .iter()
                .copied()
                .filter(|&rj| rj != piv_ri && row_alive[rj])
                .collect();

            row_alive[piv_ri] = false;
            lp_eliminated[lp_off] = true;
            contracted_lp_cols += 1;

            for rj in targets {
                let Some(&(_, a_val)) = rows[rj].iter().find(|&&(c, _)| c == piv_col) else {
                    continue;
                };
                let scale = mod_r_mul(r, a_val, inv_piv);
                ops.fmul += 1;
                let merged = sparse_row_sub_scaled(&rows[rj], &piv_row, scale, r, ops);
                // Register newly introduced LP columns in lp_inc.
                for &(c, _) in &merged {
                    let cu = c as usize;
                    if cu >= n_base_cols {
                        let lo = cu - n_base_cols;
                        if !lp_eliminated[lo] && !lp_inc[lo].contains(&rj) {
                            lp_inc[lo].push(rj);
                        }
                    }
                }
                rows[rj] = merged;
                if rows[rj].is_empty() {
                    row_alive[rj] = false;
                }
            }
        }
    }

    // Final compact re-indexing of surviving active columns.
    let mut active_col_map: HashMap<u32, u32> = HashMap::new();
    let mut next_col = 0u32;
    let mut final_rows = Vec::new();
    let mut core_nnz = 0usize;
    for (ri, row) in rows.iter().enumerate() {
        if !row_alive[ri] || row.is_empty() {
            continue;
        }
        let mut mapped = Vec::with_capacity(row.len());
        for &(c, v) in row {
            let mc = *active_col_map.entry(c).or_insert_with(|| {
                let id = next_col;
                next_col += 1;
                id
            });
            mapped.push((mc, v));
        }
        mapped.sort_unstable_by_key(|&(c, _)| c);
        core_nnz += mapped.len();
        final_rows.push(RelRow { entries: mapped });
    }
    let target_col_mapped = active_col_map
        .get(&(target_col as u32))
        .copied()
        .map(|v| v as usize)
        .unwrap_or(usize::MAX);

    ContractionResult {
        core_rows: final_rows.len(),
        core_cols: next_col as usize,
        core_nnz,
        rows: final_rows,
        n_cols: next_col as usize,
        target_col_mapped,
        d_cap,
        orig_rows,
        orig_cols,
        orig_nnz,
        contracted_lp_cols,
    }
}

/// Berlekamp-Massey over `Z/rZ` (`u128` prime `r`), returning connection polynomial `C(z) = sum c_i z^i`
/// with `c_0 == 1` (`c_L != 0` at degree `L`).
fn berlekamp_massey_mod_r(seq: &[u128], r: u128, ops: &mut OpCounter) -> Vec<u128> {
    let mut c = vec![1u128];
    let mut b = vec![1u128];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u128;

    for n in 0..seq.len() {
        let mut d = seq[n];
        for i in 1..=l {
            ops.fmul += 1;
            ops.fadd += 1;
            d = mod_r_add(r, d, mod_r_mul(r, c[i], seq[n - i]));
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let Some(inv_bb) = mod_r_inv(r, bb) else {
                break;
            };
            ops.finv += 1;
            let coef = mod_r_mul(r, d, inv_bb);
            ops.fmul += 1;
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for i in 0..b.len() {
                ops.fmul += 1;
                ops.fadd += 1;
                let prod = mod_r_mul(r, coef, b[i]);
                c[i + m] = mod_r_sub(r, c[i + m], prod);
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                bb = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    c.truncate(l + 1);
    c
}

/// Apply symmetric normal operator `y = M^T (D_row (M (D_col x))) mod r` for Sparse Wiedemann.
fn apply_normal_op_mod_r(
    rows: &[RelRow],
    n_cols: usize,
    d_row: &[u128],
    d_col: &[u128],
    x: &[u128],
    r: u128,
    ops: &mut OpCounter,
) -> Vec<u128> {
    let mut dx = vec![0u128; n_cols];
    for i in 0..n_cols {
        if x[i] != 0 {
            ops.fmul += 1;
            dx[i] = mod_r_mul(r, d_col[i], x[i]);
        }
    }
    let mut y = vec![0u128; n_cols];
    for (ri, row) in rows.iter().enumerate() {
        let mut dot = 0u128;
        for &(c, v) in &row.entries {
            let xv = dx[c as usize];
            if xv != 0 {
                ops.fmul += 1;
                ops.fadd += 1;
                dot = mod_r_add(r, dot, mod_r_mul(r, v, xv));
            }
        }
        if dot != 0 {
            ops.fmul += 1;
            let scaled = mod_r_mul(r, d_row[ri], dot);
            for &(c, v) in &row.entries {
                ops.fmul += 1;
                ops.fadd += 1;
                y[c as usize] = mod_r_add(r, y[c as usize], mod_r_mul(r, v, scaled));
            }
        }
    }
    y
}

/// Two-pass randomized Sparse Wiedemann finding a right-nullspace vector `w` (`M w == 0 mod r`)
/// with `w[target_col] != 0` and returning `(w[target_col], attempts)` normalized so the base-generator
/// coordinate is `-1` (wait: returns the full nullspace vector `w` so caller extracts `d_hat` cleanly!).
pub fn sparse_wiedemann_nullspace(
    rows: &[RelRow],
    n_cols: usize,
    seed: u64,
    r: u128,
    max_attempts: u32,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, u32)> {
    if n_cols == 0 || rows.is_empty() {
        return None;
    }
    let mut rng = SplitMix64::new(seed ^ 0x517C_C1B7_2722_0A95);
    for attempt in 1..=max_attempts {
        let d_row: Vec<u128> = (0..rows.len())
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1).max(1)))
            .collect();
        let d_col: Vec<u128> = (0..n_cols)
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1).max(1)))
            .collect();
        let u: Vec<u128> = (0..n_cols)
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1).max(1)))
            .collect();
        let mut x: Vec<u128> = (0..n_cols)
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1).max(1)))
            .collect();

        // Start from b = A x_0 so b lies in im(A).
        let b_vec = apply_normal_op_mod_r(rows, n_cols, &d_row, &d_col, &x, r, ops);
        let seq_len = 2 * n_cols + 4;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = b_vec.clone();
        for _ in 0..seq_len {
            let mut dot = 0u128;
            for i in 0..n_cols {
                if cur[i] != 0 {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    dot = mod_r_add(r, dot, mod_r_mul(r, u[i], cur[i]));
                }
            }
            seq.push(dot);
            cur = apply_normal_op_mod_r(rows, n_cols, &d_row, &d_col, &cur, r, ops);
        }

        // Connection polynomial C(z) = sum_{i=0}^L c_i z^i; minimal polynomial is rev(C(z)) = sum c_{L-j} z^j.
        let c_poly = berlekamp_massey_mod_r(&seq, r, ops);
        let l = c_poly.len().saturating_sub(1);
        if l == 0 {
            continue;
        }
        // Strip trailing zero powers of z in minpoly: rev_m(z) = z^k * g(z) with g(0) != 0.
        // In C(z), minimal poly coeff of z^j is c_{L - j}, so g(0) is the last nonzero entry of c_poly.
        let mut k_end = l;
        while k_end > 0 && c_poly[k_end] == 0 {
            k_end -= 1;
        }
        // Pass 2: evaluate y = sum_{j=0}^{k_end} c_{k_end - j} A^j b_vec (if c_{k_end} != 0, this gives A w = 0!).
        // Specifically: since sum_{j=0}^L c_{L-j} A^j b = 0 and b = A x_0:
        // let w_part = sum_{j=0}^{k_end - 1} c_{k_end - 1 - j} A^j b -> then A * w_part + c_{k_end} * b = 0?
        // Wait: write minpoly m(z) = sum_{j=0}^{k_end} m_j z^j where m_j = c_{k_end - j}.
        // Then m(A) b = 0 and m_0 = c_{k_end} != 0!
        // Evaluate w_cand = m_0 * x_0 + sum_{j=1}^{k_end} m_j * A^{j-1} b -> A * w_cand = m(A) b = 0!
        let m0 = c_poly[k_end];
        let mut w_cand = vec![0u128; n_cols];
        for i in 0..n_cols {
            ops.fmul += 1;
            w_cand[i] = mod_r_mul(r, m0, x[i]);
        }
        cur = b_vec;
        for j in 1..=k_end {
            let mj = c_poly[k_end - j];
            if mj != 0 {
                for i in 0..n_cols {
                    if cur[i] != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        w_cand[i] = mod_r_add(r, w_cand[i], mod_r_mul(r, mj, cur[i]));
                    }
                }
            }
            if j < k_end {
                cur = apply_normal_op_mod_r(rows, n_cols, &d_row, &d_col, &cur, r, ops);
            }
        }
        // Remember our operator was M^T D_row M D_col, so kernel of M is z = D_col * w_cand!
        let mut z_vec = vec![0u128; n_cols];
        let mut any_nz = false;
        for i in 0..n_cols {
            ops.fmul += 1;
            z_vec[i] = mod_r_mul(r, d_col[i], w_cand[i]);
            if z_vec[i] != 0 {
                any_nz = true;
            }
        }
        if !any_nz {
            continue;
        }
        // Verify M * z_vec == 0 across all rows!
        let mut ok = true;
        for row in rows {
            let mut dot = 0u128;
            for &(c, v) in &row.entries {
                if z_vec[c as usize] != 0 {
                    dot = mod_r_add(r, dot, mod_r_mul(r, v, z_vec[c as usize]));
                }
            }
            if dot != 0 {
                ok = false;
                break;
            }
        }
        if ok {
            return Some((z_vec, attempt));
        }
        let _ = &mut x;
    }
    None
}

/// Standard coordinate-only HECDLP extraction from a nullspace vector `w` where `col_d1` and `col_d2`
/// (or a single target column `target_col` representing `a D_1 + b D_2` -> wait: we support the exact
/// Round-1 two-target-row convention where `target_col` is the RHS variable `T` with value `-1`!).
/// Specifically, given rows `M * [log(FB), log(LPs), 1]^T = 0` where target rows encode
/// `sum c_j log(P_j) - (a_k + b_k * d) = 0`, we pass `target_rows: &[(a_k, b_k, RelRow)]` separately
/// OR embed `col_d1` and `col_d2` directly as two columns!
/// Embedding `col_d1` and `col_d2` directly as two columns makes `M * w = 0` yield
/// `d_hat = w[col_d2] * w[col_d1]^{-1} mod r` cleanly for ANY number of target rows!
pub fn solve_dlog_from_two_target_cols(
    rows: &[RelRow],
    n_cols: usize,
    col_d1: usize,
    col_d2: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(u128, u32)> {
    if col_d1 >= n_cols || col_d2 >= n_cols {
        return None;
    }
    for trial in 0..4u64 {
        let trial_seed = seed.wrapping_add(trial.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        if let Some((w, att)) = sparse_wiedemann_nullspace(rows, n_cols, trial_seed, r, 4, ops) {
            if w[col_d1] != 0 {
                if let Some(inv_d1) = mod_r_inv(r, w[col_d1]) {
                    ops.finv += 1;
                    ops.fmul += 1;
                    let d_hat = mod_r_mul(r, w[col_d2], inv_d1);
                    return Some((d_hat, att));
                }
            }
        }
    }
    None
}

// ============================================================================
// Lead R2-L4 (Part B): Order-Free Multi-Prime CRT Sparse Wiedemann (`r = None`)
// ============================================================================

/// Deterministically generate `count` certified 60-bit prime moduli `< 2^60` via `is_prime_u128`.
fn generate_crt_primes(count: usize) -> Vec<u64> {
    let mut primes = Vec::with_capacity(count);
    let mut cand = (1u64 << 60) - 1;
    if cand.is_multiple_of(2) {
        cand -= 1;
    }
    while primes.len() < count {
        if is_prime_u128(cand as u128) {
            primes.push(cand);
        }
        cand -= 2;
    }
    primes
}

#[inline]
fn mul_u64_mod_q(a: u64, b: u64, q: u64) -> u64 {
    ((a as u128 * b as u128) % (q as u128)) as u64
}

#[inline]
fn add_u64_mod_q(a: u64, b: u64, q: u64) -> u64 {
    let s = a + b;
    if s >= q {
        s - q
    } else {
        s
    }
}

#[inline]
fn sub_u64_mod_q(a: u64, b: u64, q: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + q - b
    }
}

#[inline]
fn i64_mod_q(v: i64, q: u64) -> u64 {
    if v >= 0 {
        (v as u64) % q
    } else {
        let m = v.unsigned_abs() % q;
        if m == 0 {
            0
        } else {
            q - m
        }
    }
}

/// First-pass Sparse Wiedemann over 60-bit prime `q`: computes `u^T (A^T)^{-1} v mod q`
/// DIRECTLY from the Krylov scalar sequence `a_t = u^T (A^T)^t v` and its Berlekamp-Massey
/// minimal polynomial in `O(n * nnz + n^2)` ops (no second pass needed!).
fn wiedemann_scalar_inv_mod_q(
    mat_rows: &[IntRelRow],
    n: usize,
    u: &[u64],
    v: &[u64],
    q: u64,
    ops: &mut OpCounter,
) -> Option<u64> {
    // Convert rows mod q once.
    let rows_q: Vec<Vec<(usize, u64)>> = mat_rows
        .iter()
        .map(|r| {
            r.entries
                .iter()
                .map(|&(c, val)| (c as usize, i64_mod_q(val, q)))
                .filter(|&(_, val)| val != 0)
                .collect()
        })
        .collect();

    let seq_len = 2 * n + 2;
    let mut seq = Vec::with_capacity(seq_len);
    let mut cur = v.to_vec();
    for _ in 0..seq_len {
        let mut dot = 0u64;
        for i in 0..n {
            if cur[i] != 0 && u[i] != 0 {
                ops.fmul += 1;
                ops.fadd += 1;
                dot = add_u64_mod_q(dot, mul_u64_mod_q(u[i], cur[i], q), q);
            }
        }
        seq.push(dot);
        // next = A^T * cur: (A^T * cur)[c] = sum_ri A[ri, c] * cur[ri].
        let mut next = vec![0u64; n];
        for (ri, row) in rows_q.iter().enumerate() {
            let cv = cur[ri];
            if cv == 0 {
                continue;
            }
            for &(col, val) in row {
                ops.fmul += 1;
                ops.fadd += 1;
                next[col] = add_u64_mod_q(next[col], mul_u64_mod_q(val, cv, q), q);
            }
        }
        cur = next;
    }

    // Berlekamp-Massey over F_q.
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u64;
    for k in 0..seq.len() {
        let mut d = seq[k];
        for i in 1..=l {
            ops.fmul += 1;
            ops.fadd += 1;
            d = add_u64_mod_q(d, mul_u64_mod_q(c[i], seq[k - i], q), q);
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let inv_bb = inv_mod_u64_uncounted(bb, q);
            ops.finv += 1;
            let coef = mul_u64_mod_q(d, inv_bb, q);
            ops.fmul += 1;
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for i in 0..b.len() {
                ops.fmul += 1;
                ops.fadd += 1;
                let prod = mul_u64_mod_q(coef, b[i], q);
                c[i + m] = sub_u64_mod_q(c[i + m], prod, q);
            }
            if 2 * l <= k {
                l = k + 1 - l;
                b = t;
                bb = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    if l == 0 || l >= c.len() {
        return None;
    }
    // Minimal polynomial of the sequence is m(z) = sum_{j=0}^L c_{L - j} z^j with constant term m_0 = c[L].
    // If m_0 == 0, A is singular mod q (or sequence hit kernel).
    let m0 = c[l];
    if m0 == 0 {
        return None;
    }
    // u^T (A^T)^{-1} v = -m_0^{-1} * sum_{j=1}^L m_j * a_{j-1} mod q, where m_j = c[L - j].
    let mut acc = 0u64;
    for j in 1..=l {
        let mj = c[l - j];
        if mj != 0 && seq[j - 1] != 0 {
            ops.fmul += 1;
            ops.fadd += 1;
            acc = add_u64_mod_q(acc, mul_u64_mod_q(mj, seq[j - 1], q), q);
        }
    }
    let inv_m0 = inv_mod_u64_uncounted(m0, q);
    ops.finv += 1;
    let val = mul_u64_mod_q(acc, inv_m0, q);
    ops.fmul += 1;
    Some(if val == 0 { 0 } else { q - val })
}

/// Select a full-rank square `k x k` submatrix of `int_rows` (mod a 60-bit prime `q_test`)
/// after compacting active columns, starting row preference from `row_offset` so different offsets
/// produce independent square submatrices `A_1`, `A_2`!
fn extract_full_rank_square_submatrix(
    int_rows: &[IntRelRow],
    n_cols: usize,
    row_offset: usize,
    q: u64,
) -> Option<(Vec<IntRelRow>, usize)> {
    let nrows = int_rows.len();
    if nrows < n_cols || n_cols == 0 {
        return None;
    }
    // Maintain echelon basis mod q to pick `n_cols` linearly independent rows cleanly.
    let mut piv_col_to_basis: Vec<Option<Vec<u64>>> = vec![None; n_cols];
    let mut chosen_indices = Vec::with_capacity(n_cols);
    for step in 0..nrows {
        let ri = (row_offset + step) % nrows;
        let mut dense = vec![0u64; n_cols];
        for &(c, v) in &int_rows[ri].entries {
            if (c as usize) < n_cols {
                dense[c as usize] = i64_mod_q(v, q);
            }
        }
        let mut piv = None;
        for c in 0..n_cols {
            let vc = dense[c];
            if vc == 0 {
                continue;
            }
            if let Some(ref b_row) = piv_col_to_basis[c] {
                for j in c..n_cols {
                    if b_row[j] != 0 {
                        dense[j] = sub_u64_mod_q(dense[j], mul_u64_mod_q(vc, b_row[j], q), q);
                    }
                }
            } else {
                let inv = inv_mod_u64_uncounted(vc, q);
                for slot in dense.iter_mut().skip(c) {
                    *slot = mul_u64_mod_q(*slot, inv, q);
                }
                piv_col_to_basis[c] = Some(dense);
                piv = Some(c);
                break;
            }
        }
        if piv.is_some() {
            chosen_indices.push(ri);
            if chosen_indices.len() == n_cols {
                break;
            }
        }
    }
    if chosen_indices.len() < n_cols {
        return None;
    }
    let out: Vec<IntRelRow> = chosen_indices
        .into_iter()
        .map(|ri| int_rows[ri].clone())
        .collect();
    Some((out, n_cols))
}

/// Reconstruct the exact denominator `Delta = den(u^T A^{-T} v)` via Multi-Prime CRT Sparse
/// Wiedemann + Wang Rational Reconstruction, stopping early once verified on 2 fresh primes!
fn crt_reconstruct_denominator(
    sq_rows: &[IntRelRow],
    n: usize,
    primes: &[u64],
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(BigUint, usize)> {
    let mut rng = SplitMix64::new(seed ^ 0xA5A5_5A5A_1234_5678);
    let u: Vec<u64> = (0..n).map(|_| 1 + rng.gen_range_u64(7)).collect();
    let v: Vec<u64> = (0..n).map(|_| 1 + rng.gen_range_u64(7)).collect();

    let mut q_prod = BigUint::from_u64(1);
    let mut crt_val = BigUint::zero();
    let mut primes_used = 0usize;
    let mut last_cand: Option<(crate::field::BigInt, BigUint)> = None;
    let mut confirm_hits = 0usize;

    for &q in primes {
        let Some(s_q) = wiedemann_scalar_inv_mod_q(sq_rows, n, &u, &v, q, ops) else {
            continue;
        };
        primes_used += 1;

        // Check if previous rational candidate already matches s_q mod q!
        if let Some((ref num, ref den)) = last_cand {
            let (_, den_mod_q) = den.div_rem_u64(q);
            let (_, num_mag_mod_q) = num.mag.div_rem_u64(q);
            let num_mod_q = if num.neg && num_mag_mod_q != 0 {
                q - num_mag_mod_q
            } else {
                num_mag_mod_q
            };
            let lhs = mul_u64_mod_q(den_mod_q, s_q, q);
            if lhs == num_mod_q {
                confirm_hits += 1;
                if confirm_hits >= 2 {
                    return Some((den.clone(), primes_used));
                }
            } else {
                confirm_hits = 0;
            }
        }

        // Garner / BigUint CRT update: crt_val + q_prod * ((s_q - crt_val mod q) * (q_prod mod q)^{-1} mod q).
        if q_prod == BigUint::from_u64(1) {
            q_prod = BigUint::from_u64(q);
            crt_val = BigUint::from_u64(s_q);
        } else {
            let (_, cur_mod_q) = crt_val.div_rem_u64(q);
            let (_, qp_mod_q) = q_prod.div_rem_u64(q);
            let diff = sub_u64_mod_q(s_q, cur_mod_q, q);
            let inv_qp = inv_mod_u64_uncounted(qp_mod_q, q);
            let k = mul_u64_mod_q(diff, inv_qp, q);
            crt_val = crt_val.add(&q_prod.mul_u64(k));
            q_prod = q_prod.mul_u64(q);
        }

        if primes_used >= 2 {
            if let Some(cand) = rational_reconstruct(&crt_val, &q_prod) {
                if last_cand.as_ref() != Some(&cand) {
                    last_cand = Some(cand);
                    confirm_hits = 0;
                }
            }
        }
    }
    last_cand.map(|(_, den)| (den, primes_used))
}

/// Output of Order-Free Multi-Prime CRT HECDLP (`r_opt = None`).
#[derive(Clone, Debug, Default)]
pub struct OrderFreeOutcome {
    pub recovered_order_r: Option<u128>,
    pub recovered_dlog: Option<u128>,
    pub verified_on_jac: bool,
    pub crt_primes_used: usize,
    pub denom_bits_a1: usize,
    pub denom_bits_a2: usize,
    pub gcd_annihilator: u128,
}

/// Lead R2-L4 (Part B): Recover BOTH the exact prime subgroup order `r = ord(D_1)` AND
/// `d_hat = log_{D_1}(D_2) mod r` directly from integer FB + target relations WITHOUT knowing `#J` or `r`!
#[allow(clippy::too_many_arguments)]
pub fn solve_order_free_crt_wiedemann(
    fb_int_rows: &[IntRelRow],
    all_int_rows_with_targets: &[IntRelRow],
    n_fb_cols: usize,
    col_d1: usize,
    col_d2: usize,
    curve: &HyperCurve5,
    d1: &Div5,
    d2: &Div5,
    seed: u64,
    ops: &mut OpCounter,
    group_ops: &mut u64,
) -> OrderFreeOutcome {
    let mut out = OrderFreeOutcome::default();
    if fb_int_rows.len() < n_fb_cols + 2 || n_fb_cols == 0 {
        return out;
    }
    let primes = generate_crt_primes(32);
    let Some((a1, n)) = extract_full_rank_square_submatrix(fb_int_rows, n_fb_cols, 0, primes[0])
    else {
        return out;
    };
    let offset2 = (fb_int_rows.len() / 2).max(3);
    let Some((a2, _)) =
        extract_full_rank_square_submatrix(fb_int_rows, n_fb_cols, offset2, primes[0])
    else {
        return out;
    };

    let Some((den1, p1)) = crt_reconstruct_denominator(&a1, n, &primes, seed ^ 0x1111, ops) else {
        return out;
    };
    let Some((den2, p2)) = crt_reconstruct_denominator(&a2, n, &primes, seed ^ 0x2222, ops) else {
        return out;
    };
    out.crt_primes_used = p1 + p2;
    out.denom_bits_a1 = den1.bit_len();
    out.denom_bits_a2 = den2.bit_len();

    let mut g = BigUint::gcd(den1.clone(), den2.clone());
    // If a third independent matrix helps tighten the GCD down into u128, run one more!
    if g.to_u128().is_none() || g.bit_len() > 70 {
        if let Some((a3, _)) = extract_full_rank_square_submatrix(
            fb_int_rows,
            n_fb_cols,
            (fb_int_rows.len() / 3).max(5),
            primes[0],
        ) {
            if let Some((den3, p3)) =
                crt_reconstruct_denominator(&a3, n, &primes, seed ^ 0x3333, ops)
            {
                out.crt_primes_used += p3;
                g = BigUint::gcd(g, den3);
            }
        }
    }

    // Also try a second (u, v) pair on A1 if [g] D_1 != 0 (handles vanishing adjugate scalar).
    let Some(mut g_u128) = g.to_u128() else {
        return out;
    };
    if g_u128 == 0 {
        return out;
    }
    out.gcd_annihilator = g_u128;

    let check = curve.scalar_mul(g_u128, d1, ops);
    *group_ops += 2 * (128 - g_u128.leading_zeros() as u64);
    if !check.is_identity() {
        // Take LCM with a second (u', v') draw on A1 & A2 in case of lucky factor cancellation.
        if let (Some((d1b, pb1)), Some((d2b, pb2))) = (
            crt_reconstruct_denominator(&a1, n, &primes, seed ^ 0x4444, ops),
            crt_reconstruct_denominator(&a2, n, &primes, seed ^ 0x5555, ops),
        ) {
            out.crt_primes_used += pb1 + pb2;
            let gb = BigUint::gcd(d1b, d2b);
            let lcm_g = {
                let gg = BigUint::gcd(g.clone(), gb.clone());
                let (q_g, _) = g.div_rem(&gg);
                q_g.mul(&gb)
            };
            if let Some(val) = lcm_g.to_u128() {
                g_u128 = val;
                out.gcd_annihilator = g_u128;
            }
        }
    }

    if !curve.scalar_mul(g_u128, d1, ops).is_identity() {
        return out;
    }

    // Factor g_u128 and strip all extraneous prime factors to isolate exact prime order r = ord(D_1)!
    let mut ord = g_u128;
    let factors = factor_u128(ord);
    for pf in factors {
        while ord.is_multiple_of(pf) {
            let cand = ord / pf;
            if cand == 0 {
                break;
            }
            *group_ops += 2 * (128 - cand.leading_zeros() as u64);
            if curve.scalar_mul(cand, d1, ops).is_identity() {
                ord = cand;
            } else {
                break;
            }
        }
    }
    if ord <= 1 || !is_prime_u128(ord) {
        return out;
    }
    out.recovered_order_r = Some(ord);

    // Now solve the exact same relation system modulo the discovered prime order `ord`!
    let n_total_cols = (col_d1.max(col_d2)) + 1;
    let mod_rows: Vec<RelRow> = all_int_rows_with_targets
        .iter()
        .map(|ir| RelRow::from_int_row(ir, ord))
        .collect();
    if let Some((d_hat, _att)) =
        solve_dlog_from_two_target_cols(&mod_rows, n_total_cols, col_d1, col_d2, ord, seed, ops)
    {
        *group_ops += 2 * (128 - d_hat.leading_zeros().min(127) as u64);
        if curve.scalar_mul(d_hat, d1, ops) == *d2 {
            out.recovered_dlog = Some(d_hat);
            out.verified_on_jac = true;
        }
    }
    out
}

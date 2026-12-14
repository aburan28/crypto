//! Leads R4-L3 & R4-L4 Sparse Linear Algebra Engine:
//! - Frozen Round-3 `D_cap` LP-only 2-core contraction (`contract_2core_dcap_multi`)
//! - **Lead R4-L3**: Exact Reverse-Backsubstituted Structured Gaussian Elimination (`sge_compress_mod_r`
//!   and `backsubstitute_sge_mod_r`) compressing `N -> N_core` (`30%..65%` dimension drop) over `Z/rZ`,
//!   plus Exact **Unimodular `pivot in {+-1}` Markowitz SGE over `Z`** (`sge_compress_unimodular_int`)
//!   preserving `det(A)` and lattice invariant factors for Order-Free CRT!
//! - **Lead R4-L4**: CSR Row-Wise Delayed-Reduction (`U256Acc`) **`b = 8` Block Wiedemann**
//!   (`16x16` Beckermann-Labahn Matrix BM over `F_r^{8x8}[z]` + single-vector Horner Pass-2, adaptive
//!   `b = 4` fallback for `N_core < 64`) + Frozen-R3 `b = 1` Scalar & `b = 4` Block Wiedemann baselines!
//! - Order-Free Multi-Prime CRT order recovery (`recover_order_via_crt_wiedemann`).

use crate::curve::{Div5, HyperCurve5};
use crate::field::{
    factor_u128, inv_mod_u64_uncounted, is_prime_u128, mod_r_add, mod_r_inv, mod_r_mul, mod_r_neg,
    mod_r_sub, precompute_two128_mod_r, rational_reconstruct, BigUint, OpCounter, SplitMix64,
    U256Acc,
};

/// Sparse relation row modulo `r`: sorted unique `(col_idx, coeff_mod_r)` entries.
#[derive(Clone, Debug, Default)]
pub struct RelRow {
    pub entries: Vec<(u32, u128)>,
}

/// Exact signed integer relation row (for Unimodular SGE and Order-Free Multi-Prime CRT).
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
                let mag = sum.unsigned_abs() % r;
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

    pub fn from_mod_entries(mut entries: Vec<(u32, u128)>, r: u128) -> Self {
        entries.sort_unstable_by_key(|&(c, _)| c);
        let mut out = Vec::with_capacity(entries.len());
        let mut i = 0;
        while i < entries.len() {
            let col = entries[i].0;
            let mut sum = 0u128;
            while i < entries.len() && entries[i].0 == col {
                sum = mod_r_add(r, sum, entries[i].1 % r);
                i += 1;
            }
            if sum != 0 {
                out.push((col, sum));
            }
        }
        Self { entries: out }
    }
}

impl IntRelRow {
    pub fn to_mod_r(&self, r: u128) -> RelRow {
        RelRow::from_signed(&self.entries, r)
    }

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

/// Summary of 2-core peeling / `D_cap` contraction / Markowitz SGE with full back-substitution log.
#[derive(Clone, Debug, Default)]
pub struct SgeResult {
    pub rows: Vec<RelRow>,
    pub n_cols: usize,
    pub orig_total_cols: usize,
    pub col_map_old_to_new: Vec<u32>,
    pub col_map_new_to_old: Vec<u32>,
    /// Elimination log in elimination order: `(elim_old_col, normalized_pivot_row)` where
    /// `z[elim_old_col] = -sum_{(c, v) in piv_row, c != elim_old_col} v * z[c] mod r`!
    pub elim_log: Vec<(u32, Vec<(u32, u128)>)>,
    pub orig_rows: usize,
    pub orig_cols: usize,
    pub orig_nnz: usize,
    pub core_rows: usize,
    pub core_cols: usize,
    pub core_nnz: usize,
    pub eliminated_cols: usize,
}

/// Frozen Round-3 LP-only `D_cap` 2-core contraction (for apples-to-apples R3 baseline comparison).
#[allow(clippy::too_many_arguments)]
pub fn contract_2core_dcap_multi(
    raw_rows: &[RelRow],
    n_base_cols: usize,
    protected_cols: &[usize],
    d_cap: usize,
    max_row_nnz: usize,
    r: u128,
    ops: &mut OpCounter,
) -> SgeResult {
    let mut rows: Vec<Vec<(u32, u128)>> = raw_rows.iter().map(|rr| rr.entries.clone()).collect();
    let mut row_alive = vec![true; rows.len()];
    let mut row_is_protected = vec![false; rows.len()];
    let mut max_col = n_base_cols;
    for &pc in protected_cols {
        max_col = max_col.max(pc + 1);
    }
    for row in &rows {
        for &(c, _) in row {
            max_col = max_col.max(c as usize + 1);
        }
    }
    let mut is_protected_col = vec![false; max_col];
    for &pc in protected_cols {
        if pc < max_col {
            is_protected_col[pc] = true;
        }
    }
    for (ri, row) in rows.iter().enumerate() {
        for &(c, _) in row {
            if is_protected_col[c as usize] {
                row_is_protected[ri] = true;
            }
        }
    }

    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); max_col];
    for (ri, row) in rows.iter().enumerate() {
        for &(c, _) in row {
            col_rows[c as usize].push(ri);
        }
    }
    let mut col_deg: Vec<usize> = col_rows.iter().map(|v| v.len()).collect();
    let mut queue: Vec<usize> = (0..max_col)
        .filter(|&c| !is_protected_col[c] && col_deg[c] == 1)
        .collect();
    while let Some(c) = queue.pop() {
        if col_deg[c] != 1 {
            continue;
        }
        let Some(&ri) = col_rows[c].iter().find(|&&r_idx| row_alive[r_idx]) else {
            col_deg[c] = 0;
            continue;
        };
        if row_is_protected[ri] && c < n_base_cols {
            continue;
        }
        row_alive[ri] = false;
        for &(col_k, _) in &rows[ri] {
            let ck = col_k as usize;
            col_deg[ck] = col_deg[ck].saturating_sub(1);
            if !is_protected_col[ck] && col_deg[ck] == 1 {
                queue.push(ck);
            }
        }
    }

    let mut orig_rows = 0usize;
    let mut orig_nnz = 0usize;
    let mut orig_seen = vec![false; max_col];
    for (ri, row) in rows.iter().enumerate() {
        if row_alive[ri] && !row.is_empty() {
            orig_rows += 1;
            orig_nnz += row.len();
            for &(c, _) in row {
                orig_seen[c as usize] = true;
            }
        }
    }
    let orig_cols = orig_seen.iter().filter(|&&b| b).count();

    let mut eliminated_cols = 0usize;
    if d_cap >= 2 && max_col > n_base_cols {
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
        let mut lp_elim = vec![false; max_col - n_base_cols];
        loop {
            let mut peeled = false;
            for lo in 0..lp_inc.len() {
                if lp_elim[lo] {
                    continue;
                }
                lp_inc[lo].retain(|&ri| row_alive[ri]);
                if lp_inc[lo].is_empty() {
                    lp_elim[lo] = true;
                } else if lp_inc[lo].len() == 1 {
                    let ri = lp_inc[lo][0];
                    if !row_is_protected[ri] {
                        row_alive[ri] = false;
                        lp_elim[lo] = true;
                        peeled = true;
                    }
                }
            }
            if peeled {
                continue;
            }
            let mut best: Option<(usize, usize, usize, usize)> = None;
            for (lo, inc) in lp_inc.iter().enumerate() {
                if lp_elim[lo] || is_protected_col[n_base_cols + lo] {
                    continue;
                }
                let deg = inc.len();
                if deg < 2 || deg > d_cap {
                    continue;
                }
                let mut best_piv: Option<(usize, usize)> = None;
                for &ri in inc {
                    if row_is_protected[ri] {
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
                if inc
                    .iter()
                    .any(|&rj| rj != piv_ri && rows[rj].len() + piv_nnz > max_row_nnz + 2)
                {
                    continue;
                }
                let cand = (deg, piv_nnz, lo, piv_ri);
                if best.is_none_or(|b| (cand.0, cand.1) < (b.0, b.1)) {
                    best = Some(cand);
                    if deg == 2 && piv_nnz <= 8 {
                        break;
                    }
                }
            }
            let Some((_, _, lo, piv_ri)) = best else {
                break;
            };
            let piv_col = (n_base_cols + lo) as u32;
            let piv_row = rows[piv_ri].clone();
            let Some(&(_, piv_val)) = piv_row.iter().find(|&&(c, _)| c == piv_col) else {
                lp_elim[lo] = true;
                continue;
            };
            let Some(inv_piv) = mod_r_inv(r, piv_val) else {
                lp_elim[lo] = true;
                continue;
            };
            ops.finv += 1;
            let targets: Vec<usize> = lp_inc[lo]
                .iter()
                .copied()
                .filter(|&rj| rj != piv_ri && row_alive[rj])
                .collect();
            row_alive[piv_ri] = false;
            lp_elim[lo] = true;
            eliminated_cols += 1;

            for rj in targets {
                let Some(&(_, a_val)) = rows[rj].iter().find(|&&(c, _)| c == piv_col) else {
                    continue;
                };
                let scale = mod_r_mul(r, a_val, inv_piv);
                ops.fmul += 1;
                let merged = sparse_row_sub_scaled(&rows[rj], &piv_row, scale, r, ops);
                for &(c, _) in &merged {
                    let cu = c as usize;
                    if cu >= n_base_cols {
                        let o = cu - n_base_cols;
                        if !lp_elim[o] && !lp_inc[o].contains(&rj) {
                            lp_inc[o].push(rj);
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

    finalize_sge_result(
        &rows,
        &row_alive,
        max_col,
        Vec::new(),
        orig_rows,
        orig_cols,
        orig_nnz,
        eliminated_cols,
    )
}

#[allow(clippy::too_many_arguments)]
fn finalize_sge_result(
    rows: &[Vec<(u32, u128)>],
    row_alive: &[bool],
    max_col: usize,
    elim_log: Vec<(u32, Vec<(u32, u128)>)>,
    orig_rows: usize,
    orig_cols: usize,
    orig_nnz: usize,
    eliminated_cols: usize,
) -> SgeResult {
    let mut col_used = vec![false; max_col];
    for (ri, row) in rows.iter().enumerate() {
        if row_alive[ri] && !row.is_empty() {
            for &(c, _) in row {
                col_used[c as usize] = true;
            }
        }
    }
    let mut col_map = vec![u32::MAX; max_col];
    let mut inv_map = Vec::new();
    let mut next_col = 0u32;
    for (c, &used) in col_used.iter().enumerate() {
        if used {
            col_map[c] = next_col;
            inv_map.push(c as u32);
            next_col += 1;
        }
    }
    let mut final_rows = Vec::new();
    let mut core_nnz = 0usize;
    for (ri, row) in rows.iter().enumerate() {
        if !row_alive[ri] || row.is_empty() {
            continue;
        }
        let mut mapped: Vec<(u32, u128)> =
            row.iter().map(|&(c, v)| (col_map[c as usize], v)).collect();
        mapped.sort_unstable_by_key(|&(c, _)| c);
        core_nnz += mapped.len();
        final_rows.push(RelRow { entries: mapped });
    }
    SgeResult {
        core_rows: final_rows.len(),
        core_cols: next_col as usize,
        core_nnz,
        rows: final_rows,
        n_cols: next_col as usize,
        orig_total_cols: max_col,
        col_map_old_to_new: col_map,
        col_map_new_to_old: inv_map,
        elim_log,
        orig_rows,
        orig_cols,
        orig_nnz,
        eliminated_cols,
    }
}

/// Lead R4-L3: Exact Reverse-Backsubstituted Markowitz Structured Gaussian Elimination over `Z/rZ`!
///
/// Compresses BOTH LP columns AND FB columns (`N -> N_core`, `30%..65%` dimension drop) via:
/// 1. 2-core degree-1 column peeling (recording eliminated rows in `elim_log` for back-substitution),
/// 2. Weight-`<= 3` row pivots and bounded-fill Markowitz column elimination (`col_deg <= max_col_deg`,
///    predicted fill `<= max_fill` per target row, `row_nnz <= max_row_nnz`),
/// 3. Never eliminating `protected_cols` (e.g., `col_d1`, `col_d2`, `col_off`),
/// 4. Keeping `elim_log` so `backsubstitute_sge_mod_r` recovers 100% of original FB discrete logs!
#[allow(clippy::too_many_arguments)]
pub fn sge_compress_mod_r(
    raw_rows: &[RelRow],
    n_total_cols_hint: usize,
    protected_cols: &[usize],
    max_col_deg: usize,
    max_fill: usize,
    max_row_nnz: usize,
    min_core_cols: usize,
    r: u128,
    ops: &mut OpCounter,
) -> SgeResult {
    let mut rows: Vec<Vec<(u32, u128)>> = raw_rows.iter().map(|rr| rr.entries.clone()).collect();
    let mut row_alive = vec![true; rows.len()];
    let mut max_col = n_total_cols_hint;
    for &pc in protected_cols {
        max_col = max_col.max(pc + 1);
    }
    for row in &rows {
        for &(c, _) in row {
            max_col = max_col.max(c as usize + 1);
        }
    }
    let mut is_protected = vec![false; max_col];
    for &pc in protected_cols {
        if pc < max_col {
            is_protected[pc] = true;
        }
    }

    let mut col_inc: Vec<Vec<usize>> = vec![Vec::new(); max_col];
    for (ri, row) in rows.iter().enumerate() {
        for &(c, _) in row {
            col_inc[c as usize].push(ri);
        }
    }

    // Measure pre-SGE stats.
    let mut orig_rows = 0usize;
    let mut orig_nnz = 0usize;
    let mut orig_cols = 0usize;
    for (ri, row) in rows.iter().enumerate() {
        if row_alive[ri] && !row.is_empty() {
            orig_rows += 1;
            orig_nnz += row.len();
        }
    }
    for inc in &col_inc {
        if !inc.is_empty() {
            orig_cols += 1;
        }
    }

    let mut col_elim = vec![false; max_col];
    for c in 0..max_col {
        if col_inc[c].is_empty() {
            col_elim[c] = true;
        }
    }
    let mut active_cols = orig_cols;
    let mut elim_log: Vec<(u32, Vec<(u32, u128)>)> = Vec::new();
    let mut eliminated_cols = 0usize;

    loop {
        // Phase A: Peel all degree-1 non-protected columns (recording in elim_log for exact back-sub!).
        let mut peeled_any = false;
        for c in 0..max_col {
            if col_elim[c] || is_protected[c] {
                continue;
            }
            col_inc[c].retain(|&ri| row_alive[ri]);
            if col_inc[c].is_empty() {
                col_elim[c] = true;
                active_cols = active_cols.saturating_sub(1);
                continue;
            }
            if col_inc[c].len() == 1 {
                let ri = col_inc[c][0];
                // Do NOT kill a row that is the ONLY row containing a protected column!
                let touches_prot_singleton = rows[ri].iter().any(|&(ck, _)| {
                    let cu = ck as usize;
                    is_protected[cu] && col_inc[cu].iter().filter(|&&r2| row_alive[r2]).count() <= 1
                });
                if touches_prot_singleton {
                    continue;
                }
                let piv_col = c as u32;
                let piv_row = rows[ri].clone();
                if let Some(&(_, pv)) = piv_row.iter().find(|&&(ck, _)| ck == piv_col) {
                    if let Some(inv_pv) = mod_r_inv(r, pv) {
                        ops.finv += 1;
                        let norm_row: Vec<(u32, u128)> = piv_row
                            .iter()
                            .map(|&(ck, v)| {
                                if ck == piv_col {
                                    (ck, 1)
                                } else {
                                    ops.fmul += 1;
                                    (ck, mod_r_mul(r, v, inv_pv))
                                }
                            })
                            .collect();
                        elim_log.push((piv_col, norm_row));
                    }
                }
                row_alive[ri] = false;
                col_elim[c] = true;
                active_cols = active_cols.saturating_sub(1);
                eliminated_cols += 1;
                peeled_any = true;
            }
        }
        if peeled_any {
            continue;
        }
        if active_cols <= min_core_cols {
            break;
        }

        // Refresh active incidence lists for surviving columns.
        for c in 0..max_col {
            if !col_elim[c] {
                col_inc[c].retain(|&ri| row_alive[ri]);
                if col_inc[c].is_empty() {
                    col_elim[c] = true;
                    active_cols = active_cols.saturating_sub(1);
                }
            }
        }
        if active_cols <= min_core_cols {
            break;
        }

        // Phase B: Greedy Markowitz minimum-fill pivot selection (prioritizing weight <= 3 rows!).
        // Score tuple: `(markowitz_cost, piv_nnz, deg, col_idx, piv_ri)`.
        let mut best: Option<(usize, usize, usize, usize, usize)> = None;
        for (c, inc) in col_inc.iter().enumerate() {
            if col_elim[c] || is_protected[c] {
                continue;
            }
            let deg = inc.len();
            if deg < 2 || deg > max_col_deg {
                continue;
            }
            // Pick sparsest pivot row in `inc` (preferring rows without protected cols).
            let mut best_piv: Option<(usize, usize, usize)> = None; // (has_prot, nnz, ri)
            for &ri in inc {
                let nnz = rows[ri].len();
                let hp = usize::from(rows[ri].iter().any(|&(ck, _)| is_protected[ck as usize]));
                let key = (hp, nnz, ri);
                if best_piv.is_none_or(|b| (key.0, key.1) < (b.0, b.1)) {
                    best_piv = Some(key);
                }
            }
            let Some((_, piv_nnz, piv_ri)) = best_piv else {
                continue;
            };
            // Allow `deg == 2` merges aggressively (reduces both cols & nnz whenever row cap holds),
            // and allow `deg >= 3` whenever Markowitz fill stays within budget (`<= max_fill * 12`).
            let markowitz = (deg - 1).saturating_mul(piv_nnz.saturating_sub(1));
            if deg >= 3 && piv_nnz > 3 && markowitz > max_fill.saturating_mul(12).max(24) {
                continue;
            }
            let mut row_cap_ok = true;
            for &rj in inc {
                if rj != piv_ri && rows[rj].len() + piv_nnz.saturating_sub(2) > max_row_nnz {
                    row_cap_ok = false;
                    break;
                }
            }
            if !row_cap_ok {
                continue;
            }
            let cand = (markowitz, piv_nnz, deg, c, piv_ri);
            if best.is_none_or(|b| (cand.0, cand.1, cand.2) < (b.0, b.1, b.2)) {
                best = Some(cand);
                if markowitz <= 4 {
                    break;
                }
            }
        }

        let Some((_, _, _, piv_c_usize, piv_ri)) = best else {
            break;
        };
        let piv_col = piv_c_usize as u32;
        let piv_row = rows[piv_ri].clone();
        let Some(&(_, piv_val)) = piv_row.iter().find(|&&(ck, _)| ck == piv_col) else {
            col_elim[piv_c_usize] = true;
            active_cols = active_cols.saturating_sub(1);
            continue;
        };
        let Some(inv_piv) = mod_r_inv(r, piv_val) else {
            col_elim[piv_c_usize] = true;
            active_cols = active_cols.saturating_sub(1);
            continue;
        };
        ops.finv += 1;

        // Normalize pivot row once for BOTH elimination and reverse back-substitution!
        let norm_piv: Vec<(u32, u128)> = piv_row
            .iter()
            .map(|&(ck, v)| {
                if ck == piv_col {
                    (ck, 1)
                } else {
                    ops.fmul += 1;
                    (ck, mod_r_mul(r, v, inv_piv))
                }
            })
            .collect();
        elim_log.push((piv_col, norm_piv.clone()));

        let targets: Vec<usize> = col_inc[piv_c_usize]
            .iter()
            .copied()
            .filter(|&rj| rj != piv_ri && row_alive[rj])
            .collect();
        row_alive[piv_ri] = false;
        col_elim[piv_c_usize] = true;
        active_cols = active_cols.saturating_sub(1);
        eliminated_cols += 1;

        for rj in targets {
            let Some(&(_, a_val)) = rows[rj].iter().find(|&&(ck, _)| ck == piv_col) else {
                continue;
            };
            let merged = sparse_row_sub_scaled(&rows[rj], &norm_piv, a_val, r, ops);
            for &(ck, _) in &merged {
                let cu = ck as usize;
                if !col_elim[cu] && !col_inc[cu].contains(&rj) {
                    col_inc[cu].push(rj);
                }
            }
            rows[rj] = merged;
            if rows[rj].is_empty() {
                row_alive[rj] = false;
            }
        }
    }

    finalize_sge_result(
        &rows,
        &row_alive,
        max_col,
        elim_log,
        orig_rows,
        orig_cols,
        orig_nnz,
        eliminated_cols,
    )
}

/// Replay `sge.elim_log` in exact reverse order to lift a compressed core nullspace vector
/// `z_core` (`len == sge.n_cols`) back to the FULL original column space (`len == sge.orig_total_cols`)!
pub fn backsubstitute_sge_mod_r(
    sge: &SgeResult,
    z_core: &[u128],
    r: u128,
    ops: &mut OpCounter,
) -> Vec<u128> {
    let mut z_full = vec![0u128; sge.orig_total_cols];
    for (new_c, &val) in z_core.iter().enumerate() {
        let old_c = sge.col_map_new_to_old[new_c] as usize;
        z_full[old_c] = val;
    }
    for (elim_col, norm_piv) in sge.elim_log.iter().rev() {
        let mut acc = 0u128;
        for &(c, v) in norm_piv {
            if c == *elim_col {
                continue;
            }
            let zc = z_full[c as usize];
            if zc != 0 {
                ops.fmul += 1;
                ops.fadd += 1;
                acc = mod_r_add(r, acc, mod_r_mul(r, v, zc));
            }
        }
        z_full[*elim_col as usize] = mod_r_neg(r, acc);
    }
    z_full
}

// ============================================================================
// Lead R4-L3: Exact Unimodular (`pivot in {+-1}`) Markowitz SGE over `Z`
// ============================================================================

pub type UnimodularElimStep = (u32, i64, Vec<(u32, i64)>);

#[derive(Clone, Debug, Default)]
pub struct UnimodularSgeResult {
    pub core_int_rows: Vec<IntRelRow>,
    pub n_core_cols: usize,
    pub orig_total_cols: usize,
    pub col_map_old_to_new: Vec<u32>,
    pub col_map_new_to_old: Vec<u32>,
    /// Elimination log over `Z`: `(elim_old_col, piv_sign in {+1,-1}, piv_row_entries)`.
    /// Satisfies `piv_sign * z[elim_col] + sum_{c != elim_col} v * z[c] == 0`.
    pub elim_log_int: Vec<UnimodularElimStep>,
    pub orig_cols: usize,
    pub eliminated_cols: usize,
}

fn int_row_sub_scaled(
    dst: &[(u32, i64)],
    pivot: &[(u32, i64)],
    scale: i64,
    max_abs: i64,
) -> Option<Vec<(u32, i64)>> {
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
            let v = -(scale as i128) * (vj as i128);
            if v.abs() > max_abs as i128 {
                return None;
            }
            if v != 0 {
                out.push((cj, v as i64));
            }
            j += 1;
        } else {
            let v = (vi as i128) - (scale as i128) * (vj as i128);
            if v.abs() > max_abs as i128 {
                return None;
            }
            if v != 0 {
                out.push((ci, v as i64));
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
        let v = -(scale as i128) * (pivot[j].1 as i128);
        if v.abs() > max_abs as i128 {
            return None;
        }
        if v != 0 {
            out.push((pivot[j].0, v as i64));
        }
        j += 1;
    }
    Some(out)
}

/// Exact Unimodular (`pivot in {+1, -1}`) Markowitz SGE over `Z` for Order-Free Multi-Prime CRT!
/// Every row operation belongs to `GL_m(Z)`, preserving exact `det(A)` and Smith Normal Form while
/// shrinking the CRT dimension `N -> N_core` (`30%..55%`) AND preserving exact back-substitution
/// for `100%` of original FB discrete logs!
pub fn sge_compress_unimodular_int(
    raw_rows: &[IntRelRow],
    n_fb_cols: usize,
    max_col_deg: usize,
    max_row_nnz: usize,
    min_core_cols: usize,
) -> UnimodularSgeResult {
    let mut rows: Vec<Vec<(u32, i64)>> = raw_rows.iter().map(|r| r.entries.clone()).collect();
    let mut row_alive = vec![true; rows.len()];
    let mut col_inc: Vec<Vec<usize>> = vec![Vec::new(); n_fb_cols];
    for (ri, row) in rows.iter().enumerate() {
        for &(c, _) in row {
            if (c as usize) < n_fb_cols {
                col_inc[c as usize].push(ri);
            }
        }
    }
    // First 2-core peel degree-1 columns cleanly (preserving unimodularity only for `|v| == 1`!).
    let mut col_elim = vec![false; n_fb_cols];
    let mut active_cols = 0usize;
    for c in 0..n_fb_cols {
        if col_inc[c].is_empty() {
            col_elim[c] = true;
        } else {
            active_cols += 1;
        }
    }
    let orig_cols = active_cols;
    let mut elim_log_int: Vec<UnimodularElimStep> = Vec::new();
    let mut eliminated_cols = 0usize;

    loop {
        if active_cols <= min_core_cols {
            break;
        }
        for c in 0..n_fb_cols {
            if !col_elim[c] {
                col_inc[c].retain(|&ri| row_alive[ri]);
                if col_inc[c].is_empty() {
                    col_elim[c] = true;
                    active_cols = active_cols.saturating_sub(1);
                }
            }
        }
        if active_cols <= min_core_cols {
            break;
        }

        // Greedy Markowitz pick strictly requiring unimodular pivot `|v| == 1`!
        let mut best: Option<(usize, usize, usize, usize, usize, i64)> = None;
        for (c, inc) in col_inc.iter().enumerate() {
            if col_elim[c] {
                continue;
            }
            let deg = inc.len();
            if deg == 0 || deg > max_col_deg {
                continue;
            }
            let mut best_piv: Option<(usize, usize, i64)> = None;
            for &ri in inc {
                if let Some(&(_, pv)) = rows[ri].iter().find(|&&(ck, _)| ck == c as u32) {
                    if pv == 1 || pv == -1 {
                        let nnz = rows[ri].len();
                        if best_piv.is_none_or(|(bn, _, _)| nnz < bn) {
                            best_piv = Some((nnz, ri, pv));
                        }
                    }
                }
            }
            let Some((piv_nnz, piv_ri, piv_sgn)) = best_piv else {
                continue;
            };
            if deg > 1
                && inc.iter().any(|&rj| {
                    rj != piv_ri && rows[rj].len() + piv_nnz.saturating_sub(2) > max_row_nnz
                })
            {
                continue;
            }
            let markowitz = deg
                .saturating_sub(1)
                .saturating_mul(piv_nnz.saturating_sub(1));
            if deg >= 3 && piv_nnz > 3 && markowitz > 96 {
                continue;
            }
            let cand = (markowitz, piv_nnz, deg, c, piv_ri, piv_sgn);
            if best.is_none_or(|b| (cand.0, cand.1, cand.2) < (b.0, b.1, b.2)) {
                best = Some(cand);
                if markowitz <= 4 {
                    break;
                }
            }
        }
        let Some((_, _, _, piv_c, piv_ri, piv_sgn)) = best else {
            break;
        };
        let piv_col = piv_c as u32;
        let piv_row = rows[piv_ri].clone();
        let targets: Vec<usize> = col_inc[piv_c]
            .iter()
            .copied()
            .filter(|&rj| rj != piv_ri && row_alive[rj])
            .collect();

        // Dry-run coefficient guard (`|entry| <= 2000`) so CRT denominators stay razor-small!
        let mut new_rows: Vec<(usize, Vec<(u32, i64)>)> = Vec::with_capacity(targets.len());
        let mut all_ok = true;
        for &rj in &targets {
            let Some(&(_, av)) = rows[rj].iter().find(|&&(ck, _)| ck == piv_col) else {
                continue;
            };
            let scale = av * piv_sgn; // since piv_sgn in {+1, -1}, av / piv_sgn == av * piv_sgn!
            if let Some(merged) = int_row_sub_scaled(&rows[rj], &piv_row, scale, 2000) {
                new_rows.push((rj, merged));
            } else {
                all_ok = false;
                break;
            }
        }
        if !all_ok {
            // Skip this pivot if it would inflate integer magnitudes.
            col_inc[piv_c].retain(|&ri| ri != piv_ri);
            if col_inc[piv_c].is_empty() {
                break;
            }
            continue;
        }

        elim_log_int.push((piv_col, piv_sgn, piv_row));
        row_alive[piv_ri] = false;
        col_elim[piv_c] = true;
        active_cols = active_cols.saturating_sub(1);
        eliminated_cols += 1;

        for (rj, merged) in new_rows {
            for &(ck, _) in &merged {
                let cu = ck as usize;
                if !col_elim[cu] && !col_inc[cu].contains(&rj) {
                    col_inc[cu].push(rj);
                }
            }
            rows[rj] = merged;
            if rows[rj].is_empty() {
                row_alive[rj] = false;
            }
        }
    }

    let mut col_used = vec![false; n_fb_cols];
    for (ri, row) in rows.iter().enumerate() {
        if row_alive[ri] && !row.is_empty() {
            for &(c, _) in row {
                col_used[c as usize] = true;
            }
        }
    }
    let mut old_to_new = vec![u32::MAX; n_fb_cols];
    let mut new_to_old = Vec::new();
    let mut next_id = 0u32;
    for (c, &used) in col_used.iter().enumerate() {
        if used {
            old_to_new[c] = next_id;
            new_to_old.push(c as u32);
            next_id += 1;
        }
    }
    let mut core_int_rows = Vec::new();
    for (ri, row) in rows.iter().enumerate() {
        if !row_alive[ri] || row.is_empty() {
            continue;
        }
        let pairs: Vec<(u32, i64)> = row
            .iter()
            .map(|&(c, v)| (old_to_new[c as usize], v))
            .collect();
        core_int_rows.push(IntRelRow::from_signed(&pairs));
    }
    UnimodularSgeResult {
        core_int_rows,
        n_core_cols: next_id as usize,
        orig_total_cols: n_fb_cols,
        col_map_old_to_new: old_to_new,
        col_map_new_to_old: new_to_old,
        elim_log_int,
        orig_cols,
        eliminated_cols,
    }
}

/// Replay unimodular integer SGE elimination log modulo discovered prime `r` to lift core FB logs
/// `z_core` (`len == usge.n_core_cols`) to ALL original FB discrete logs (`len == usge.orig_total_cols`)!
pub fn backsubstitute_unimodular_mod_r(
    usge: &UnimodularSgeResult,
    z_core: &[u128],
    r: u128,
    ops: &mut OpCounter,
) -> Vec<u128> {
    let mut z_full = vec![0u128; usge.orig_total_cols];
    for (nc, &val) in z_core.iter().enumerate() {
        z_full[usge.col_map_new_to_old[nc] as usize] = val;
    }
    for (elim_col, piv_sgn, piv_row) in usge.elim_log_int.iter().rev() {
        let mut acc = 0u128;
        for &(c, v) in piv_row {
            if c == *elim_col {
                continue;
            }
            let zc = z_full[c as usize];
            if zc != 0 {
                let vm = i64_to_mod_r(v, r);
                ops.fmul += 1;
                ops.fadd += 1;
                acc = mod_r_add(r, acc, mod_r_mul(r, vm, zc));
            }
        }
        // `piv_sgn * z[elim_col] + acc == 0 mod r` => if piv_sgn == +1: `-acc`; if piv_sgn == -1: `+acc`.
        z_full[*elim_col as usize] = if *piv_sgn == 1 {
            mod_r_neg(r, acc)
        } else {
            acc
        };
    }
    z_full
}

// ============================================================================
// Wiedemann Metrics + Frozen Scalar (`b = 1`) + Delayed-Reduction Block (`b = 4`, `b = 8`)
// ============================================================================

#[derive(Clone, Debug)]
pub struct WiedemannSolution {
    pub nullspace_vec: Vec<u128>,
    pub attempts: u32,
    pub seq_spmv_passes: u64,
    pub mod_reductions_saved: u64,
    pub fmuls_saved_signsplit: u64,
    pub unit_entries_pct: f64,
    pub krylov_len: usize,
    pub minpoly_deg: usize,
    pub block_size: usize,
}

fn verify_kernel_vec(rows: &[RelRow], z_vec: &[u128], r: u128) -> bool {
    if z_vec.iter().all(|&v| v == 0) {
        return false;
    }
    for row in rows {
        let mut dot = 0u128;
        for &(c, v) in &row.entries {
            let zv = z_vec[c as usize];
            if zv != 0 {
                dot = mod_r_add(r, dot, mod_r_mul(r, v, zv));
            }
        }
        if dot != 0 {
            return false;
        }
    }
    true
}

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

/// Apply symmetric normal operator `y = M^T (D_row (M (D_col x))) mod r` using CSR row-wise
/// delayed modular reduction (`U256Acc`)!
#[allow(clippy::too_many_arguments)]
fn apply_normal_op_delayed_scalar(
    rows: &[RelRow],
    n_cols: usize,
    d_row: &[u128],
    d_col: &[u128],
    x: &[u128],
    r: u128,
    two128: u128,
    ops: &mut OpCounter,
    mod_reds_saved: &mut u64,
) -> Vec<u128> {
    let mut dx = vec![0u128; n_cols];
    for i in 0..n_cols {
        if x[i] != 0 {
            ops.fmul += 1;
            dx[i] = mod_r_mul(r, d_col[i], x[i]);
        }
    }
    let mut y_acc = vec![U256Acc::zero(); n_cols];
    let mut y_touches = vec![0u64; n_cols];
    for (ri, row) in rows.iter().enumerate() {
        let mut dot_acc = U256Acc::zero();
        let mut nz = 0u64;
        for &(c, v) in &row.entries {
            let xv = dx[c as usize];
            if xv != 0 {
                ops.fmul += 1;
                ops.fadd += 1;
                dot_acc.add_mul_u128(v, xv);
                nz += 1;
            }
        }
        if nz > 1 {
            *mod_reds_saved += nz - 1;
        }
        if !dot_acc.is_zero() {
            let dot = dot_acc.reduce_mod_r(r, two128);
            if dot != 0 {
                ops.fmul += 1;
                let scaled = mod_r_mul(r, d_row[ri], dot);
                for &(c, v) in &row.entries {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    y_acc[c as usize].add_mul_u128(v, scaled);
                    y_touches[c as usize] += 1;
                }
            }
        }
    }
    let mut y = vec![0u128; n_cols];
    for i in 0..n_cols {
        if y_touches[i] > 1 {
            *mod_reds_saved += y_touches[i] - 1;
        }
        if !y_acc[i].is_zero() {
            y[i] = y_acc[i].reduce_mod_r(r, two128);
        }
    }
    y
}

/// Frozen Round-3 Scalar Wiedemann (`b = 1`) baseline.
pub fn scalar_wiedemann_nullspace(
    rows: &[RelRow],
    n_cols: usize,
    seed: u64,
    r: u128,
    max_attempts: u32,
    ops: &mut OpCounter,
) -> Option<WiedemannSolution> {
    if n_cols == 0 || rows.is_empty() {
        return None;
    }
    let two128 = precompute_two128_mod_r(r);
    let mut rng = SplitMix64::new(seed ^ 0x517C_C1B7_2722_0A95);
    let mut total_passes = 0u64;
    let mut dummy_saved = 0u64;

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
        let x: Vec<u128> = (0..n_cols)
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1).max(1)))
            .collect();

        let b_vec = apply_normal_op_delayed_scalar(
            rows,
            n_cols,
            &d_row,
            &d_col,
            &x,
            r,
            two128,
            ops,
            &mut dummy_saved,
        );
        total_passes += 1;
        let seq_len = 2 * n_cols + 4;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = b_vec.clone();
        for step in 0..seq_len {
            let mut dot_acc = U256Acc::zero();
            for i in 0..n_cols {
                if cur[i] != 0 {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    dot_acc.add_mul_u128(u[i], cur[i]);
                }
            }
            seq.push(dot_acc.reduce_mod_r(r, two128));
            if step + 1 < seq_len {
                cur = apply_normal_op_delayed_scalar(
                    rows,
                    n_cols,
                    &d_row,
                    &d_col,
                    &cur,
                    r,
                    two128,
                    ops,
                    &mut dummy_saved,
                );
                total_passes += 1;
            }
        }

        let c_poly = berlekamp_massey_mod_r(&seq, r, ops);
        let l = c_poly.len().saturating_sub(1);
        if l == 0 {
            continue;
        }
        let mut k_end = l;
        while k_end > 0 && c_poly[k_end] == 0 {
            k_end -= 1;
        }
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
                cur = apply_normal_op_delayed_scalar(
                    rows,
                    n_cols,
                    &d_row,
                    &d_col,
                    &cur,
                    r,
                    two128,
                    ops,
                    &mut dummy_saved,
                );
                total_passes += 1;
            }
        }
        let mut z_vec = vec![0u128; n_cols];
        for i in 0..n_cols {
            ops.fmul += 1;
            z_vec[i] = mod_r_mul(r, d_col[i], w_cand[i]);
        }
        if verify_kernel_vec(rows, &z_vec, r) {
            return Some(WiedemannSolution {
                nullspace_vec: z_vec,
                attempts: attempt,
                seq_spmv_passes: total_passes,
                mod_reductions_saved: 0,
                fmuls_saved_signsplit: 0,
                unit_entries_pct: 0.0,
                krylov_len: seq_len,
                minpoly_deg: k_end,
                block_size: 1,
            });
        }
    }
    None
}

/// Apply symmetric normal operator `Y = M^T (D_row (M (D_col X))) mod r` simultaneously to `B`
/// columns using CSR row-wise & column-wise **delayed modular reduction (`U256Acc`)**!
#[allow(clippy::too_many_arguments)]
fn apply_normal_op_delayed_block<const B: usize>(
    rows: &[RelRow],
    n_cols: usize,
    d_row: &[u128],
    d_col: &[u128],
    x: &[[u128; B]],
    r: u128,
    two128: u128,
    ops: &mut OpCounter,
    mod_reds_saved: &mut u64,
) -> Vec<[u128; B]> {
    let mut dx = vec![[0u128; B]; n_cols];
    for i in 0..n_cols {
        let dc = d_col[i];
        for lane in 0..B {
            let v = x[i][lane];
            if v != 0 {
                ops.fmul += 1;
                dx[i][lane] = mod_r_mul(r, dc, v);
            }
        }
    }
    let mut y_acc = vec![[U256Acc::zero(); B]; n_cols];
    let mut col_touches = vec![0u64; n_cols];
    for (ri, row) in rows.iter().enumerate() {
        let mut dots = [U256Acc::zero(); B];
        let mut lane_nz = [0u64; B];
        for &(c, v) in &row.entries {
            let xv = &dx[c as usize];
            for lane in 0..B {
                if xv[lane] != 0 {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    dots[lane].add_mul_u128(v, xv[lane]);
                    lane_nz[lane] += 1;
                }
            }
        }
        let dr = d_row[ri];
        let mut scaled = [0u128; B];
        let mut any_nz = false;
        for lane in 0..B {
            if lane_nz[lane] > 1 {
                *mod_reds_saved += lane_nz[lane] - 1;
            }
            if !dots[lane].is_zero() {
                let dm = dots[lane].reduce_mod_r(r, two128);
                if dm != 0 {
                    ops.fmul += 1;
                    scaled[lane] = mod_r_mul(r, dr, dm);
                    any_nz = true;
                }
            }
        }
        if any_nz {
            for &(c, v) in &row.entries {
                let yc = &mut y_acc[c as usize];
                col_touches[c as usize] += 1;
                for lane in 0..B {
                    if scaled[lane] != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        yc[lane].add_mul_u128(v, scaled[lane]);
                    }
                }
            }
        }
    }
    let mut y = vec![[0u128; B]; n_cols];
    for i in 0..n_cols {
        if col_touches[i] > 1 {
            *mod_reds_saved += (col_touches[i] - 1) * (B as u64);
        }
        for lane in 0..B {
            if !y_acc[i][lane].is_zero() {
                y[i][lane] = y_acc[i][lane].reduce_mod_r(r, two128);
            }
        }
    }
    y
}

/// Generic Beckermann-Labahn (1994) right `sigma`-basis over `F_r^{B x B}[z]` (`2B x 2B` basis,
/// supporting BOTH `b = 4` (`8x8`) AND `b = 8` (`16x16`) with delayed `U256Acc` discrepancies!).
fn beckermann_labahn_generic<const B: usize, const M: usize>(
    seq: &[[[u128; B]; B]],
    r: u128,
    two128: u128,
    ops: &mut OpCounter,
    mod_reds_saved: &mut u64,
) -> Vec<(usize, Vec<[u128; B]>)> {
    debug_assert_eq!(M, 2 * B);
    let t_len = seq.len();
    let mut basis: [Vec<[u128; M]>; M] = std::array::from_fn(|c| {
        let mut v = [0u128; M];
        v[c] = 1;
        vec![v]
    });
    let mut delta: [usize; M] = std::array::from_fn(|c| usize::from(c >= B));

    for k in 0..t_len {
        for row_idx in 0..B {
            let mut disc = [0u128; M];
            for c in 0..M {
                let p_col = &basis[c];
                let max_j = k.min(p_col.len().saturating_sub(1));
                let mut acc = U256Acc::zero();
                let mut nz = 0u64;
                for j in 0..=max_j {
                    let s_row = &seq[k - j][row_idx];
                    let f_j = &p_col[j];
                    for u in 0..B {
                        let fu = f_j[u];
                        if fu != 0 && s_row[u] != 0 {
                            ops.fmul += 1;
                            ops.fadd += 1;
                            acc.add_mul_u128(s_row[u], fu);
                            nz += 1;
                        }
                    }
                }
                if nz > 1 {
                    *mod_reds_saved += nz - 1;
                }
                let mut d_val = acc.reduce_mod_r(r, two128);
                if k < p_col.len() {
                    let gk = p_col[k][B + row_idx];
                    if gk != 0 {
                        ops.fadd += 1;
                        d_val = mod_r_sub(r, d_val, gk);
                    }
                }
                disc[c] = d_val;
            }

            let mut piv: Option<usize> = None;
            for c in 0..M {
                if disc[c] != 0 && piv.is_none_or(|p_idx| delta[c] < delta[p_idx]) {
                    piv = Some(c);
                }
            }
            let Some(piv_c) = piv else {
                continue;
            };
            let Some(inv_piv) = mod_r_inv(r, disc[piv_c]) else {
                continue;
            };
            ops.finv += 1;

            let piv_poly = basis[piv_c].clone();
            for c in 0..M {
                if c == piv_c || disc[c] == 0 {
                    continue;
                }
                ops.fmul += 1;
                let alpha = mod_r_mul(r, disc[c], inv_piv);
                if basis[c].len() < piv_poly.len() {
                    basis[c].resize(piv_poly.len(), [0u128; M]);
                }
                for (deg_i, pv) in piv_poly.iter().enumerate() {
                    let dst = &mut basis[c][deg_i];
                    for lane in 0..M {
                        if pv[lane] != 0 {
                            ops.fmul += 1;
                            ops.fadd += 1;
                            let prod = mod_r_mul(r, alpha, pv[lane]);
                            dst[lane] = mod_r_sub(r, dst[lane], prod);
                        }
                    }
                }
                while basis[c].len() > 1 && basis[c].last().unwrap().iter().all(|&x| x == 0) {
                    basis[c].pop();
                }
            }
            basis[piv_c].insert(0, [0u128; M]);
            delta[piv_c] += 1;
        }
    }

    let mut candidates: Vec<(usize, Vec<[u128; B]>)> = Vec::with_capacity(M);
    for c in 0..M {
        let mut f_poly: Vec<[u128; B]> = basis[c]
            .iter()
            .map(|row_m| std::array::from_fn(|u| row_m[u]))
            .collect();
        while f_poly.len() > 1 && f_poly.last().unwrap().iter().all(|&x| x == 0) {
            f_poly.pop();
        }
        if f_poly.iter().any(|v| v.iter().any(|&x| x != 0)) {
            candidates.push((delta[c], f_poly));
        }
    }
    candidates.sort_by_key(|(d, f)| (*d, f.len()));
    candidates
}

fn block_wiedemann_delayed_const<const B: usize, const M: usize>(
    rows: &[RelRow],
    n_cols: usize,
    seed: u64,
    r: u128,
    max_attempts: u32,
    ops: &mut OpCounter,
) -> Option<WiedemannSolution> {
    if n_cols == 0 || rows.is_empty() {
        return None;
    }
    let two128 = precompute_two128_mod_r(r);
    let mut rng = SplitMix64::new(seed ^ (B as u64).wrapping_mul(0xB8B8_517C_C1B7_2722));
    let mut total_passes = 0u64;
    let mut mod_reds_saved = 0u64;

    for attempt in 1..=max_attempts {
        let d_row: Vec<u128> = (0..rows.len())
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1).max(1)))
            .collect();
        let d_col: Vec<u128> = (0..n_cols)
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1).max(1)))
            .collect();
        // Coppersmith (1994) coordinate left-projection `U = [e_{u_0}, ..., e_{u_{B-1}}]`
        // (valid with probability >= 1 - 2n/r thanks to Kaltofen-Saunders diagonal `D_row, D_col`,
        // eliminating all `B^2 * n` dense inner-product multiplies per Krylov step!).
        let mut u_cols = [0usize; B];
        for lane in 0..B {
            let mut pick = (rng.next_u64() as usize) % n_cols;
            if n_cols >= B {
                while u_cols[..lane].contains(&pick) {
                    pick = (pick + 1) % n_cols;
                }
            }
            u_cols[lane] = pick;
        }
        let v0: Vec<[u128; B]> = (0..n_cols)
            .map(|_| std::array::from_fn(|_| 1 + (rng.next_u64() as u128 % (r - 1).max(1))))
            .collect();

        let b_mat = apply_normal_op_delayed_block::<B>(
            rows,
            n_cols,
            &d_row,
            &d_col,
            &v0,
            r,
            two128,
            ops,
            &mut mod_reds_saved,
        );
        total_passes += 1;

        // `T = ceil(2*n/B) + 4` (`T ~ 0.25*n + 4` for B=8, `T ~ 0.5*n + 4` for B=4).
        let seq_len = ((2 * n_cols).div_ceil(B) + 4).min(2 * n_cols + 4).max(10);
        let mut seq: Vec<[[u128; B]; B]> = Vec::with_capacity(seq_len);
        let mut cur = b_mat.clone();

        for step in 0..seq_len {
            let mut s_t = [[0u128; B]; B];
            for r_lane in 0..B {
                s_t[r_lane] = cur[u_cols[r_lane]];
            }
            seq.push(s_t);
            if step + 1 < seq_len {
                cur = apply_normal_op_delayed_block::<B>(
                    rows,
                    n_cols,
                    &d_row,
                    &d_col,
                    &cur,
                    r,
                    two128,
                    ops,
                    &mut mod_reds_saved,
                );
                total_passes += 1;
            }
        }

        let candidates =
            beckermann_labahn_generic::<B, M>(&seq, r, two128, ops, &mut mod_reds_saved);
        for (_delta_c, f_poly) in candidates {
            let deg = f_poly.len().saturating_sub(1);
            let h: Vec<[u128; B]> = (0..=deg).map(|j| f_poly[deg - j]).collect();
            let Some(s_start) = h.iter().position(|v| v.iter().any(|&x| x != 0)) else {
                continue;
            };
            // Pass 2: Single-vector Horner evaluation (`deg - s_start - 1` scalar delayed-reduction SpMVs!).
            let mut acc = vec![0u128; n_cols];
            if deg > s_start {
                for j in (s_start + 1..=deg).rev() {
                    if j < deg {
                        acc = apply_normal_op_delayed_scalar(
                            rows,
                            n_cols,
                            &d_row,
                            &d_col,
                            &acc,
                            r,
                            two128,
                            ops,
                            &mut mod_reds_saved,
                        );
                        total_passes += 1;
                    }
                    let hj = &h[j];
                    for i in 0..n_cols {
                        let mut sum_acc = U256Acc::zero();
                        for lane in 0..B {
                            let hjl = hj[lane];
                            if hjl != 0 && b_mat[i][lane] != 0 {
                                ops.fmul += 1;
                                ops.fadd += 1;
                                sum_acc.add_mul_u128(b_mat[i][lane], hjl);
                            }
                        }
                        if !sum_acc.is_zero() {
                            acc[i] = mod_r_add(r, acc[i], sum_acc.reduce_mod_r(r, two128));
                        }
                    }
                }
            }
            let hs = &h[s_start];
            let mut w_cur = acc;
            for i in 0..n_cols {
                let mut sum_acc = U256Acc::zero();
                for lane in 0..B {
                    let hsl = hs[lane];
                    if hsl != 0 && v0[i][lane] != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        sum_acc.add_mul_u128(v0[i][lane], hsl);
                    }
                }
                if !sum_acc.is_zero() {
                    w_cur[i] = mod_r_add(r, w_cur[i], sum_acc.reduce_mod_r(r, two128));
                }
            }
            if w_cur.iter().all(|&x| x == 0) {
                continue;
            }
            for _ in 0..=s_start {
                let mut z_vec = vec![0u128; n_cols];
                for i in 0..n_cols {
                    ops.fmul += 1;
                    z_vec[i] = mod_r_mul(r, d_col[i], w_cur[i]);
                }
                if verify_kernel_vec(rows, &z_vec, r) {
                    return Some(WiedemannSolution {
                        nullspace_vec: z_vec,
                        attempts: attempt,
                        seq_spmv_passes: total_passes,
                        mod_reductions_saved: mod_reds_saved,
                        fmuls_saved_signsplit: 0,
                        unit_entries_pct: 0.0,
                        krylov_len: seq_len,
                        minpoly_deg: deg,
                        block_size: B,
                    });
                }
                let next_w = apply_normal_op_delayed_scalar(
                    rows,
                    n_cols,
                    &d_row,
                    &d_col,
                    &w_cur,
                    r,
                    two128,
                    ops,
                    &mut mod_reds_saved,
                );
                total_passes += 1;
                if next_w.iter().all(|&x| x == 0) {
                    break;
                }
                w_cur = next_w;
            }
        }
    }
    None
}

/// Frozen Round-3 `b = 4` Block Wiedemann (`8x8` Beckermann-Labahn + Horner Pass-2).
pub fn block_wiedemann_nullspace_b4(
    rows: &[RelRow],
    n_cols: usize,
    seed: u64,
    r: u128,
    max_attempts: u32,
    ops: &mut OpCounter,
) -> Option<WiedemannSolution> {
    block_wiedemann_delayed_const::<4, 8>(rows, n_cols, seed, r, max_attempts, ops)
}

/// Lead R4-L4: Delayed-Reduction `b = 8` Block Wiedemann (`16x16` Beckermann-Labahn over `F_r^{8x8}[z]`
/// with CSR row-wise `U256Acc` delayed reduction and Horner Pass-2), with adaptive `b = 4` (`28 <= N < 64`)
/// and scalar `b = 1` (`N < 28`) fallback for tiny SGE-compressed cores.
pub fn block_wiedemann_nullspace_b8_adaptive(
    rows: &[RelRow],
    n_cols: usize,
    seed: u64,
    r: u128,
    max_attempts: u32,
    ops: &mut OpCounter,
) -> Option<WiedemannSolution> {
    if n_cols >= 64 {
        block_wiedemann_delayed_const::<8, 16>(rows, n_cols, seed, r, max_attempts, ops)
    } else if n_cols >= 28 {
        block_wiedemann_delayed_const::<4, 8>(rows, n_cols, seed, r, max_attempts, ops)
    } else {
        scalar_wiedemann_nullspace(rows, n_cols, seed, r, max_attempts, ops)
    }
}

// ============================================================================
// Lead R5-L3/L4: Sign-Split `+-1` Zero-Multiply CSR Delayed-Reduction Block Wiedemann!
// Separates every sparse row into `pos_cols` (`+1`), `neg_cols` (`r - 1`), and `heavy_cols`
// (`v != +-1`), eliminating 100% of `fmul`s on all unit entries in BOTH `M * x` AND `M^T * w`!
// ============================================================================

#[derive(Clone, Debug, Default)]
pub struct SignSplitRow {
    pub pos_cols: Vec<u32>,
    pub neg_cols: Vec<u32>,
    pub heavy_cols: Vec<(u32, u128)>,
}

#[derive(Clone, Debug, Default)]
pub struct SignSplitCsr {
    pub rows: Vec<SignSplitRow>,
    pub unit_entries: usize,
    pub total_entries: usize,
}

impl SignSplitCsr {
    pub fn from_rel_rows(rows: &[RelRow], r: u128) -> Self {
        let neg_one = r.saturating_sub(1);
        let mut out_rows = Vec::with_capacity(rows.len());
        let mut unit_entries = 0usize;
        let mut total_entries = 0usize;
        for row in rows {
            let mut srow = SignSplitRow::default();
            for &(c, v) in &row.entries {
                if v == 0 {
                    continue;
                }
                total_entries += 1;
                if v == 1 {
                    srow.pos_cols.push(c);
                    unit_entries += 1;
                } else if v == neg_one {
                    srow.neg_cols.push(c);
                    unit_entries += 1;
                } else {
                    srow.heavy_cols.push((c, v));
                }
            }
            out_rows.push(srow);
        }
        Self {
            rows: out_rows,
            unit_entries,
            total_entries,
        }
    }

    #[inline]
    pub fn unit_entries_pct(&self) -> f64 {
        if self.total_entries == 0 {
            0.0
        } else {
            100.0 * (self.unit_entries as f64) / (self.total_entries as f64)
        }
    }
}

/// Sign-split `+-1` zero-multiply CSR delayed-reduction scalar normal operator
/// `y = M^T D_row M D_col x mod r` (ZERO `fmul` on all `+1` and `-1` entries!).
#[allow(clippy::too_many_arguments)]
pub fn apply_normal_op_signsplit_scalar(
    csr: &SignSplitCsr,
    n_cols: usize,
    d_row: &[u128],
    d_col: &[u128],
    x: &[u128],
    r: u128,
    two128: u128,
    ops: &mut OpCounter,
    mod_reds_saved: &mut u64,
    fmuls_saved: &mut u64,
) -> Vec<u128> {
    let mut dx = vec![0u128; n_cols];
    for i in 0..n_cols {
        if x[i] != 0 {
            ops.fmul += 1;
            dx[i] = mod_r_mul(r, d_col[i], x[i]);
        }
    }
    let mut y_pos = vec![U256Acc::zero(); n_cols];
    let mut y_neg = vec![U256Acc::zero(); n_cols];
    let mut y_heavy = vec![U256Acc::zero(); n_cols];
    let mut col_touches = vec![0u64; n_cols];

    for (ri, row) in csr.rows.iter().enumerate() {
        let mut p_acc = U256Acc::zero();
        let mut n_acc = U256Acc::zero();
        let mut h_acc = U256Acc::zero();
        let mut nz = 0u64;
        for &c in &row.pos_cols {
            let xv = dx[c as usize];
            if xv != 0 {
                ops.fadd += 1;
                *fmuls_saved += 1;
                p_acc.add_u128(xv);
                nz += 1;
            }
        }
        for &c in &row.neg_cols {
            let xv = dx[c as usize];
            if xv != 0 {
                ops.fadd += 1;
                *fmuls_saved += 1;
                n_acc.add_u128(xv);
                nz += 1;
            }
        }
        for &(c, v) in &row.heavy_cols {
            let xv = dx[c as usize];
            if xv != 0 {
                ops.fmul += 1;
                ops.fadd += 1;
                h_acc.add_mul_u128(v, xv);
                nz += 1;
            }
        }
        if nz > 1 {
            *mod_reds_saved += nz - 1;
        }
        let mut dot = 0u128;
        if !p_acc.is_zero() {
            dot = p_acc.reduce_mod_r(r, two128);
        }
        if !n_acc.is_zero() {
            ops.fadd += 1;
            dot = mod_r_sub(r, dot, n_acc.reduce_mod_r(r, two128));
        }
        if !h_acc.is_zero() {
            ops.fadd += 1;
            dot = mod_r_add(r, dot, h_acc.reduce_mod_r(r, two128));
        }
        if dot != 0 {
            ops.fmul += 1;
            let scaled = mod_r_mul(r, d_row[ri], dot);
            for &c in &row.pos_cols {
                ops.fadd += 1;
                *fmuls_saved += 1;
                y_pos[c as usize].add_u128(scaled);
                col_touches[c as usize] += 1;
            }
            for &c in &row.neg_cols {
                ops.fadd += 1;
                *fmuls_saved += 1;
                y_neg[c as usize].add_u128(scaled);
                col_touches[c as usize] += 1;
            }
            for &(c, v) in &row.heavy_cols {
                ops.fmul += 1;
                ops.fadd += 1;
                y_heavy[c as usize].add_mul_u128(v, scaled);
                col_touches[c as usize] += 1;
            }
        }
    }
    let mut y = vec![0u128; n_cols];
    for i in 0..n_cols {
        if col_touches[i] > 1 {
            *mod_reds_saved += col_touches[i] - 1;
        }
        let mut v = 0u128;
        if !y_pos[i].is_zero() {
            v = y_pos[i].reduce_mod_r(r, two128);
        }
        if !y_neg[i].is_zero() {
            ops.fadd += 1;
            v = mod_r_sub(r, v, y_neg[i].reduce_mod_r(r, two128));
        }
        if !y_heavy[i].is_zero() {
            ops.fadd += 1;
            v = mod_r_add(r, v, y_heavy[i].reduce_mod_r(r, two128));
        }
        y[i] = v;
    }
    y
}

/// Sign-split `+-1` zero-multiply CSR delayed-reduction `B`-lane block normal operator
/// `Y = M^T D_row M D_col X mod r` (ZERO `fmul` on all `+1` and `-1` entries across all `B` lanes!).
#[allow(clippy::too_many_arguments)]
pub fn apply_normal_op_signsplit_block<const B: usize>(
    csr: &SignSplitCsr,
    n_cols: usize,
    d_row: &[u128],
    d_col: &[u128],
    x: &[[u128; B]],
    r: u128,
    two128: u128,
    ops: &mut OpCounter,
    mod_reds_saved: &mut u64,
    fmuls_saved: &mut u64,
) -> Vec<[u128; B]> {
    let mut dx = vec![[0u128; B]; n_cols];
    for i in 0..n_cols {
        let dc = d_col[i];
        for lane in 0..B {
            let xv = x[i][lane];
            if xv != 0 {
                ops.fmul += 1;
                dx[i][lane] = mod_r_mul(r, dc, xv);
            }
        }
    }
    let mut y_pos = vec![[U256Acc::zero(); B]; n_cols];
    let mut y_neg = vec![[U256Acc::zero(); B]; n_cols];
    let mut y_heavy = vec![[U256Acc::zero(); B]; n_cols];
    let mut col_touches = vec![[0u64; B]; n_cols];

    for (ri, row) in csr.rows.iter().enumerate() {
        let mut p_acc = [U256Acc::zero(); B];
        let mut n_acc = [U256Acc::zero(); B];
        let mut h_acc = [U256Acc::zero(); B];
        let mut nz = [0u64; B];
        for &c in &row.pos_cols {
            let row_x = &dx[c as usize];
            for lane in 0..B {
                let xv = row_x[lane];
                if xv != 0 {
                    ops.fadd += 1;
                    *fmuls_saved += 1;
                    p_acc[lane].add_u128(xv);
                    nz[lane] += 1;
                }
            }
        }
        for &c in &row.neg_cols {
            let row_x = &dx[c as usize];
            for lane in 0..B {
                let xv = row_x[lane];
                if xv != 0 {
                    ops.fadd += 1;
                    *fmuls_saved += 1;
                    n_acc[lane].add_u128(xv);
                    nz[lane] += 1;
                }
            }
        }
        for &(c, v) in &row.heavy_cols {
            let row_x = &dx[c as usize];
            for lane in 0..B {
                let xv = row_x[lane];
                if xv != 0 {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    h_acc[lane].add_mul_u128(v, xv);
                    nz[lane] += 1;
                }
            }
        }
        let dr = d_row[ri];
        let mut scaled = [0u128; B];
        let mut any_nz = false;
        for lane in 0..B {
            if nz[lane] > 1 {
                *mod_reds_saved += nz[lane] - 1;
            }
            let mut dot = 0u128;
            if !p_acc[lane].is_zero() {
                dot = p_acc[lane].reduce_mod_r(r, two128);
            }
            if !n_acc[lane].is_zero() {
                ops.fadd += 1;
                dot = mod_r_sub(r, dot, n_acc[lane].reduce_mod_r(r, two128));
            }
            if !h_acc[lane].is_zero() {
                ops.fadd += 1;
                dot = mod_r_add(r, dot, h_acc[lane].reduce_mod_r(r, two128));
            }
            if dot != 0 {
                ops.fmul += 1;
                scaled[lane] = mod_r_mul(r, dr, dot);
                any_nz = true;
            }
        }
        if any_nz {
            for &c in &row.pos_cols {
                let cu = c as usize;
                for lane in 0..B {
                    let sv = scaled[lane];
                    if sv != 0 {
                        ops.fadd += 1;
                        *fmuls_saved += 1;
                        y_pos[cu][lane].add_u128(sv);
                        col_touches[cu][lane] += 1;
                    }
                }
            }
            for &c in &row.neg_cols {
                let cu = c as usize;
                for lane in 0..B {
                    let sv = scaled[lane];
                    if sv != 0 {
                        ops.fadd += 1;
                        *fmuls_saved += 1;
                        y_neg[cu][lane].add_u128(sv);
                        col_touches[cu][lane] += 1;
                    }
                }
            }
            for &(c, v) in &row.heavy_cols {
                let cu = c as usize;
                for lane in 0..B {
                    let sv = scaled[lane];
                    if sv != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        y_heavy[cu][lane].add_mul_u128(v, sv);
                        col_touches[cu][lane] += 1;
                    }
                }
            }
        }
    }

    let mut y = vec![[0u128; B]; n_cols];
    for i in 0..n_cols {
        for lane in 0..B {
            if col_touches[i][lane] > 1 {
                *mod_reds_saved += col_touches[i][lane] - 1;
            }
            let mut v = 0u128;
            if !y_pos[i][lane].is_zero() {
                v = y_pos[i][lane].reduce_mod_r(r, two128);
            }
            if !y_neg[i][lane].is_zero() {
                ops.fadd += 1;
                v = mod_r_sub(r, v, y_neg[i][lane].reduce_mod_r(r, two128));
            }
            if !y_heavy[i][lane].is_zero() {
                ops.fadd += 1;
                v = mod_r_add(r, v, y_heavy[i][lane].reduce_mod_r(r, two128));
            }
            y[i][lane] = v;
        }
    }
    y
}

fn block_wiedemann_signsplit_const<const B: usize, const M: usize>(
    rows: &[RelRow],
    n_cols: usize,
    seed: u64,
    r: u128,
    max_attempts: u32,
    ops: &mut OpCounter,
) -> Option<WiedemannSolution> {
    if n_cols == 0 || rows.is_empty() {
        return None;
    }
    let csr = SignSplitCsr::from_rel_rows(rows, r);
    let unit_pct = csr.unit_entries_pct();
    let two128 = precompute_two128_mod_r(r);
    let mut rng = SplitMix64::new(seed ^ (B as u64).wrapping_mul(0xB8B8_517C_C1B7_2722));
    let mut total_passes = 0u64;
    let mut mod_reds_saved = 0u64;
    let mut fmuls_saved = 0u64;

    for attempt in 1..=max_attempts {
        let d_row: Vec<u128> = (0..rows.len())
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1).max(1)))
            .collect();
        let d_col: Vec<u128> = (0..n_cols)
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1).max(1)))
            .collect();
        let mut u_cols = [0usize; B];
        for lane in 0..B {
            let mut pick = (rng.next_u64() as usize) % n_cols;
            if n_cols >= B {
                while u_cols[..lane].contains(&pick) {
                    pick = (pick + 1) % n_cols;
                }
            }
            u_cols[lane] = pick;
        }
        let v0: Vec<[u128; B]> = (0..n_cols)
            .map(|_| std::array::from_fn(|_| 1 + (rng.next_u64() as u128 % (r - 1).max(1))))
            .collect();

        let b_mat = apply_normal_op_signsplit_block::<B>(
            &csr,
            n_cols,
            &d_row,
            &d_col,
            &v0,
            r,
            two128,
            ops,
            &mut mod_reds_saved,
            &mut fmuls_saved,
        );
        total_passes += 1;

        let seq_len = ((2 * n_cols).div_ceil(B) + 4).min(2 * n_cols + 4).max(10);
        let mut seq: Vec<[[u128; B]; B]> = Vec::with_capacity(seq_len);
        let mut cur = b_mat.clone();

        for step in 0..seq_len {
            let mut s_t = [[0u128; B]; B];
            for r_lane in 0..B {
                s_t[r_lane] = cur[u_cols[r_lane]];
            }
            seq.push(s_t);
            if step + 1 < seq_len {
                cur = apply_normal_op_signsplit_block::<B>(
                    &csr,
                    n_cols,
                    &d_row,
                    &d_col,
                    &cur,
                    r,
                    two128,
                    ops,
                    &mut mod_reds_saved,
                    &mut fmuls_saved,
                );
                total_passes += 1;
            }
        }

        let candidates =
            beckermann_labahn_generic::<B, M>(&seq, r, two128, ops, &mut mod_reds_saved);
        for (_delta_c, f_poly) in candidates {
            let deg = f_poly.len().saturating_sub(1);
            let h: Vec<[u128; B]> = (0..=deg).map(|j| f_poly[deg - j]).collect();
            let Some(s_start) = h.iter().position(|v| v.iter().any(|&x| x != 0)) else {
                continue;
            };
            let mut acc = vec![0u128; n_cols];
            if deg > s_start {
                for j in (s_start + 1..=deg).rev() {
                    if j < deg {
                        acc = apply_normal_op_signsplit_scalar(
                            &csr,
                            n_cols,
                            &d_row,
                            &d_col,
                            &acc,
                            r,
                            two128,
                            ops,
                            &mut mod_reds_saved,
                            &mut fmuls_saved,
                        );
                        total_passes += 1;
                    }
                    let hj = &h[j];
                    for i in 0..n_cols {
                        let mut sum_acc = U256Acc::zero();
                        for lane in 0..B {
                            let hjl = hj[lane];
                            if hjl != 0 && b_mat[i][lane] != 0 {
                                ops.fmul += 1;
                                ops.fadd += 1;
                                sum_acc.add_mul_u128(b_mat[i][lane], hjl);
                            }
                        }
                        if !sum_acc.is_zero() {
                            acc[i] = mod_r_add(r, acc[i], sum_acc.reduce_mod_r(r, two128));
                        }
                    }
                }
            }
            let hs = &h[s_start];
            let mut w_cur = acc;
            for i in 0..n_cols {
                let mut sum_acc = U256Acc::zero();
                for lane in 0..B {
                    let hsl = hs[lane];
                    if hsl != 0 && v0[i][lane] != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        sum_acc.add_mul_u128(v0[i][lane], hsl);
                    }
                }
                if !sum_acc.is_zero() {
                    w_cur[i] = mod_r_add(r, w_cur[i], sum_acc.reduce_mod_r(r, two128));
                }
            }
            if w_cur.iter().all(|&x| x == 0) {
                continue;
            }
            for _ in 0..=s_start {
                let mut z_vec = vec![0u128; n_cols];
                for i in 0..n_cols {
                    ops.fmul += 1;
                    z_vec[i] = mod_r_mul(r, d_col[i], w_cur[i]);
                }
                if verify_kernel_vec(rows, &z_vec, r) {
                    return Some(WiedemannSolution {
                        nullspace_vec: z_vec,
                        attempts: attempt,
                        seq_spmv_passes: total_passes,
                        mod_reductions_saved: mod_reds_saved,
                        fmuls_saved_signsplit: fmuls_saved,
                        unit_entries_pct: unit_pct,
                        krylov_len: seq_len,
                        minpoly_deg: deg,
                        block_size: B,
                    });
                }
                let next_w = apply_normal_op_signsplit_scalar(
                    &csr,
                    n_cols,
                    &d_row,
                    &d_col,
                    &w_cur,
                    r,
                    two128,
                    ops,
                    &mut mod_reds_saved,
                    &mut fmuls_saved,
                );
                total_passes += 1;
                if next_w.iter().all(|&x| x == 0) {
                    break;
                }
                w_cur = next_w;
            }
        }
    }
    None
}

/// Lead R5-L3/L4: Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction `b = 8` Adaptive Block Wiedemann!
pub fn block_wiedemann_signsplit_b8_adaptive(
    rows: &[RelRow],
    n_cols: usize,
    seed: u64,
    r: u128,
    max_attempts: u32,
    ops: &mut OpCounter,
) -> Option<WiedemannSolution> {
    if n_cols >= 64 {
        block_wiedemann_signsplit_const::<8, 16>(rows, n_cols, seed, r, max_attempts, ops)
    } else if n_cols >= 24 {
        block_wiedemann_signsplit_const::<4, 8>(rows, n_cols, seed, r, max_attempts, ops)
    } else {
        block_wiedemann_signsplit_const::<2, 4>(rows, n_cols, seed, r, max_attempts, ops)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WiedemannMode {
    ScalarB1,
    BlockB4,
    BlockB8Adaptive,
    SignSplitBlockB8Adaptive,
}

#[allow(clippy::too_many_arguments)]
pub fn solve_dlog_two_target_cols(
    rows: &[RelRow],
    n_cols: usize,
    col_d1: usize,
    col_d2: usize,
    r: u128,
    seed: u64,
    mode: WiedemannMode,
    ops: &mut OpCounter,
) -> Option<(u128, WiedemannSolution)> {
    if col_d1 >= n_cols || col_d2 >= n_cols {
        return None;
    }
    for trial in 0..4u64 {
        let trial_seed = seed.wrapping_add(trial.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let sol_opt = match mode {
            WiedemannMode::ScalarB1 => {
                scalar_wiedemann_nullspace(rows, n_cols, trial_seed, r, 4, ops)
            }
            WiedemannMode::BlockB4 => {
                block_wiedemann_nullspace_b4(rows, n_cols, trial_seed, r, 4, ops)
            }
            WiedemannMode::BlockB8Adaptive => {
                block_wiedemann_nullspace_b8_adaptive(rows, n_cols, trial_seed, r, 4, ops)
            }
            WiedemannMode::SignSplitBlockB8Adaptive => {
                block_wiedemann_signsplit_b8_adaptive(rows, n_cols, trial_seed, r, 4, ops)
            }
        };
        if let Some(sol) = sol_opt {
            if sol.nullspace_vec[col_d1] != 0 {
                if let Some(inv_d1) = mod_r_inv(r, sol.nullspace_vec[col_d1]) {
                    ops.finv += 1;
                    ops.fmul += 1;
                    let d_hat = mod_r_mul(r, sol.nullspace_vec[col_d2], inv_d1);
                    return Some((d_hat, sol));
                }
            }
        }
    }
    None
}

/// Recover full normalized core discrete-log vector `ell_core[j] = z[j] * z[col_d1]^{-1} mod r`
/// in ONE delayed-reduction Block Wiedemann (`b = 8` adaptive) solve!
pub fn solve_full_core_logs_b8(
    rows: &[RelRow],
    n_cols: usize,
    col_d1: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, WiedemannSolution)> {
    if col_d1 >= n_cols {
        return None;
    }
    for trial in 0..4u64 {
        let trial_seed = seed.wrapping_add(trial.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        if let Some(sol) =
            block_wiedemann_signsplit_b8_adaptive(rows, n_cols, trial_seed, r, 4, ops)
        {
            if sol.nullspace_vec[col_d1] != 0 {
                if let Some(inv_d1) = mod_r_inv(r, sol.nullspace_vec[col_d1]) {
                    ops.finv += 1;
                    let mut logs = vec![0u128; n_cols];
                    for (j, &zj) in sol.nullspace_vec.iter().enumerate() {
                        if zj != 0 {
                            ops.fmul += 1;
                            logs[j] = mod_r_mul(r, zj, inv_d1);
                        }
                    }
                    return Some((logs, sol));
                }
            }
        }
    }
    None
}

// ============================================================================
// Order-Free Multi-Prime CRT Order Recovery (`r = None`)
// ============================================================================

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

fn wiedemann_scalar_inv_mod_q(
    mat_rows: &[IntRelRow],
    n: usize,
    u: &[u64],
    v: &[u64],
    q: u64,
    ops: &mut OpCounter,
) -> Option<u64> {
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
    let m0 = c[l];
    if m0 == 0 {
        return None;
    }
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

#[derive(Clone, Debug, Default)]
pub struct OrderRecoveryOutcome {
    pub recovered_order_r: Option<u128>,
    pub crt_primes_used: usize,
    pub denom_bits_a1: usize,
    pub denom_bits_a2: usize,
    pub gcd_annihilator: u128,
}

/// Order-Free Multi-Prime CRT Wiedemann recovering exact prime subgroup order `r = ord(D_1)`.
pub fn recover_order_via_crt_wiedemann(
    fb_int_rows: &[IntRelRow],
    n_fb_cols: usize,
    curve: &HyperCurve5,
    d1: &Div5,
    seed: u64,
    ops: &mut OpCounter,
    group_ops: &mut u64,
) -> OrderRecoveryOutcome {
    let mut out = OrderRecoveryOutcome::default();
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
    if ord > 1 && is_prime_u128(ord) {
        out.recovered_order_r = Some(ord);
    }
    out
}

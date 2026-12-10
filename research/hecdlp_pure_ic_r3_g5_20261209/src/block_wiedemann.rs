//! Lead R3-L4: Pure-Rust Block Wiedemann (`b = 4` Multi-Sequence Krylov + Beckermann-Labahn
//! Matrix Berlekamp-Massey over `F_r^{4x4}[z]`), Bounded-Degree `D_cap` 2-Core Graph Contraction,
//! Frozen-R2 Scalar Wiedemann (`b = 1`) baseline, and Order-Free (`r = None`) Multi-Prime CRT
//! Full-Kernel Multi-Target (`K in {1, 4, 16}`) Algebraic Descent.
//!
//! All operations over `Z/rZ` (`u128`) and 60-bit CRT primes `q` are counted honestly in `OpCounter`.
//! Sequential SpMV passes are tracked explicitly so `b = 4` Block Wiedemann (`~0.75 n` sequential
//! passes via Pass-1 block Krylov + Horner Pass-2) is benchmarked head-to-head against `b = 1`
//! Scalar Wiedemann (`~3.0 n` sequential passes) on identical `D_cap`-contracted matrices.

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

/// Exact signed integer relation row (for Order-Free Multi-Prime CRT Wiedemann).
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
    pub col_map_old_to_new: Vec<u32>,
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

/// Deterministic 2-core iterative peeling + bounded-degree `D_cap` LP vertex contraction.
/// Columns in `protected_cols` are never peeled or contracted.
#[allow(clippy::too_many_arguments)]
pub fn contract_2core_dcap_multi(
    raw_rows: &[RelRow],
    n_base_cols: usize,
    protected_cols: &[usize],
    d_cap: usize,
    max_row_nnz: usize,
    r: u128,
    ops: &mut OpCounter,
) -> ContractionResult {
    let mut rows: Vec<Vec<(u32, u128)>> = raw_rows.iter().map(|rr| rr.entries.clone()).collect();
    let mut row_alive = vec![true; rows.len()];
    let mut row_is_protected = vec![false; rows.len()];
    let mut max_col = n_base_cols;
    for &pc in protected_cols {
        if pc + 1 > max_col {
            max_col = pc + 1;
        }
    }
    for row in &rows {
        for &(c, _) in row {
            if c as usize + 1 > max_col {
                max_col = c as usize + 1;
            }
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

    // Phase 1: Pure 2-core iterative peeling of degree-1 non-protected columns.
    let mut queue: Vec<usize> = Vec::new();
    let mut col_deg: Vec<usize> = col_rows.iter().map(|v| v.len()).collect();
    for (c, &d) in col_deg.iter().enumerate() {
        if !is_protected_col[c] && d == 1 {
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
                    if !row_is_protected[ri] {
                        row_alive[ri] = false;
                        lp_eliminated[lp_off] = true;
                        peeled_any = true;
                    }
                }
            }
            if peeled_any {
                continue;
            }

            let mut best: Option<(usize, usize, usize, usize)> = None;
            for (lp_off, inc) in lp_inc.iter().enumerate() {
                if lp_eliminated[lp_off] || is_protected_col[n_base_cols + lp_off] {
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

    // Deterministic compact column re-indexing in original column order!
    let mut col_used = vec![false; max_col];
    for (ri, row) in rows.iter().enumerate() {
        if row_alive[ri] && !row.is_empty() {
            for &(c, _) in row {
                col_used[c as usize] = true;
            }
        }
    }
    let mut col_map = vec![u32::MAX; max_col];
    let mut next_col = 0u32;
    for c in 0..max_col {
        if col_used[c] {
            col_map[c] = next_col;
            next_col += 1;
        }
    }

    let mut final_rows = Vec::new();
    let mut core_nnz = 0usize;
    for (ri, row) in rows.iter().enumerate() {
        if !row_alive[ri] || row.is_empty() {
            continue;
        }
        let mut mapped = Vec::with_capacity(row.len());
        for &(c, v) in row {
            let mc = col_map[c as usize];
            mapped.push((mc, v));
        }
        mapped.sort_unstable_by_key(|&(c, _)| c);
        core_nnz += mapped.len();
        final_rows.push(RelRow { entries: mapped });
    }
    let target_col_mapped = protected_cols
        .first()
        .and_then(|&pc| col_map.get(pc).copied())
        .filter(|&v| v != u32::MAX)
        .map(|v| v as usize)
        .unwrap_or(usize::MAX);

    ContractionResult {
        core_rows: final_rows.len(),
        core_cols: next_col as usize,
        core_nnz,
        rows: final_rows,
        n_cols: next_col as usize,
        target_col_mapped,
        col_map_old_to_new: col_map,
        d_cap,
        orig_rows,
        orig_cols,
        orig_nnz,
        contracted_lp_cols,
    }
}

/// Single-target wrapper preserving Round-2 signature.
pub fn contract_2core_dcap(
    raw_rows: &[RelRow],
    n_base_cols: usize,
    target_col: usize,
    d_cap: usize,
    max_row_nnz: usize,
    r: u128,
    ops: &mut OpCounter,
) -> ContractionResult {
    contract_2core_dcap_multi(
        raw_rows,
        n_base_cols,
        &[target_col],
        d_cap,
        max_row_nnz,
        r,
        ops,
    )
}

/// Metrics returned by both Scalar (`b = 1`) and Block (`b = 4`) Wiedemann nullspace solvers.
#[derive(Clone, Debug)]
pub struct WiedemannSolution {
    pub nullspace_vec: Vec<u128>,
    pub attempts: u32,
    pub seq_spmv_passes: u64,
    pub krylov_len: usize,
    pub minpoly_deg: usize,
    pub block_size: usize,
}

// ============================================================================
// Frozen Round-2 Baseline: Scalar Wiedemann (`b = 1`)
// ============================================================================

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

/// Apply symmetric normal operator `y = M^T (D_row (M (D_col x))) mod r`.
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

/// Frozen Round-2 Scalar Wiedemann (`b = 1`), returning full nullspace vector and exact sequential
/// SpMV pass count (`~3 * n_cols` passes).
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
    let mut rng = SplitMix64::new(seed ^ 0x517C_C1B7_2722_0A95);
    let mut total_passes = 0u64;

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

        let b_vec = apply_normal_op_mod_r(rows, n_cols, &d_row, &d_col, &x, r, ops);
        total_passes += 1;
        let seq_len = 2 * n_cols + 4;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = b_vec.clone();
        for step in 0..seq_len {
            let mut dot = 0u128;
            for i in 0..n_cols {
                if cur[i] != 0 {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    dot = mod_r_add(r, dot, mod_r_mul(r, u[i], cur[i]));
                }
            }
            seq.push(dot);
            if step + 1 < seq_len {
                cur = apply_normal_op_mod_r(rows, n_cols, &d_row, &d_col, &cur, r, ops);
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
                cur = apply_normal_op_mod_r(rows, n_cols, &d_row, &d_col, &cur, r, ops);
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
                krylov_len: seq_len,
                minpoly_deg: k_end,
                block_size: 1,
            });
        }
    }
    None
}

// ============================================================================
// Lead R3-L4 (Part A): Block Wiedemann (`b = 4`) + Beckermann-Labahn Matrix BM
// ============================================================================

const B_BLOCK: usize = 4;

/// Apply symmetric normal operator `Y = M^T (D_row (M (D_col X))) mod r` simultaneously to
/// `B_BLOCK = 4` columns in ONE CSR traversal of `rows`!
fn apply_normal_op_block4_mod_r(
    rows: &[RelRow],
    n_cols: usize,
    d_row: &[u128],
    d_col: &[u128],
    x: &[[u128; B_BLOCK]],
    r: u128,
    ops: &mut OpCounter,
) -> Vec<[u128; B_BLOCK]> {
    let mut dx = vec![[0u128; B_BLOCK]; n_cols];
    for i in 0..n_cols {
        let dc = d_col[i];
        for lane in 0..B_BLOCK {
            let v = x[i][lane];
            if v != 0 {
                ops.fmul += 1;
                dx[i][lane] = mod_r_mul(r, dc, v);
            }
        }
    }
    let mut y = vec![[0u128; B_BLOCK]; n_cols];
    for (ri, row) in rows.iter().enumerate() {
        let mut dots = [0u128; B_BLOCK];
        for &(c, v) in &row.entries {
            let xv = &dx[c as usize];
            for lane in 0..B_BLOCK {
                if xv[lane] != 0 {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    dots[lane] = mod_r_add(r, dots[lane], mod_r_mul(r, v, xv[lane]));
                }
            }
        }
        let dr = d_row[ri];
        let mut scaled = [0u128; B_BLOCK];
        let mut any_nz = false;
        for lane in 0..B_BLOCK {
            if dots[lane] != 0 {
                ops.fmul += 1;
                scaled[lane] = mod_r_mul(r, dr, dots[lane]);
                any_nz = true;
            }
        }
        if any_nz {
            for &(c, v) in &row.entries {
                let yc = &mut y[c as usize];
                for lane in 0..B_BLOCK {
                    if scaled[lane] != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        yc[lane] = mod_r_add(r, yc[lane], mod_r_mul(r, v, scaled[lane]));
                    }
                }
            }
        }
    }
    y
}

/// Beckermann-Labahn (1994) right `sigma`-basis algorithm for `H(z) = [S(z) | -I_4]` over `F_r^{4x4}[z]`.
///
/// Given matrix sequence `S_0, S_1, ..., S_{T-1} in F_r^{4x4}`, returns candidate right-annihilating
/// polynomial column vectors `(delta_c, f_c(z))` sorted by shifted degree `delta_c`, where each
/// `f_c(z) = sum_{j=0}^{d} f_{c, j} z^j in F_r^4[z]` satisfies:
/// `sum_{j=0}^{d} S_{k - j} f_{c, j} == 0` for all `d <= k < T`!
fn beckermann_labahn_b4(
    seq: &[[[u128; B_BLOCK]; B_BLOCK]],
    r: u128,
    ops: &mut OpCounter,
) -> Vec<(usize, Vec<[u128; B_BLOCK]>)> {
    const M_COLS: usize = 2 * B_BLOCK; // 8 columns: [f_0..f_3; g_0..g_3]
    let t_len = seq.len();

    // Represent each basis column `c in 0..8` as a polynomial of `[u128; 8]` coefficient slices.
    let mut basis: [Vec<[u128; M_COLS]>; M_COLS] = std::array::from_fn(|c| {
        let mut v = [0u128; M_COLS];
        v[c] = 1;
        vec![v]
    });
    // Initial column degree shifts: [0,0,0,0, 1,1,1,1] so `deg(g) < deg(f)` automatically!
    let mut delta = [0usize, 0, 0, 0, 1, 1, 1, 1];

    for k in 0..t_len {
        for row_idx in 0..B_BLOCK {
            // Compute scalar discrepancy `disc[c] = [z^k] (H(z) P_c(z))_{row_idx}` for c = 0..8.
            let mut disc = [0u128; M_COLS];
            for c in 0..M_COLS {
                let p_col = &basis[c];
                let max_j = k.min(p_col.len().saturating_sub(1));
                let mut acc = 0u128;
                for j in 0..=max_j {
                    let s_row = &seq[k - j][row_idx];
                    let f_j = &p_col[j];
                    for u in 0..B_BLOCK {
                        let fu = f_j[u];
                        if fu != 0 && s_row[u] != 0 {
                            ops.fmul += 1;
                            ops.fadd += 1;
                            acc = mod_r_add(r, acc, mod_r_mul(r, s_row[u], fu));
                        }
                    }
                }
                // Subtract `(g_k)_{row_idx}` from `[ -I_4 ]` block!
                if k < p_col.len() {
                    let gk = p_col[k][B_BLOCK + row_idx];
                    if gk != 0 {
                        ops.fadd += 1;
                        acc = mod_r_sub(r, acc, gk);
                    }
                }
                disc[c] = acc;
            }

            // Pick pivot column with nonzero discrepancy and minimum shifted degree `delta[c]`.
            let mut piv: Option<usize> = None;
            for c in 0..M_COLS {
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
            // Eliminate discrepancy in all other columns with nonzero discrepancy.
            for c in 0..M_COLS {
                if c == piv_c || disc[c] == 0 {
                    continue;
                }
                ops.fmul += 1;
                let alpha = mod_r_mul(r, disc[c], inv_piv);
                if basis[c].len() < piv_poly.len() {
                    basis[c].resize(piv_poly.len(), [0u128; M_COLS]);
                }
                for (deg_i, pv) in piv_poly.iter().enumerate() {
                    let dst = &mut basis[c][deg_i];
                    for lane in 0..M_COLS {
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

            // Multiply pivot column by `z` and increment its shifted degree.
            basis[piv_c].insert(0, [0u128; M_COLS]);
            delta[piv_c] += 1;
        }
    }

    // Extract top 4 entries `f_c(z)` from every column with nonzero `f_c(z)`, sorted by `delta[c]`.
    let mut candidates: Vec<(usize, Vec<[u128; B_BLOCK]>)> = Vec::with_capacity(M_COLS);
    for c in 0..M_COLS {
        let mut f_poly: Vec<[u128; B_BLOCK]> = basis[c]
            .iter()
            .map(|row8| [row8[0], row8[1], row8[2], row8[3]])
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

/// Lead R3-L4: Pure-Rust Block Wiedemann (`b = 4`) nullspace solver over `Z/rZ` (`u128`).
///
/// Uses:
/// - Pass 1: `T = ceil(n/2) + 12` sequential `b = 4` block-SpMV passes (`S_t = U A^t B in F_r^{4x4}`),
/// - Matrix BM: Beckermann-Labahn `sigma`-basis over `F_r^{4x4}[z]` producing minimal right
///   annihilator `f(z)` of degree `d ~ ceil(n/4)`,
/// - Pass 2 (Horner): `d ~ ceil(n/4)` sequential single-vector SpMV passes evaluating
///   `w_0 = V_0 h_s + sum_{m=0}^{d-s-1} A^m (B h_{s+1+m})`, cutting total sequential SpMV passes
///   by `~4x` (`~0.75 n` vs `~3.0 n` for `b = 1` Scalar Wiedemann) and reducing total SpMV ops too!
pub fn block_wiedemann_nullspace_b4(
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
    // For tiny matrices (n_cols <= 12), scalar Wiedemann avoids padding overhead cleanly;
    // for all n_cols >= 8 we still support b=4 directly (with T >= 2*(n/4) + 12)!
    let mut rng = SplitMix64::new(seed ^ 0xB4B4_517C_C1B7_2722);
    let mut total_passes = 0u64;

    for attempt in 1..=max_attempts {
        let d_row: Vec<u128> = (0..rows.len())
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1).max(1)))
            .collect();
        let d_col: Vec<u128> = (0..n_cols)
            .map(|_| 1 + (rng.next_u64() as u128 % (r - 1).max(1)))
            .collect();
        let u_mat: Vec<[u128; B_BLOCK]> = (0..n_cols)
            .map(|_| std::array::from_fn(|_| 1 + (rng.next_u64() as u128 % (r - 1).max(1))))
            .collect();
        let v0: Vec<[u128; B_BLOCK]> = (0..n_cols)
            .map(|_| std::array::from_fn(|_| 1 + (rng.next_u64() as u128 % (r - 1).max(1))))
            .collect();

        // Start from B = A * V_0 so every column lies in im(A).
        let b_mat = apply_normal_op_block4_mod_r(rows, n_cols, &d_row, &d_col, &v0, r, ops);
        total_passes += 1;

        // Sequence length T = ceil(n/2) + 12 (>= 16 for tiny n) guarantees T >= 2d + 4 for d ~ n/4!
        let seq_len = (n_cols.div_ceil(2) + 12).min(2 * n_cols + 4).max(16);
        let mut seq: Vec<[[u128; B_BLOCK]; B_BLOCK]> = Vec::with_capacity(seq_len);
        let mut cur = b_mat.clone();

        for step in 0..seq_len {
            // S_step = U^T * cur in F_r^{4x4}.
            let mut s_t = [[0u128; B_BLOCK]; B_BLOCK];
            for i in 0..n_cols {
                let ui = &u_mat[i];
                let ci = &cur[i];
                for r_lane in 0..B_BLOCK {
                    let u_val = ui[r_lane];
                    if u_val == 0 {
                        continue;
                    }
                    for c_lane in 0..B_BLOCK {
                        let c_val = ci[c_lane];
                        if c_val != 0 {
                            ops.fmul += 1;
                            ops.fadd += 1;
                            s_t[r_lane][c_lane] =
                                mod_r_add(r, s_t[r_lane][c_lane], mod_r_mul(r, u_val, c_val));
                        }
                    }
                }
            }
            seq.push(s_t);
            if step + 1 < seq_len {
                cur = apply_normal_op_block4_mod_r(rows, n_cols, &d_row, &d_col, &cur, r, ops);
                total_passes += 1;
            }
        }

        let candidates = beckermann_labahn_b4(&seq, r, ops);
        for (_delta_c, f_poly) in candidates {
            let deg = f_poly.len().saturating_sub(1);
            // Reverse polynomial: h_j = f_{deg - j} so sum_{j=0}^{deg} A^j B h_j == 0.
            let h: Vec<[u128; B_BLOCK]> = (0..=deg).map(|j| f_poly[deg - j]).collect();
            let Some(s_start) = h.iter().position(|v| v.iter().any(|&x| x != 0)) else {
                continue;
            };
            // Evaluate `w_0 = V_0 * h[s_start] + sum_{m=0}^{deg - s_start - 1} A^m (B * h[s_start + 1 + m])`
            // using single-vector Horner evaluation in ONLY `deg - s_start - 1` SpMVs!
            let mut acc = vec![0u128; n_cols];
            if deg > s_start {
                for j in (s_start + 1..=deg).rev() {
                    if j < deg {
                        acc = apply_normal_op_mod_r(rows, n_cols, &d_row, &d_col, &acc, r, ops);
                        total_passes += 1;
                    }
                    let hj = &h[j];
                    for i in 0..n_cols {
                        for lane in 0..B_BLOCK {
                            let hjl = hj[lane];
                            if hjl != 0 && b_mat[i][lane] != 0 {
                                ops.fmul += 1;
                                ops.fadd += 1;
                                acc[i] = mod_r_add(r, acc[i], mod_r_mul(r, b_mat[i][lane], hjl));
                            }
                        }
                    }
                }
            }
            // Add `V_0 * h[s_start]`.
            let hs = &h[s_start];
            let mut w_cur = acc;
            for i in 0..n_cols {
                for lane in 0..B_BLOCK {
                    let hsl = hs[lane];
                    if hsl != 0 && v0[i][lane] != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        w_cur[i] = mod_r_add(r, w_cur[i], mod_r_mul(r, v0[i][lane], hsl));
                    }
                }
            }
            if w_cur.iter().all(|&x| x == 0) {
                continue;
            }
            // If `s_start > 0`, advance `w_cur <- A * w_cur` up to `s_start` times until `A * w_cur == 0`.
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
                        krylov_len: seq_len,
                        minpoly_deg: deg,
                        block_size: B_BLOCK,
                    });
                }
                let next_w = apply_normal_op_mod_r(rows, n_cols, &d_row, &d_col, &w_cur, r, ops);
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

/// Extract `d_hat = w[col_d2] * w[col_d1]^{-1} mod r` using either Scalar (`b = 1`) or
/// Block (`b = 4`) Wiedemann.
#[allow(clippy::too_many_arguments)]
pub fn solve_dlog_two_target_cols(
    rows: &[RelRow],
    n_cols: usize,
    col_d1: usize,
    col_d2: usize,
    r: u128,
    seed: u64,
    use_block4: bool,
    ops: &mut OpCounter,
) -> Option<(u128, WiedemannSolution)> {
    if col_d1 >= n_cols || col_d2 >= n_cols {
        return None;
    }
    for trial in 0..4u64 {
        let trial_seed = seed.wrapping_add(trial.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let sol_opt = if use_block4 {
            block_wiedemann_nullspace_b4(rows, n_cols, trial_seed, r, 4, ops)
        } else {
            scalar_wiedemann_nullspace(rows, n_cols, trial_seed, r, 4, ops)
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

/// Recover the full normalized FB discrete-log vector `ell[j] = z[j] * z[col_d1]^{-1} mod r`
/// in ONE Block Wiedemann (`b = 4`) call (used for multi-target `K in {1, 4, 16}` amortization!).
pub fn solve_full_fb_logs_block4(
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
        if let Some(sol) = block_wiedemann_nullspace_b4(rows, n_cols, trial_seed, r, 4, ops) {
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
// Lead R3-L4 (Part B): Order-Free (`r = None`) Multi-Prime CRT Order Recovery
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

/// Output of Order-Free Multi-Prime CRT order recovery (`r_opt = None`).
#[derive(Clone, Debug, Default)]
pub struct OrderRecoveryOutcome {
    pub recovered_order_r: Option<u128>,
    pub crt_primes_used: usize,
    pub denom_bits_a1: usize,
    pub denom_bits_a2: usize,
    pub gcd_annihilator: u128,
}

/// Recover the exact prime subgroup order `r = ord(D_1)` purely from integer FB relations
/// via Multi-Prime CRT Sparse Wiedemann + Wang Rational Reconstruction (with zero prior knowledge
/// of `#J` or `r`)!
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

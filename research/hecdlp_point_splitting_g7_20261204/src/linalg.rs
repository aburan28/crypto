//! 2-core signed/multiplicative gain-graph pruning, spanning-tree LP elimination,
//! Implicit 2-Core Sparse Wiedemann over `Z/rZ`, and dense modulo-`r` elimination.

use std::collections::{HashMap, VecDeque};

use crate::field::{
    add_mod_u128, inv_mod_u128, mul_mod_u128, neg_mod_u128, sub_mod_u128, OpCounter, Rng64,
};

/// One sparse linear relation modulo prime `r`:
/// `sum_{(j, c)} c * FB[j] + sum_{(k, w)} w * LP[k] == rhs (mod r)`.
#[derive(Clone, Debug)]
pub struct LpRelation {
    pub fb_terms: Vec<(usize, u128)>,
    pub lp_terms: Vec<(u64, u128)>,
    pub rhs: u128,
}

impl LpRelation {
    pub fn canonicalize(
        mut fb_terms: Vec<(usize, u128)>,
        mut lp_terms: Vec<(u64, u128)>,
        rhs: u128,
        r: u128,
    ) -> Option<Self> {
        fb_terms.sort_unstable_by_key(|&(j, _)| j);
        let mut merged_fb: Vec<(usize, u128)> = Vec::with_capacity(fb_terms.len());
        for (j, c) in fb_terms {
            let cr = c % r;
            if cr == 0 {
                continue;
            }
            if let Some(last) = merged_fb.last_mut() {
                if last.0 == j {
                    last.1 = add_mod_u128(last.1, cr, r);
                    if last.1 == 0 {
                        merged_fb.pop();
                    }
                    continue;
                }
            }
            merged_fb.push((j, cr));
        }

        lp_terms.sort_unstable_by_key(|&(k, _)| k);
        let mut merged_lp: Vec<(u64, u128)> = Vec::with_capacity(lp_terms.len());
        for (k, w) in lp_terms {
            let wr = w % r;
            if wr == 0 {
                continue;
            }
            if let Some(last) = merged_lp.last_mut() {
                if last.0 == k {
                    last.1 = add_mod_u128(last.1, wr, r);
                    if last.1 == 0 {
                        merged_lp.pop();
                    }
                    continue;
                }
            }
            merged_lp.push((k, wr));
        }

        if merged_fb.is_empty() && merged_lp.is_empty() {
            return None;
        }
        Some(Self {
            fb_terms: merged_fb,
            lp_terms: merged_lp,
            rhs: rhs % r,
        })
    }

    /// Scale-invariant 64-bit fingerprint modulo `r` to reject duplicate/negated relations.
    pub fn dedup_signature(&self, r: u128) -> u64 {
        let lead = if !self.fb_terms.is_empty() {
            self.fb_terms[0].1
        } else {
            self.lp_terms[0].1
        };
        let inv = inv_mod_u128(lead, r).unwrap_or(1);
        let mut h = 0xCBF2_9CE4_8422_2325u64;
        let mix = |h: &mut u64, v: u64| {
            *h ^= v;
            *h = h.wrapping_mul(0x0100_0000_01B3);
        };
        mix(&mut h, self.fb_terms.len() as u64);
        for &(j, c) in &self.fb_terms {
            let cn = mul_mod_u128(c, inv, r);
            mix(&mut h, j as u64);
            mix(&mut h, cn as u64);
            mix(&mut h, (cn >> 64) as u64);
        }
        mix(&mut h, 0xFFFF_FFFF);
        mix(&mut h, self.lp_terms.len() as u64);
        for &(k, w) in &self.lp_terms {
            let wn = mul_mod_u128(w, inv, r);
            mix(&mut h, k);
            mix(&mut h, wn as u64);
            mix(&mut h, (wn >> 64) as u64);
        }
        let rn = mul_mod_u128(self.rhs, inv, r);
        mix(&mut h, rn as u64);
        mix(&mut h, (rn >> 64) as u64);
        h
    }
}

/// Summary and output of solving the relation system modulo `r`.
#[derive(Clone, Debug)]
pub struct LinAlgSolution {
    /// Virtual logs `log_{D_1}(P_j) mod r` for each FB column (`None` if untouched).
    pub fb_logs: Vec<Option<u128>>,
    /// Virtual logs `log_{D_1}(L_k) mod r` for each solved 2-core LP vertex.
    pub lp_logs: HashMap<u64, u128>,
    pub rows_2core: usize,
    pub cols_active_fb: usize,
    pub cols_2core_lp: usize,
    pub raw_2core_nnz: usize,
    pub operator_nnz: usize,
    pub wiedemann_succeeded: bool,
}

/// Strips all degree-0 and degree-1 LP vertices iteratively (exact 2-core peel).
pub fn prune_2core(relations: &[LpRelation]) -> (Vec<LpRelation>, Vec<u64>) {
    let n = relations.len();
    let mut alive = vec![true; n];
    let mut lp_inc: HashMap<u64, Vec<usize>> = HashMap::new();
    let mut lp_deg: HashMap<u64, usize> = HashMap::new();

    for (idx, rel) in relations.iter().enumerate() {
        for &(k, _) in &rel.lp_terms {
            lp_inc.entry(k).or_default().push(idx);
            *lp_deg.entry(k).or_insert(0) += 1;
        }
    }

    let mut queue: VecDeque<u64> = lp_deg
        .iter()
        .filter_map(|(&k, &d)| if d == 1 { Some(k) } else { None })
        .collect();

    while let Some(k) = queue.pop_front() {
        if lp_deg.get(&k).copied().unwrap_or(0) != 1 {
            continue;
        }
        if let Some(inc) = lp_inc.get(&k) {
            for &r_idx in inc {
                if alive[r_idx] {
                    alive[r_idx] = false;
                    for &(other_k, _) in &relations[r_idx].lp_terms {
                        if let Some(d) = lp_deg.get_mut(&other_k) {
                            *d -= 1;
                            if *d == 1 {
                                queue.push_back(other_k);
                            }
                        }
                    }
                }
            }
        }
    }

    let mut kept = Vec::new();
    let mut surviving_lps: Vec<u64> = lp_deg
        .into_iter()
        .filter_map(|(k, d)| if d >= 2 { Some(k) } else { None })
        .collect();
    surviving_lps.sort_unstable();

    for (idx, rel) in relations.iter().enumerate() {
        if alive[idx] {
            kept.push(rel.clone());
        }
    }
    (kept, surviving_lps)
}

/// Implicit 2-Core Unmaterialized Sparse Wiedemann solver over `F_r` (`[A_FB | B_LP] x == rhs`).
pub fn solve_implicit_2core_wiedemann(
    relations: &[LpRelation],
    num_fb_cols: usize,
    known_zero_fb: &[bool],
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<LinAlgSolution> {
    let (kept_rows, surviving_lps) = prune_2core(relations);
    if kept_rows.is_empty() {
        return None;
    }

    // Identify active non-zero FB columns touched by `kept_rows`.
    let mut fb_touched = vec![false; num_fb_cols];
    for row in &kept_rows {
        for &(j, _) in &row.fb_terms {
            if j < num_fb_cols && !known_zero_fb[j] {
                fb_touched[j] = true;
            }
        }
    }
    let mut fb_to_compact = vec![usize::MAX; num_fb_cols];
    let mut compact_to_fb = Vec::new();
    for j in 0..num_fb_cols {
        if fb_touched[j] {
            fb_to_compact[j] = compact_to_fb.len();
            compact_to_fb.push(j);
        }
    }
    let cols_active_fb = compact_to_fb.len();
    if cols_active_fb == 0 {
        return None;
    }

    let mut lp_to_compact: HashMap<u64, usize> = HashMap::with_capacity(surviving_lps.len());
    for (idx, &k) in surviving_lps.iter().enumerate() {
        lp_to_compact.insert(k, cols_active_fb + idx);
    }
    let cols_2core_lp = surviving_lps.len();
    let total_cols = cols_active_fb + cols_2core_lp;
    if kept_rows.len() < total_cols {
        return None;
    }

    // Build compact sparse rows directly without LP path-fill materialization!
    let mut sparse_rows: Vec<(Vec<(usize, u128)>, u128)> = Vec::with_capacity(kept_rows.len());
    let mut raw_nnz = 0usize;
    for row in &kept_rows {
        let mut entries = Vec::with_capacity(row.fb_terms.len() + row.lp_terms.len());
        for &(j, c) in &row.fb_terms {
            if j < num_fb_cols && !known_zero_fb[j] {
                let col = fb_to_compact[j];
                entries.push((col, c));
            }
        }
        for &(k, w) in &row.lp_terms {
            let col = lp_to_compact[&k];
            entries.push((col, w));
        }
        if !entries.is_empty() {
            raw_nnz += entries.len();
            sparse_rows.push((entries, row.rhs));
        }
    }
    if sparse_rows.len() < total_cols {
        return None;
    }

    // Attempt Sparse Wiedemann (up to 2 random diagonal/projection seeds).
    for _attempt in 0..2 {
        if let Some(sol_vec) = sparse_wiedemann_solve(&sparse_rows, total_cols, r, rng, ops) {
            let mut fb_logs = vec![None; num_fb_cols];
            for (j, &is_z) in known_zero_fb.iter().enumerate() {
                if is_z {
                    fb_logs[j] = Some(0);
                }
            }
            for (c_idx, &orig_j) in compact_to_fb.iter().enumerate() {
                fb_logs[orig_j] = Some(sol_vec[c_idx]);
            }
            let mut lp_logs = HashMap::with_capacity(cols_2core_lp);
            for (idx, &k) in surviving_lps.iter().enumerate() {
                lp_logs.insert(k, sol_vec[cols_active_fb + idx]);
            }
            return Some(LinAlgSolution {
                fb_logs,
                lp_logs,
                rows_2core: sparse_rows.len(),
                cols_active_fb,
                cols_2core_lp,
                raw_2core_nnz: raw_nnz,
                operator_nnz: raw_nnz,
                wiedemann_succeeded: true,
            });
        }
    }

    // Sparse pivot extraction if a disconnected 2-LP cycle left 1 free column while FB_1 is determined.
    let determined = sparse_gaussian_extract(&sparse_rows, total_cols, r, ops)?;
    let mut fb_logs = vec![None; num_fb_cols];
    for (j, &is_z) in known_zero_fb.iter().enumerate() {
        if is_z {
            fb_logs[j] = Some(0);
        }
    }
    let mut determined_fb = 0usize;
    for (c_idx, &orig_j) in compact_to_fb.iter().enumerate() {
        if let Some(v) = determined[c_idx] {
            fb_logs[orig_j] = Some(v);
            determined_fb += 1;
        }
    }
    if determined_fb * 2 < cols_active_fb {
        return None;
    }
    let mut lp_logs = HashMap::new();
    for (idx, &k) in surviving_lps.iter().enumerate() {
        if let Some(v) = determined[cols_active_fb + idx] {
            lp_logs.insert(k, v);
        }
    }
    Some(LinAlgSolution {
        fb_logs,
        lp_logs,
        rows_2core: sparse_rows.len(),
        cols_active_fb,
        cols_2core_lp,
        raw_2core_nnz: raw_nnz,
        operator_nnz: raw_nnz,
        wiedemann_succeeded: false,
    })
}

/// Spanning-Tree / Pivot LP Elimination followed by Sparse Wiedemann on `FB_1` ONLY.
/// Used to measure explicit LP path-fill blowup (`operator_nnz` vs `raw_2core_nnz`) against Lead G7-L4!
pub fn solve_tree_eliminated_wiedemann(
    relations: &[LpRelation],
    num_fb_cols: usize,
    known_zero_fb: &[bool],
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<LinAlgSolution> {
    let (kept_rows, surviving_lps) = prune_2core(relations);
    if kept_rows.is_empty() {
        return None;
    }

    let mut fb_touched = vec![false; num_fb_cols];
    for row in &kept_rows {
        for &(j, _) in &row.fb_terms {
            if j < num_fb_cols && !known_zero_fb[j] {
                fb_touched[j] = true;
            }
        }
    }
    let mut fb_to_compact = vec![usize::MAX; num_fb_cols];
    let mut compact_to_fb = Vec::new();
    for j in 0..num_fb_cols {
        if fb_touched[j] {
            fb_to_compact[j] = compact_to_fb.len();
            compact_to_fb.push(j);
        }
    }
    let cols_active_fb = compact_to_fb.len();
    if cols_active_fb == 0 {
        return None;
    }
    let cols_2core_lp = surviving_lps.len();
    if kept_rows.len() < cols_active_fb + cols_2core_lp {
        return None;
    }

    type WorkRow = (Vec<(usize, u128)>, Vec<(u64, u128)>, u128);
    type LpPivot = (u64, Vec<(usize, u128)>, Vec<(u64, u128)>, u128);

    // Represent each row as `(fb_vec, lp_vec, rhs)` and eliminate LP variables one by one
    // (minimum-degree / spanning-tree pivot order), charging all fill-in arithmetic!
    let mut raw_nnz = 0usize;
    let mut work_rows: Vec<WorkRow> = Vec::with_capacity(kept_rows.len());
    for row in &kept_rows {
        let mut fbs = Vec::with_capacity(row.fb_terms.len());
        for &(j, c) in &row.fb_terms {
            if j < num_fb_cols && !known_zero_fb[j] {
                fbs.push((fb_to_compact[j], c));
            }
        }
        raw_nnz += fbs.len() + row.lp_terms.len();
        work_rows.push((fbs, row.lp_terms.clone(), row.rhs));
    }

    // Eliminate LP variables using minimum-fill pivot selection; store pivot equations for back-substitution.
    let mut lp_pivots: Vec<LpPivot> = Vec::with_capacity(cols_2core_lp);
    let mut active_row = vec![true; work_rows.len()];

    loop {
        // Pick the LP key in remaining active rows whose shortest incident row has minimum total weight.
        let mut best_choice: Option<(usize, u64, u128, usize)> = None; // (weight, lp_key, coeff, row_idx)
        for (r_idx, (_, lps, _)) in work_rows.iter().enumerate() {
            if !active_row[r_idx] || lps.is_empty() {
                continue;
            }
            let w_tot = work_rows[r_idx].0.len() + lps.len();
            let (k0, c0) = lps[0];
            if best_choice.is_none_or(|b| w_tot < b.0) {
                best_choice = Some((w_tot, k0, c0, r_idx));
            }
        }
        let Some((_, piv_k, piv_c, piv_row_idx)) = best_choice else {
            break;
        };
        active_row[piv_row_idx] = false;

        let inv_piv = inv_mod_u128(piv_c, r)?;
        ops.finv += 1;
        let (piv_fb_raw, piv_lp_raw, piv_rhs_raw) = work_rows[piv_row_idx].clone();

        let piv_fb: Vec<(usize, u128)> = piv_fb_raw
            .into_iter()
            .map(|(j, c)| {
                ops.fmul += 1;
                (j, mul_mod_u128(c, inv_piv, r))
            })
            .collect();
        let piv_lp: Vec<(u64, u128)> = piv_lp_raw
            .into_iter()
            .filter(|&(k, _)| k != piv_k)
            .map(|(k, w)| {
                ops.fmul += 1;
                (k, mul_mod_u128(w, inv_piv, r))
            })
            .collect();
        ops.fmul += 1;
        let piv_rhs = mul_mod_u128(piv_rhs_raw, inv_piv, r);

        // Substitute `LP[piv_k] = piv_rhs - piv_fb - piv_lp` into every other row containing `piv_k`!
        for (r_idx, row_ref) in work_rows.iter_mut().enumerate() {
            if !active_row[r_idx] {
                continue;
            }
            let Some(pos) = row_ref.1.iter().position(|&(k, _)| k == piv_k) else {
                continue;
            };
            let factor = row_ref.1[pos].1;
            row_ref.1.remove(pos);
            let neg_factor = neg_mod_u128(factor, r);
            row_ref.0 = linear_comb_sparse_usize(&row_ref.0, &piv_fb, neg_factor, r, ops);
            row_ref.1 = linear_comb_sparse_u64(&row_ref.1, &piv_lp, neg_factor, r, ops);
            ops.fmul += 1;
            ops.fadd += 1;
            let sub_rhs = mul_mod_u128(factor, piv_rhs, r);
            row_ref.2 = sub_mod_u128(row_ref.2, sub_rhs, r);
        }

        lp_pivots.push((piv_k, piv_fb, piv_lp, piv_rhs));
    }

    let mut pure_fb_rows: Vec<(Vec<(usize, u128)>, u128)> = Vec::new();
    let mut eliminated_nnz = 0usize;
    for (r_idx, (fbs, lps, rhs)) in work_rows.into_iter().enumerate() {
        if active_row[r_idx] && lps.is_empty() && !fbs.is_empty() {
            eliminated_nnz += fbs.len();
            pure_fb_rows.push((fbs, rhs));
        }
    }
    if pure_fb_rows.len() < cols_active_fb {
        return None;
    }

    let mut fb_vec_opt = None;
    let mut used_wiedemann = false;
    for _ in 0..2 {
        if let Some(sol) = sparse_wiedemann_solve(&pure_fb_rows, cols_active_fb, r, rng, ops) {
            fb_vec_opt = Some(sol);
            used_wiedemann = true;
            break;
        }
    }
    let fb_sol_opt: Vec<Option<u128>> = if let Some(sol) = fb_vec_opt {
        sol.into_iter().map(Some).collect()
    } else {
        sparse_gaussian_extract(&pure_fb_rows, cols_active_fb, r, ops)?
    };

    let mut fb_logs = vec![None; num_fb_cols];
    for (j, &is_z) in known_zero_fb.iter().enumerate() {
        if is_z {
            fb_logs[j] = Some(0);
        }
    }
    let mut determined_fb = 0usize;
    for (c_idx, &orig_j) in compact_to_fb.iter().enumerate() {
        if let Some(val) = fb_sol_opt[c_idx] {
            fb_logs[orig_j] = Some(val);
            determined_fb += 1;
        }
    }
    if determined_fb * 2 < cols_active_fb {
        return None;
    }

    // Back-substitute LP pivots in reverse order!
    let mut lp_logs: HashMap<u64, u128> = HashMap::with_capacity(lp_pivots.len());
    for (piv_k, piv_fb, piv_lp, piv_rhs) in lp_pivots.into_iter().rev() {
        let mut val = piv_rhs;
        let mut ok = true;
        for (c_idx, coeff) in piv_fb {
            let Some(x_fb) = fb_sol_opt[c_idx] else {
                ok = false;
                break;
            };
            ops.fmul += 1;
            ops.fadd += 1;
            val = sub_mod_u128(val, mul_mod_u128(coeff, x_fb, r), r);
        }
        if !ok {
            continue;
        }
        for (other_k, coeff) in piv_lp {
            let Some(&x_lp) = lp_logs.get(&other_k) else {
                ok = false;
                break;
            };
            ops.fmul += 1;
            ops.fadd += 1;
            val = sub_mod_u128(val, mul_mod_u128(coeff, x_lp, r), r);
        }
        if ok {
            lp_logs.insert(piv_k, val);
        }
    }

    Some(LinAlgSolution {
        fb_logs,
        lp_logs,
        rows_2core: kept_rows.len(),
        cols_active_fb,
        cols_2core_lp,
        raw_2core_nnz: raw_nnz,
        operator_nnz: eliminated_nnz,
        wiedemann_succeeded: used_wiedemann,
    })
}

fn linear_comb_sparse_usize(
    a: &[(usize, u128)],
    b: &[(usize, u128)],
    scale_b: u128,
    r: u128,
    ops: &mut OpCounter,
) -> Vec<(usize, u128)> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let mut ia = 0usize;
    let mut ib = 0usize;
    while ia < a.len() && ib < b.len() {
        let (ja, ca) = a[ia];
        let (jb, cb) = b[ib];
        if ja < jb {
            out.push((ja, ca));
            ia += 1;
        } else if jb < ja {
            ops.fmul += 1;
            let prod = mul_mod_u128(cb, scale_b, r);
            if prod != 0 {
                out.push((jb, prod));
            }
            ib += 1;
        } else {
            ops.fmul += 1;
            ops.fadd += 1;
            let prod = mul_mod_u128(cb, scale_b, r);
            let sum = add_mod_u128(ca, prod, r);
            if sum != 0 {
                out.push((ja, sum));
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
        ops.fmul += 1;
        let prod = mul_mod_u128(b[ib].1, scale_b, r);
        if prod != 0 {
            out.push((b[ib].0, prod));
        }
        ib += 1;
    }
    out
}

fn linear_comb_sparse_u64(
    a: &[(u64, u128)],
    b: &[(u64, u128)],
    scale_b: u128,
    r: u128,
    ops: &mut OpCounter,
) -> Vec<(u64, u128)> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let mut ia = 0usize;
    let mut ib = 0usize;
    while ia < a.len() && ib < b.len() {
        let (ka, ca) = a[ia];
        let (kb, cb) = b[ib];
        if ka < kb {
            out.push((ka, ca));
            ia += 1;
        } else if kb < ka {
            ops.fmul += 1;
            let prod = mul_mod_u128(cb, scale_b, r);
            if prod != 0 {
                out.push((kb, prod));
            }
            ib += 1;
        } else {
            ops.fmul += 1;
            ops.fadd += 1;
            let prod = mul_mod_u128(cb, scale_b, r);
            let sum = add_mod_u128(ca, prod, r);
            if sum != 0 {
                out.push((ka, sum));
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
        ops.fmul += 1;
        let prod = mul_mod_u128(b[ib].1, scale_b, r);
        if prod != 0 {
            out.push((b[ib].0, prod));
        }
        ib += 1;
    }
    out
}

// ── Symmetrized Sparse Wiedemann + Berlekamp-Massey over F_r ─────────────

pub fn sparse_wiedemann_solve(
    rows: &[(Vec<(usize, u128)>, u128)],
    ncols: usize,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<Vec<u128>> {
    let nrows = rows.len();
    if ncols == 0 || nrows < ncols {
        return None;
    }
    // Random non-zero diagonal weights `d_0..d_{nrows-1}` for symmetrization `S = M^T D M`.
    let diag: Vec<u128> = (0..nrows).map(|_| 1 + rng.gen_range_u128(r - 1)).collect();

    // Compute `b_prime = M^T * (D * rhs)`.
    let mut b_prime = vec![0u128; ncols];
    for ((entries, rhs), &di) in rows.iter().zip(diag.iter()) {
        if *rhs == 0 {
            continue;
        }
        ops.fmul += 1;
        let d_rhs = mul_mod_u128(*rhs, di, r);
        for &(col, val) in entries {
            ops.fmul += 1;
            ops.fadd += 1;
            let term = mul_mod_u128(val, d_rhs, r);
            b_prime[col] = add_mod_u128(b_prime[col], term, r);
        }
    }
    if b_prime.iter().all(|&v| v == 0) {
        return None;
    }

    // Random projection `u_proj` (sparse up to 24 coordinates when ncols > 24).
    let mut proj: Vec<(usize, u128)> = Vec::new();
    if ncols <= 24 {
        for i in 0..ncols {
            proj.push((i, 1 + rng.gen_range_u128(r - 1)));
        }
    } else {
        for _ in 0..24 {
            proj.push((rng.gen_range_usize(ncols), 1 + rng.gen_range_u128(r - 1)));
        }
    }

    let seq_len = 2 * ncols + 2;
    let mut seq = Vec::with_capacity(seq_len);
    let mut cur_v = b_prime.clone();
    let mut next_v = vec![0u128; ncols];
    let mut row_buf = vec![0u128; nrows];

    for _ in 0..seq_len {
        let mut dot = 0u128;
        for &(idx, u_val) in &proj {
            if cur_v[idx] != 0 {
                ops.fmul += 1;
                ops.fadd += 1;
                dot = add_mod_u128(dot, mul_mod_u128(u_val, cur_v[idx], r), r);
            }
        }
        seq.push(dot);
        apply_mt_d_m(rows, &diag, &cur_v, &mut row_buf, &mut next_v, r, ops);
        std::mem::swap(&mut cur_v, &mut next_v);
    }

    // Connection polynomial `Lambda(Z) = 1 + lam[1] Z + ... + lam[L] Z^L` via Berlekamp-Massey.
    let lam = berlekamp_massey_mod_r(&seq, r, ops);
    let l_deg = lam.len() - 1;
    if l_deg == 0 || lam[l_deg] == 0 {
        return None;
    }

    // `x = (-lam[L])^{-1} * sum_{j=0}^{L-1} lam[L - 1 - j] * S^j b_prime (mod r)`.
    let neg_last = neg_mod_u128(lam[l_deg], r);
    let inv_neg_last = inv_mod_u128(neg_last, r)?;
    ops.finv += 1;

    let mut acc_x = vec![0u128; ncols];
    cur_v.copy_from_slice(&b_prime);
    for j in 0..l_deg {
        let weight = lam[l_deg - 1 - j];
        if weight != 0 {
            for col in 0..ncols {
                if cur_v[col] != 0 {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    let term = mul_mod_u128(weight, cur_v[col], r);
                    acc_x[col] = add_mod_u128(acc_x[col], term, r);
                }
            }
        }
        if j + 1 < l_deg {
            apply_mt_d_m(rows, &diag, &cur_v, &mut row_buf, &mut next_v, r, ops);
            std::mem::swap(&mut cur_v, &mut next_v);
        }
    }

    for val in &mut acc_x {
        if *val != 0 {
            ops.fmul += 1;
            *val = mul_mod_u128(*val, inv_neg_last, r);
        }
    }

    // Exact certificate check: verify `M * acc_x == rhs (mod r)` on every equation!
    for (entries, rhs) in rows {
        let mut lhs = 0u128;
        for &(col, coeff) in entries {
            if acc_x[col] != 0 {
                ops.fmul += 1;
                ops.fadd += 1;
                lhs = add_mod_u128(lhs, mul_mod_u128(coeff, acc_x[col], r), r);
            }
        }
        if lhs != *rhs {
            return None;
        }
    }
    Some(acc_x)
}

fn apply_mt_d_m(
    rows: &[(Vec<(usize, u128)>, u128)],
    diag: &[u128],
    v: &[u128],
    row_buf: &mut [u128],
    out: &mut [u128],
    r: u128,
    ops: &mut OpCounter,
) {
    out.fill(0);
    for (r_idx, ((entries, _), &di)) in rows.iter().zip(diag.iter()).enumerate() {
        let mut dot = 0u128;
        for &(col, coeff) in entries {
            let vc = v[col];
            if vc != 0 {
                ops.fmul += 1;
                ops.fadd += 1;
                dot = add_mod_u128(dot, mul_mod_u128(coeff, vc, r), r);
            }
        }
        if dot != 0 {
            ops.fmul += 1;
            row_buf[r_idx] = mul_mod_u128(dot, di, r);
        } else {
            row_buf[r_idx] = 0;
        }
    }
    for ((entries, _), &yr) in rows.iter().zip(row_buf.iter()) {
        if yr == 0 {
            continue;
        }
        for &(col, coeff) in entries {
            ops.fmul += 1;
            ops.fadd += 1;
            out[col] = add_mod_u128(out[col], mul_mod_u128(coeff, yr, r), r);
        }
    }
}

/// Berlekamp-Massey minimal connection polynomial over `F_r`:
/// returns `c` with `c[0] == 1` and `sum_{j=0}^L c[j] * seq[k - j] == 0 (mod r)` for all `k >= L`.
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
            if c[i] != 0 && seq[idx - i] != 0 {
                ops.fmul += 1;
                ops.fadd += 1;
                d = add_mod_u128(d, mul_mod_u128(c[i], seq[idx - i], r), r);
            }
        }
        if d == 0 {
            m += 1;
        } else if 2 * l <= idx {
            let t = c.clone();
            let inv_bb =
                inv_mod_u128(bb, r).expect("BM nonzero discrepancy invertible mod prime r");
            ops.finv += 1;
            ops.fmul += 1;
            let coef = mul_mod_u128(d, inv_bb, r);
            for j in 0..=(n - m) {
                if b[j] != 0 {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    let sub = mul_mod_u128(coef, b[j], r);
                    c[j + m] = sub_mod_u128(c[j + m], sub, r);
                }
            }
            l = idx + 1 - l;
            b = t;
            bb = d;
            m = 1;
        } else {
            let inv_bb =
                inv_mod_u128(bb, r).expect("BM nonzero discrepancy invertible mod prime r");
            ops.finv += 1;
            ops.fmul += 1;
            let coef = mul_mod_u128(d, inv_bb, r);
            for j in 0..=(n - m) {
                if b[j] != 0 {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    let sub = mul_mod_u128(coef, b[j], r);
                    c[j + m] = sub_mod_u128(c[j + m], sub, r);
                }
            }
            m += 1;
        }
    }
    c.truncate(l + 1);
    while c.len() > 1 && *c.last().unwrap() == 0 {
        c.pop();
    }
    c
}

/// Sparse Gauss-Jordan extraction for partially-underdetermined systems: returns `Some(val)`
/// for every uniquely determined column (`row == [(col, 1)]`) and `None` for any free column.
pub fn sparse_gaussian_extract(
    rows: &[(Vec<(usize, u128)>, u128)],
    ncols: usize,
    r: u128,
    ops: &mut OpCounter,
) -> Option<Vec<Option<u128>>> {
    let mut work: Vec<(Vec<(usize, u128)>, u128)> = rows.to_vec();
    let mut pivot_of_col: Vec<Option<usize>> = vec![None; ncols];

    for r_idx in 0..work.len() {
        // Reduce `work[r_idx]` by already-established pivots.
        let mut cur_entries = std::mem::take(&mut work[r_idx].0);
        let mut cur_rhs = work[r_idx].1;
        let mut pos = 0usize;
        while pos < cur_entries.len() {
            let (col, coeff) = cur_entries[pos];
            if let Some(piv_r) = pivot_of_col[col] {
                let neg_c = neg_mod_u128(coeff, r);
                cur_entries = linear_comb_sparse_usize(&cur_entries, &work[piv_r].0, neg_c, r, ops);
                ops.fmul += 1;
                ops.fadd += 1;
                cur_rhs = sub_mod_u128(cur_rhs, mul_mod_u128(coeff, work[piv_r].1, r), r);
                pos = 0;
            } else {
                pos += 1;
            }
        }
        if cur_entries.is_empty() {
            if cur_rhs != 0 {
                return None; // inconsistent!
            }
            continue;
        }
        // Normalize leading entry `(piv_col, 1)` and eliminate `piv_col` from all previous pivot rows!
        let (piv_col, piv_val) = cur_entries[0];
        let inv_p = inv_mod_u128(piv_val, r)?;
        ops.finv += 1;
        for (_, c) in &mut cur_entries {
            ops.fmul += 1;
            *c = mul_mod_u128(*c, inv_p, r);
        }
        cur_entries[0].1 = 1;
        ops.fmul += 1;
        cur_rhs = mul_mod_u128(cur_rhs, inv_p, r);

        for &other_piv_opt in &pivot_of_col {
            if let Some(prev_r) = other_piv_opt {
                if let Some(found_pos) = work[prev_r].0.iter().position(|&(c, _)| c == piv_col) {
                    let factor = work[prev_r].0[found_pos].1;
                    let neg_f = neg_mod_u128(factor, r);
                    work[prev_r].0 =
                        linear_comb_sparse_usize(&work[prev_r].0, &cur_entries, neg_f, r, ops);
                    ops.fmul += 1;
                    ops.fadd += 1;
                    work[prev_r].1 =
                        sub_mod_u128(work[prev_r].1, mul_mod_u128(factor, cur_rhs, r), r);
                }
            }
        }
        work[r_idx] = (cur_entries, cur_rhs);
        pivot_of_col[piv_col] = Some(r_idx);
    }

    let mut out = vec![None; ncols];
    for (col, piv_opt) in pivot_of_col.into_iter().enumerate() {
        if let Some(r_idx) = piv_opt {
            if work[r_idx].0.len() == 1 && work[r_idx].0[0].0 == col {
                out[col] = Some(work[r_idx].1);
            }
        }
    }
    Some(out)
}

/// Dense `O(nrows * ncols^2)` Gaussian elimination modulo `r` for the Enge-Gaudry dense `B=2` baseline.
pub fn solve_dense_gaussian_mod_r(
    rows: &[(Vec<(usize, u128)>, u128)],
    ncols: usize,
    r: u128,
    ops: &mut OpCounter,
) -> Option<Vec<Option<u128>>> {
    let nrows = rows.len();
    if ncols == 0 || nrows == 0 {
        return None;
    }
    let mut mat = vec![0u128; nrows * (ncols + 1)];
    let stride = ncols + 1;
    for (i, (entries, rhs)) in rows.iter().enumerate() {
        for &(col, val) in entries {
            mat[i * stride + col] = add_mod_u128(mat[i * stride + col], val, r);
        }
        mat[i * stride + ncols] = *rhs;
    }

    let mut pivot_row = 0usize;
    let mut pivot_of_col = vec![usize::MAX; ncols];
    for col in 0..ncols {
        if pivot_row >= nrows {
            break;
        }
        let mut found = None;
        for r_idx in pivot_row..nrows {
            if mat[r_idx * stride + col] != 0 {
                found = Some(r_idx);
                break;
            }
        }
        let Some(sel) = found else {
            continue;
        };
        if sel != pivot_row {
            for k in col..=ncols {
                mat.swap(pivot_row * stride + k, sel * stride + k);
            }
        }
        let piv_val = mat[pivot_row * stride + col];
        let inv_piv = inv_mod_u128(piv_val, r)?;
        ops.finv += 1;
        mat[pivot_row * stride + col] = 1;
        for k in (col + 1)..=ncols {
            let v = mat[pivot_row * stride + k];
            if v != 0 {
                ops.fmul += 1;
                mat[pivot_row * stride + k] = mul_mod_u128(v, inv_piv, r);
            }
        }

        // Dense row elimination across all other rows!
        for r_idx in 0..nrows {
            if r_idx == pivot_row {
                continue;
            }
            let factor = mat[r_idx * stride + col];
            if factor == 0 {
                continue;
            }
            mat[r_idx * stride + col] = 0;
            for k in (col + 1)..=ncols {
                let pv = mat[pivot_row * stride + k];
                ops.fmul += 1;
                ops.fadd += 1;
                let sub = mul_mod_u128(factor, pv, r);
                mat[r_idx * stride + k] = sub_mod_u128(mat[r_idx * stride + k], sub, r);
            }
        }
        pivot_of_col[col] = pivot_row;
        pivot_row += 1;
    }

    let mut out = vec![None; ncols];
    for col in 0..ncols {
        let pr = pivot_of_col[col];
        if pr == usize::MAX {
            continue;
        }
        let mut unique = true;
        for other in (col + 1)..ncols {
            if mat[pr * stride + other] != 0 {
                unique = false;
                break;
            }
        }
        if unique {
            out[col] = Some(mat[pr * stride + ncols]);
        }
    }
    Some(out)
}

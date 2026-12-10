//! Lead R2-L4: Sparse Linear Algebra, Bounded-Degree `D_cap` 2-Core Graph
//! Contraction (`D_cap in {0, 2, 3, 4}`), Unmaterialized Kaltofen-Saunders
//! `U256` Sparse Wiedemann, and Order-Free Multi-Prime CRT Sparse Wiedemann
//! with Wang Rational Reconstruction (recovering unknown order `r` and `d_hat`
//! with ZERO order input).

use std::collections::{HashMap, HashSet};

use crate::bigint::{
    crt_step_u64, factor_u256, is_prime_u64, wang_rational_reconstruct, BigInt, BigNat, Prng, U256,
};
use crate::field::{Fp, OpCounter};

/// Sparse integer relation row `sum_{(col, coeff)} coeff * P_col == 0`.
pub type IntRow = Vec<(usize, i64)>;

/// Modular sparse relation row `sum_{(col, coeff)} coeff * P_col == 0 (mod r)`.
pub type ModRow = Vec<(usize, U256)>;

/// Recorded pivot row removed during bounded-degree `D_cap` contraction so any
/// contracted LP column can be back-substituted after solving the active matrix.
#[derive(Clone, Debug)]
pub struct ContractionPivot {
    pub lp_col: usize,
    pub piv_coeff_mod: U256,
    pub piv_coeff_int: i64,
    pub other_terms_mod: ModRow,
    pub other_terms_int: IntRow,
}

/// Statistics from 2-core peeling + bounded-degree `D_cap` contraction.
#[derive(Clone, Copy, Debug, Default)]
pub struct ContractionStats {
    pub raw_rows: usize,
    pub dedup_rows: usize,
    pub total_cols: usize,
    pub fb_cols: usize,
    pub active_cols_after_2core: usize,
    pub active_rows_after_2core: usize,
    pub nnz_after_2core: usize,
    pub d_cap: usize,
    pub pivots_contracted: usize,
    pub active_cols_after_dcap: usize,
    pub active_rows_after_dcap: usize,
    pub nnz_after_dcap: usize,
}

/// Result of 2-core peeling + `D_cap` contraction ready for Sparse Wiedemann.
#[derive(Clone, Debug)]
pub struct ContractedSystem {
    pub stats: ContractionStats,
    /// Original global column id for each active column `0..active_cols.len()`.
    pub active_cols: Vec<usize>,
    /// Map from global column id -> active column index.
    pub global_to_active: HashMap<usize, usize>,
    /// Active rows re-indexed to `0..active_cols.len()` (exact integer form, when built in int mode).
    pub rows_int: Vec<IntRow>,
    /// Active rows re-indexed to `0..active_cols.len()` (modular `U256` form, when `modulus` given).
    pub rows_mod: Vec<ModRow>,
    /// Removed pivots in elimination order (back-substitute in REVERSE order).
    pub pivots: Vec<ContractionPivot>,
}

fn gcd_i64(mut a: i64, mut b: i64) -> i64 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

/// Projectively normalize an integer sparse row (sort by column, combine duplicates,
/// remove zeros, divide by GCD, make first entry positive).
pub fn normalize_int_row(raw: &[(usize, i64)]) -> IntRow {
    if raw.is_empty() {
        return Vec::new();
    }
    let mut tmp = raw.to_vec();
    tmp.sort_unstable_by_key(|&(c, _)| c);
    let mut merged: IntRow = Vec::with_capacity(tmp.len());
    for (c, v) in tmp {
        if v == 0 {
            continue;
        }
        if let Some(last) = merged.last_mut() {
            if last.0 == c {
                last.1 += v;
                continue;
            }
        }
        merged.push((c, v));
    }
    merged.retain(|&(_, v)| v != 0);
    if merged.is_empty() {
        return merged;
    }
    let mut g = 0i64;
    for &(_, v) in &merged {
        g = if g == 0 { v.abs() } else { gcd_i64(g, v) };
    }
    let sign = if merged[0].1 < 0 { -1 } else { 1 };
    if g > 1 || sign < 0 {
        for (_, v) in &mut merged {
            *v = (*v / g) * sign;
        }
    }
    merged
}

/// Deduplicate integer sparse rows projectively so duplicate relations cannot
/// manufacture artificial 2-cycles in the LP graph.
pub fn deduplicate_int_rows(raw_rows: &[IntRow]) -> Vec<IntRow> {
    let mut seen: HashSet<IntRow> = HashSet::with_capacity(raw_rows.len());
    let mut out = Vec::with_capacity(raw_rows.len());
    for row in raw_rows {
        let norm = normalize_int_row(row);
        if norm.is_empty() {
            continue;
        }
        if seen.insert(norm.clone()) {
            out.push(norm);
        }
    }
    out
}

/// Perform iterative 2-core LP peeling followed by Bounded-Degree `D_cap`
/// Markowitz Pivot Contraction (`d_cap in {0, 2, 3, 4}`).
///
/// - Columns `0..fb_cols` are protected factor-base columns (never peeled or contracted).
/// - Columns `>= fb_cols` are LP columns (peeled if degree <= 1, contracted if `2 <= deg <= d_cap`).
/// - If `modulus` is `Some(r)`, elimination proceeds mod `r` with `U256` arithmetic (charging `op_charge`).
/// - If `modulus` is `None`, elimination proceeds over exact `i64` integers (with overflow & fill-in guards)
///   for Order-Free CRT solving!
pub fn peel_2core_and_contract(
    raw_rows: &[IntRow],
    fb_cols: usize,
    total_cols: usize,
    d_cap: usize,
    max_row_weight: usize,
    modulus: Option<U256>,
    op_charge: &Fp,
) -> ContractedSystem {
    let dedup = deduplicate_int_rows(raw_rows);
    let mut stats = ContractionStats {
        raw_rows: raw_rows.len(),
        dedup_rows: dedup.len(),
        total_cols,
        fb_cols,
        d_cap,
        ..ContractionStats::default()
    };

    // Working representation: each row can be alive or dead
    let num_rows = dedup.len();
    let mut row_alive = vec![true; num_rows];
    let mut rows_int: Vec<IntRow> = dedup;
    let mut rows_mod: Vec<ModRow> = if let Some(r) = modulus {
        rows_int
            .iter()
            .map(|row| {
                row.iter()
                    .filter_map(|&(c, v)| {
                        let mv = U256::from_i64_mod(v, r);
                        if mv.is_zero() {
                            None
                        } else {
                            Some((c, mv))
                        }
                    })
                    .collect()
            })
            .collect()
    } else {
        Vec::new()
    };

    // Column degree and incidence tracking
    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); total_cols];
    for (ri, row) in rows_int.iter().enumerate() {
        for &(c, _) in row {
            if c < total_cols {
                col_rows[c].push(ri);
            }
        }
    }

    // Helper: 2-core peeling loop removing all LP columns of degree <= 1
    let run_2core_peel = |row_alive: &mut [bool],
                          rows_int: &mut [IntRow],
                          rows_mod: &mut [ModRow],
                          col_rows: &mut [Vec<usize>],
                          col_removed: &mut [bool]| {
        let mut queue: Vec<usize> = Vec::new();
        for c in fb_cols..total_cols {
            if !col_removed[c] {
                col_rows[c].retain(|&ri| row_alive[ri]);
                if col_rows[c].len() <= 1 {
                    queue.push(c);
                }
            }
        }
        while let Some(c) = queue.pop() {
            if col_removed[c] {
                continue;
            }
            col_rows[c].retain(|&ri| row_alive[ri]);
            if col_rows[c].len() > 1 {
                continue;
            }
            col_removed[c] = true;
            if let Some(&ri) = col_rows[c].first() {
                if row_alive[ri] {
                    row_alive[ri] = false;
                    let cols_in_row: Vec<usize> = if modulus.is_some() {
                        rows_mod[ri].iter().map(|&(col, _)| col).collect()
                    } else {
                        rows_int[ri].iter().map(|&(col, _)| col).collect()
                    };
                    for other_c in cols_in_row {
                        if other_c >= fb_cols && !col_removed[other_c] {
                            col_rows[other_c].retain(|&r| row_alive[r]);
                            if col_rows[other_c].len() <= 1 {
                                queue.push(other_c);
                            }
                        }
                    }
                }
            }
        }
    };

    let mut col_removed = vec![false; total_cols];
    run_2core_peel(
        &mut row_alive,
        &mut rows_int,
        &mut rows_mod,
        &mut col_rows,
        &mut col_removed,
    );

    // Record 2-core statistics
    let mut active_2core_cols = HashSet::new();
    let mut rows_2core = 0usize;
    let mut nnz_2core = 0usize;
    for ri in 0..num_rows {
        if !row_alive[ri] {
            continue;
        }
        rows_2core += 1;
        if modulus.is_some() {
            nnz_2core += rows_mod[ri].len();
            for &(c, _) in &rows_mod[ri] {
                active_2core_cols.insert(c);
            }
        } else {
            nnz_2core += rows_int[ri].len();
            for &(c, _) in &rows_int[ri] {
                active_2core_cols.insert(c);
            }
        }
    }
    stats.active_rows_after_2core = rows_2core;
    stats.active_cols_after_2core = active_2core_cols.len();
    stats.nnz_after_2core = nnz_2core;

    // Phase 2: Bounded-Degree D_cap Markowitz Pivot Contraction
    let mut pivots: Vec<ContractionPivot> = Vec::new();
    let mut extra_ops = OpCounter::default();

    if d_cap >= 2 {
        let mut skipped_cols: HashSet<usize> = HashSet::new();
        loop {
            // Find active LP column with smallest degree 2 <= deg <= d_cap and best Markowitz score
            let mut best: Option<(usize, usize, usize, usize)> = None; // (deg, markowitz, col, piv_row)
            for c in fb_cols..total_cols {
                if col_removed[c] || skipped_cols.contains(&c) {
                    continue;
                }
                col_rows[c].retain(|&ri| row_alive[ri]);
                let deg = col_rows[c].len();
                if deg < 2 || deg > d_cap {
                    continue;
                }
                // Pick sparsest row containing c as pivot row
                let mut best_piv = None;
                for &ri in &col_rows[c] {
                    let w = if modulus.is_some() {
                        rows_mod[ri].len()
                    } else {
                        rows_int[ri].len()
                    };
                    if best_piv.is_none_or(|(_, bw)| w < bw) {
                        best_piv = Some((ri, w));
                    }
                }
                let Some((piv_ri, piv_w)) = best_piv else {
                    continue;
                };
                let markowitz = (deg - 1) * piv_w.saturating_sub(1);
                let cand = (deg, markowitz, c, piv_ri);
                if best.is_none_or(|b| (cand.0, cand.1) < (b.0, b.1)) {
                    best = Some(cand);
                }
            }

            let Some((_deg, _score, lp_col, piv_ri)) = best else {
                break;
            };

            let inc_rows: Vec<usize> = col_rows[lp_col]
                .iter()
                .copied()
                .filter(|&ri| row_alive[ri] && ri != piv_ri)
                .collect();

            if let Some(r_mod) = modulus {
                let piv_row = rows_mod[piv_ri].clone();
                let Some(&(_, a_piv)) = piv_row.iter().find(|&&(c, _)| c == lp_col) else {
                    skipped_cols.insert(lp_col);
                    continue;
                };
                let Some(inv_a_piv) = a_piv.inv_mod(r_mod) else {
                    skipped_cols.insert(lp_col);
                    continue;
                };
                extra_ops.finv += 1;

                // Simulate all eliminations first to check fill-in guard
                let mut new_rows: Vec<(usize, ModRow)> = Vec::with_capacity(inc_rows.len());
                let mut ok = true;
                for &ri in &inc_rows {
                    let Some(&(_, a_i)) = rows_mod[ri].iter().find(|&&(c, _)| c == lp_col) else {
                        continue;
                    };
                    let factor = a_i.mul_mod(inv_a_piv, r_mod);
                    extra_ops.fmul += 1;
                    let merged =
                        combine_mod_rows(&rows_mod[ri], &piv_row, factor, r_mod, &mut extra_ops);
                    if merged.len() > max_row_weight {
                        ok = false;
                        break;
                    }
                    new_rows.push((ri, merged));
                }
                if !ok {
                    skipped_cols.insert(lp_col);
                    continue;
                }

                // Commit contraction
                let other_terms_mod: ModRow =
                    piv_row.into_iter().filter(|&(c, _)| c != lp_col).collect();
                pivots.push(ContractionPivot {
                    lp_col,
                    piv_coeff_mod: a_piv,
                    piv_coeff_int: 0,
                    other_terms_mod,
                    other_terms_int: Vec::new(),
                });
                row_alive[piv_ri] = false;
                col_removed[lp_col] = true;
                stats.pivots_contracted += 1;

                for (ri, new_row) in new_rows {
                    if new_row.is_empty() {
                        row_alive[ri] = false;
                    } else {
                        for &(c, _) in &new_row {
                            if !col_rows[c].contains(&ri) {
                                col_rows[c].push(ri);
                            }
                        }
                        rows_mod[ri] = new_row;
                    }
                }
            } else {
                // Exact integer elimination with GCD normalization & overflow guard
                let piv_row = rows_int[piv_ri].clone();
                let Some(&(_, a_piv)) = piv_row.iter().find(|&&(c, _)| c == lp_col) else {
                    skipped_cols.insert(lp_col);
                    continue;
                };
                if a_piv == 0 || a_piv.abs() > 10_000 {
                    skipped_cols.insert(lp_col);
                    continue;
                }
                let mut new_rows: Vec<(usize, IntRow)> = Vec::with_capacity(inc_rows.len());
                let mut ok = true;
                for &ri in &inc_rows {
                    let Some(&(_, a_i)) = rows_int[ri].iter().find(|&&(c, _)| c == lp_col) else {
                        continue;
                    };
                    match combine_int_rows(&rows_int[ri], &piv_row, a_piv, a_i) {
                        Some(merged) if merged.len() <= max_row_weight => {
                            extra_ops.fmul += (rows_int[ri].len() + piv_row.len()) as u64;
                            new_rows.push((ri, merged));
                        }
                        _ => {
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok {
                    skipped_cols.insert(lp_col);
                    continue;
                }

                let other_terms_int: IntRow =
                    piv_row.into_iter().filter(|&(c, _)| c != lp_col).collect();
                pivots.push(ContractionPivot {
                    lp_col,
                    piv_coeff_mod: U256::ZERO,
                    piv_coeff_int: a_piv,
                    other_terms_mod: Vec::new(),
                    other_terms_int,
                });
                row_alive[piv_ri] = false;
                col_removed[lp_col] = true;
                stats.pivots_contracted += 1;

                for (ri, new_row) in new_rows {
                    if new_row.is_empty() {
                        row_alive[ri] = false;
                    } else {
                        for &(c, _) in &new_row {
                            if !col_rows[c].contains(&ri) {
                                col_rows[c].push(ri);
                            }
                        }
                        rows_int[ri] = new_row;
                    }
                }
            }

            // Re-peel any LP columns whose degree dropped to <= 1
            run_2core_peel(
                &mut row_alive,
                &mut rows_int,
                &mut rows_mod,
                &mut col_rows,
                &mut col_removed,
            );
        }
    }
    op_charge.charge(extra_ops);

    // Collect remaining active columns and re-index active rows cleanly
    let mut active_set: HashSet<usize> = HashSet::new();
    for ri in 0..num_rows {
        if !row_alive[ri] {
            continue;
        }
        if modulus.is_some() {
            for &(c, _) in &rows_mod[ri] {
                active_set.insert(c);
            }
        } else {
            for &(c, _) in &rows_int[ri] {
                active_set.insert(c);
            }
        }
    }
    let mut active_cols: Vec<usize> = active_set.into_iter().collect();
    active_cols.sort_unstable();
    let mut global_to_active: HashMap<usize, usize> = HashMap::with_capacity(active_cols.len());
    for (local_i, &glob_c) in active_cols.iter().enumerate() {
        global_to_active.insert(glob_c, local_i);
    }

    let mut final_rows_mod = Vec::new();
    let mut final_rows_int = Vec::new();
    let mut nnz_final = 0usize;
    if modulus.is_some() {
        for ri in 0..num_rows {
            if !row_alive[ri] || rows_mod[ri].is_empty() {
                continue;
            }
            let r: ModRow = rows_mod[ri]
                .iter()
                .map(|&(c, v)| (global_to_active[&c], v))
                .collect();
            nnz_final += r.len();
            final_rows_mod.push(r);
        }
    } else {
        for ri in 0..num_rows {
            if !row_alive[ri] || rows_int[ri].is_empty() {
                continue;
            }
            let r: IntRow = rows_int[ri]
                .iter()
                .map(|&(c, v)| (global_to_active[&c], v))
                .collect();
            nnz_final += r.len();
            final_rows_int.push(r);
        }
    }

    stats.active_cols_after_dcap = active_cols.len();
    stats.active_rows_after_dcap = if modulus.is_some() {
        final_rows_mod.len()
    } else {
        final_rows_int.len()
    };
    stats.nnz_after_dcap = nnz_final;

    ContractedSystem {
        stats,
        active_cols,
        global_to_active,
        rows_int: final_rows_int,
        rows_mod: final_rows_mod,
        pivots,
    }
}

fn combine_mod_rows(
    row: &ModRow,
    piv: &ModRow,
    factor: U256,
    r_mod: U256,
    ops: &mut OpCounter,
) -> ModRow {
    let mut map: HashMap<usize, U256> = HashMap::with_capacity(row.len() + piv.len());
    for &(c, v) in row {
        map.insert(c, v);
    }
    for &(c, v) in piv {
        let sub = factor.mul_mod(v, r_mod);
        ops.fmul += 1;
        let cur = map.get(&c).copied().unwrap_or(U256::ZERO);
        let next = cur.sub_mod(sub, r_mod);
        ops.fadd += 1;
        if next.is_zero() {
            map.remove(&c);
        } else {
            map.insert(c, next);
        }
    }
    let mut out: ModRow = map.into_iter().collect();
    out.sort_unstable_by_key(|&(c, _)| c);
    out
}

/// Compute `a_piv * row - a_i * piv` over exact integers, returning `None` if
/// any intermediate exceeds `10^12` (guarding against coefficient blow-up).
fn combine_int_rows(row: &IntRow, piv: &IntRow, a_piv: i64, a_i: i64) -> Option<IntRow> {
    let g = gcd_i64(a_piv, a_i);
    let m1 = i128::from(a_piv / g);
    let m2 = i128::from(a_i / g);
    let mut map: HashMap<usize, i128> = HashMap::with_capacity(row.len() + piv.len());
    for &(c, v) in row {
        let val = m1 * i128::from(v);
        if val.abs() > 1_000_000_000_000 {
            return None;
        }
        map.insert(c, val);
    }
    for &(c, v) in piv {
        let cur = map.get(&c).copied().unwrap_or(0);
        let next = cur - m2 * i128::from(v);
        if next.abs() > 1_000_000_000_000 {
            return None;
        }
        if next == 0 {
            map.remove(&c);
        } else {
            map.insert(c, next);
        }
    }
    let raw: Vec<(usize, i64)> = map.into_iter().map(|(c, v)| (c, v as i64)).collect();
    Some(normalize_int_row(&raw))
}

/// Back-substitute contracted LP columns in reverse pivot order given the
/// solved logs `logs_by_global` for all active columns (`mod r`).
pub fn back_substitute_pivots(
    pivots: &[ContractionPivot],
    r_mod: U256,
    logs_by_global: &mut HashMap<usize, U256>,
    op_charge: &Fp,
) {
    let mut ops = OpCounter::default();
    for piv in pivots.iter().rev() {
        if !piv.other_terms_mod.is_empty() {
            let mut sum = U256::ZERO;
            let mut all_present = true;
            for &(c, coeff) in &piv.other_terms_mod {
                if let Some(&val) = logs_by_global.get(&c) {
                    sum = sum.add_mod(coeff.mul_mod(val, r_mod), r_mod);
                    ops.fmul += 1;
                    ops.fadd += 1;
                } else {
                    all_present = false;
                    break;
                }
            }
            if all_present {
                if let Some(inv_p) = piv.piv_coeff_mod.inv_mod(r_mod) {
                    ops.finv += 1;
                    let val = sum.neg_mod(r_mod).mul_mod(inv_p, r_mod);
                    ops.fmul += 1;
                    logs_by_global.insert(piv.lp_col, val);
                }
            }
        } else if piv.piv_coeff_int != 0 {
            let mut sum = U256::ZERO;
            let mut all_present = true;
            for &(c, coeff) in &piv.other_terms_int {
                if let Some(&val) = logs_by_global.get(&c) {
                    let cm = U256::from_i64_mod(coeff, r_mod);
                    sum = sum.add_mod(cm.mul_mod(val, r_mod), r_mod);
                    ops.fmul += 1;
                    ops.fadd += 1;
                } else {
                    all_present = false;
                    break;
                }
            }
            if all_present {
                let pm = U256::from_i64_mod(piv.piv_coeff_int, r_mod);
                if let Some(inv_p) = pm.inv_mod(r_mod) {
                    ops.finv += 1;
                    let val = sum.neg_mod(r_mod).mul_mod(inv_p, r_mod);
                    ops.fmul += 1;
                    logs_by_global.insert(piv.lp_col, val);
                }
            }
        }
    }
    op_charge.charge(ops);
}

// ---------------------------------------------------------------------------
// Unmaterialized Kaltofen-Saunders Sparse Wiedemann over Z / r Z (U256)
// ---------------------------------------------------------------------------

/// Berlekamp-Massey over `Z / m Z` (`m` prime `U256`). Returns connection
/// polynomial `C(z) = c_0 + c_1 z + ... + c_L z^L` (`c_0 = 1`) such that
/// `sum_{i=0}^L c_i * s[k - i] == 0 (mod m)` for all `k >= L`.
fn berlekamp_massey_u256(seq: &[U256], m: U256, ops: &mut OpCounter) -> Option<Vec<U256>> {
    let n = seq.len();
    let mut c = vec![U256::ONE];
    let mut b = vec![U256::ONE];
    let mut l = 0usize;
    let mut shift = 1usize;
    let mut b_disc = U256::ONE;

    for i in 0..n {
        let mut d = seq[i];
        for j in 1..=l {
            if j < c.len() && !c[j].is_zero() {
                d = d.add_mod(c[j].mul_mod(seq[i - j], m), m);
                ops.fmul += 1;
                ops.fadd += 1;
            }
        }
        if d.is_zero() {
            shift += 1;
            continue;
        }
        let inv_b = b_disc.inv_mod(m)?;
        ops.finv += 1;
        let coef = d.mul_mod(inv_b, m);
        ops.fmul += 1;
        let t = c.clone();
        if c.len() < b.len() + shift {
            c.resize(b.len() + shift, U256::ZERO);
        }
        for (j, &bj) in b.iter().enumerate() {
            if !bj.is_zero() {
                let prod = coef.mul_mod(bj, m);
                ops.fmul += 1;
                c[j + shift] = c[j + shift].sub_mod(prod, m);
                ops.fadd += 1;
            }
        }
        if 2 * l <= i {
            l = i + 1 - l;
            b = t;
            b_disc = d;
            shift = 1;
        } else {
            shift += 1;
        }
    }
    while c.len() > 1 && c.last().unwrap().is_zero() {
        c.pop();
    }
    Some(c)
}

fn spmv_ata_precond(
    rows: &[ModRow],
    n: usize,
    dl: &[U256],
    dr: &[U256],
    v: &[U256],
    r_mod: U256,
    ops: &mut OpCounter,
) -> Vec<U256> {
    let mut av = vec![U256::ZERO; rows.len()];
    for (ri, row) in rows.iter().enumerate() {
        let mut acc = U256::ZERO;
        for &(c, coeff) in row {
            let vc = v[c];
            if !vc.is_zero() {
                acc = acc.add_mod(coeff.mul_mod(vc, r_mod), r_mod);
                ops.fmul += 1;
                ops.fadd += 1;
            }
        }
        if !acc.is_zero() {
            av[ri] = acc.mul_mod(dl[ri], r_mod);
            ops.fmul += 1;
        }
    }
    let mut out = vec![U256::ZERO; n];
    for (ri, row) in rows.iter().enumerate() {
        let w = av[ri];
        if w.is_zero() {
            continue;
        }
        for &(c, coeff) in row {
            out[c] = out[c].add_mod(coeff.mul_mod(w, r_mod), r_mod);
            ops.fmul += 1;
            ops.fadd += 1;
        }
    }
    for c in 0..n {
        if !out[c].is_zero() {
            out[c] = out[c].mul_mod(dr[c], r_mod);
            ops.fmul += 1;
        }
    }
    out
}

/// Check `A * x == 0 (mod r)` and `x != 0`.
pub fn verify_right_nullvector(rows: &[ModRow], x: &[U256], r_mod: U256) -> bool {
    if x.iter().all(|v| v.is_zero()) {
        return false;
    }
    for row in rows {
        let mut acc = U256::ZERO;
        for &(c, coeff) in row {
            acc = acc.add_mod(coeff.mul_mod(x[c], r_mod), r_mod);
        }
        if !acc.is_zero() {
            return false;
        }
    }
    true
}

/// Find a non-zero right nullvector `x in (Z/rZ)^n` satisfying `A x == 0 (mod r)`
/// using unmaterialized Kaltofen-Saunders Sparse Wiedemann (with exact dense Gauss
/// fallback only when `r <= 8*n^2` to avoid small-field Krylov degeneracy).
pub fn solve_right_nullvector_u256(
    rows: &[ModRow],
    n: usize,
    r_mod: U256,
    seed: u64,
    op_charge: &Fp,
) -> Option<Vec<U256>> {
    if n == 0 || rows.is_empty() {
        return None;
    }
    let threshold = U256::from_u64(8u64.saturating_mul((n as u64).saturating_mul(n as u64)));
    if r_mod <= threshold && n <= 1024 {
        return solve_dense_nullvector_u256(rows, n, r_mod, op_charge);
    }

    let mut rng = Prng::new(seed ^ 0xA1ED_E4A2_0008_0001);
    let mut ops = OpCounter::default();
    let seq_len = 2 * n + 2;

    for _attempt in 0..8 {
        let dl: Vec<U256> = (0..rows.len())
            .map(|_| rng.next_nonzero_u256_below(r_mod))
            .collect();
        let dr: Vec<U256> = (0..n).map(|_| rng.next_nonzero_u256_below(r_mod)).collect();
        let u: Vec<U256> = (0..n).map(|_| rng.next_u256_below(r_mod)).collect();
        let b: Vec<U256> = (0..n).map(|_| rng.next_nonzero_u256_below(r_mod)).collect();

        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = b.clone();
        for _ in 0..seq_len {
            let mut dot = U256::ZERO;
            for i in 0..n {
                if !u[i].is_zero() && !cur[i].is_zero() {
                    dot = dot.add_mod(u[i].mul_mod(cur[i], r_mod), r_mod);
                    ops.fmul += 1;
                    ops.fadd += 1;
                }
            }
            seq.push(dot);
            cur = spmv_ata_precond(rows, n, &dl, &dr, &cur, r_mod, &mut ops);
        }

        let Some(c_poly) = berlekamp_massey_u256(&seq, r_mod, &mut ops) else {
            continue;
        };
        let deg = c_poly.len() - 1;
        if deg == 0 {
            continue;
        }
        // Minimal polynomial in ascending powers: P(lambda) = sum_{j=0}^{deg} p[j] lambda^j
        // where p[j] = c_poly[deg - j]. If p[0] == 0, factor out powers of lambda.
        let p_asc: Vec<U256> = (0..=deg).map(|j| c_poly[deg - j]).collect();
        let mut z_pow = 0usize;
        while z_pow < p_asc.len() && p_asc[z_pow].is_zero() {
            z_pow += 1;
        }
        if z_pow == 0 || z_pow >= p_asc.len() {
            continue;
        }
        // Compute w = (P(B) / B^{z_pow}) * b, then apply B up to z_pow - 1 times until B*x == 0
        let g_coeffs = &p_asc[z_pow..];
        let mut w = vec![U256::ZERO; n];
        let mut cur_b = b.clone();
        for &gc in g_coeffs {
            if !gc.is_zero() {
                for i in 0..n {
                    w[i] = w[i].add_mod(gc.mul_mod(cur_b[i], r_mod), r_mod);
                    ops.fmul += 1;
                    ops.fadd += 1;
                }
            }
            cur_b = spmv_ata_precond(rows, n, &dl, &dr, &cur_b, r_mod, &mut ops);
        }
        for _ in 0..z_pow {
            let next_w = spmv_ata_precond(rows, n, &dl, &dr, &w, r_mod, &mut ops);
            if next_w.iter().all(|v| v.is_zero()) {
                if verify_right_nullvector(rows, &w, r_mod) {
                    op_charge.charge(ops);
                    return Some(w);
                }
                break;
            }
            w = next_w;
        }
    }

    op_charge.charge(ops);
    if n <= 1024 {
        solve_dense_nullvector_u256(rows, n, r_mod, op_charge)
    } else {
        None
    }
}

/// Dense Gaussian elimination over `Z / r Z` (fallback only for small `r <= 8 n^2`).
pub fn solve_dense_nullvector_u256(
    rows: &[ModRow],
    n: usize,
    r_mod: U256,
    op_charge: &Fp,
) -> Option<Vec<U256>> {
    let m = rows.len();
    let mut mat = vec![vec![U256::ZERO; n]; m];
    for (ri, row) in rows.iter().enumerate() {
        for &(c, v) in row {
            mat[ri][c] = mat[ri][c].add_mod(v, r_mod);
        }
    }
    let mut ops = OpCounter::default();
    let mut piv_col_for_row = Vec::new();
    let mut is_piv_col = vec![false; n];
    let mut cur_row = 0usize;

    for col in 0..n {
        if cur_row >= m {
            break;
        }
        let mut piv = None;
        for (r_idx, r_vec) in mat.iter().enumerate().skip(cur_row) {
            if !r_vec[col].is_zero() {
                piv = Some(r_idx);
                break;
            }
        }
        let Some(pr) = piv else {
            continue;
        };
        mat.swap(cur_row, pr);
        let inv_p = mat[cur_row][col].inv_mod(r_mod)?;
        ops.finv += 1;
        for val in mat[cur_row].iter_mut().skip(col) {
            if !val.is_zero() {
                *val = val.mul_mod(inv_p, r_mod);
                ops.fmul += 1;
            }
        }
        for r_idx in 0..m {
            if r_idx == cur_row {
                continue;
            }
            let factor = mat[r_idx][col];
            if factor.is_zero() {
                continue;
            }
            mat[r_idx][col] = U256::ZERO;
            for c in (col + 1)..n {
                let pv = mat[cur_row][c];
                if !pv.is_zero() {
                    let sub = factor.mul_mod(pv, r_mod);
                    ops.fmul += 1;
                    mat[r_idx][c] = mat[r_idx][c].sub_mod(sub, r_mod);
                    ops.fadd += 1;
                }
            }
        }
        piv_col_for_row.push((cur_row, col));
        is_piv_col[col] = true;
        cur_row += 1;
    }
    op_charge.charge(ops);

    let free_col = (0..n).find(|&c| !is_piv_col[c])?;
    let mut x = vec![U256::ZERO; n];
    x[free_col] = U256::ONE;
    for &(ri, pc) in &piv_col_for_row {
        x[pc] = mat[ri][free_col].neg_mod(r_mod);
    }
    if verify_right_nullvector(rows, &x, r_mod) {
        Some(x)
    } else {
        None
    }
}

// ---------------------------------------------------------------------------
// R2-L4 Order-Free Multi-Prime CRT Sparse Wiedemann (`r = None`)
// ---------------------------------------------------------------------------

/// Fast `u64` sparse Wiedemann solver for an invertible square matrix `M = A^T (mod q)`
/// (`q` a 61-bit prime): solves `A^T y == rhs (mod q)` using ONLY sparse SpMV!
fn sparse_wiedemann_transpose_u64(
    a_rows: &[IntRow],
    n: usize,
    rhs: &[u64],
    q: u64,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<Vec<u64>> {
    let q128 = u128::from(q);
    // Pre-reduce A rows mod q once
    let a_mod: Vec<Vec<(usize, u64)>> = a_rows
        .iter()
        .map(|row| {
            row.iter()
                .filter_map(|&(c, v)| {
                    let m = if v >= 0 {
                        (v as u64) % q
                    } else {
                        let r = v.unsigned_abs() % q;
                        if r == 0 {
                            0
                        } else {
                            q - r
                        }
                    };
                    if m == 0 {
                        None
                    } else {
                        Some((c, m))
                    }
                })
                .collect()
        })
        .collect();

    let spmv_at = |v: &[u64], ops: &mut OpCounter| -> Vec<u64> {
        let mut out = vec![0u64; n];
        for (ri, row) in a_mod.iter().enumerate() {
            let vi = v[ri];
            if vi == 0 {
                continue;
            }
            for &(c, coeff) in row {
                let prod = (u128::from(vi) * u128::from(coeff)) % q128;
                let s = u128::from(out[c]) + prod;
                out[c] = (s % q128) as u64;
                ops.fmul += 1;
                ops.fadd += 1;
            }
        }
        out
    };

    if rhs.iter().all(|&v| v == 0) {
        return Some(vec![0u64; n]);
    }

    let mut rng = Prng::new(seed ^ q);
    let seq_len = 2 * n + 2;

    for _attempt in 0..6 {
        let u: Vec<u64> = (0..n).map(|_| rng.next_u64() % q).collect();
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = rhs.to_vec();
        for _ in 0..seq_len {
            let mut dot = 0u128;
            for i in 0..n {
                if u[i] != 0 && cur[i] != 0 {
                    dot = (dot + u128::from(u[i]) * u128::from(cur[i])) % q128;
                    ops.fmul += 1;
                    ops.fadd += 1;
                }
            }
            seq.push(dot as u64);
            cur = spmv_at(&cur, ops);
        }

        let Some(c_poly) = berlekamp_massey_u64(&seq, q, ops) else {
            continue;
        };
        let deg = c_poly.len() - 1;
        if deg == 0 {
            continue;
        }
        // Minimal polynomial P(lambda) = sum_{j=0}^{deg} p[j] lambda^j where p[j] = c_poly[deg - j]
        let p0 = c_poly[deg];
        if p0 == 0 {
            continue; // Singular or defective draw
        }
        let inv_p0 = inv_mod_u64_q(p0, q)?;
        ops.finv += 1;
        let neg_inv_p0 = if inv_p0 == 0 { 0 } else { q - inv_p0 };

        // y = -p0^{-1} * sum_{j=1}^{deg} p[j] * M^{j-1} * rhs
        let mut y = vec![0u64; n];
        let mut cur_v = rhs.to_vec();
        for j in 1..=deg {
            let pj = c_poly[deg - j];
            if pj != 0 {
                let scale = ((u128::from(pj) * u128::from(neg_inv_p0)) % q128) as u64;
                ops.fmul += 1;
                for i in 0..n {
                    if cur_v[i] != 0 {
                        let prod = (u128::from(scale) * u128::from(cur_v[i])) % q128;
                        let s = u128::from(y[i]) + prod;
                        y[i] = (s % q128) as u64;
                        ops.fmul += 1;
                        ops.fadd += 1;
                    }
                }
            }
            if j < deg {
                cur_v = spmv_at(&cur_v, ops);
            }
        }
        // Verify A^T y == rhs (mod q) in 1 SpMV!
        let check = spmv_at(&y, ops);
        if check == rhs {
            return Some(y);
        }
    }
    None
}

fn berlekamp_massey_u64(seq: &[u64], q: u64, ops: &mut OpCounter) -> Option<Vec<u64>> {
    let q128 = u128::from(q);
    let n = seq.len();
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut shift = 1usize;
    let mut b_disc = 1u64;

    for i in 0..n {
        let mut d = u128::from(seq[i]);
        for j in 1..=l {
            if j < c.len() && c[j] != 0 {
                d = (d + u128::from(c[j]) * u128::from(seq[i - j])) % q128;
                ops.fmul += 1;
                ops.fadd += 1;
            }
        }
        let d64 = d as u64;
        if d64 == 0 {
            shift += 1;
            continue;
        }
        let inv_b = inv_mod_u64_q(b_disc, q)?;
        ops.finv += 1;
        let coef = ((u128::from(d64) * u128::from(inv_b)) % q128) as u64;
        ops.fmul += 1;
        let t = c.clone();
        if c.len() < b.len() + shift {
            c.resize(b.len() + shift, 0);
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj != 0 {
                let prod = ((u128::from(coef) * u128::from(bj)) % q128) as u64;
                ops.fmul += 1;
                c[j + shift] = if c[j + shift] >= prod {
                    c[j + shift] - prod
                } else {
                    q + c[j + shift] - prod
                };
                ops.fadd += 1;
            }
        }
        if 2 * l <= i {
            l = i + 1 - l;
            b = t;
            b_disc = d64;
            shift = 1;
        } else {
            shift += 1;
        }
    }
    while c.len() > 1 && *c.last().unwrap() == 0 {
        c.pop();
    }
    Some(c)
}

#[inline]
fn inv_mod_u64_q(a: u64, q: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(q);
    let mut new_r: i128 = i128::from(a % q);
    while new_r != 0 {
        let quo = r / new_r;
        let tmp_t = t - quo * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - quo * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    Some(if t < 0 {
        (t + i128::from(q)) as u64
    } else {
        t as u64
    })
}

/// Select `n` linearly independent row indices from `rows` mod 61-bit prime `q`,
/// starting with a deterministic Fisher-Yates permutation so repeated calls yield
/// distinct full-rank square submatrices `A_1, A_2, A_3`.
fn select_nonsingular_row_subset(
    rows: &[IntRow],
    n: usize,
    q: u64,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<Vec<usize>> {
    if rows.len() < n {
        return None;
    }
    let q128 = u128::from(q);
    let mut order: Vec<usize> = (0..rows.len()).collect();
    let mut rng = Prng::new(seed);
    for i in (1..order.len()).rev() {
        let j = (rng.next_u64() as usize) % (i + 1);
        order.swap(i, j);
    }

    // Incremental sparse-ish Gaussian basis mod q to pick n linearly independent rows
    let mut basis: Vec<Option<Vec<u64>>> = vec![None; n];
    let mut chosen = Vec::with_capacity(n);

    for &ri in &order {
        let mut vec_r = vec![0u64; n];
        for &(c, v) in &rows[ri] {
            let m = if v >= 0 {
                (v as u64) % q
            } else {
                let rem = v.unsigned_abs() % q;
                if rem == 0 {
                    0
                } else {
                    q - rem
                }
            };
            vec_r[c] = ((u128::from(vec_r[c]) + u128::from(m)) % q128) as u64;
        }
        let mut piv_col = None;
        for col in 0..n {
            let val = vec_r[col];
            if val == 0 {
                continue;
            }
            if let Some(ref brow) = basis[col] {
                for c in col..n {
                    let bv = brow[c];
                    if bv != 0 {
                        let sub = ((u128::from(val) * u128::from(bv)) % q128) as u64;
                        vec_r[c] = if vec_r[c] >= sub {
                            vec_r[c] - sub
                        } else {
                            q + vec_r[c] - sub
                        };
                        ops.fmul += 1;
                        ops.fadd += 1;
                    }
                }
            } else {
                piv_col = Some(col);
                break;
            }
        }
        if let Some(pc) = piv_col {
            let inv = inv_mod_u64_q(vec_r[pc], q)?;
            ops.finv += 1;
            for v in vec_r.iter_mut().skip(pc) {
                if *v != 0 {
                    *v = ((u128::from(*v) * u128::from(inv)) % q128) as u64;
                    ops.fmul += 1;
                }
            }
            basis[pc] = Some(vec_r);
            chosen.push(ri);
            if chosen.len() == n {
                return Some(chosen);
            }
        }
    }
    None
}

/// Generate a deterministic stream of distinct 61-bit CRT primes starting below `2^61`.
fn generate_crt_primes(count: usize) -> Vec<u64> {
    let mut primes = Vec::with_capacity(count);
    let mut cand = (1u64 << 61) - 1;
    while primes.len() < count {
        if is_prime_u64(cand) {
            primes.push(cand);
        }
        cand -= 2;
    }
    primes
}

/// Verify exact integer identity `A^T z == den * rhs_int` over `BigInt`.
fn verify_exact_int_transpose(
    a_rows: &[IntRow],
    n: usize,
    z: &[BigInt],
    den: &BigNat,
    rhs_int: &[i64],
) -> bool {
    let mut lhs = vec![BigInt::zero(); n];
    for (ri, row) in a_rows.iter().enumerate() {
        if z[ri].is_zero() {
            continue;
        }
        for &(c, coeff) in row {
            lhs[c] = lhs[c].add(&z[ri].mul_i64(coeff));
        }
    }
    for c in 0..n {
        let target = BigInt::from_i64(rhs_int[c]).mul_bignat(den);
        if lhs[c] != target {
            return false;
        }
    }
    true
}

/// Receipt returned by Order-Free Multi-Prime CRT Sparse Wiedemann.
#[derive(Clone, Debug)]
pub struct OrderFreeCrtResult {
    pub recovered_order: U256,
    pub crt_primes_used_total: usize,
    pub submatrices_solved: usize,
    pub raw_denominators_bits: Vec<usize>,
    pub d_hat: U256,
}

/// R2-L4 Order-Free HECDLP via Multi-Prime CRT Sparse Wiedemann + Wang Rational
/// Reconstruction (requires ZERO `#J(C_8)` or subgroup order `r` as input!).
///
/// Given:
/// - `sys`: exact-integer contracted active relation matrix `M` (`rows_int`, `m >= n + 2`),
/// - `v1_active`: active-coordinate decomposition of `[a1] D_1` (`a1 >= 1`),
/// - `v2_active`: active-coordinate decomposition of `[a2] D_1 + [b2] D_2` (`b2 != 0`),
/// - `annihilates_d1`: group-law oracle checking `[k] D_1 == O`,
/// - `verify_dlog`: group-law oracle checking `[d_hat] D_1 == D_2`.
///
/// Recovers the exact unknown order `r = ord(D_1)` from the GCD of exact rational
/// denominators `D_s^*` of `A_s^{-T} v1` across independent full-rank square submatrices
/// `A_s` of `M`, then recovers `d_hat (mod r)` and certifies `[d_hat] D_1 == D_2`.
/// Pure-IC order discovery from an exact integer relation matrix `sys` and a target
/// vector `v1_active` representing `[a1] D_1`: solves `A_s^T y = v1` over `Q` via
/// Multi-Prime CRT Sparse Wiedemann + Wang Rational Reconstruction across up to 3
/// independent non-singular square submatrices `A_s`, takes `gcd(a1 * D_s^*)`, and
/// strips extraneous factors using `annihilates_d1` to return exact `ord(D_1)`.
pub fn recover_order_via_crt(
    sys: &ContractedSystem,
    v1_active: &[i64],
    a1: u64,
    seed: u64,
    op_charge: &Fp,
    annihilates_d1: &mut impl FnMut(U256) -> bool,
) -> Option<(U256, usize, usize, Vec<usize>)> {
    let n = sys.active_cols.len();
    if n == 0 || sys.rows_int.len() < n {
        return None;
    }
    let crt_primes = generate_crt_primes(40);
    let mut ops = OpCounter::default();
    let mut denoms: Vec<BigNat> = Vec::new();
    let mut total_primes_used = 0usize;

    let target_subs = if sys.rows_int.len() >= n + 3 { 3 } else { 2 };
    for s_idx in 0..target_subs {
        let Some(row_idxs) = select_nonsingular_row_subset(
            &sys.rows_int,
            n,
            crt_primes[0],
            seed.wrapping_add((s_idx as u64).wrapping_mul(0x9E37_79B9)),
            &mut ops,
        ) else {
            continue;
        };
        let a_sub: Vec<IntRow> = row_idxs
            .iter()
            .map(|&ri| sys.rows_int[ri].clone())
            .collect();

        let mut acc = vec![BigNat::zero(); n];
        let mut prod = BigNat::one();
        let mut found_den: Option<BigNat> = None;
        let mut sub_primes = 0usize;

        for (p_idx, &q) in crt_primes.iter().enumerate() {
            let rhs_q: Vec<u64> = v1_active
                .iter()
                .map(|&v| {
                    if v >= 0 {
                        (v as u64) % q
                    } else {
                        let rem = v.unsigned_abs() % q;
                        if rem == 0 {
                            0
                        } else {
                            q - rem
                        }
                    }
                })
                .collect();
            let Some(y_q) = sparse_wiedemann_transpose_u64(
                &a_sub,
                n,
                &rhs_q,
                q,
                seed ^ ((s_idx as u64) << 16) ^ (p_idx as u64),
                &mut ops,
            ) else {
                continue;
            };
            total_primes_used += 1;
            sub_primes += 1;

            if prod.is_one() {
                for j in 0..n {
                    acc[j] = BigNat::from_u64(y_q[j]);
                }
                prod = BigNat::from_u64(q);
            } else {
                let mut next_prod = BigNat::zero();
                for j in 0..n {
                    let (na, np) = crt_step_u64(&acc[j], &prod, y_q[j], q);
                    acc[j] = na;
                    next_prod = np;
                }
                prod = next_prod;
            }

            if sub_primes >= 2 {
                let mut fracs: Vec<(BigInt, BigNat)> = Vec::with_capacity(n);
                let mut all_ok = true;
                for acc_j in acc.iter().take(n) {
                    if let Some(f) = wang_rational_reconstruct(acc_j, &prod) {
                        fracs.push(f);
                    } else {
                        all_ok = false;
                        break;
                    }
                }
                if all_ok {
                    let mut common_den = BigNat::one();
                    for (_, d) in &fracs {
                        common_den = BigNat::lcm(&common_den, d);
                    }
                    let z_vec: Vec<BigInt> = fracs
                        .iter()
                        .map(|(num, d)| {
                            let mult = common_den.div_rem(d).0;
                            num.mul_bignat(&mult)
                        })
                        .collect();
                    if verify_exact_int_transpose(&a_sub, n, &z_vec, &common_den, v1_active) {
                        found_den = Some(common_den);
                        break;
                    }
                }
            }
        }
        if let Some(d_star) = found_den {
            denoms.push(d_star.mul_u64(a1));
        }
    }
    op_charge.charge(ops);

    if denoms.is_empty() {
        return None;
    }
    let raw_denominators_bits: Vec<usize> = denoms.iter().map(BigNat::bits).collect();

    let mut m_ord = denoms[0].clone();
    for d in denoms.iter().skip(1) {
        m_ord = BigNat::gcd(m_ord, d.clone());
    }
    let mut ord_u256 = m_ord.to_u256_checked()?;
    if ord_u256 <= U256::ONE || !annihilates_d1(ord_u256) {
        return None;
    }

    let factors = factor_u256(ord_u256);
    for (q, mult) in factors {
        for _ in 0..mult {
            let cand = ord_u256.div_rem(q).0;
            if cand > U256::ONE && annihilates_d1(cand) {
                ord_u256 = cand;
            } else {
                break;
            }
        }
    }
    Some((
        ord_u256,
        total_primes_used,
        denoms.len(),
        raw_denominators_bits,
    ))
}

#[allow(clippy::too_many_arguments)]
pub fn solve_order_free_crt_wiedemann(
    sys: &ContractedSystem,
    v1_active: &[i64],
    a1: u64,
    v2_active: &[i64],
    a2: u64,
    b2: u64,
    seed: u64,
    op_charge: &Fp,
    annihilates_d1: &mut impl FnMut(U256) -> bool,
    verify_dlog: &mut impl FnMut(U256) -> bool,
) -> Option<OrderFreeCrtResult> {
    let n = sys.active_cols.len();
    let (r, total_primes_used, submatrices_solved, raw_denominators_bits) =
        recover_order_via_crt(sys, v1_active, a1, seed, op_charge, annihilates_d1)?;

    // Now reduce active integer matrix mod recovered exact prime order `r` and run U256 Sparse Wiedemann!
    let rows_mod: Vec<ModRow> = sys
        .rows_int
        .iter()
        .map(|row| {
            row.iter()
                .filter_map(|&(c, v)| {
                    let mv = U256::from_i64_mod(v, r);
                    if mv.is_zero() {
                        None
                    } else {
                        Some((c, mv))
                    }
                })
                .collect()
        })
        .collect();

    let x_vec = solve_right_nullvector_u256(&rows_mod, n, r, seed ^ 0x04DE_4F4E, op_charge)?;
    let mut s1 = U256::ZERO;
    let mut s2 = U256::ZERO;
    for i in 0..n {
        if v1_active[i] != 0 {
            s1 = s1.add_mod(U256::from_i64_mod(v1_active[i], r).mul_mod(x_vec[i], r), r);
        }
        if v2_active[i] != 0 {
            s2 = s2.add_mod(U256::from_i64_mod(v2_active[i], r).mul_mod(x_vec[i], r), r);
        }
    }
    let inv_a1 = U256::from_u64(a1).inv_mod(r)?;
    let l1 = s1.mul_mod(inv_a1, r);
    let inv_l1 = l1.inv_mod(r)?;
    let num = s2.sub_mod(U256::from_u64(a2).mul_mod(l1, r), r);
    let inv_b2 = U256::from_u64(b2).inv_mod(r)?;
    let l2 = num.mul_mod(inv_b2, r);
    let d_hat = l2.mul_mod(inv_l1, r);

    if verify_dlog(d_hat) {
        Some(OrderFreeCrtResult {
            recovered_order: r,
            crt_primes_used_total: total_primes_used,
            submatrices_solved,
            raw_denominators_bits,
            d_hat,
        })
    } else {
        None
    }
}

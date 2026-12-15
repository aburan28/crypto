//! Unified Sparse Linear Algebra Engine for Pure Index Calculus (`g = 2..=9`):
//! 1. Unimodular `+-1` Markowitz `Z`-SGE + exact reverse back-substitution.
//! 2. Modular Markowitz SGE over `Z/rZ` + exact modular reverse back-substitution.
//! 3. Sign-Split `+-1` Zero-Mul CSR `U256` Delayed-Reduction Block Wiedemann (`b = 8` for
//!    `N_core >= 64` or forced, adaptive `b = 4` for `N_core < 64`, `0` dense fallback!).
//! 4. Order-Free (`r = None`) CRT Order Discovery via 61-bit sparse Wiedemann transpose + Wang.

use std::collections::{HashMap, HashSet};

use crate::bigint::{
    crt_step_u64, factor_u256, is_prime_u64, wang_rational_reconstruct, BigInt, BigNat, Prng, U256,
};
use crate::field::{Fp, OpCounter};

pub type IntRow = Vec<(usize, i64)>;
pub type ModRow = Vec<(usize, U256)>;

pub fn normalize_int_row(row: &IntRow) -> IntRow {
    let mut tmp = row.clone();
    tmp.sort_unstable_by_key(|&(c, _)| c);
    let mut out: IntRow = Vec::with_capacity(tmp.len());
    for (c, v) in tmp {
        if v == 0 {
            continue;
        }
        if let Some(last) = out.last_mut() {
            if last.0 == c {
                last.1 += v;
                continue;
            }
        }
        out.push((c, v));
    }
    out.retain(|&(_, v)| v != 0);
    if out.is_empty() {
        return out;
    }
    let mut g = 0u64;
    for &(_, v) in &out {
        g = gcd_u64(g, v.unsigned_abs());
        if g == 1 {
            break;
        }
    }
    if g > 1 {
        let gi = g as i64;
        for (_, v) in &mut out {
            *v /= gi;
        }
    }
    if out[0].1 < 0 {
        for (_, v) in &mut out {
            *v = -*v;
        }
    }
    out
}

fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

#[derive(Clone, Debug, Default)]
pub struct MarkowitzSgeStats {
    pub raw_rows: usize,
    pub dedup_rows: usize,
    pub cols_after_2core: usize,
    pub rows_after_2core: usize,
    pub nnz_after_2core: usize,
    pub pivots_eliminated: usize,
    pub cols_after_sge: usize,
    pub rows_after_sge: usize,
    pub nnz_after_sge: usize,
    pub shrink_ratio_pct: f64,
}

#[derive(Clone, Debug)]
pub struct SgeCompressedSystem {
    pub stats: MarkowitzSgeStats,
    pub active_cols: Vec<usize>,
    pub global_to_active: HashMap<usize, usize>,
    pub rows_int: Vec<IntRow>,
    pub rows_mod: Vec<ModRow>,
    pub unimodular_pivots: Vec<(usize, i64, IntRow)>,
    pub recoverable_cols: HashSet<usize>,
}

fn add_scaled_int_row(target: &IntRow, piv: &IntRow, scale: i64) -> Option<IntRow> {
    const MAX_ABS: i64 = 64;
    let mut map: HashMap<usize, i64> = HashMap::with_capacity(target.len() + piv.len());
    for &(c, v) in target {
        *map.entry(c).or_insert(0) += v;
    }
    for &(c, v) in piv {
        let prod = v.checked_mul(scale)?;
        let e = map.entry(c).or_insert(0);
        *e = e.checked_add(prod)?;
    }
    let mut out: IntRow = map.into_iter().filter(|&(_, v)| v != 0).collect();
    out.sort_unstable_by_key(|&(c, _)| c);
    for &(_, v) in &out {
        if v.abs() > MAX_ABS {
            return None;
        }
    }
    Some(out)
}

#[allow(clippy::too_many_arguments)]
pub fn unimodular_markowitz_sge(
    raw_rows: &[IntRow],
    fb_cols: usize,
    total_cols: usize,
    max_col_deg: usize,
    max_fill: usize,
    min_core_cols: usize,
    r_opt: Option<U256>,
    k: &Fp,
) -> SgeCompressedSystem {
    let mut seen_rows: HashSet<IntRow> = HashSet::with_capacity(raw_rows.len());
    let mut rows: Vec<IntRow> = Vec::with_capacity(raw_rows.len());
    for r in raw_rows {
        let nr = normalize_int_row(r);
        if !nr.is_empty() && seen_rows.insert(nr.clone()) {
            rows.push(nr);
        }
    }
    let dedup_rows = rows.len();

    let mut row_alive = vec![true; rows.len()];
    loop {
        let mut col_deg = vec![0usize; total_cols];
        for (ri, row) in rows.iter().enumerate() {
            if !row_alive[ri] {
                continue;
            }
            for &(c, _) in row {
                col_deg[c] += 1;
            }
        }
        let mut changed = false;
        for (ri, row) in rows.iter().enumerate() {
            if !row_alive[ri] {
                continue;
            }
            if row.iter().any(|&(c, _)| c >= fb_cols && col_deg[c] <= 1) {
                row_alive[ri] = false;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }

    let mut cur_rows: Vec<IntRow> = rows
        .into_iter()
        .enumerate()
        .filter(|&(ri, _)| row_alive[ri])
        .map(|(_, r)| r)
        .collect();

    let mut recoverable_cols: HashSet<usize> = HashSet::new();
    let mut nnz_after_2core = 0usize;
    for row in &cur_rows {
        nnz_after_2core += row.len();
        for &(c, _) in row {
            recoverable_cols.insert(c);
        }
    }
    let cols_after_2core = recoverable_cols.len();
    let rows_after_2core = cur_rows.len();

    let mut alive_row = vec![true; cur_rows.len()];
    let mut eliminated_col = vec![false; total_cols];
    let mut skipped_col = vec![false; total_cols];
    let mut active_col_count = cols_after_2core;
    let mut active_row_count = rows_after_2core;
    let mut unimodular_pivots: Vec<(usize, i64, IntRow)> = Vec::new();
    let mut sge_fadds = 0u64;

    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); total_cols];
    for (ri, row) in cur_rows.iter().enumerate() {
        for &(c, _) in row {
            col_rows[c].push(ri);
        }
    }

    let target_min_cols = min_core_cols.max(8);

    loop {
        if active_col_count <= target_min_cols || active_row_count <= active_col_count + 2 {
            break;
        }
        let mut live_col_deg = vec![0usize; total_cols];
        for (ri, row) in cur_rows.iter().enumerate() {
            if !alive_row[ri] {
                continue;
            }
            for &(c, v) in row {
                if v != 0 {
                    live_col_deg[c] += 1;
                }
            }
        }

        let mut best: Option<(usize, usize, i64, usize)> = None;
        for c in 0..total_cols {
            if eliminated_col[c]
                || skipped_col[c]
                || live_col_deg[c] < 2
                || live_col_deg[c] > max_col_deg
            {
                continue;
            }
            let c_deg = live_col_deg[c];
            let mut best_piv_in_col: Option<(usize, i64, usize)> = None;
            for &ri in &col_rows[c] {
                if !alive_row[ri] {
                    continue;
                }
                if let Some(&(_, coeff)) = cur_rows[ri].iter().find(|&&(col, _)| col == c) {
                    if coeff.abs() == 1 {
                        let safe = cur_rows[ri]
                            .iter()
                            .all(|&(oc, ov)| oc == c || ov == 0 || live_col_deg[oc] >= 2);
                        if safe {
                            let rlen = cur_rows[ri].len();
                            if best_piv_in_col.is_none_or(|(_, _, bl)| rlen < bl) {
                                best_piv_in_col = Some((ri, coeff, rlen));
                            }
                        }
                    }
                }
            }
            let Some((piv_ri, piv_sgn, piv_len)) = best_piv_in_col else {
                continue;
            };
            let markowitz = (c_deg - 1) * piv_len.saturating_sub(1);
            let max_allowed = if c >= fb_cols {
                max_fill * 12
            } else {
                max_fill * 8
            };
            if markowitz > max_allowed {
                continue;
            }
            let priority = markowitz * 4 + if c < fb_cols { 2 } else { 0 };
            if best.is_none_or(|(_, _, _, bs)| priority < bs) {
                best = Some((c, piv_ri, piv_sgn, priority));
            }
        }

        let Some((col, piv_ri, piv_sgn, _)) = best else {
            break;
        };

        let piv_full = cur_rows[piv_ri].clone();
        let other_terms: IntRow = piv_full
            .iter()
            .copied()
            .filter(|&(c, _)| c != col)
            .collect();

        let mut updates: Vec<(usize, IntRow)> = Vec::new();
        let mut ok = true;
        let mut net_fill = 0isize;
        let mut incident: Vec<usize> = col_rows[col]
            .iter()
            .copied()
            .filter(|&ri| alive_row[ri] && ri != piv_ri)
            .collect();
        incident.sort_unstable();
        incident.dedup();

        for ri in incident {
            let Some(&(_, c_val)) = cur_rows[ri].iter().find(|&&(cc, _)| cc == col) else {
                continue;
            };
            if c_val == 0 {
                continue;
            }
            let scale = -c_val * piv_sgn;
            let Some(new_row) = add_scaled_int_row(&cur_rows[ri], &piv_full, scale) else {
                ok = false;
                break;
            };
            net_fill += (new_row.len() as isize) - (cur_rows[ri].len() as isize);
            sge_fadds += (cur_rows[ri].len() + piv_full.len()) as u64;
            updates.push((ri, new_row));
        }

        if !ok || (updates.len() > 1 && net_fill > (max_fill as isize) * 6) {
            skipped_col[col] = true;
            continue;
        }

        alive_row[piv_ri] = false;
        active_row_count = active_row_count.saturating_sub(1);
        eliminated_col[col] = true;
        active_col_count = active_col_count.saturating_sub(1);
        unimodular_pivots.push((col, piv_sgn, other_terms));

        for (ri, new_row) in updates {
            if new_row.is_empty() {
                alive_row[ri] = false;
                active_row_count = active_row_count.saturating_sub(1);
            } else {
                for &(nc, _) in &new_row {
                    col_rows[nc].push(ri);
                }
                cur_rows[ri] = new_row;
            }
        }
    }

    k.charge(OpCounter {
        fmul: 0,
        fsqr: 0,
        fadd: sge_fadds,
        finv: 0,
    });

    let mut final_rows_int: Vec<IntRow> = Vec::new();
    let mut seen_core: HashSet<IntRow> = HashSet::new();
    let mut active_set: HashSet<usize> = HashSet::new();
    for (ri, row) in cur_rows.into_iter().enumerate() {
        if !alive_row[ri] || row.is_empty() {
            continue;
        }
        let nr = normalize_int_row(&row);
        if !nr.is_empty() && seen_core.insert(nr.clone()) {
            for &(c, _) in &nr {
                active_set.insert(c);
            }
            final_rows_int.push(nr);
        }
    }

    let mut active_cols: Vec<usize> = active_set.into_iter().collect();
    active_cols.sort_unstable();
    let mut global_to_active: HashMap<usize, usize> = HashMap::with_capacity(active_cols.len());
    for (idx, &gc) in active_cols.iter().enumerate() {
        global_to_active.insert(gc, idx);
    }

    let mut rows_int_reidx: Vec<IntRow> = Vec::with_capacity(final_rows_int.len());
    let mut rows_mod_reidx: Vec<ModRow> = Vec::new();
    let mut nnz_after_sge = 0usize;

    for row in &final_rows_int {
        nnz_after_sge += row.len();
        let re_int: IntRow = row
            .iter()
            .map(|&(gc, v)| (global_to_active[&gc], v))
            .collect();
        if let Some(r) = r_opt {
            let re_mod: ModRow = re_int
                .iter()
                .map(|&(ac, v)| (ac, U256::from_i64_mod(v, r)))
                .filter(|&(_, v)| !v.is_zero())
                .collect();
            if !re_mod.is_empty() {
                rows_mod_reidx.push(re_mod);
            }
        }
        rows_int_reidx.push(re_int);
    }

    let cols_after_sge = active_cols.len();
    let rows_after_sge = rows_int_reidx.len();
    let shrink_ratio_pct = if cols_after_2core > 0 {
        100.0 * (1.0 - (cols_after_sge as f64) / (cols_after_2core as f64))
    } else {
        0.0
    };

    SgeCompressedSystem {
        stats: MarkowitzSgeStats {
            raw_rows: raw_rows.len(),
            dedup_rows,
            cols_after_2core,
            rows_after_2core,
            nnz_after_2core,
            pivots_eliminated: unimodular_pivots.len(),
            cols_after_sge,
            rows_after_sge,
            nnz_after_sge,
            shrink_ratio_pct,
        },
        active_cols,
        global_to_active,
        rows_int: rows_int_reidx,
        rows_mod: rows_mod_reidx,
        unimodular_pivots,
        recoverable_cols,
    }
}

pub fn backsubstitute_sge_logs(
    sge: &SgeCompressedSystem,
    core_nullvec: &[U256],
    r: U256,
    k: &Fp,
) -> HashMap<usize, U256> {
    let mut logs: HashMap<usize, U256> =
        HashMap::with_capacity(core_nullvec.len() + sge.unimodular_pivots.len());
    for (&gc, &val) in sge.active_cols.iter().zip(core_nullvec.iter()) {
        logs.insert(gc, val);
    }

    let mut fadds = 0u64;
    let mut fmuls = 0u64;
    for (col, piv_sgn, other_terms) in sge.unimodular_pivots.iter().rev() {
        let mut acc = U256::ZERO;
        let mut all_known = true;
        for &(oc, coeff) in other_terms {
            let Some(&ov) = logs.get(&oc) else {
                all_known = false;
                break;
            };
            if coeff == 1 {
                acc = acc.add_mod(ov, r);
                fadds += 1;
            } else if coeff == -1 {
                acc = acc.sub_mod(ov, r);
                fadds += 1;
            } else if coeff == 2 {
                acc = acc.add_mod(ov, r).add_mod(ov, r);
                fadds += 2;
            } else if coeff == -2 {
                acc = acc.sub_mod(ov, r).sub_mod(ov, r);
                fadds += 2;
            } else {
                let c_mod = U256::from_i64_mod(coeff, r);
                acc = acc.add_mod(c_mod.mul_mod(ov, r), r);
                fmuls += 1;
                fadds += 1;
            }
        }
        if !all_known {
            continue;
        }
        let val = if *piv_sgn > 0 { acc.neg_mod(r) } else { acc };
        logs.insert(*col, val);
    }

    k.charge(OpCounter {
        fmul: fmuls,
        fsqr: 0,
        fadd: fadds,
        finv: 0,
    });
    logs
}

pub fn project_target_to_sge_core(
    sge: &SgeCompressedSystem,
    global_terms: &[(usize, i64)],
) -> Option<Vec<i64>> {
    let mut map: HashMap<usize, i64> = HashMap::new();
    for &(c, v) in global_terms {
        if v != 0 {
            *map.entry(c).or_insert(0) += v;
        }
    }
    for (col, piv_sgn, other_terms) in &sge.unimodular_pivots {
        if let Some(val) = map.remove(col) {
            if val == 0 {
                continue;
            }
            let scale = -val.checked_mul(*piv_sgn)?;
            for &(oc, coeff) in other_terms {
                let prod = scale.checked_mul(coeff)?;
                let e = map.entry(oc).or_insert(0);
                *e = e.checked_add(prod)?;
            }
        }
    }
    let mut out = vec![0i64; sge.active_cols.len()];
    for (gc, v) in map {
        if v == 0 {
            continue;
        }
        let &ac = sge.global_to_active.get(&gc)?;
        out[ac] = v;
    }
    Some(out)
}

#[derive(Clone, Debug)]
pub struct ModularSgeSystem {
    pub stats: MarkowitzSgeStats,
    pub active_cols: Vec<usize>,
    pub global_to_active: HashMap<usize, usize>,
    pub rows_mod: Vec<ModRow>,
    pub mod_pivots: Vec<(usize, ModRow)>,
    pub recoverable_cols: HashSet<usize>,
}

#[allow(clippy::too_many_arguments)]
pub fn modular_markowitz_sge(
    raw_rows: &[IntRow],
    fb_cols: usize,
    total_cols: usize,
    max_col_deg: usize,
    max_fill: usize,
    min_core_cols: usize,
    r: U256,
    k: &Fp,
) -> ModularSgeSystem {
    let pre = unimodular_markowitz_sge(raw_rows, fb_cols, total_cols, 0, 0, total_cols, Some(r), k);
    let mut cur_rows: Vec<ModRow> = pre
        .rows_int
        .iter()
        .map(|row| {
            let mut mr: ModRow = row
                .iter()
                .map(|&(ac, v)| (pre.active_cols[ac], U256::from_i64_mod(v, r)))
                .filter(|&(_, v)| !v.is_zero())
                .collect();
            mr.sort_unstable_by_key(|&(c, _)| c);
            mr
        })
        .filter(|mr| !mr.is_empty())
        .collect();

    let mut recoverable_cols: HashSet<usize> = HashSet::new();
    let mut nnz_after_2core = 0usize;
    for row in &cur_rows {
        nnz_after_2core += row.len();
        for &(c, _) in row {
            recoverable_cols.insert(c);
        }
    }
    let cols_after_2core = recoverable_cols.len();
    let rows_after_2core = cur_rows.len();

    let mut alive_row = vec![true; cur_rows.len()];
    let mut eliminated_col = vec![false; total_cols];
    let mut skipped_col = vec![false; total_cols];
    let mut active_col_count = cols_after_2core;
    let mut active_row_count = rows_after_2core;
    let mut mod_pivots: Vec<(usize, ModRow)> = Vec::new();
    let mut fmuls = 0u64;
    let mut fadds = 0u64;
    let mut finvs = 0u64;

    let mut col_rows: Vec<Vec<usize>> = vec![Vec::new(); total_cols];
    for (ri, row) in cur_rows.iter().enumerate() {
        for &(c, _) in row {
            col_rows[c].push(ri);
        }
    }
    let target_min_cols = min_core_cols.max(8);

    loop {
        if active_col_count <= target_min_cols || active_row_count <= active_col_count + 2 {
            break;
        }
        let mut live_col_deg = vec![0usize; total_cols];
        for (ri, row) in cur_rows.iter().enumerate() {
            if !alive_row[ri] {
                continue;
            }
            for &(c, v) in row {
                if !v.is_zero() {
                    live_col_deg[c] += 1;
                }
            }
        }

        let mut best: Option<(usize, usize, U256, usize)> = None;
        for c in 0..total_cols {
            if eliminated_col[c]
                || skipped_col[c]
                || live_col_deg[c] < 2
                || live_col_deg[c] > max_col_deg
            {
                continue;
            }
            let c_deg = live_col_deg[c];
            let mut best_piv: Option<(usize, U256, usize)> = None;
            for &ri in &col_rows[c] {
                if !alive_row[ri] {
                    continue;
                }
                if let Some(&(_, coeff)) = cur_rows[ri].iter().find(|&&(col, _)| col == c) {
                    if !coeff.is_zero() {
                        let safe = cur_rows[ri]
                            .iter()
                            .all(|&(oc, ov)| oc == c || ov.is_zero() || live_col_deg[oc] >= 2);
                        if safe {
                            let rlen = cur_rows[ri].len();
                            if best_piv.is_none_or(|(_, _, bl)| rlen < bl) {
                                best_piv = Some((ri, coeff, rlen));
                            }
                        }
                    }
                }
            }
            let Some((piv_ri, piv_val, piv_len)) = best_piv else {
                continue;
            };
            let markowitz = (c_deg - 1) * piv_len.saturating_sub(1);
            if markowitz > max_fill * 10 {
                continue;
            }
            let priority = markowitz * 4 + if c < fb_cols { 2 } else { 0 };
            if best.is_none_or(|(_, _, _, bs)| priority < bs) {
                best = Some((c, piv_ri, piv_val, priority));
            }
        }

        let Some((col, piv_ri, piv_val, _)) = best else {
            break;
        };
        let Some(inv_piv) = piv_val.inv_mod(r) else {
            skipped_col[col] = true;
            continue;
        };
        finvs += 1;

        let mut other_monic: ModRow = Vec::with_capacity(cur_rows[piv_ri].len());
        for &(c, v) in &cur_rows[piv_ri] {
            if c != col && !v.is_zero() {
                other_monic.push((c, v.mul_mod(inv_piv, r)));
                fmuls += 1;
            }
        }

        let mut incident: Vec<usize> = col_rows[col]
            .iter()
            .copied()
            .filter(|&ri| alive_row[ri] && ri != piv_ri)
            .collect();
        incident.sort_unstable();
        incident.dedup();

        let mut updates: Vec<(usize, ModRow)> = Vec::new();
        let mut net_fill = 0isize;
        for ri in incident {
            let Some(&(_, c_val)) = cur_rows[ri].iter().find(|&&(cc, _)| cc == col) else {
                continue;
            };
            if c_val.is_zero() {
                continue;
            }
            let mut map: HashMap<usize, U256> =
                HashMap::with_capacity(cur_rows[ri].len() + other_monic.len());
            for &(cc, vv) in &cur_rows[ri] {
                if cc != col && !vv.is_zero() {
                    map.insert(cc, vv);
                }
            }
            for &(cc, pv) in &other_monic {
                let sub = c_val.mul_mod(pv, r);
                fmuls += 1;
                let e = map.entry(cc).or_insert(U256::ZERO);
                *e = e.sub_mod(sub, r);
                fadds += 1;
            }
            let mut new_row: ModRow = map.into_iter().filter(|&(_, v)| !v.is_zero()).collect();
            new_row.sort_unstable_by_key(|&(c, _)| c);
            net_fill += (new_row.len() as isize) - (cur_rows[ri].len() as isize);
            updates.push((ri, new_row));
        }

        if updates.len() > 1 && net_fill > (max_fill as isize) * 6 {
            skipped_col[col] = true;
            continue;
        }

        alive_row[piv_ri] = false;
        active_row_count = active_row_count.saturating_sub(1);
        eliminated_col[col] = true;
        active_col_count = active_col_count.saturating_sub(1);
        mod_pivots.push((col, other_monic));

        for (ri, new_row) in updates {
            if new_row.is_empty() {
                alive_row[ri] = false;
                active_row_count = active_row_count.saturating_sub(1);
            } else {
                for &(nc, _) in &new_row {
                    col_rows[nc].push(ri);
                }
                cur_rows[ri] = new_row;
            }
        }
    }

    k.charge(OpCounter {
        fmul: fmuls,
        fsqr: 0,
        fadd: fadds,
        finv: finvs,
    });

    let mut active_set: HashSet<usize> = HashSet::new();
    let mut final_rows: Vec<ModRow> = Vec::new();
    for (ri, row) in cur_rows.into_iter().enumerate() {
        if !alive_row[ri] || row.is_empty() {
            continue;
        }
        for &(c, _) in &row {
            active_set.insert(c);
        }
        final_rows.push(row);
    }
    let mut active_cols: Vec<usize> = active_set.into_iter().collect();
    active_cols.sort_unstable();
    let mut global_to_active = HashMap::with_capacity(active_cols.len());
    for (idx, &gc) in active_cols.iter().enumerate() {
        global_to_active.insert(gc, idx);
    }

    let mut nnz_after_sge = 0usize;
    let rows_mod: Vec<ModRow> = final_rows
        .into_iter()
        .map(|row| {
            nnz_after_sge += row.len();
            row.into_iter()
                .map(|(gc, v)| (global_to_active[&gc], v))
                .collect()
        })
        .collect();

    let cols_after_sge = active_cols.len();
    let rows_after_sge = rows_mod.len();
    let shrink_ratio_pct = if cols_after_2core > 0 {
        100.0 * (1.0 - (cols_after_sge as f64) / (cols_after_2core as f64))
    } else {
        0.0
    };

    ModularSgeSystem {
        stats: MarkowitzSgeStats {
            raw_rows: raw_rows.len(),
            dedup_rows: pre.stats.dedup_rows,
            cols_after_2core,
            rows_after_2core,
            nnz_after_2core,
            pivots_eliminated: mod_pivots.len(),
            cols_after_sge,
            rows_after_sge,
            nnz_after_sge,
            shrink_ratio_pct,
        },
        active_cols,
        global_to_active,
        rows_mod,
        mod_pivots,
        recoverable_cols,
    }
}

pub fn backsubstitute_mod_sge_logs(
    sge: &ModularSgeSystem,
    core_nullvec: &[U256],
    r: U256,
    k: &Fp,
) -> HashMap<usize, U256> {
    let mut logs: HashMap<usize, U256> =
        HashMap::with_capacity(core_nullvec.len() + sge.mod_pivots.len());
    for (&gc, &val) in sge.active_cols.iter().zip(core_nullvec.iter()) {
        logs.insert(gc, val);
    }
    let mut fmuls = 0u64;
    let mut fadds = 0u64;
    for (col, other_monic) in sge.mod_pivots.iter().rev() {
        let mut acc = U256::ZERO;
        let mut all_known = true;
        for &(oc, coeff) in other_monic {
            let Some(&ov) = logs.get(&oc) else {
                all_known = false;
                break;
            };
            acc = acc.add_mod(coeff.mul_mod(ov, r), r);
            fmuls += 1;
            fadds += 1;
        }
        if all_known {
            logs.insert(*col, acc.neg_mod(r));
        }
    }
    k.charge(OpCounter {
        fmul: fmuls,
        fsqr: 0,
        fadd: fadds,
        finv: 0,
    });
    logs
}

#[derive(Clone, Copy, Default)]
struct U320([u64; 5]);

impl U320 {
    #[inline]
    fn add_u256(&mut self, x: U256) {
        let mut carry = 0u128;
        for i in 0..4 {
            let s = (self.0[i] as u128) + (x.0[i] as u128) + carry;
            self.0[i] = s as u64;
            carry = s >> 64;
        }
        self.0[4] = self.0[4].wrapping_add(carry as u64);
    }

    #[inline]
    fn add_u256_mul_u64(&mut self, x: U256, c: u64) {
        let c128 = c as u128;
        let mut carry = 0u128;
        for i in 0..4 {
            let s = (self.0[i] as u128) + (x.0[i] as u128) * c128 + carry;
            self.0[i] = s as u64;
            carry = s >> 64;
        }
        self.0[4] = self.0[4].wrapping_add(carry as u64);
    }

    #[inline]
    fn is_zero(&self) -> bool {
        (self.0[0] | self.0[1] | self.0[2] | self.0[3] | self.0[4]) == 0
    }

    #[inline]
    fn rem_mod(&self, r: U256) -> U256 {
        if self.is_zero() {
            return U256::ZERO;
        }
        U256::rem_u512(
            [
                self.0[0], self.0[1], self.0[2], self.0[3], self.0[4], 0, 0, 0,
            ],
            r,
        )
    }
}

#[inline]
fn fits_u62(r: U256) -> Option<u128> {
    if r.0[1] == 0 && r.0[2] == 0 && r.0[3] == 0 && r.0[0] < (1u64 << 62) {
        Some(r.0[0] as u128)
    } else {
        None
    }
}

#[derive(Clone, Debug)]
pub struct SignSplitCsr {
    pub nrows: usize,
    pub ncols: usize,
    pub pos_ptr: Vec<usize>,
    pub pos_cols: Vec<usize>,
    pub neg_ptr: Vec<usize>,
    pub neg_cols: Vec<usize>,
    pub oth_ptr: Vec<usize>,
    pub oth_entries: Vec<(usize, i64)>,
}

impl SignSplitCsr {
    pub fn from_int_rows(rows: &[IntRow], ncols: usize) -> Self {
        let nrows = rows.len();
        let mut pos_ptr = Vec::with_capacity(nrows + 1);
        let mut neg_ptr = Vec::with_capacity(nrows + 1);
        let mut oth_ptr = Vec::with_capacity(nrows + 1);
        let mut pos_cols = Vec::new();
        let mut neg_cols = Vec::new();
        let mut oth_entries = Vec::new();
        pos_ptr.push(0);
        neg_ptr.push(0);
        oth_ptr.push(0);
        for row in rows {
            for &(c, v) in row {
                if v == 1 {
                    pos_cols.push(c);
                } else if v == -1 {
                    neg_cols.push(c);
                } else if v != 0 {
                    oth_entries.push((c, v));
                }
            }
            pos_ptr.push(pos_cols.len());
            neg_ptr.push(neg_cols.len());
            oth_ptr.push(oth_entries.len());
        }
        Self {
            nrows,
            ncols,
            pos_ptr,
            pos_cols,
            neg_ptr,
            neg_cols,
            oth_ptr,
            oth_entries,
        }
    }
}

#[derive(Clone, Debug)]
pub struct DelayedBwReceipt {
    pub nullvec: Vec<U256>,
    pub block_size: usize,
    pub n_cols: usize,
    pub sequence_len: usize,
    pub generator_deg: usize,
    pub sequential_spmv_passes: u64,
    pub delayed_row_reductions: u64,
    pub zero_mul_unit_nonzeros: u64,
    pub total_nonzeros_touched: u64,
    pub dense_fallback_used: bool,
    pub ops: OpCounter,
}

pub fn verify_right_nullvector_int(rows: &[IntRow], w: &[U256], r: U256) -> bool {
    if w.iter().all(|x| x.is_zero()) {
        return false;
    }
    if let Some(r128) = fits_u62(r) {
        for row in rows {
            let mut pos = 0u128;
            let mut neg = 0u128;
            for &(col, coeff) in row {
                let v = w[col].0[0] as u128;
                if v == 0 || coeff == 0 {
                    continue;
                }
                if coeff > 0 {
                    pos += v * (coeff as u128);
                } else {
                    neg += v * ((-coeff) as u128);
                }
            }
            if (pos % r128) != (neg % r128) {
                return false;
            }
        }
        return true;
    }
    for row in rows {
        let mut pos = U320::default();
        let mut neg = U320::default();
        for &(col, coeff) in row {
            if w[col].is_zero() || coeff == 0 {
                continue;
            }
            if coeff > 0 {
                pos.add_u256_mul_u64(w[col], coeff as u64);
            } else {
                neg.add_u256_mul_u64(w[col], (-coeff) as u64);
            }
        }
        if pos.rem_mod(r) != neg.rem_mod(r) {
            return false;
        }
    }
    true
}

pub fn verify_right_nullvector_mod(rows: &[ModRow], w: &[U256], r: U256) -> bool {
    if w.iter().all(|x| x.is_zero()) {
        return false;
    }
    for row in rows {
        let mut acc = U256::ZERO;
        for &(col, coeff) in row {
            if !w[col].is_zero() && !coeff.is_zero() {
                acc = acc.add_mod(coeff.mul_mod(w[col], r), r);
            }
        }
        if !acc.is_zero() {
            return false;
        }
    }
    true
}

#[allow(clippy::too_many_arguments)]
fn apply_csr_delayed_block<const B: usize>(
    csr: &SignSplitCsr,
    extra_weights: &[(usize, usize, U256)],
    v_in: &[[U256; B]],
    r: U256,
    k: &Fp,
    row_reductions: &mut u64,
    unit_nonzeros: &mut u64,
    nonzeros_touched: &mut u64,
) -> Vec<[U256; B]> {
    let m = csr.nrows;
    let n = csr.ncols;
    let mut y = vec![[U256::ZERO; B]; m];
    let mut muls = 0u64;
    let mut adds = 0u64;

    if let Some(r128) = fits_u62(r) {
        for ri in 0..m {
            let mut pos = [0u128; B];
            let mut neg = [0u128; B];
            let ps = &csr.pos_cols[csr.pos_ptr[ri]..csr.pos_ptr[ri + 1]];
            for &col in ps {
                let vc = &v_in[col];
                for lane in 0..B {
                    pos[lane] += vc[lane].0[0] as u128;
                }
            }
            let ns = &csr.neg_cols[csr.neg_ptr[ri]..csr.neg_ptr[ri + 1]];
            for &col in ns {
                let vc = &v_in[col];
                for lane in 0..B {
                    neg[lane] += vc[lane].0[0] as u128;
                }
            }
            let u_cnt = ((ps.len() + ns.len()) * B) as u64;
            *unit_nonzeros += u_cnt;
            *nonzeros_touched += u_cnt;
            adds += u_cnt;

            for &(col, coeff) in &csr.oth_entries[csr.oth_ptr[ri]..csr.oth_ptr[ri + 1]] {
                let vc = &v_in[col];
                *nonzeros_touched += B as u64;
                if coeff == 2 {
                    for lane in 0..B {
                        pos[lane] += (vc[lane].0[0] as u128) << 1;
                    }
                    adds += (2 * B) as u64;
                } else if coeff == -2 {
                    for lane in 0..B {
                        neg[lane] += (vc[lane].0[0] as u128) << 1;
                    }
                    adds += (2 * B) as u64;
                } else if coeff > 0 {
                    let c = coeff as u128;
                    for lane in 0..B {
                        pos[lane] += (vc[lane].0[0] as u128) * c;
                    }
                    muls += B as u64;
                    adds += B as u64;
                } else {
                    let c = (-coeff) as u128;
                    for lane in 0..B {
                        neg[lane] += (vc[lane].0[0] as u128) * c;
                    }
                    muls += B as u64;
                    adds += B as u64;
                }
            }
            for lane in 0..B {
                let p_mod = pos[lane] % r128;
                let n_mod = neg[lane] % r128;
                let diff = if p_mod >= n_mod {
                    p_mod - n_mod
                } else {
                    r128 + p_mod - n_mod
                };
                y[ri][lane] = U256::from_u64(diff as u64);
            }
            *row_reductions += B as u64;
            muls += B as u64;
            adds += B as u64;
        }
    } else {
        for ri in 0..m {
            let mut pos = [U320::default(); B];
            let mut neg = [U320::default(); B];
            let ps = &csr.pos_cols[csr.pos_ptr[ri]..csr.pos_ptr[ri + 1]];
            for &col in ps {
                let vc = &v_in[col];
                for lane in 0..B {
                    pos[lane].add_u256(vc[lane]);
                }
            }
            let ns = &csr.neg_cols[csr.neg_ptr[ri]..csr.neg_ptr[ri + 1]];
            for &col in ns {
                let vc = &v_in[col];
                for lane in 0..B {
                    neg[lane].add_u256(vc[lane]);
                }
            }
            let u_cnt = ((ps.len() + ns.len()) * B) as u64;
            *unit_nonzeros += u_cnt;
            *nonzeros_touched += u_cnt;
            adds += u_cnt;

            for &(col, coeff) in &csr.oth_entries[csr.oth_ptr[ri]..csr.oth_ptr[ri + 1]] {
                let vc = &v_in[col];
                *nonzeros_touched += B as u64;
                if coeff == 2 {
                    for lane in 0..B {
                        pos[lane].add_u256(vc[lane]);
                        pos[lane].add_u256(vc[lane]);
                    }
                    adds += (2 * B) as u64;
                } else if coeff == -2 {
                    for lane in 0..B {
                        neg[lane].add_u256(vc[lane]);
                        neg[lane].add_u256(vc[lane]);
                    }
                    adds += (2 * B) as u64;
                } else if coeff > 0 {
                    let c = coeff as u64;
                    for lane in 0..B {
                        pos[lane].add_u256_mul_u64(vc[lane], c);
                    }
                    muls += B as u64;
                    adds += B as u64;
                } else {
                    let c = (-coeff) as u64;
                    for lane in 0..B {
                        neg[lane].add_u256_mul_u64(vc[lane], c);
                    }
                    muls += B as u64;
                    adds += B as u64;
                }
            }
            for lane in 0..B {
                y[ri][lane] = pos[lane].rem_mod(r).sub_mod(neg[lane].rem_mod(r), r);
            }
            *row_reductions += B as u64;
            muls += B as u64;
            adds += B as u64;
        }
    }

    let mut out = vec![[U256::ZERO; B]; n];
    for (i, slot) in out.iter_mut().enumerate().take(n.min(m)) {
        *slot = y[i];
    }
    for &(dst, src, w) in extra_weights {
        let ys = &y[src];
        for lane in 0..B {
            if !ys[lane].is_zero() {
                out[dst][lane] = out[dst][lane].add_mod(w.mul_mod(ys[lane], r), r);
                muls += 1;
                adds += 1;
            }
        }
    }
    k.charge(OpCounter {
        fmul: muls,
        fsqr: 0,
        fadd: adds,
        finv: 0,
    });
    out
}

#[allow(clippy::too_many_arguments)]
fn apply_csr_delayed_single(
    csr: &SignSplitCsr,
    extra_weights: &[(usize, usize, U256)],
    v_in: &[U256],
    r: U256,
    k: &Fp,
    row_reductions: &mut u64,
    unit_nonzeros: &mut u64,
    nonzeros_touched: &mut u64,
) -> Vec<U256> {
    let m = csr.nrows;
    let n = csr.ncols;
    let mut y = vec![U256::ZERO; m];
    let mut muls = 0u64;
    let mut adds = 0u64;

    if let Some(r128) = fits_u62(r) {
        for ri in 0..m {
            let mut pos = 0u128;
            let mut neg = 0u128;
            let ps = &csr.pos_cols[csr.pos_ptr[ri]..csr.pos_ptr[ri + 1]];
            for &col in ps {
                pos += v_in[col].0[0] as u128;
            }
            let ns = &csr.neg_cols[csr.neg_ptr[ri]..csr.neg_ptr[ri + 1]];
            for &col in ns {
                neg += v_in[col].0[0] as u128;
            }
            let u_cnt = (ps.len() + ns.len()) as u64;
            *unit_nonzeros += u_cnt;
            *nonzeros_touched += u_cnt;
            adds += u_cnt;

            for &(col, coeff) in &csr.oth_entries[csr.oth_ptr[ri]..csr.oth_ptr[ri + 1]] {
                let v = v_in[col].0[0] as u128;
                *nonzeros_touched += 1;
                if coeff == 2 {
                    pos += v << 1;
                    adds += 2;
                } else if coeff == -2 {
                    neg += v << 1;
                    adds += 2;
                } else if coeff > 0 {
                    pos += v * (coeff as u128);
                    muls += 1;
                    adds += 1;
                } else {
                    neg += v * ((-coeff) as u128);
                    muls += 1;
                    adds += 1;
                }
            }
            let p_mod = pos % r128;
            let n_mod = neg % r128;
            let diff = if p_mod >= n_mod {
                p_mod - n_mod
            } else {
                r128 + p_mod - n_mod
            };
            y[ri] = U256::from_u64(diff as u64);
            *row_reductions += 1;
            muls += 1;
            adds += 1;
        }
    } else {
        for ri in 0..m {
            let mut pos = U320::default();
            let mut neg = U320::default();
            let ps = &csr.pos_cols[csr.pos_ptr[ri]..csr.pos_ptr[ri + 1]];
            for &col in ps {
                pos.add_u256(v_in[col]);
            }
            let ns = &csr.neg_cols[csr.neg_ptr[ri]..csr.neg_ptr[ri + 1]];
            for &col in ns {
                neg.add_u256(v_in[col]);
            }
            let u_cnt = (ps.len() + ns.len()) as u64;
            *unit_nonzeros += u_cnt;
            *nonzeros_touched += u_cnt;
            adds += u_cnt;

            for &(col, coeff) in &csr.oth_entries[csr.oth_ptr[ri]..csr.oth_ptr[ri + 1]] {
                let v = v_in[col];
                *nonzeros_touched += 1;
                if coeff == 2 {
                    pos.add_u256(v);
                    pos.add_u256(v);
                    adds += 2;
                } else if coeff == -2 {
                    neg.add_u256(v);
                    neg.add_u256(v);
                    adds += 2;
                } else if coeff > 0 {
                    pos.add_u256_mul_u64(v, coeff as u64);
                    muls += 1;
                    adds += 1;
                } else {
                    neg.add_u256_mul_u64(v, (-coeff) as u64);
                    muls += 1;
                    adds += 1;
                }
            }
            y[ri] = pos.rem_mod(r).sub_mod(neg.rem_mod(r), r);
            *row_reductions += 1;
            muls += 1;
            adds += 1;
        }
    }

    let mut out = vec![U256::ZERO; n];
    for (i, slot) in out.iter_mut().enumerate().take(n.min(m)) {
        *slot = y[i];
    }
    for &(dst, src, w) in extra_weights {
        if !y[src].is_zero() {
            out[dst] = out[dst].add_mod(w.mul_mod(y[src], r), r);
            muls += 1;
            adds += 1;
        }
    }
    k.charge(OpCounter {
        fmul: muls,
        fsqr: 0,
        fadd: adds,
        finv: 0,
    });
    out
}

pub fn matrix_berlekamp_massey<const B: usize>(
    seq: &[[[U256; B]; B]],
    r: U256,
    k: &Fp,
) -> Vec<(usize, Vec<[U256; B]>)> {
    let l_len = seq.len();
    let cols = 2 * B;
    let mut p_poly: Vec<Vec<[U256; B]>> = Vec::with_capacity(cols);
    let mut q_poly: Vec<Vec<[U256; B]>> = Vec::with_capacity(cols);
    let mut degs = vec![0usize; cols];

    for c in 0..B {
        let mut e = [U256::ZERO; B];
        e[c] = U256::ONE;
        p_poly.push(vec![e]);
        q_poly.push(vec![[U256::ZERO; B]]);
    }
    for c in 0..B {
        let mut e = [U256::ZERO; B];
        e[c] = U256::ONE;
        p_poly.push(vec![[U256::ZERO; B]]);
        q_poly.push(vec![e]);
    }

    let mut muls = 0u64;
    let mut adds = 0u64;
    let mut invs = 0u64;

    for t in 0..l_len {
        let mut disc = vec![[U256::ZERO; B]; cols];
        for c in 0..cols {
            let mut dvec = [U256::ZERO; B];
            let qlen = q_poly[c].len().min(t + 1);
            for j in 0..qlen {
                let qj = &q_poly[c][j];
                if qj.iter().all(|x| x.is_zero()) {
                    continue;
                }
                let s_mat = &seq[t - j];
                for row_i in 0..B {
                    let mut sum = dvec[row_i];
                    for col_l in 0..B {
                        if !qj[col_l].is_zero() && !s_mat[row_i][col_l].is_zero() {
                            sum = sum.add_mod(s_mat[row_i][col_l].mul_mod(qj[col_l], r), r);
                            muls += 1;
                            adds += 1;
                        }
                    }
                    dvec[row_i] = sum;
                }
            }
            if t < p_poly[c].len() {
                for row_i in 0..B {
                    if !p_poly[c][t][row_i].is_zero() {
                        dvec[row_i] = dvec[row_i].sub_mod(p_poly[c][t][row_i], r);
                        adds += 1;
                    }
                }
            }
            disc[c] = dvec;
        }

        let mut used_piv = vec![false; cols];
        for row_i in 0..B {
            let mut piv: Option<usize> = None;
            for c in 0..cols {
                if !used_piv[c]
                    && !disc[c][row_i].is_zero()
                    && piv.is_none_or(|p_idx| degs[c] < degs[p_idx])
                {
                    piv = Some(c);
                }
            }
            let Some(p_idx) = piv else {
                continue;
            };
            let Some(inv_piv) = disc[p_idx][row_i].inv_mod(r) else {
                continue;
            };
            invs += 1;

            let piv_disc = disc[p_idx];
            let piv_p = p_poly[p_idx].clone();
            let piv_q = q_poly[p_idx].clone();

            for c in 0..cols {
                if c == p_idx || used_piv[c] || disc[c][row_i].is_zero() {
                    continue;
                }
                let factor = disc[c][row_i].mul_mod(inv_piv, r);
                muls += 1;
                for ri in row_i..B {
                    if !piv_disc[ri].is_zero() {
                        disc[c][ri] = disc[c][ri].sub_mod(factor.mul_mod(piv_disc[ri], r), r);
                        muls += 1;
                        adds += 1;
                    }
                }
                if p_poly[c].len() < piv_p.len() {
                    p_poly[c].resize(piv_p.len(), [U256::ZERO; B]);
                }
                for (j, pv) in piv_p.iter().enumerate() {
                    for ri in 0..B {
                        if !pv[ri].is_zero() {
                            p_poly[c][j][ri] =
                                p_poly[c][j][ri].sub_mod(factor.mul_mod(pv[ri], r), r);
                            muls += 1;
                            adds += 1;
                        }
                    }
                }
                if q_poly[c].len() < piv_q.len() {
                    q_poly[c].resize(piv_q.len(), [U256::ZERO; B]);
                }
                for (j, qv) in piv_q.iter().enumerate() {
                    for ri in 0..B {
                        if !qv[ri].is_zero() {
                            q_poly[c][j][ri] =
                                q_poly[c][j][ri].sub_mod(factor.mul_mod(qv[ri], r), r);
                            muls += 1;
                            adds += 1;
                        }
                    }
                }
            }

            p_poly[p_idx].insert(0, [U256::ZERO; B]);
            q_poly[p_idx].insert(0, [U256::ZERO; B]);
            degs[p_idx] += 1;
            used_piv[p_idx] = true;
        }
    }

    k.charge(OpCounter {
        fmul: muls,
        fsqr: 0,
        fadd: adds,
        finv: invs,
    });

    let mut out: Vec<(usize, Vec<[U256; B]>)> = Vec::with_capacity(cols);
    for c in 0..cols {
        let mut q = q_poly[c].clone();
        while q.len() > 1 && q.last().is_some_and(|v| v.iter().all(|x| x.is_zero())) {
            q.pop();
        }
        if !q.is_empty() && q.iter().any(|v| v.iter().any(|x| !x.is_zero())) {
            out.push((degs[c], q));
        }
    }
    out.sort_by_key(|(d, _)| *d);
    out
}

pub fn solve_bw_sign_split_csr<const B: usize>(
    rows_int: &[IntRow],
    n: usize,
    r: U256,
    seed: u64,
    k: &Fp,
) -> Option<DelayedBwReceipt> {
    let m = rows_int.len();
    if n == 0 || m == 0 {
        return None;
    }
    let ops0 = k.ops();
    let csr = SignSplitCsr::from_int_rows(rows_int, n);
    let mut rng = Prng::new(seed ^ 0xB800_5555);
    let seq_len = (2 * n.div_ceil(B) + 6).max(12);
    let mut total_passes = 0u64;
    let mut row_reductions = 0u64;
    let mut unit_nonzeros = 0u64;
    let mut nonzeros_touched = 0u64;

    for _attempt in 0..8u64 {
        let mut extra_weights: Vec<(usize, usize, U256)> = Vec::new();
        if m > n {
            for src in n..m {
                let dst = (rng.next_u64() as usize) % n;
                let w = U256::from_u64((rng.next_u64() % 0xFFFF_FFF0) + 1)
                    .div_rem(r)
                    .1;
                let w = if w.is_zero() { U256::ONE } else { w };
                extra_weights.push((dst, src, w));
            }
        }

        let mut left_proj: Vec<Vec<(usize, U256)>> = Vec::with_capacity(B);
        for row_i in 0..B {
            let mut entries = Vec::with_capacity(4);
            for j in 0..4usize {
                let col = ((rng.next_u64() as usize) + row_i * 7 + j) % n;
                let w = rng.next_nonzero_u256_below(r);
                entries.push((col, w));
            }
            left_proj.push(entries);
        }
        let mut z_block = vec![[U256::ZERO; B]; n];
        for row in z_block.iter_mut() {
            for lane in row.iter_mut() {
                *lane = rng.next_nonzero_u256_below(r);
            }
        }

        let mut cur = apply_csr_delayed_block::<B>(
            &csr,
            &extra_weights,
            &z_block,
            r,
            k,
            &mut row_reductions,
            &mut unit_nonzeros,
            &mut nonzeros_touched,
        );
        total_passes += 1;
        let mut seq: Vec<[[U256; B]; B]> = Vec::with_capacity(seq_len);
        for t in 0..seq_len {
            let mut mat = [[U256::ZERO; B]; B];
            for r_i in 0..B {
                for &(col, w) in &left_proj[r_i] {
                    for c_i in 0..B {
                        mat[r_i][c_i] = mat[r_i][c_i].add_mod(w.mul_mod(cur[col][c_i], r), r);
                    }
                }
            }
            k.charge(OpCounter {
                fmul: (B * 4 * B) as u64,
                fsqr: 0,
                fadd: (B * 4 * B) as u64,
                finv: 0,
            });
            seq.push(mat);

            if t + 1 < seq_len {
                cur = apply_csr_delayed_block::<B>(
                    &csr,
                    &extra_weights,
                    &cur,
                    r,
                    k,
                    &mut row_reductions,
                    &mut unit_nonzeros,
                    &mut nonzeros_touched,
                );
                total_passes += 1;
            }
        }

        let candidates = matrix_berlekamp_massey::<B>(&seq, r, k);
        for (_deg_est, q_coeffs) in candidates.into_iter().take(2 * B) {
            if q_coeffs.iter().all(|v| v.iter().all(|x| x.is_zero())) {
                continue;
            }
            let mut f_coeffs: Vec<[U256; B]> = q_coeffs.into_iter().rev().collect();
            while f_coeffs.len() > 1 && f_coeffs.last().unwrap().iter().all(|x| x.is_zero()) {
                f_coeffs.pop();
            }
            let first_nz = f_coeffs
                .iter()
                .position(|v| v.iter().any(|x| !x.is_zero()))
                .unwrap_or(0);
            let f_trim = &f_coeffs[first_nz..];
            if f_trim.is_empty() {
                continue;
            }
            let d = f_trim.len() - 1;

            let mut w = vec![U256::ZERO; n];
            let mut h_muls = 0u64;
            let mut h_adds = 0u64;
            for j in (0..=d).rev() {
                if j < d {
                    w = apply_csr_delayed_single(
                        &csr,
                        &extra_weights,
                        &w,
                        r,
                        k,
                        &mut row_reductions,
                        &mut unit_nonzeros,
                        &mut nonzeros_touched,
                    );
                    total_passes += 1;
                }
                let fv = &f_trim[j];
                for i in 0..n {
                    for lane in 0..B {
                        if !fv[lane].is_zero() {
                            w[i] = w[i].add_mod(z_block[i][lane].mul_mod(fv[lane], r), r);
                            h_muls += 1;
                            h_adds += 1;
                        }
                    }
                }
            }
            k.charge(OpCounter {
                fmul: h_muls,
                fsqr: 0,
                fadd: h_adds,
                finv: 0,
            });

            if w.iter().all(|x| x.is_zero()) {
                continue;
            }
            let mut cand = w;
            for _ in 0..=4 {
                if verify_right_nullvector_int(rows_int, &cand, r) {
                    return Some(DelayedBwReceipt {
                        nullvec: cand,
                        block_size: B,
                        n_cols: n,
                        sequence_len: seq_len,
                        generator_deg: d,
                        sequential_spmv_passes: total_passes,
                        delayed_row_reductions: row_reductions,
                        zero_mul_unit_nonzeros: unit_nonzeros,
                        total_nonzeros_touched: nonzeros_touched,
                        dense_fallback_used: false,
                        ops: k.ops().delta_since(ops0),
                    });
                }
                let next_w = apply_csr_delayed_single(
                    &csr,
                    &extra_weights,
                    &cand,
                    r,
                    k,
                    &mut row_reductions,
                    &mut unit_nonzeros,
                    &mut nonzeros_touched,
                );
                total_passes += 1;
                if next_w.iter().all(|x| x.is_zero()) {
                    if verify_right_nullvector_int(rows_int, &cand, r) {
                        return Some(DelayedBwReceipt {
                            nullvec: cand,
                            block_size: B,
                            n_cols: n,
                            sequence_len: seq_len,
                            generator_deg: d,
                            sequential_spmv_passes: total_passes,
                            delayed_row_reductions: row_reductions,
                            zero_mul_unit_nonzeros: unit_nonzeros,
                            total_nonzeros_touched: nonzeros_touched,
                            dense_fallback_used: false,
                            ops: k.ops().delta_since(ops0),
                        });
                    }
                    break;
                }
                cand = next_w;
            }
        }
    }
    None
}

pub fn solve_right_nullvector_bw(
    rows_int: &[IntRow],
    n: usize,
    r: U256,
    seed: u64,
    force_b8: bool,
    k: &Fp,
) -> Option<DelayedBwReceipt> {
    if force_b8 || n >= 64 {
        if let Some(res) = solve_bw_sign_split_csr::<8>(rows_int, n, r, seed, k) {
            return Some(res);
        }
    }
    solve_bw_sign_split_csr::<4>(rows_int, n, r, seed ^ 0x4444, k)
}

pub fn solve_bw_mod_const<const B: usize>(
    rows_mod: &[ModRow],
    n: usize,
    r: U256,
    seed: u64,
    k: &Fp,
) -> Option<DelayedBwReceipt> {
    let m = rows_mod.len();
    if n == 0 || m == 0 {
        return None;
    }
    let ops0 = k.ops();
    let mut rng = Prng::new(seed ^ 0xB400_9999);
    let seq_len = (2 * n.div_ceil(B) + 6).max(12);
    let mut total_passes = 0u64;
    let mut nonzeros_touched = 0u64;

    let apply_block = |v_in: &[[U256; B]],
                       extra_weights: &[(usize, usize, U256)],
                       k: &Fp,
                       nz: &mut u64|
     -> Vec<[U256; B]> {
        let mut y = vec![[U256::ZERO; B]; m];
        let mut muls = 0u64;
        let mut adds = 0u64;
        for (ri, row) in rows_mod.iter().enumerate() {
            for &(col, coeff) in row {
                let vc = &v_in[col];
                *nz += B as u64;
                for lane in 0..B {
                    if !vc[lane].is_zero() {
                        y[ri][lane] = y[ri][lane].add_mod(coeff.mul_mod(vc[lane], r), r);
                        muls += 1;
                        adds += 1;
                    }
                }
            }
        }
        let mut out = vec![[U256::ZERO; B]; n];
        for (i, slot) in out.iter_mut().enumerate().take(n.min(m)) {
            *slot = y[i];
        }
        for &(dst, src, w) in extra_weights {
            for lane in 0..B {
                if !y[src][lane].is_zero() {
                    out[dst][lane] = out[dst][lane].add_mod(w.mul_mod(y[src][lane], r), r);
                    muls += 1;
                    adds += 1;
                }
            }
        }
        k.charge(OpCounter {
            fmul: muls,
            fsqr: 0,
            fadd: adds,
            finv: 0,
        });
        out
    };

    let apply_single = |v_in: &[U256],
                        extra_weights: &[(usize, usize, U256)],
                        k: &Fp,
                        nz: &mut u64|
     -> Vec<U256> {
        let mut y = vec![U256::ZERO; m];
        let mut muls = 0u64;
        let mut adds = 0u64;
        for (ri, row) in rows_mod.iter().enumerate() {
            for &(col, coeff) in row {
                if !v_in[col].is_zero() {
                    y[ri] = y[ri].add_mod(coeff.mul_mod(v_in[col], r), r);
                    muls += 1;
                    adds += 1;
                    *nz += 1;
                }
            }
        }
        let mut out = vec![U256::ZERO; n];
        for (i, slot) in out.iter_mut().enumerate().take(n.min(m)) {
            *slot = y[i];
        }
        for &(dst, src, w) in extra_weights {
            if !y[src].is_zero() {
                out[dst] = out[dst].add_mod(w.mul_mod(y[src], r), r);
                muls += 1;
                adds += 1;
            }
        }
        k.charge(OpCounter {
            fmul: muls,
            fsqr: 0,
            fadd: adds,
            finv: 0,
        });
        out
    };

    for _attempt in 0..8u64 {
        let mut extra_weights: Vec<(usize, usize, U256)> = Vec::new();
        if m > n {
            for src in n..m {
                let dst = (rng.next_u64() as usize) % n;
                let w = rng.next_nonzero_u256_below(r);
                extra_weights.push((dst, src, w));
            }
        }
        let mut left_proj: Vec<Vec<(usize, U256)>> = Vec::with_capacity(B);
        for row_i in 0..B {
            let mut entries = Vec::with_capacity(4);
            for j in 0..4usize {
                let col = ((rng.next_u64() as usize) + row_i * 7 + j) % n;
                let w = rng.next_nonzero_u256_below(r);
                entries.push((col, w));
            }
            left_proj.push(entries);
        }
        let mut z_block = vec![[U256::ZERO; B]; n];
        for row in z_block.iter_mut() {
            for lane in row.iter_mut() {
                *lane = rng.next_nonzero_u256_below(r);
            }
        }

        let mut cur = apply_block(&z_block, &extra_weights, k, &mut nonzeros_touched);
        total_passes += 1;
        let mut seq: Vec<[[U256; B]; B]> = Vec::with_capacity(seq_len);
        for t in 0..seq_len {
            let mut mat = [[U256::ZERO; B]; B];
            for r_i in 0..B {
                for &(col, w) in &left_proj[r_i] {
                    for c_i in 0..B {
                        mat[r_i][c_i] = mat[r_i][c_i].add_mod(w.mul_mod(cur[col][c_i], r), r);
                    }
                }
            }
            k.charge(OpCounter {
                fmul: (B * 4 * B) as u64,
                fsqr: 0,
                fadd: (B * 4 * B) as u64,
                finv: 0,
            });
            seq.push(mat);
            if t + 1 < seq_len {
                cur = apply_block(&cur, &extra_weights, k, &mut nonzeros_touched);
                total_passes += 1;
            }
        }
        let candidates = matrix_berlekamp_massey::<B>(&seq, r, k);
        for (_deg_est, q_coeffs) in candidates.into_iter().take(2 * B) {
            if q_coeffs.iter().all(|v| v.iter().all(|x| x.is_zero())) {
                continue;
            }
            let mut f_coeffs: Vec<[U256; B]> = q_coeffs.into_iter().rev().collect();
            while f_coeffs.len() > 1 && f_coeffs.last().unwrap().iter().all(|x| x.is_zero()) {
                f_coeffs.pop();
            }
            let first_nz = f_coeffs
                .iter()
                .position(|v| v.iter().any(|x| !x.is_zero()))
                .unwrap_or(0);
            let f_trim = &f_coeffs[first_nz..];
            if f_trim.is_empty() {
                continue;
            }
            let d = f_trim.len() - 1;
            let mut w = vec![U256::ZERO; n];
            for j in (0..=d).rev() {
                if j < d {
                    w = apply_single(&w, &extra_weights, k, &mut nonzeros_touched);
                    total_passes += 1;
                }
                let fv = &f_trim[j];
                for i in 0..n {
                    for lane in 0..B {
                        if !fv[lane].is_zero() {
                            w[i] = w[i].add_mod(z_block[i][lane].mul_mod(fv[lane], r), r);
                        }
                    }
                }
            }
            if w.iter().all(|x| x.is_zero()) {
                continue;
            }
            let mut cand = w;
            for _ in 0..=4 {
                if verify_right_nullvector_mod(rows_mod, &cand, r) {
                    return Some(DelayedBwReceipt {
                        nullvec: cand,
                        block_size: B,
                        n_cols: n,
                        sequence_len: seq_len,
                        generator_deg: d,
                        sequential_spmv_passes: total_passes,
                        delayed_row_reductions: 0,
                        zero_mul_unit_nonzeros: 0,
                        total_nonzeros_touched: nonzeros_touched,
                        dense_fallback_used: false,
                        ops: k.ops().delta_since(ops0),
                    });
                }
                let next_w = apply_single(&cand, &extra_weights, k, &mut nonzeros_touched);
                total_passes += 1;
                if next_w.iter().all(|x| x.is_zero()) {
                    break;
                }
                cand = next_w;
            }
        }
    }
    None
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

fn sparse_wiedemann_transpose_u64(
    a_rows: &[IntRow],
    n: usize,
    rhs: &[u64],
    q: u64,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<Vec<u64>> {
    let q128 = u128::from(q);
    let a_mod: Vec<Vec<(usize, u64)>> = a_rows
        .iter()
        .map(|row| {
            row.iter()
                .filter_map(|&(c, v)| {
                    let mv = if v >= 0 {
                        (v as u64) % q
                    } else {
                        let rem = v.unsigned_abs() % q;
                        if rem == 0 {
                            0
                        } else {
                            q - rem
                        }
                    };
                    if mv == 0 {
                        None
                    } else {
                        Some((c, mv))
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
                out[c] = ((u128::from(out[c]) + prod) % q128) as u64;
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
        let p0 = c_poly[deg];
        if p0 == 0 {
            continue;
        }
        let inv_p0 = inv_mod_u64_q(p0, q)?;
        ops.finv += 1;
        let neg_inv_p0 = if inv_p0 == 0 { 0 } else { q - inv_p0 };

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
                        y[i] = ((u128::from(y[i]) + prod) % q128) as u64;
                        ops.fmul += 1;
                        ops.fadd += 1;
                    }
                }
            }
            if j < deg {
                cur_v = spmv_at(&cur_v, ops);
            }
        }
        if spmv_at(&y, ops) == rhs {
            return Some(y);
        }
    }
    None
}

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

pub fn recover_order_via_crt(
    sge: &SgeCompressedSystem,
    v1_active: &[i64],
    seed: u64,
    op_charge: &Fp,
    annihilates_d1: &mut impl FnMut(U256) -> bool,
) -> Option<(U256, usize, usize)> {
    let n = sge.active_cols.len();
    if n == 0 || sge.rows_int.len() < n {
        return None;
    }
    let crt_primes = generate_crt_primes(40);
    let mut ops = OpCounter::default();
    let mut denoms: Vec<BigNat> = Vec::new();
    let mut total_primes_used = 0usize;

    let target_subs = 2usize;
    for s_idx in 0..target_subs {
        let Some(row_idxs) = select_nonsingular_row_subset(
            &sge.rows_int,
            n,
            crt_primes[0],
            seed.wrapping_add((s_idx as u64).wrapping_mul(0x9E37_79B9)),
            &mut ops,
        ) else {
            continue;
        };
        let a_sub: Vec<IntRow> = row_idxs
            .iter()
            .map(|&ri| sge.rows_int[ri].clone())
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
            denoms.push(d_star);
        }
    }
    op_charge.charge(ops);

    if denoms.is_empty() {
        return None;
    }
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
    Some((ord_u256, total_primes_used, denoms.len()))
}

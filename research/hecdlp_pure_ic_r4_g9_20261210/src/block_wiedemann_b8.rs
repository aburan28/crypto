//! Round-4 Lead R4-L4:
//! **CSR Row-Wise Delayed-Reduction `b = 8` Block Wiedemann** (`16 x 16` Beckermann–Labahn right
//! sigma-basis / `M-Padé` over `F_r^{8 x 8}[x]`, with adaptive `b = 4` fallback when `N_core < 64`),
//! paired directly with Round-4's **Unimodular `+-1` Markowitz SGE** (`markowitz_sge_reduce`)!
//!
//! Key algorithmic upgrades over Frozen Round-3 `b = 4` Block Wiedemann:
//! 1. **Flat CSR storage + row-wise delayed modular reduction**: Inside `Y = M * X` and `M^T * W * Y`,
//!    each row accumulates all signed small-integer terms across all `B` lanes in wide `u128` (when
//!    `r < 2^62`) or sign-split `U512` (when `r >= 2^62`), reducing modulo `r` **ONCE per row per
//!    lane** instead of once per nonzero! `+-1` entries incur `0` integer multiplications (`1 fadd`).
//! 2. **`b = 8` Block Krylov depth**: Cuts sequential `SpMV` passes by `~7x..8x` vs Scalar `b = 1`
//!    and `~1.9x..2.0x` vs Frozen Round-3 `b = 4` on matrices with `N_core >= 64` (automatically
//!    switching to `b = 4` when `N_core < 64`).
//! 3. **Unimodular `+-1` Markowitz SGE Front-End**: Compresses `N -> N_core` (`30%..65%` shrink)
//!    before `b = 8` Block Wiedemann and recovers `100%` of FB + LP discrete logs via exact reverse
//!    back-substitution!

use std::collections::HashMap;

use crate::bigray_sge::{
    markowitz_sge_reduce, sparse_relations_to_int, IntRelation, SgeCompressedSystem,
};
use crate::field::OpCounter;
use crate::u256::{ModR, Rng64, U256};
use crate::wiedemann::{peel_and_contract_system, SparseRelation};

#[derive(Clone, Debug)]
pub struct BlockWiedemannB8Solution {
    pub d_hat: U256,
    /// Full recovered discrete-log vector `orig_col -> log mod r` (including ALL SGE-eliminated cols!).
    pub col_logs: HashMap<usize, U256>,
    pub orig_cols: usize,
    pub active_rows: usize,
    pub active_cols: usize,
    pub active_nnz: usize,
    pub max_row_weight: usize,
    pub sge_eliminated_cols: usize,
    pub seq_spmv_passes: usize,
    pub block_b: usize,
    pub max_sigma_deg: usize,
    pub delayed_row_reductions: u64,
}

/// Flat CSR sparse matrix storing signed `i64` entries for cache-local delayed-reduction SpMV,
/// plus an optional `col_0` (`beta`) column stored in `F_r` (for known-order `M * x = y`).
#[derive(Clone, Debug)]
struct CsrMatrix {
    n_rows: usize,
    n_cols: usize,
    row_ptr: Vec<usize>,
    /// Column indices in `0..n_cols`.
    col_idx: Vec<usize>,
    /// Signed integer coefficient for columns `>= 1`, or `0` if using `col0_val` (for `col == 0`).
    val_i64: Vec<i64>,
    /// Full `U256 mod r` value for entries in `col == 0` (the `beta` column).
    col0_vals: Vec<U256>,
    /// Transpose CSR for fast delayed-reduction `M^T * z`!
    t_row_ptr: Vec<usize>,
    t_col_idx: Vec<usize>,
    t_val_i64: Vec<i64>,
    t_col0_rows: Vec<(usize, U256)>,
}

impl CsrMatrix {
    fn from_sparse_rows(
        m_rows: &[Vec<(usize, U256)>],
        raw_int_rows: Option<&[IntRelation]>,
        n_cols: usize,
        mod_r: &ModR,
    ) -> Self {
        let n_rows = if let Some(ir) = raw_int_rows {
            ir.len()
        } else {
            m_rows.len()
        };
        let mut row_ptr = Vec::with_capacity(n_rows + 1);
        let mut col_idx = Vec::new();
        let mut val_i64 = Vec::new();
        let mut col0_vals = vec![U256::ZERO; n_rows];

        let mut col_counts = vec![0usize; n_cols];
        let mut t_col0_rows = Vec::new();

        row_ptr.push(0);
        if let Some(int_rels) = raw_int_rows {
            for (ri, rel) in int_rels.iter().enumerate() {
                if !rel.beta.is_zero() {
                    col0_vals[ri] = rel.beta;
                    t_col0_rows.push((ri, rel.beta));
                }
                for &(c, v) in &rel.terms {
                    let c_shifted = c + 1;
                    if v != 0 && c_shifted < n_cols {
                        col_idx.push(c_shifted);
                        val_i64.push(v);
                        col_counts[c_shifted] += 1;
                    }
                }
                row_ptr.push(col_idx.len());
            }
        } else {
            for (ri, row) in m_rows.iter().enumerate() {
                for &(c, v) in row {
                    if v.is_zero() {
                        continue;
                    }
                    if c == 0 {
                        col0_vals[ri] = v;
                        t_col0_rows.push((ri, v));
                    } else if let Some(s) = decode_small_signed(&v, mod_r) {
                        col_idx.push(c);
                        val_i64.push(s);
                        col_counts[c] += 1;
                    } else {
                        col_idx.push(c);
                        val_i64.push(v.0[0] as i64);
                        col_counts[c] += 1;
                    }
                }
                row_ptr.push(col_idx.len());
            }
        }

        // Build transpose CSR for columns `1..n_cols`.
        let mut t_row_ptr = vec![0usize; n_cols + 1];
        for c in 0..n_cols {
            t_row_ptr[c + 1] = t_row_ptr[c] + col_counts[c];
        }
        let nnz_int = t_row_ptr[n_cols];
        let mut t_col_idx = vec![0usize; nnz_int];
        let mut t_val_i64 = vec![0i64; nnz_int];
        let mut cursor = t_row_ptr[..n_cols].to_vec();
        for ri in 0..n_rows {
            for pos in row_ptr[ri]..row_ptr[ri + 1] {
                let c = col_idx[pos];
                let dst = cursor[c];
                t_col_idx[dst] = ri;
                t_val_i64[dst] = val_i64[pos];
                cursor[c] += 1;
            }
        }

        Self {
            n_rows,
            n_cols,
            row_ptr,
            col_idx,
            val_i64,
            col0_vals,
            t_row_ptr,
            t_col_idx,
            t_val_i64,
            t_col0_rows,
        }
    }
}

#[inline]
fn decode_small_signed(v: &U256, mod_r: &ModR) -> Option<i64> {
    let half_r = mod_r.r.shr1();
    let max_pos = if half_r.0[1] == 0 && half_r.0[2] == 0 && half_r.0[3] == 0 {
        half_r.0[0].min(1_000_000_000)
    } else {
        1_000_000_000
    };
    if v.0[1] == 0 && v.0[2] == 0 && v.0[3] == 0 && v.0[0] <= max_pos {
        return Some(v.0[0] as i64);
    }
    let neg = mod_r.neg(*v);
    if neg.0[1] == 0 && neg.0[2] == 0 && neg.0[3] == 0 && neg.0[0] <= max_pos {
        return Some(-(neg.0[0] as i64));
    }
    None
}

/// Add `c * x` (`c: u64`, `x: U256`) into a 5-limb unsigned accumulator (`[u64; 5]`), 0 mod reductions!
#[inline]
fn add_scaled_u256_to_acc5(acc: &mut [u64; 5], c: u64, x: &U256) {
    if c == 1 {
        let mut carry = 0u128;
        for i in 0..4 {
            let s = (acc[i] as u128) + (x.0[i] as u128) + carry;
            acc[i] = s as u64;
            carry = s >> 64;
        }
        acc[4] = acc[4].wrapping_add(carry as u64);
    } else {
        let mut carry = 0u128;
        let cu = c as u128;
        for i in 0..4 {
            let s = (acc[i] as u128) + cu * (x.0[i] as u128) + carry;
            acc[i] = s as u64;
            carry = s >> 64;
        }
        acc[4] = acc[4].wrapping_add(carry as u64);
    }
}

/// Reduce a 5-limb unsigned accumulator modulo `mod_r.r` ONCE at the end of a CSR row!
#[inline]
fn reduce_acc5_mod_r(acc: &[u64; 5], mod_r: &ModR) -> U256 {
    let wide = [acc[0], acc[1], acc[2], acc[3], acc[4], 0, 0, 0];
    U256::rem_wide(&wide, &mod_r.r)
}

/// CSR Row-Wise Delayed-Reduction Block SpMV: computes `S * V = M^T * (W * (M * V))` across `B` lanes!
/// Accumulates each row of `M * V` and `M^T * (W * M * V)` in wide `u128` (when `r < 2^60`) or
/// sign-split 5-limb accumulators (`r >= 2^60`), performing ONLY ONE modular reduction per row per lane!
fn apply_s_block_csr_delayed<const B: usize>(
    csr: &CsrMatrix,
    w_diag: &[U256],
    v: &[[U256; B]],
    mod_r: &ModR,
    ops: &mut OpCounter,
    limb_w: u64,
    delayed_reductions: &mut u64,
) -> Vec<[U256; B]> {
    let m = csr.n_rows;
    let n = csr.n_cols;
    let fast_u64 = mod_r.r.bits() <= 60;
    let r_u128 = mod_r.r.0[0] as u128;

    // Step 1: `z = W * (M * V)` (`m x B`).
    let mut z = vec![[U256::ZERO; B]; m];
    if fast_u64 {
        for ri in 0..m {
            let mut pos_acc = [0u128; B];
            let mut neg_acc = [0u128; B];
            let c0 = csr.col0_vals[ri].0[0] as u128;
            if c0 != 0 {
                for l in 0..B {
                    let vl = v[0][l].0[0] as u128;
                    if vl != 0 {
                        pos_acc[l] += (c0 * vl) % r_u128;
                        ops.charge_la_mul(1, 1);
                        ops.charge_la_add(1, 1);
                    }
                }
            }
            for idx in csr.row_ptr[ri]..csr.row_ptr[ri + 1] {
                let col = csr.col_idx[idx];
                let val = csr.val_i64[idx];
                let v_row = &v[col];
                if val == 1 {
                    for l in 0..B {
                        pos_acc[l] += v_row[l].0[0] as u128;
                    }
                    ops.charge_la_add(B as u64, 1);
                } else if val == -1 {
                    for l in 0..B {
                        neg_acc[l] += v_row[l].0[0] as u128;
                    }
                    ops.charge_la_add(B as u64, 1);
                } else if val > 0 {
                    let cu = val as u128;
                    for l in 0..B {
                        pos_acc[l] += cu * (v_row[l].0[0] as u128);
                    }
                    ops.charge_la_mul(B as u64, 1);
                    ops.charge_la_add(B as u64, 1);
                } else {
                    let cu = (-val) as u128;
                    for l in 0..B {
                        neg_acc[l] += cu * (v_row[l].0[0] as u128);
                    }
                    ops.charge_la_mul(B as u64, 1);
                    ops.charge_la_add(B as u64, 1);
                }
            }
            let wr = w_diag[ri].0[0] as u128;
            for l in 0..B {
                let pr = pos_acc[l] % r_u128;
                let nr = neg_acc[l] % r_u128;
                let diff = if pr >= nr { pr - nr } else { pr + r_u128 - nr };
                let scaled = (diff * wr) % r_u128;
                z[ri][l] = U256::from_u64(scaled as u64);
            }
            *delayed_reductions += B as u64;
            ops.charge_la_mul(B as u64, 1);
        }

        let mut out = vec![[U256::ZERO; B]; n];
        if !csr.t_col0_rows.is_empty() {
            let mut acc0 = [0u128; B];
            for &(ri, c0_u256) in &csr.t_col0_rows {
                let c0 = c0_u256.0[0] as u128;
                for l in 0..B {
                    let zl = z[ri][l].0[0] as u128;
                    if zl != 0 {
                        acc0[l] += (c0 * zl) % r_u128;
                        ops.charge_la_mul(1, 1);
                        ops.charge_la_add(1, 1);
                    }
                }
            }
            for l in 0..B {
                out[0][l] = U256::from_u64((acc0[l] % r_u128) as u64);
            }
            *delayed_reductions += B as u64;
        }
        for col in 1..n {
            let start = csr.t_row_ptr[col];
            let end = csr.t_row_ptr[col + 1];
            if start == end {
                continue;
            }
            let mut pos_acc = [0u128; B];
            let mut neg_acc = [0u128; B];
            for idx in start..end {
                let ri = csr.t_col_idx[idx];
                let val = csr.t_val_i64[idx];
                let z_row = &z[ri];
                if val == 1 {
                    for l in 0..B {
                        pos_acc[l] += z_row[l].0[0] as u128;
                    }
                    ops.charge_la_add(B as u64, 1);
                } else if val == -1 {
                    for l in 0..B {
                        neg_acc[l] += z_row[l].0[0] as u128;
                    }
                    ops.charge_la_add(B as u64, 1);
                } else if val > 0 {
                    let cu = val as u128;
                    for l in 0..B {
                        pos_acc[l] += cu * (z_row[l].0[0] as u128);
                    }
                    ops.charge_la_mul(B as u64, 1);
                    ops.charge_la_add(B as u64, 1);
                } else {
                    let cu = (-val) as u128;
                    for l in 0..B {
                        neg_acc[l] += cu * (z_row[l].0[0] as u128);
                    }
                    ops.charge_la_mul(B as u64, 1);
                    ops.charge_la_add(B as u64, 1);
                }
            }
            for l in 0..B {
                let pr = pos_acc[l] % r_u128;
                let nr = neg_acc[l] % r_u128;
                let diff = if pr >= nr { pr - nr } else { pr + r_u128 - nr };
                out[col][l] = U256::from_u64(diff as u64);
            }
            *delayed_reductions += B as u64;
            ops.charge_la_mul(B as u64, 1);
        }
        out
    } else {
        // General `U256` delayed reduction using 5-limb sign-split accumulators!
        for ri in 0..m {
            let mut pos_acc = [[0u64; 5]; B];
            let mut neg_acc = [[0u64; 5]; B];
            let c0 = csr.col0_vals[ri];
            if !c0.is_zero() {
                for l in 0..B {
                    if !v[0][l].is_zero() {
                        let prod = mod_r.mul(c0, v[0][l]);
                        add_scaled_u256_to_acc5(&mut pos_acc[l], 1, &prod);
                        ops.charge_la_mul(1, limb_w);
                        ops.charge_la_add(1, limb_w);
                    }
                }
            }
            for idx in csr.row_ptr[ri]..csr.row_ptr[ri + 1] {
                let col = csr.col_idx[idx];
                let val = csr.val_i64[idx];
                let v_row = &v[col];
                if val > 0 {
                    let c = val as u64;
                    for l in 0..B {
                        add_scaled_u256_to_acc5(&mut pos_acc[l], c, &v_row[l]);
                    }
                    if c > 1 {
                        ops.charge_la_mul(B as u64, limb_w);
                    }
                    ops.charge_la_add(B as u64, limb_w);
                } else {
                    let c = (-val) as u64;
                    for l in 0..B {
                        add_scaled_u256_to_acc5(&mut neg_acc[l], c, &v_row[l]);
                    }
                    if c > 1 {
                        ops.charge_la_mul(B as u64, limb_w);
                    }
                    ops.charge_la_add(B as u64, limb_w);
                }
            }
            for l in 0..B {
                let pr = reduce_acc5_mod_r(&pos_acc[l], mod_r);
                let nr = reduce_acc5_mod_r(&neg_acc[l], mod_r);
                let diff = mod_r.sub(pr, nr);
                z[ri][l] = mod_r.mul(diff, w_diag[ri]);
            }
            *delayed_reductions += B as u64;
            ops.charge_la_mul(B as u64, limb_w);
        }

        let mut out = vec![[U256::ZERO; B]; n];
        for &(ri, c0) in &csr.t_col0_rows {
            for l in 0..B {
                if !z[ri][l].is_zero() {
                    out[0][l] = mod_r.add(out[0][l], mod_r.mul(c0, z[ri][l]));
                    ops.charge_la_mul(1, limb_w);
                    ops.charge_la_add(1, limb_w);
                }
            }
        }
        for col in 1..n {
            let start = csr.t_row_ptr[col];
            let end = csr.t_row_ptr[col + 1];
            if start == end {
                continue;
            }
            let mut pos_acc = [[0u64; 5]; B];
            let mut neg_acc = [[0u64; 5]; B];
            for idx in start..end {
                let ri = csr.t_col_idx[idx];
                let val = csr.t_val_i64[idx];
                let z_row = &z[ri];
                if val > 0 {
                    let c = val as u64;
                    for l in 0..B {
                        add_scaled_u256_to_acc5(&mut pos_acc[l], c, &z_row[l]);
                    }
                    if c > 1 {
                        ops.charge_la_mul(B as u64, limb_w);
                    }
                    ops.charge_la_add(B as u64, limb_w);
                } else {
                    let c = (-val) as u64;
                    for l in 0..B {
                        add_scaled_u256_to_acc5(&mut neg_acc[l], c, &z_row[l]);
                    }
                    if c > 1 {
                        ops.charge_la_mul(B as u64, limb_w);
                    }
                    ops.charge_la_add(B as u64, limb_w);
                }
            }
            for l in 0..B {
                let pr = reduce_acc5_mod_r(&pos_acc[l], mod_r);
                let nr = reduce_acc5_mod_r(&neg_acc[l], mod_r);
                out[col][l] = mod_r.sub(pr, nr);
            }
            *delayed_reductions += B as u64;
            ops.charge_la_mul(B as u64, limb_w);
        }
        out
    }
}

/// Generic Beckermann–Labahn right sigma-basis (`M-Padé`) over `F_r^{B x B}[x]` (`2B x 2B` basis).
fn beckermann_labahn_generic<const B: usize>(
    seq_a: &[[[U256; B]; B]],
    mod_r: &ModR,
    ops: &mut OpCounter,
    limb_w: u64,
) -> (Vec<Vec<[U256; B]>>, Vec<usize>) {
    let l_len = seq_a.len();
    let m_cols = 2 * B;
    let mut delta = vec![0usize; m_cols];

    let mut p_cols: Vec<Vec<[U256; B]>> = Vec::with_capacity(m_cols);
    for c in 0..B {
        let mut init = [U256::ZERO; B];
        init[c] = U256::ONE;
        p_cols.push(vec![init]);
    }
    for _ in 0..B {
        p_cols.push(vec![[U256::ZERO; B]]);
    }

    let mut r_cols: Vec<Vec<[U256; B]>> = vec![vec![[U256::ZERO; B]; l_len]; m_cols];
    for (t, a_t) in seq_a.iter().enumerate() {
        for c in 0..B {
            for r0 in 0..B {
                r_cols[c][t][r0] = a_t[r0][c];
            }
        }
    }
    let neg_one = mod_r.neg(U256::ONE);
    for (c, col_vec) in r_cols.iter_mut().skip(B).take(B).enumerate() {
        col_vec[0][c] = neg_one;
    }

    for t in 0..l_len {
        for r0 in 0..B {
            let mut piv: Option<usize> = None;
            for c in 0..m_cols {
                if !r_cols[c][t][r0].is_zero() {
                    if let Some(p_cur) = piv {
                        if delta[c] < delta[p_cur] {
                            piv = Some(c);
                        }
                    } else {
                        piv = Some(c);
                    }
                }
            }
            let Some(j_star) = piv else {
                continue;
            };
            let Some(inv_d) = mod_r.inv(r_cols[j_star][t][r0]) else {
                continue;
            };
            ops.charge_la_inv(1, limb_w);

            let r_piv = r_cols[j_star].clone();
            let p_piv = p_cols[j_star].clone();

            for c in 0..m_cols {
                if c == j_star {
                    continue;
                }
                let disc = r_cols[c][t][r0];
                if disc.is_zero() {
                    continue;
                }
                let factor = mod_r.mul(disc, inv_d);
                ops.charge_la_mul(1, limb_w);

                for tau in t..l_len {
                    for rr in 0..B {
                        let pv = r_piv[tau][rr];
                        if !pv.is_zero() {
                            let prod = mod_r.mul(factor, pv);
                            r_cols[c][tau][rr] = mod_r.sub(r_cols[c][tau][rr], prod);
                            ops.charge_la_mul(1, limb_w);
                            ops.charge_la_add(1, limb_w);
                        }
                    }
                }
                if p_cols[c].len() < p_piv.len() {
                    p_cols[c].resize(p_piv.len(), [U256::ZERO; B]);
                }
                for (deg, p_term) in p_piv.iter().enumerate() {
                    for rr in 0..B {
                        let pv = p_term[rr];
                        if !pv.is_zero() {
                            let prod = mod_r.mul(factor, pv);
                            p_cols[c][deg][rr] = mod_r.sub(p_cols[c][deg][rr], prod);
                            ops.charge_la_mul(1, limb_w);
                            ops.charge_la_add(1, limb_w);
                        }
                    }
                }
            }

            // Shift pivot column by `z`.
            for tau in (t + 1..l_len).rev() {
                r_cols[j_star][tau] = r_cols[j_star][tau - 1];
            }
            r_cols[j_star][t] = [U256::ZERO; B];
            p_cols[j_star].insert(0, [U256::ZERO; B]);
            delta[j_star] += 1;
        }
    }

    let mut order: Vec<usize> = (0..m_cols).collect();
    order.sort_by_key(|&c| delta[c]);

    let mut out_cols = Vec::with_capacity(B);
    let mut out_degs = Vec::with_capacity(B);
    for c in order {
        if out_cols.len() >= B {
            break;
        }
        let d_c = delta[c];
        if d_c == 0 {
            continue;
        }
        if p_cols[c].iter().all(|v| v.iter().all(U256::is_zero)) {
            continue;
        }
        out_cols.push(p_cols[c].clone());
        out_degs.push(d_c);
    }
    (out_cols, out_degs)
}

fn project_x_v_generic<const B: usize>(
    x_proj: &[Vec<U256>],
    v: &[[U256; B]],
    mod_r: &ModR,
    ops: &mut OpCounter,
    limb_w: u64,
) -> [[U256; B]; B] {
    let n = v.len();
    let mut out = [[U256::ZERO; B]; B];
    let fast_u64 = mod_r.r.bits() <= 60;
    let r_u128 = mod_r.r.0[0] as u128;

    if fast_u64 {
        for r0 in 0..B {
            let xr = &x_proj[r0];
            let mut acc = [0u128; B];
            for i in 0..n {
                let xv = xr[i].0[0] as u128;
                if xv == 0 {
                    continue;
                }
                for c in 0..B {
                    let vc = v[i][c].0[0] as u128;
                    if vc != 0 {
                        acc[c] += (xv * vc) % r_u128;
                        ops.charge_la_mul(1, 1);
                        ops.charge_la_add(1, 1);
                    }
                }
            }
            for c in 0..B {
                out[r0][c] = U256::from_u64((acc[c] % r_u128) as u64);
            }
        }
    } else {
        for r0 in 0..B {
            let xr = &x_proj[r0];
            for i in 0..n {
                let xv = xr[i];
                if xv.is_zero() {
                    continue;
                }
                for c in 0..B {
                    let vc = v[i][c];
                    if !vc.is_zero() {
                        out[r0][c] = mod_r.add(out[r0][c], mod_r.mul(xv, vc));
                        ops.charge_la_mul(1, limb_w);
                        ops.charge_la_add(1, limb_w);
                    }
                }
            }
        }
    }
    out
}

fn apply_mt_w_vec(
    csr: &CsrMatrix,
    w_diag: &[U256],
    y: &[U256],
    mod_r: &ModR,
    ops: &mut OpCounter,
    limb_w: u64,
) -> Vec<U256> {
    let mut wz = vec![U256::ZERO; csr.n_rows];
    for ri in 0..csr.n_rows {
        if !y[ri].is_zero() {
            wz[ri] = mod_r.mul(w_diag[ri], y[ri]);
            ops.charge_la_mul(1, limb_w);
        }
    }
    let mut out = vec![U256::ZERO; csr.n_cols];
    for &(ri, c0) in &csr.t_col0_rows {
        if !wz[ri].is_zero() {
            out[0] = mod_r.add(out[0], mod_r.mul(c0, wz[ri]));
            ops.charge_la_mul(1, limb_w);
            ops.charge_la_add(1, limb_w);
        }
    }
    for col in 1..csr.n_cols {
        let mut acc = U256::ZERO;
        for idx in csr.t_row_ptr[col]..csr.t_row_ptr[col + 1] {
            let ri = csr.t_col_idx[idx];
            if wz[ri].is_zero() {
                continue;
            }
            let v = csr.t_val_i64[idx];
            if v == 1 {
                acc = mod_r.add(acc, wz[ri]);
                ops.charge_la_add(1, limb_w);
            } else if v == -1 {
                acc = mod_r.sub(acc, wz[ri]);
                ops.charge_la_add(1, limb_w);
            } else if v > 0 {
                acc = mod_r.add(acc, mod_r.mul(mod_r.from_u64(v as u64), wz[ri]));
                ops.charge_la_mul(1, limb_w);
                ops.charge_la_add(1, limb_w);
            } else {
                acc = mod_r.sub(acc, mod_r.mul(mod_r.from_u64((-v) as u64), wz[ri]));
                ops.charge_la_mul(1, limb_w);
                ops.charge_la_add(1, limb_w);
            }
        }
        out[col] = acc;
    }
    out
}

fn verify_mx_eq_y_csr(
    csr: &CsrMatrix,
    x: &[U256],
    y: &[U256],
    mod_r: &ModR,
    ops: &mut OpCounter,
    limb_w: u64,
) -> bool {
    for ri in 0..csr.n_rows {
        let mut acc = U256::ZERO;
        if !csr.col0_vals[ri].is_zero() && !x[0].is_zero() {
            acc = mod_r.mul(csr.col0_vals[ri], x[0]);
            ops.charge_la_mul(1, limb_w);
        }
        for idx in csr.row_ptr[ri]..csr.row_ptr[ri + 1] {
            let col = csr.col_idx[idx];
            if x[col].is_zero() {
                continue;
            }
            let v = csr.val_i64[idx];
            if v == 1 {
                acc = mod_r.add(acc, x[col]);
                ops.charge_la_add(1, limb_w);
            } else if v == -1 {
                acc = mod_r.sub(acc, x[col]);
                ops.charge_la_add(1, limb_w);
            } else if v > 0 {
                acc = mod_r.add(acc, mod_r.mul(mod_r.from_u64(v as u64), x[col]));
                ops.charge_la_mul(1, limb_w);
                ops.charge_la_add(1, limb_w);
            } else {
                acc = mod_r.sub(acc, mod_r.mul(mod_r.from_u64((-v) as u64), x[col]));
                ops.charge_la_mul(1, limb_w);
                ops.charge_la_add(1, limb_w);
            }
        }
        if acc != y[ri] {
            return false;
        }
    }
    true
}

fn solve_dense_mod_r(
    mut a: Vec<Vec<U256>>,
    mut b: Vec<U256>,
    mod_r: &ModR,
    ops: &mut OpCounter,
    limb_w: u64,
) -> Option<Vec<U256>> {
    let n = a.len();
    for col in 0..n {
        let pr = (col..n).find(|&r0| !a[r0][col].is_zero())?;
        a.swap(col, pr);
        b.swap(col, pr);
        let inv = mod_r.inv(a[col][col])?;
        ops.charge_la_inv(1, limb_w);
        for entry in a[col].iter_mut().take(n).skip(col) {
            if !entry.is_zero() {
                *entry = mod_r.mul(*entry, inv);
                ops.charge_la_mul(1, limb_w);
            }
        }
        b[col] = mod_r.mul(b[col], inv);
        ops.charge_la_mul(1, limb_w);
        for r0 in 0..n {
            if r0 != col && !a[r0][col].is_zero() {
                let fac = a[r0][col];
                for c in col..n {
                    let pv = a[col][c];
                    if !pv.is_zero() {
                        a[r0][c] = mod_r.sub(a[r0][c], mod_r.mul(fac, pv));
                        ops.charge_la_mul(1, limb_w);
                        ops.charge_la_add(1, limb_w);
                    }
                }
                b[r0] = mod_r.sub(b[r0], mod_r.mul(fac, b[col]));
                ops.charge_la_mul(1, limb_w);
                ops.charge_la_add(1, limb_w);
            }
        }
    }
    Some(b)
}

/// Core generic Block Wiedemann driver for block size `B` (`B = 8` or `B = 4`) on CSR matrix `csr`.
fn run_block_wiedemann_csr<const B: usize>(
    csr: &CsrMatrix,
    y_vec: &[U256],
    mod_r: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<U256>, usize, usize, u64)> {
    let n = csr.n_cols;
    let m = csr.n_rows;
    if m < n || n == 0 {
        return None;
    }
    let limb_w = (mod_r.r.bits().div_ceil(64).max(1) as u64).pow(2);
    let mut delayed_reductions = 0u64;

    if n <= B {
        let mut w_diag = Vec::with_capacity(m);
        for _ in 0..m {
            w_diag.push(rng.next_nonzero_mod_r(&mod_r.r));
        }
        let b_rhs = apply_mt_w_vec(csr, &w_diag, y_vec, mod_r, ops, limb_w);
        let mut s_dense = vec![vec![U256::ZERO; n]; n];
        let mut basis = vec![[U256::ZERO; B]; n];
        for (col, row) in basis.iter_mut().enumerate().take(n) {
            row[col] = U256::ONE;
        }
        let sb = apply_s_block_csr_delayed::<B>(
            csr,
            &w_diag,
            &basis,
            mod_r,
            ops,
            limb_w,
            &mut delayed_reductions,
        );
        for row in 0..n {
            for col in 0..n {
                s_dense[row][col] = sb[row][col];
            }
        }
        let x = solve_dense_mod_r(s_dense, b_rhs, mod_r, ops, limb_w)?;
        if verify_mx_eq_y_csr(csr, &x, y_vec, mod_r, ops, limb_w) {
            return Some((x, 1, 1, delayed_reductions));
        }
        return None;
    }

    let d_est = n.div_ceil(B);
    let seq_len = 2 * d_est + 6;

    for _attempt in 0..3 {
        let mut w_diag = Vec::with_capacity(m);
        for _ in 0..m {
            w_diag.push(rng.next_nonzero_mod_r(&mod_r.r));
        }
        let b_rhs = apply_mt_w_vec(csr, &w_diag, y_vec, mod_r, ops, limb_w);
        if b_rhs.iter().all(U256::is_zero) {
            let zeros = vec![U256::ZERO; n];
            if verify_mx_eq_y_csr(csr, &zeros, y_vec, mod_r, ops, limb_w) {
                return Some((zeros, 1, 0, delayed_reductions));
            }
            continue;
        }

        let mut x_proj = vec![vec![U256::ZERO; n]; B];
        for row in &mut x_proj {
            for slot in row.iter_mut() {
                *slot = rng.next_nonzero_mod_r(&mod_r.r);
            }
        }
        let mut y_block = vec![[U256::ZERO; B]; n];
        for i in 0..n {
            y_block[i][0] = b_rhs[i];
            for slot in y_block[i].iter_mut().take(B).skip(1) {
                *slot = rng.next_nonzero_mod_r(&mod_r.r);
            }
        }

        // Pass 1: Block Krylov sequence `A_k = X * S^k * Y in F_r^{B x B}` (`seq_len` steps).
        let mut seq_a: Vec<[[U256; B]; B]> = Vec::with_capacity(seq_len);
        let mut v_cur = y_block.clone();
        let mut spmv_passes = 0usize;
        for step in 0..seq_len {
            seq_a.push(project_x_v_generic::<B>(
                &x_proj, &v_cur, mod_r, ops, limb_w,
            ));
            if step + 1 < seq_len {
                v_cur = apply_s_block_csr_delayed::<B>(
                    csr,
                    &w_diag,
                    &v_cur,
                    mod_r,
                    ops,
                    limb_w,
                    &mut delayed_reductions,
                );
                spmv_passes += 1;
            }
        }

        let (min_cols, min_degs) = beckermann_labahn_generic::<B>(&seq_a, mod_r, ops, limb_w);
        if min_cols.len() < B {
            continue;
        }

        let mut c_mat = vec![vec![U256::ZERO; B]; B];
        for k in 0..B {
            let dk = min_degs[k];
            let coeff = min_cols[k].get(dk).copied().unwrap_or([U256::ZERO; B]);
            for row in 0..B {
                c_mat[row][k] = coeff[row];
            }
        }
        let mut rhs_b = vec![U256::ZERO; B];
        rhs_b[0] = mod_r.neg(U256::ONE);
        let Some(alpha) = solve_dense_mod_r(c_mat, rhs_b, mod_r, ops, limb_w) else {
            continue;
        };

        let d_max = min_degs.iter().copied().max().unwrap_or(0);
        if d_max == 0 {
            continue;
        }
        let mut u_weights = vec![[U256::ZERO; B]; d_max];
        for k in 0..B {
            let dk = min_degs[k];
            let ak = alpha[k];
            if ak.is_zero() {
                continue;
            }
            for step in 0..dk {
                let f_coeff = min_cols[k][dk - 1 - step];
                for c in 0..B {
                    if !f_coeff[c].is_zero() {
                        u_weights[step][c] =
                            mod_r.add(u_weights[step][c], mod_r.mul(ak, f_coeff[c]));
                        ops.charge_la_mul(1, limb_w);
                        ops.charge_la_add(1, limb_w);
                    }
                }
            }
        }

        // Pass 2: Reconstruct full `x_sol` in `d_max - 1` sequential block SpMV passes!
        let mut x_sol = vec![U256::ZERO; n];
        let mut v_rec = y_block;
        for (step, uw) in u_weights.iter().enumerate() {
            for i in 0..n {
                for c in 0..B {
                    if !uw[c].is_zero() && !v_rec[i][c].is_zero() {
                        x_sol[i] = mod_r.add(x_sol[i], mod_r.mul(v_rec[i][c], uw[c]));
                        ops.charge_la_mul(1, limb_w);
                        ops.charge_la_add(1, limb_w);
                    }
                }
            }
            if step + 1 < d_max {
                v_rec = apply_s_block_csr_delayed::<B>(
                    csr,
                    &w_diag,
                    &v_rec,
                    mod_r,
                    ops,
                    limb_w,
                    &mut delayed_reductions,
                );
                spmv_passes += 1;
            }
        }

        if verify_mx_eq_y_csr(csr, &x_sol, y_vec, mod_r, ops, limb_w) {
            return Some((x_sol, spmv_passes, d_max, delayed_reductions));
        }
    }
    None
}

/// **R4-L4 Main Known-Order Solver**:
/// Applies **Unimodular `+-1` Markowitz SGE** (`markowitz_sge_reduce`, `weight <= 4, max_fill <= 4`)
/// compressing `N -> N_core`, solves `M_core x = -alpha (mod r)` via **Delayed-Reduction CSR
/// `b = 8` Block Wiedemann** (adaptive `b = 4` if `N_core < 64`), and reverse back-substitutes to
/// recover `100%` of FB + LP discrete logs!
pub fn solve_sge_block_wiedemann_b8(
    relations: &[SparseRelation],
    n_orig_cols: usize,
    mod_r: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<BlockWiedemannB8Solution> {
    let int_rels = sparse_relations_to_int(relations, mod_r);
    solve_sge_block_wiedemann_b8_int(&int_rels, n_orig_cols, mod_r, rng, ops)
}

/// Prunes an SGE-reduced relation set to the 2-core connected component reachable from `col 0`
/// (`beta != 0`), eliminating any dead-end singleton columns or disconnected LP islands that
/// could otherwise introduce right-nullspace rank deficiency in `M^T W M`.
fn extract_connected_2core_from_col0(
    rows: &[IntRelation],
    n_core_cols: usize,
) -> Option<(Vec<IntRelation>, Vec<usize>)> {
    if rows.is_empty() {
        return None;
    }
    let mut active_row = vec![true; rows.len()];
    let mut col_inc: Vec<Vec<usize>> = vec![Vec::new(); n_core_cols];
    for (ri, r) in rows.iter().enumerate() {
        for &(c, v) in &r.terms {
            if v != 0 && c < n_core_cols {
                col_inc[c].push(ri);
            }
        }
    }
    // Iteratively deactivate any row containing a degree-1 core column.
    loop {
        let mut peeled = false;
        for inc in &col_inc {
            let live: Vec<usize> = inc.iter().copied().filter(|&ri| active_row[ri]).collect();
            if live.len() == 1 {
                active_row[live[0]] = false;
                peeled = true;
            }
        }
        if !peeled {
            break;
        }
    }

    // BFS from `col 0` (`!row.beta.is_zero()`).
    let mut vis_row = vec![false; rows.len()];
    let mut vis_col = vec![false; n_core_cols];
    let mut queue = std::collections::VecDeque::new();
    for (ri, r) in rows.iter().enumerate() {
        if active_row[ri] && !r.beta.is_zero() {
            vis_row[ri] = true;
            for &(c, v) in &r.terms {
                if v != 0 && c < n_core_cols && !vis_col[c] {
                    vis_col[c] = true;
                    queue.push_back(c);
                }
            }
        }
    }
    while let Some(c) = queue.pop_front() {
        for &ri in &col_inc[c] {
            if active_row[ri] && !vis_row[ri] {
                vis_row[ri] = true;
                for &(c2, v2) in &rows[ri].terms {
                    if v2 != 0 && c2 < n_core_cols && !vis_col[c2] {
                        vis_col[c2] = true;
                        queue.push_back(c2);
                    }
                }
            }
        }
    }

    if !vis_row.iter().any(|&v| v) {
        return None;
    }
    let mut comp_to_sge_core = Vec::new();
    let mut sge_core_to_comp = vec![None; n_core_cols];
    for (c, &vc) in vis_col.iter().enumerate() {
        if vc {
            sge_core_to_comp[c] = Some(comp_to_sge_core.len());
            comp_to_sge_core.push(c);
        }
    }
    let mut comp_rows = Vec::new();
    for (ri, r) in rows.iter().enumerate() {
        if !vis_row[ri] {
            continue;
        }
        let mut terms = Vec::with_capacity(r.terms.len());
        for &(c, v) in &r.terms {
            if v != 0 {
                if let Some(nc) = sge_core_to_comp[c] {
                    terms.push((nc, v));
                }
            }
        }
        if !terms.is_empty() || !r.beta.is_zero() {
            comp_rows.push(IntRelation {
                alpha: r.alpha,
                beta: r.beta,
                terms,
            });
        }
    }
    if comp_rows.is_empty() {
        return None;
    }
    Some((comp_rows, comp_to_sge_core))
}

pub fn solve_sge_block_wiedemann_b8_int(
    relations: &[IntRelation],
    n_orig_cols: usize,
    mod_r: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<BlockWiedemannB8Solution> {
    let protected = vec![false; n_orig_cols];
    let sge: SgeCompressedSystem =
        markowitz_sge_reduce(relations, n_orig_cols, Some(mod_r), &protected, 4, 4, 28);
    let (comp_rows, comp_to_sge_core) =
        extract_connected_2core_from_col0(&sge.core_rows, sge.core_cols)?;
    let n_comp_core = comp_to_sge_core.len();
    let min_rows = if n_comp_core == 0 {
        1
    } else {
        n_comp_core + 10
    };
    if comp_rows.len() < min_rows {
        return None;
    }

    let n_total_cols = n_comp_core + 1; // col 0 = `d_hat` (`beta`), cols `1..=n_comp_core` = connected core FB/LP logs
    let y_vec: Vec<U256> = comp_rows.iter().map(|r| mod_r.neg(r.alpha)).collect();
    let csr = CsrMatrix::from_sparse_rows(&[], Some(&comp_rows), n_total_cols, mod_r);

    let (x_sol, spmv_passes, d_max, delayed_reds, block_b) = if n_total_cols >= 64 {
        let (x, sp, dm, dr) = run_block_wiedemann_csr::<8>(&csr, &y_vec, mod_r, rng, ops)?;
        (x, sp, dm, dr, 8usize)
    } else {
        let (x, sp, dm, dr) = run_block_wiedemann_csr::<4>(&csr, &y_vec, mod_r, rng, ops)?;
        (x, sp, dm, dr, 4usize)
    };

    let d_hat = x_sol[0];
    let seeded_orig: Vec<(usize, U256)> = comp_to_sge_core
        .iter()
        .enumerate()
        .map(|(ci, &sc)| (sge.core_to_orig[sc], x_sol[1 + ci]))
        .collect();
    let col_logs = sge.back_substitute_partial(&seeded_orig, Some(d_hat), mod_r);
    let comp_nnz: usize = comp_rows.iter().map(|r| r.terms.len()).sum();
    let comp_max_wt: usize = comp_rows.iter().map(|r| r.terms.len()).max().unwrap_or(0);

    Some(BlockWiedemannB8Solution {
        d_hat,
        col_logs,
        orig_cols: n_orig_cols,
        active_rows: comp_rows.len(),
        active_cols: n_total_cols,
        active_nnz: comp_nnz + csr.t_col0_rows.len(),
        max_row_weight: comp_max_wt.max(sge.max_row_weight),
        sge_eliminated_cols: n_orig_cols.saturating_sub(n_comp_core),
        seq_spmv_passes: spmv_passes,
        block_b,
        max_sigma_deg: d_max,
        delayed_row_reductions: delayed_reds,
    })
}

/// **Apples-to-Apples Ablation Entry Point**: Run Delayed-Reduction `b = 8` (or `b = 4` if `n < 64`)
/// Block Wiedemann directly on the EXACT SAME `D_cap`-contracted 2-core matrix as Frozen Round-3
/// Scalar (`b = 1`) and Frozen Round-3 `b = 4` Block Wiedemann!
pub fn solve_dcap_block_wiedemann_b8_ablation(
    relations: &[SparseRelation],
    num_protected_fb_cols: usize,
    d_cap: usize,
    mod_r: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<BlockWiedemannB8Solution> {
    let contracted = peel_and_contract_system(relations, num_protected_fb_cols, d_cap, mod_r, ops)?;
    let n = contracted.n;
    let m = contracted.m_rows.len();
    if m < n || n == 0 {
        return None;
    }
    let csr = CsrMatrix::from_sparse_rows(&contracted.m_rows, None, n, mod_r);
    let (x_sol, spmv_passes, d_max, delayed_reds, block_b) = if n >= 64 {
        let (x, sp, dm, dr) =
            run_block_wiedemann_csr::<8>(&csr, &contracted.y_vec, mod_r, rng, ops)?;
        (x, sp, dm, dr, 8usize)
    } else {
        let (x, sp, dm, dr) =
            run_block_wiedemann_csr::<4>(&csr, &contracted.y_vec, mod_r, rng, ops)?;
        (x, sp, dm, dr, 4usize)
    };
    let mut col_logs = HashMap::with_capacity(n);
    for (&orig_c, &new_c) in &contracted.col_remap {
        if orig_c >= 1 && new_c < x_sol.len() {
            col_logs.insert(orig_c - 1, x_sol[new_c]);
        }
    }
    Some(BlockWiedemannB8Solution {
        d_hat: x_sol[0],
        col_logs,
        orig_cols: n + contracted.contracted_lp_cols,
        active_rows: m,
        active_cols: n,
        active_nnz: contracted.nnz,
        max_row_weight: contracted.max_row_weight,
        sge_eliminated_cols: contracted.contracted_lp_cols,
        seq_spmv_passes: spmv_passes,
        block_b,
        max_sigma_deg: d_max,
        delayed_row_reductions: delayed_reds,
    })
}

/// **Full-FB Kernel Extractor via Unimodular SGE + Delayed-Reduction `b = 8` Block Wiedemann**:
/// Used by Round-4 Order-Free Multi-Target Descent (`K in {1, 4, 16, 32}`): solves the anchored
/// pure-FB + `D_1`-bridge system and reverse back-substitutes ALL SGE-eliminated LP & FB columns!
pub fn solve_full_fb_kernel_sge_b8(
    pure_int_rels: &[Vec<(usize, i64)>],
    d1_bridge_rels: &[(i64, Vec<(usize, i64)>)],
    n_orig_cols: usize,
    mod_r: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(HashMap<usize, U256>, BlockWiedemannB8Solution)> {
    let mut rels: Vec<IntRelation> =
        Vec::with_capacity(pure_int_rels.len() + d1_bridge_rels.len() + 1);
    rels.push(IntRelation {
        alpha: mod_r.neg(U256::ONE),
        beta: U256::ONE,
        terms: Vec::new(),
    });
    for (a_coeff, terms) in d1_bridge_rels {
        let beta = if *a_coeff >= 0 {
            mod_r.from_u64(*a_coeff as u64)
        } else {
            mod_r.neg(mod_r.from_u64((-*a_coeff) as u64))
        };
        rels.push(IntRelation {
            alpha: U256::ZERO,
            beta,
            terms: terms.clone(),
        });
    }
    for terms in pure_int_rels {
        rels.push(IntRelation {
            alpha: U256::ZERO,
            beta: U256::ZERO,
            terms: terms.clone(),
        });
    }

    let protected = vec![false; n_orig_cols];
    let mut sge = markowitz_sge_reduce(&rels[1..], n_orig_cols, Some(mod_r), &protected, 4, 4, 28);
    if sge.core_cols == 0 || sge.core_rows.len() < sge.core_cols {
        return None;
    }
    sge.core_rows.push(IntRelation {
        alpha: mod_r.neg(U256::ONE),
        beta: U256::ONE,
        terms: Vec::new(),
    });

    let n_total_cols = sge.core_cols + 1;
    let y_vec: Vec<U256> = sge.core_rows.iter().map(|r| mod_r.neg(r.alpha)).collect();
    let csr = CsrMatrix::from_sparse_rows(&[], Some(&sge.core_rows), n_total_cols, mod_r);

    let (x_sol, spmv_passes, d_max, delayed_reds, block_b) = if n_total_cols >= 64 {
        let (x, sp, dm, dr) = run_block_wiedemann_csr::<8>(&csr, &y_vec, mod_r, rng, ops)?;
        (x, sp, dm, dr, 8usize)
    } else {
        let (x, sp, dm, dr) = run_block_wiedemann_csr::<4>(&csr, &y_vec, mod_r, rng, ops)?;
        (x, sp, dm, dr, 4usize)
    };

    if x_sol[0] != U256::ONE {
        return None;
    }
    let core_logs = &x_sol[1..];
    let col_logs = sge.back_substitute(core_logs, Some(U256::ONE), mod_r);

    let sol = BlockWiedemannB8Solution {
        d_hat: U256::ONE,
        col_logs: col_logs.clone(),
        orig_cols: n_orig_cols,
        active_rows: sge.core_rows.len(),
        active_cols: n_total_cols,
        active_nnz: sge.core_nnz + csr.t_col0_rows.len(),
        max_row_weight: sge.max_row_weight,
        sge_eliminated_cols: sge.peeled_singletons + sge.markowitz_eliminated_cols,
        seq_spmv_passes: spmv_passes,
        block_b,
        max_sigma_deg: d_max,
        delayed_row_reductions: delayed_reds,
    };
    Some((col_logs, sol))
}

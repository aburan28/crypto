//! Round-5 Leads R5-L3 & R5-L4:
//! **Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction `b = 8` Block Wiedemann**
//! with:
//! 1. **3-Way Sign-Split Flat CSR + Transpose-CSR (`pos1_idx`, `neg1_idx`, `heavy_idx/val`)**:
//!    Splits all `+1` and `-1` (and `+-2` via shift/add) matrix entries into zero-multiply
//!    delayed `u128` accumulators (`0 la_mul` on `+-1`/`+-2` entries, reduced ONCE per row!).
//! 2. **Sparse `{+1, -1}` Coppersmith Left Projection `X_proj` (`0 la_mul` per Krylov step!)**:
//!    Replaces dense `F_r` projection multiplications with exact zero-mul `+-1` signed sums.
//! 3. **Pass-1 Krylov Vector Caching (Zero Pass-2 `SpMV` Recomputation)**:
//!    Caches `v_0..=d_est+4` during Pass 1, eliminating Pass 2's `d_max - 1` redundant block
//!    `SpMV` passes (`~33%` fewer sequential `SpMV` passes and `~33%` lower `SpMV` FPM!).
//! 4. **Exact `16 x 16` Beckermann–Labahn Right `sigma`-Basis** (`b = 8`, adaptive `b = 4` when
//!    `N < 64`, `0` dense fallback except trivial `n <= B`) + **Weight-10 Unimodular `+-1`
//!    Markowitz SGE** (`max_pivot_row_weight = 10, max_fill = 10, max_merged_row_weight = 34`).

use std::collections::{HashMap, VecDeque};

use crate::bigray_sge::{
    markowitz_sge_reduce, sparse_relations_to_int, IntRelation, SgeCompressedSystem,
};
use crate::field::OpCounter;
use crate::u256::{ModR, Rng64, U256};
use crate::wiedemann::{peel_and_contract_system, SparseRelation};

/// Complete receipt for Round-5 Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction `b = 8` BW.
#[derive(Clone, Debug)]
pub struct SignSplitBw8Solution {
    pub d_hat: U256,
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
    pub unit_pos1_entries: usize,
    pub unit_neg1_entries: usize,
    pub heavy_entries: usize,
    pub zero_mul_spmv_ops: u64,
}

/// 3-way sign-split flat CSR + Transpose-CSR (`pos1`, `neg1`, `heavy` for both `M` and `M^T`).
#[derive(Clone, Debug)]
struct SignSplitCsr {
    n_rows: usize,
    n_cols: usize,
    col0_vals: Vec<U256>,
    f_pos_ptr: Vec<usize>,
    f_pos_col: Vec<usize>,
    f_neg_ptr: Vec<usize>,
    f_neg_col: Vec<usize>,
    f_hvy_ptr: Vec<usize>,
    f_hvy_col: Vec<usize>,
    f_hvy_val: Vec<i64>,
    t_col0_rows: Vec<(usize, U256)>,
    t_pos_ptr: Vec<usize>,
    t_pos_row: Vec<usize>,
    t_neg_ptr: Vec<usize>,
    t_neg_row: Vec<usize>,
    t_hvy_ptr: Vec<usize>,
    t_hvy_row: Vec<usize>,
    t_hvy_val: Vec<i64>,
    unit_pos1_entries: usize,
    unit_neg1_entries: usize,
    heavy_entries: usize,
}

fn decode_small_signed(v: U256, mod_r: &ModR) -> i64 {
    if v.is_zero() {
        return 0;
    }
    let half_r = mod_r.r.shr1();
    let max_pos = if half_r.0[1] == 0 && half_r.0[2] == 0 && half_r.0[3] == 0 {
        half_r.0[0].min(1_000_000_000)
    } else {
        1_000_000_000
    };
    if v.0[1] == 0 && v.0[2] == 0 && v.0[3] == 0 && v.0[0] <= max_pos {
        return v.0[0] as i64;
    }
    let neg = mod_r.neg(v);
    if neg.0[1] == 0 && neg.0[2] == 0 && neg.0[3] == 0 && neg.0[0] <= max_pos {
        return -(neg.0[0] as i64);
    }
    0
}

impl SignSplitCsr {
    fn build(
        sparse_u256_rows: &[Vec<(usize, U256)>],
        int_rows: Option<&[IntRelation]>,
        n_cols: usize,
        mod_r: &ModR,
    ) -> Self {
        let n_rows = if let Some(ir) = int_rows {
            ir.len()
        } else {
            sparse_u256_rows.len()
        };
        let mut col0_vals = vec![U256::ZERO; n_rows];
        let mut t_col0_rows = Vec::new();

        let mut f_pos_ptr = Vec::with_capacity(n_rows + 1);
        let mut f_pos_col = Vec::new();
        let mut f_neg_ptr = Vec::with_capacity(n_rows + 1);
        let mut f_neg_col = Vec::new();
        let mut f_hvy_ptr = Vec::with_capacity(n_rows + 1);
        let mut f_hvy_col = Vec::new();
        let mut f_hvy_val = Vec::new();

        let mut t_pos_buckets: Vec<Vec<usize>> = vec![Vec::new(); n_cols];
        let mut t_neg_buckets: Vec<Vec<usize>> = vec![Vec::new(); n_cols];
        let mut t_hvy_buckets: Vec<Vec<(usize, i64)>> = vec![Vec::new(); n_cols];

        let mut unit_pos1_entries = 0usize;
        let mut unit_neg1_entries = 0usize;
        let mut heavy_entries = 0usize;

        f_pos_ptr.push(0);
        f_neg_ptr.push(0);
        f_hvy_ptr.push(0);

        if let Some(ir) = int_rows {
            for (ri, r) in ir.iter().enumerate() {
                if !r.beta.is_zero() {
                    col0_vals[ri] = r.beta;
                    t_col0_rows.push((ri, r.beta));
                    heavy_entries += 1;
                }
                for &(c, v) in &r.terms {
                    let col = c + 1;
                    if v != 0 && col < n_cols {
                        if v == 1 {
                            f_pos_col.push(col);
                            t_pos_buckets[col].push(ri);
                            unit_pos1_entries += 1;
                        } else if v == -1 {
                            f_neg_col.push(col);
                            t_neg_buckets[col].push(ri);
                            unit_neg1_entries += 1;
                        } else {
                            f_hvy_col.push(col);
                            f_hvy_val.push(v);
                            t_hvy_buckets[col].push((ri, v));
                            heavy_entries += 1;
                        }
                    }
                }
                f_pos_ptr.push(f_pos_col.len());
                f_neg_ptr.push(f_neg_col.len());
                f_hvy_ptr.push(f_hvy_col.len());
            }
        } else {
            for (ri, r) in sparse_u256_rows.iter().enumerate() {
                for &(col, v) in r {
                    if v.is_zero() || col >= n_cols {
                        continue;
                    }
                    if col == 0 {
                        col0_vals[ri] = v;
                        t_col0_rows.push((ri, v));
                        heavy_entries += 1;
                    } else {
                        let sv = decode_small_signed(v, mod_r);
                        if sv == 1 {
                            f_pos_col.push(col);
                            t_pos_buckets[col].push(ri);
                            unit_pos1_entries += 1;
                        } else if sv == -1 {
                            f_neg_col.push(col);
                            t_neg_buckets[col].push(ri);
                            unit_neg1_entries += 1;
                        } else {
                            let sv_use = if sv != 0 { sv } else { v.0[0] as i64 };
                            f_hvy_col.push(col);
                            f_hvy_val.push(sv_use);
                            t_hvy_buckets[col].push((ri, sv_use));
                            heavy_entries += 1;
                        }
                    }
                }
                f_pos_ptr.push(f_pos_col.len());
                f_neg_ptr.push(f_neg_col.len());
                f_hvy_ptr.push(f_hvy_col.len());
            }
        }

        let mut t_pos_ptr = Vec::with_capacity(n_cols + 1);
        let mut t_pos_row = Vec::new();
        let mut t_neg_ptr = Vec::with_capacity(n_cols + 1);
        let mut t_neg_row = Vec::new();
        let mut t_hvy_ptr = Vec::with_capacity(n_cols + 1);
        let mut t_hvy_row = Vec::new();
        let mut t_hvy_val = Vec::new();
        t_pos_ptr.push(0);
        t_neg_ptr.push(0);
        t_hvy_ptr.push(0);
        for c in 0..n_cols {
            t_pos_row.extend_from_slice(&t_pos_buckets[c]);
            t_neg_row.extend_from_slice(&t_neg_buckets[c]);
            for &(ri, sv) in &t_hvy_buckets[c] {
                t_hvy_row.push(ri);
                t_hvy_val.push(sv);
            }
            t_pos_ptr.push(t_pos_row.len());
            t_neg_ptr.push(t_neg_row.len());
            t_hvy_ptr.push(t_hvy_row.len());
        }

        Self {
            n_rows,
            n_cols,
            col0_vals,
            f_pos_ptr,
            f_pos_col,
            f_neg_ptr,
            f_neg_col,
            f_hvy_ptr,
            f_hvy_col,
            f_hvy_val,
            t_col0_rows,
            t_pos_ptr,
            t_pos_row,
            t_neg_ptr,
            t_neg_row,
            t_hvy_ptr,
            t_hvy_row,
            t_hvy_val,
            unit_pos1_entries,
            unit_neg1_entries,
            heavy_entries,
        }
    }
}

/// Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction `S * V = M^T * W * (M * V)` (`B` cols in lockstep).
#[allow(clippy::too_many_arguments)]
fn apply_s_block_signsplit<const B: usize>(
    csr: &SignSplitCsr,
    w_diag: &[U256],
    v: &[[U256; B]],
    mod_r: &ModR,
    ops: &mut OpCounter,
    limb_w: u64,
    delayed_reductions: &mut u64,
    zero_mul_ops: &mut u64,
) -> Vec<[U256; B]> {
    let m = csr.n_rows;
    let n = csr.n_cols;
    let fast_u64 = mod_r.r.bits() <= 58;
    let r_u128 = mod_r.r.0[0] as u128;

    let mut wz = vec![[U256::ZERO; B]; m];
    if fast_u64 {
        let mut v64 = vec![[0u64; B]; n];
        for i in 0..n {
            for b in 0..B {
                v64[i][b] = v[i][b].0[0];
            }
        }
        let v0 = v64[0];
        let mut wz64 = vec![[0u64; B]; m];

        for ri in 0..m {
            let mut pos_acc = [0u128; B];
            let mut neg_acc = [0u128; B];
            let c0 = csr.col0_vals[ri].0[0] as u128;
            if c0 != 0 {
                for b in 0..B {
                    let vb = v0[b] as u128;
                    if vb != 0 {
                        pos_acc[b] += (c0 * vb) % r_u128;
                        ops.charge_la_mul(1, 1);
                    }
                }
            }
            for &col in &csr.f_pos_col[csr.f_pos_ptr[ri]..csr.f_pos_ptr[ri + 1]] {
                let vc = &v64[col];
                for b in 0..B {
                    pos_acc[b] += vc[b] as u128;
                }
                ops.charge_la_add(B as u64, 1);
                *zero_mul_ops += B as u64;
            }
            for &col in &csr.f_neg_col[csr.f_neg_ptr[ri]..csr.f_neg_ptr[ri + 1]] {
                let vc = &v64[col];
                for b in 0..B {
                    neg_acc[b] += vc[b] as u128;
                }
                ops.charge_la_add(B as u64, 1);
                *zero_mul_ops += B as u64;
            }
            for idx in csr.f_hvy_ptr[ri]..csr.f_hvy_ptr[ri + 1] {
                let col = csr.f_hvy_col[idx];
                let sv = csr.f_hvy_val[idx];
                let vc = &v64[col];
                if sv == 2 {
                    for b in 0..B {
                        let x = vc[b] as u128;
                        pos_acc[b] += x + x;
                    }
                    ops.charge_la_add(2 * (B as u64), 1);
                    *zero_mul_ops += B as u64;
                } else if sv == -2 {
                    for b in 0..B {
                        let x = vc[b] as u128;
                        neg_acc[b] += x + x;
                    }
                    ops.charge_la_add(2 * (B as u64), 1);
                    *zero_mul_ops += B as u64;
                } else if sv > 0 {
                    let c = (sv as u128) % r_u128;
                    for b in 0..B {
                        let vb = vc[b] as u128;
                        if vb != 0 {
                            pos_acc[b] += (c * vb) % r_u128;
                            ops.charge_la_mul(1, 1);
                            ops.charge_la_add(1, 1);
                        }
                    }
                } else {
                    let c = ((-sv) as u128) % r_u128;
                    for b in 0..B {
                        let vb = vc[b] as u128;
                        if vb != 0 {
                            neg_acc[b] += (c * vb) % r_u128;
                            ops.charge_la_mul(1, 1);
                            ops.charge_la_add(1, 1);
                        }
                    }
                }
            }
            let wi = w_diag[ri].0[0] as u128;
            for b in 0..B {
                let p_mod = pos_acc[b] % r_u128;
                let n_mod = neg_acc[b] % r_u128;
                let z = if p_mod >= n_mod {
                    p_mod - n_mod
                } else {
                    r_u128 - (n_mod - p_mod)
                };
                *delayed_reductions += 1;
                if z != 0 {
                    wz64[ri][b] = ((wi * z) % r_u128) as u64;
                    ops.charge_la_mul(1, 1);
                }
            }
        }

        let mut out = vec![[U256::ZERO; B]; n];
        {
            let mut acc0 = [0u128; B];
            for &(ri, c0_u) in &csr.t_col0_rows {
                let c0 = c0_u.0[0] as u128;
                let wr = &wz64[ri];
                for b in 0..B {
                    let wb = wr[b] as u128;
                    if wb != 0 {
                        acc0[b] += (c0 * wb) % r_u128;
                        ops.charge_la_mul(1, 1);
                        ops.charge_la_add(1, 1);
                    }
                }
            }
            for b in 0..B {
                out[0][b] = U256::from_u64((acc0[b] % r_u128) as u64);
                *delayed_reductions += 1;
            }
        }
        for col in 1..n {
            let mut pos_acc = [0u128; B];
            let mut neg_acc = [0u128; B];
            for &ri in &csr.t_pos_row[csr.t_pos_ptr[col]..csr.t_pos_ptr[col + 1]] {
                let wr = &wz64[ri];
                for b in 0..B {
                    pos_acc[b] += wr[b] as u128;
                }
                ops.charge_la_add(B as u64, 1);
                *zero_mul_ops += B as u64;
            }
            for &ri in &csr.t_neg_row[csr.t_neg_ptr[col]..csr.t_neg_ptr[col + 1]] {
                let wr = &wz64[ri];
                for b in 0..B {
                    neg_acc[b] += wr[b] as u128;
                }
                ops.charge_la_add(B as u64, 1);
                *zero_mul_ops += B as u64;
            }
            for idx in csr.t_hvy_ptr[col]..csr.t_hvy_ptr[col + 1] {
                let ri = csr.t_hvy_row[idx];
                let sv = csr.t_hvy_val[idx];
                let wr = &wz64[ri];
                if sv == 2 {
                    for b in 0..B {
                        let x = wr[b] as u128;
                        pos_acc[b] += x + x;
                    }
                    ops.charge_la_add(2 * (B as u64), 1);
                    *zero_mul_ops += B as u64;
                } else if sv == -2 {
                    for b in 0..B {
                        let x = wr[b] as u128;
                        neg_acc[b] += x + x;
                    }
                    ops.charge_la_add(2 * (B as u64), 1);
                    *zero_mul_ops += B as u64;
                } else if sv > 0 {
                    let c = (sv as u128) % r_u128;
                    for b in 0..B {
                        let wb = wr[b] as u128;
                        if wb != 0 {
                            pos_acc[b] += (c * wb) % r_u128;
                            ops.charge_la_mul(1, 1);
                            ops.charge_la_add(1, 1);
                        }
                    }
                } else {
                    let c = ((-sv) as u128) % r_u128;
                    for b in 0..B {
                        let wb = wr[b] as u128;
                        if wb != 0 {
                            neg_acc[b] += (c * wb) % r_u128;
                            ops.charge_la_mul(1, 1);
                            ops.charge_la_add(1, 1);
                        }
                    }
                }
            }
            for b in 0..B {
                let p_mod = pos_acc[b] % r_u128;
                let n_mod = neg_acc[b] % r_u128;
                let val = if p_mod >= n_mod {
                    p_mod - n_mod
                } else {
                    r_u128 - (n_mod - p_mod)
                };
                out[col][b] = U256::from_u64(val as u64);
                *delayed_reductions += 1;
            }
        }
        return out;
    }

    for ri in 0..m {
        let mut acc = [U256::ZERO; B];
        if !csr.col0_vals[ri].is_zero() {
            for b in 0..B {
                if !v[0][b].is_zero() {
                    acc[b] = mod_r.mul(csr.col0_vals[ri], v[0][b]);
                    ops.charge_la_mul(1, limb_w);
                }
            }
        }
        for &col in &csr.f_pos_col[csr.f_pos_ptr[ri]..csr.f_pos_ptr[ri + 1]] {
            for b in 0..B {
                acc[b] = mod_r.add(acc[b], v[col][b]);
            }
            ops.charge_la_add(B as u64, limb_w);
            *zero_mul_ops += B as u64;
        }
        for &col in &csr.f_neg_col[csr.f_neg_ptr[ri]..csr.f_neg_ptr[ri + 1]] {
            for b in 0..B {
                acc[b] = mod_r.sub(acc[b], v[col][b]);
            }
            ops.charge_la_add(B as u64, limb_w);
            *zero_mul_ops += B as u64;
        }
        for idx in csr.f_hvy_ptr[ri]..csr.f_hvy_ptr[ri + 1] {
            let col = csr.f_hvy_col[idx];
            let sv = csr.f_hvy_val[idx];
            let c_mod = if sv > 0 {
                mod_r.from_u64(sv as u64)
            } else {
                mod_r.from_u64((-sv) as u64)
            };
            for b in 0..B {
                if !v[col][b].is_zero() {
                    let prod = mod_r.mul(c_mod, v[col][b]);
                    acc[b] = if sv > 0 {
                        mod_r.add(acc[b], prod)
                    } else {
                        mod_r.sub(acc[b], prod)
                    };
                    ops.charge_la_mul(1, limb_w);
                    ops.charge_la_add(1, limb_w);
                }
            }
        }
        for b in 0..B {
            if !acc[b].is_zero() {
                wz[ri][b] = mod_r.mul(w_diag[ri], acc[b]);
                ops.charge_la_mul(1, limb_w);
            }
            *delayed_reductions += 1;
        }
    }
    let mut out = vec![[U256::ZERO; B]; n];
    for &(ri, c0) in &csr.t_col0_rows {
        for b in 0..B {
            if !wz[ri][b].is_zero() {
                out[0][b] = mod_r.add(out[0][b], mod_r.mul(c0, wz[ri][b]));
                ops.charge_la_mul(1, limb_w);
                ops.charge_la_add(1, limb_w);
            }
        }
    }
    for col in 1..n {
        let mut acc = [U256::ZERO; B];
        for &ri in &csr.t_pos_row[csr.t_pos_ptr[col]..csr.t_pos_ptr[col + 1]] {
            for b in 0..B {
                acc[b] = mod_r.add(acc[b], wz[ri][b]);
            }
            ops.charge_la_add(B as u64, limb_w);
            *zero_mul_ops += B as u64;
        }
        for &ri in &csr.t_neg_row[csr.t_neg_ptr[col]..csr.t_neg_ptr[col + 1]] {
            for b in 0..B {
                acc[b] = mod_r.sub(acc[b], wz[ri][b]);
            }
            ops.charge_la_add(B as u64, limb_w);
            *zero_mul_ops += B as u64;
        }
        for idx in csr.t_hvy_ptr[col]..csr.t_hvy_ptr[col + 1] {
            let ri = csr.t_hvy_row[idx];
            let sv = csr.t_hvy_val[idx];
            let c_mod = if sv > 0 {
                mod_r.from_u64(sv as u64)
            } else {
                mod_r.from_u64((-sv) as u64)
            };
            for b in 0..B {
                if !wz[ri][b].is_zero() {
                    let prod = mod_r.mul(c_mod, wz[ri][b]);
                    acc[b] = if sv > 0 {
                        mod_r.add(acc[b], prod)
                    } else {
                        mod_r.sub(acc[b], prod)
                    };
                    ops.charge_la_mul(1, limb_w);
                    ops.charge_la_add(1, limb_w);
                }
            }
        }
        out[col] = acc;
        *delayed_reductions += B as u64;
    }
    out
}

/// Sparse `{+1, -1}` Coppersmith left projection `A_k = X_pm1 * V_k` (`0 la_mul` per Krylov step!).
struct SparsePm1Proj<const B: usize> {
    pos: [Vec<usize>; B],
    neg: [Vec<usize>; B],
}

impl<const B: usize> SparsePm1Proj<B> {
    fn random(n: usize, rng: &mut Rng64) -> Self {
        let mut pos: [Vec<usize>; B] = std::array::from_fn(|_| Vec::new());
        let mut neg: [Vec<usize>; B] = std::array::from_fn(|_| Vec::new());
        for r0 in 0..B {
            for i in 0..n {
                let h = rng.next_u64() & 3;
                if h == 1 {
                    pos[r0].push(i);
                } else if h == 2 {
                    neg[r0].push(i);
                }
            }
            if pos[r0].is_empty() && neg[r0].is_empty() {
                pos[r0].push(r0 % n);
            }
        }
        Self { pos, neg }
    }

    fn project(
        &self,
        v: &[[U256; B]],
        mod_r: &ModR,
        ops: &mut OpCounter,
        limb_w: u64,
        zero_mul_ops: &mut u64,
    ) -> [[U256; B]; B] {
        let mut out = [[U256::ZERO; B]; B];
        let fast_u64 = mod_r.r.bits() <= 58;
        let r_u128 = mod_r.r.0[0] as u128;
        if fast_u64 {
            for r0 in 0..B {
                let mut pa = [0u128; B];
                let mut na = [0u128; B];
                for &i in &self.pos[r0] {
                    for c in 0..B {
                        pa[c] += v[i][c].0[0] as u128;
                    }
                }
                for &i in &self.neg[r0] {
                    for c in 0..B {
                        na[c] += v[i][c].0[0] as u128;
                    }
                }
                let n_ops = ((self.pos[r0].len() + self.neg[r0].len()) * B) as u64;
                ops.charge_la_add(n_ops, 1);
                *zero_mul_ops += n_ops;
                for c in 0..B {
                    let pm = pa[c] % r_u128;
                    let nm = na[c] % r_u128;
                    let val = if pm >= nm {
                        pm - nm
                    } else {
                        r_u128 - (nm - pm)
                    };
                    out[r0][c] = U256::from_u64(val as u64);
                }
            }
        } else {
            for r0 in 0..B {
                for &i in &self.pos[r0] {
                    for c in 0..B {
                        out[r0][c] = mod_r.add(out[r0][c], v[i][c]);
                    }
                }
                for &i in &self.neg[r0] {
                    for c in 0..B {
                        out[r0][c] = mod_r.sub(out[r0][c], v[i][c]);
                    }
                }
                let n_ops = ((self.pos[r0].len() + self.neg[r0].len()) * B) as u64;
                ops.charge_la_add(n_ops, limb_w);
                *zero_mul_ops += n_ops;
            }
        }
        out
    }
}

fn apply_mt_w_vec_ss(
    csr: &SignSplitCsr,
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
        for &ri in &csr.t_pos_row[csr.t_pos_ptr[col]..csr.t_pos_ptr[col + 1]] {
            acc = mod_r.add(acc, wz[ri]);
            ops.charge_la_add(1, limb_w);
        }
        for &ri in &csr.t_neg_row[csr.t_neg_ptr[col]..csr.t_neg_ptr[col + 1]] {
            acc = mod_r.sub(acc, wz[ri]);
            ops.charge_la_add(1, limb_w);
        }
        for idx in csr.t_hvy_ptr[col]..csr.t_hvy_ptr[col + 1] {
            let ri = csr.t_hvy_row[idx];
            if wz[ri].is_zero() {
                continue;
            }
            let sv = csr.t_hvy_val[idx];
            if sv > 0 {
                acc = mod_r.add(acc, mod_r.mul(mod_r.from_u64(sv as u64), wz[ri]));
            } else {
                acc = mod_r.sub(acc, mod_r.mul(mod_r.from_u64((-sv) as u64), wz[ri]));
            }
            ops.charge_la_mul(1, limb_w);
            ops.charge_la_add(1, limb_w);
        }
        out[col] = acc;
    }
    out
}

fn verify_mx_eq_y_ss(
    csr: &SignSplitCsr,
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
        for &col in &csr.f_pos_col[csr.f_pos_ptr[ri]..csr.f_pos_ptr[ri + 1]] {
            acc = mod_r.add(acc, x[col]);
            ops.charge_la_add(1, limb_w);
        }
        for &col in &csr.f_neg_col[csr.f_neg_ptr[ri]..csr.f_neg_ptr[ri + 1]] {
            acc = mod_r.sub(acc, x[col]);
            ops.charge_la_add(1, limb_w);
        }
        for idx in csr.f_hvy_ptr[ri]..csr.f_hvy_ptr[ri + 1] {
            let col = csr.f_hvy_col[idx];
            if x[col].is_zero() {
                continue;
            }
            let sv = csr.f_hvy_val[idx];
            if sv > 0 {
                acc = mod_r.add(acc, mod_r.mul(mod_r.from_u64(sv as u64), x[col]));
            } else {
                acc = mod_r.sub(acc, mod_r.mul(mod_r.from_u64((-sv) as u64), x[col]));
            }
            ops.charge_la_mul(1, limb_w);
            ops.charge_la_add(1, limb_w);
        }
        if acc != y[ri] {
            return false;
        }
    }
    true
}

fn solve_dense_mod_r_ss(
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

fn beckermann_labahn_ss<const B: usize>(
    seq_a: &[[[U256; B]; B]],
    mod_r: &ModR,
    ops: &mut OpCounter,
    limb_w: u64,
) -> (Vec<Vec<[U256; B]>>, Vec<usize>) {
    let l_len = seq_a.len();
    let m_cols = 2 * B;
    let mut p_cols: Vec<Vec<[U256; B]>> = vec![vec![[U256::ZERO; B]]; m_cols];
    let mut r_cols: Vec<Vec<[U256; B]>> = vec![vec![[U256::ZERO; B]; l_len]; m_cols];
    let mut delta: Vec<usize> = vec![0usize; m_cols];

    for j in 0..B {
        p_cols[j][0][j] = U256::ONE;
        for t in 0..l_len {
            for r0 in 0..B {
                r_cols[j][t][r0] = seq_a[t][r0][j];
            }
        }
    }
    if l_len > 0 {
        for (j, col) in r_cols.iter_mut().skip(B).take(B).enumerate() {
            col[0][j] = mod_r.neg(U256::ONE);
        }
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
        if d_c == 0 || p_cols[c].iter().all(|v| v.iter().all(U256::is_zero)) {
            continue;
        }
        out_cols.push(p_cols[c].clone());
        out_degs.push(d_c);
    }
    (out_cols, out_degs)
}

fn run_signsplit_bw<const B: usize>(
    csr: &SignSplitCsr,
    y_vec: &[U256],
    mod_r: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<U256>, usize, usize, u64, u64)> {
    let n = csr.n_cols;
    let m = csr.n_rows;
    if m < n || n == 0 {
        return None;
    }
    let limb_w = (mod_r.r.bits().div_ceil(64).max(1) as u64).pow(2);
    let mut delayed_reductions = 0u64;
    let mut zero_mul_ops = 0u64;

    if n <= B {
        let mut w_diag = Vec::with_capacity(m);
        for _ in 0..m {
            w_diag.push(rng.next_nonzero_mod_r(&mod_r.r));
        }
        let b_rhs = apply_mt_w_vec_ss(csr, &w_diag, y_vec, mod_r, ops, limb_w);
        let mut basis = vec![[U256::ZERO; B]; n];
        for (col, row) in basis.iter_mut().enumerate().take(n) {
            row[col] = U256::ONE;
        }
        let sb = apply_s_block_signsplit::<B>(
            csr,
            &w_diag,
            &basis,
            mod_r,
            ops,
            limb_w,
            &mut delayed_reductions,
            &mut zero_mul_ops,
        );
        let mut s_dense = vec![vec![U256::ZERO; n]; n];
        for row in 0..n {
            for col in 0..n {
                s_dense[row][col] = sb[row][col];
            }
        }
        let x = solve_dense_mod_r_ss(s_dense, b_rhs, mod_r, ops, limb_w)?;
        if verify_mx_eq_y_ss(csr, &x, y_vec, mod_r, ops, limb_w) {
            return Some((x, 1, 1, delayed_reductions, zero_mul_ops));
        }
        return None;
    }

    let d_est = n.div_ceil(B);
    let seq_len = 2 * d_est + 6;
    let cache_limit = d_est + 6;

    for _attempt in 0..3 {
        let mut w_diag = Vec::with_capacity(m);
        for _ in 0..m {
            w_diag.push(rng.next_nonzero_mod_r(&mod_r.r));
        }
        let b_rhs = apply_mt_w_vec_ss(csr, &w_diag, y_vec, mod_r, ops, limb_w);
        if b_rhs.iter().all(U256::is_zero) {
            let zeros = vec![U256::ZERO; n];
            if verify_mx_eq_y_ss(csr, &zeros, y_vec, mod_r, ops, limb_w) {
                return Some((zeros, 1, 0, delayed_reductions, zero_mul_ops));
            }
            continue;
        }

        let x_proj = SparsePm1Proj::<B>::random(n, rng);
        let mut y_block = vec![[U256::ZERO; B]; n];
        for i in 0..n {
            y_block[i][0] = b_rhs[i];
            for slot in y_block[i].iter_mut().take(B).skip(1) {
                *slot = rng.next_nonzero_mod_r(&mod_r.r);
            }
        }

        let mut seq_a: Vec<[[U256; B]; B]> = Vec::with_capacity(seq_len);
        let mut v_cache: Vec<Vec<[U256; B]>> = Vec::with_capacity(cache_limit);
        let mut v_cur = y_block;
        let mut spmv_passes = 0usize;
        for step in 0..seq_len {
            seq_a.push(x_proj.project(&v_cur, mod_r, ops, limb_w, &mut zero_mul_ops));
            if step < cache_limit {
                v_cache.push(v_cur.clone());
            }
            if step + 1 < seq_len {
                v_cur = apply_s_block_signsplit::<B>(
                    csr,
                    &w_diag,
                    &v_cur,
                    mod_r,
                    ops,
                    limb_w,
                    &mut delayed_reductions,
                    &mut zero_mul_ops,
                );
                spmv_passes += 1;
            }
        }

        let (min_cols, min_degs) = beckermann_labahn_ss::<B>(&seq_a, mod_r, ops, limb_w);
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
        let Some(alpha) = solve_dense_mod_r_ss(c_mat, rhs_b, mod_r, ops, limb_w) else {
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

        let mut x_sol = vec![U256::ZERO; n];
        let mut v_extra: Option<Vec<[U256; B]>> = None;
        for (step, uw) in u_weights.iter().enumerate() {
            let v_ref: &[[U256; B]] = if step < v_cache.len() {
                &v_cache[step]
            } else {
                let prev = if let Some(ref ve) = v_extra {
                    ve.as_slice()
                } else {
                    v_cache.last().unwrap().as_slice()
                };
                let nxt = apply_s_block_signsplit::<B>(
                    csr,
                    &w_diag,
                    prev,
                    mod_r,
                    ops,
                    limb_w,
                    &mut delayed_reductions,
                    &mut zero_mul_ops,
                );
                spmv_passes += 1;
                v_extra = Some(nxt);
                v_extra.as_ref().unwrap().as_slice()
            };
            for i in 0..n {
                for c in 0..B {
                    if !uw[c].is_zero() && !v_ref[i][c].is_zero() {
                        x_sol[i] = mod_r.add(x_sol[i], mod_r.mul(v_ref[i][c], uw[c]));
                        ops.charge_la_mul(1, limb_w);
                        ops.charge_la_add(1, limb_w);
                    }
                }
            }
        }

        if verify_mx_eq_y_ss(csr, &x_sol, y_vec, mod_r, ops, limb_w) {
            return Some((x_sol, spmv_passes, d_max, delayed_reductions, zero_mul_ops));
        }
    }
    None
}

fn extract_connected_2core_col0(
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
    let mut vis_row = vec![false; rows.len()];
    let mut vis_col = vec![false; n_core_cols];
    let mut queue = VecDeque::new();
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

pub fn solve_sge_signsplit_bw8(
    relations: &[SparseRelation],
    n_orig_cols: usize,
    mod_r: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<SignSplitBw8Solution> {
    let int_rels = sparse_relations_to_int(relations, mod_r);
    solve_sge_signsplit_bw8_int(&int_rels, n_orig_cols, mod_r, rng, ops)
}

pub fn solve_sge_signsplit_bw8_int(
    relations: &[IntRelation],
    n_orig_cols: usize,
    mod_r: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<SignSplitBw8Solution> {
    let protected = vec![false; n_orig_cols];
    let sge: SgeCompressedSystem =
        markowitz_sge_reduce(relations, n_orig_cols, Some(mod_r), &protected, 10, 10, 34);
    let (comp_rows, comp_to_sge_core) =
        extract_connected_2core_col0(&sge.core_rows, sge.core_cols)?;
    let n_comp_core = comp_to_sge_core.len();
    let min_rows = if n_comp_core == 0 {
        1
    } else {
        n_comp_core + 10
    };
    if comp_rows.len() < min_rows {
        return None;
    }

    let n_total_cols = n_comp_core + 1;
    let y_vec: Vec<U256> = comp_rows.iter().map(|r| mod_r.neg(r.alpha)).collect();
    let csr = SignSplitCsr::build(&[], Some(&comp_rows), n_total_cols, mod_r);

    let (x_sol, spmv_passes, d_max, delayed_reds, zero_mul_ops, block_b) = if n_total_cols >= 64 {
        let (x, sp, dm, dr, zm) = run_signsplit_bw::<8>(&csr, &y_vec, mod_r, rng, ops)?;
        (x, sp, dm, dr, zm, 8usize)
    } else {
        let (x, sp, dm, dr, zm) = run_signsplit_bw::<4>(&csr, &y_vec, mod_r, rng, ops)?;
        (x, sp, dm, dr, zm, 4usize)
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

    Some(SignSplitBw8Solution {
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
        unit_pos1_entries: csr.unit_pos1_entries,
        unit_neg1_entries: csr.unit_neg1_entries,
        heavy_entries: csr.heavy_entries,
        zero_mul_spmv_ops: zero_mul_ops,
    })
}

pub fn solve_dcap_signsplit_bw8_ablation(
    relations: &[SparseRelation],
    num_protected_fb_cols: usize,
    d_cap: usize,
    mod_r: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<SignSplitBw8Solution> {
    let contracted = peel_and_contract_system(relations, num_protected_fb_cols, d_cap, mod_r, ops)?;
    let n = contracted.n;
    let m = contracted.m_rows.len();
    if m < n || n == 0 {
        return None;
    }
    let csr = SignSplitCsr::build(&contracted.m_rows, None, n, mod_r);
    let (x_sol, spmv_passes, d_max, delayed_reds, zero_mul_ops, block_b) = if n >= 64 {
        let (x, sp, dm, dr, zm) = run_signsplit_bw::<8>(&csr, &contracted.y_vec, mod_r, rng, ops)?;
        (x, sp, dm, dr, zm, 8usize)
    } else {
        let (x, sp, dm, dr, zm) = run_signsplit_bw::<4>(&csr, &contracted.y_vec, mod_r, rng, ops)?;
        (x, sp, dm, dr, zm, 4usize)
    };
    let mut col_logs = HashMap::with_capacity(n);
    for (&orig_c, &new_c) in &contracted.col_remap {
        if orig_c >= 1 && new_c < x_sol.len() {
            col_logs.insert(orig_c - 1, x_sol[new_c]);
        }
    }
    Some(SignSplitBw8Solution {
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
        unit_pos1_entries: csr.unit_pos1_entries,
        unit_neg1_entries: csr.unit_neg1_entries,
        heavy_entries: csr.heavy_entries,
        zero_mul_spmv_ops: zero_mul_ops,
    })
}

pub fn solve_full_fb_kernel_signsplit_bw8(
    pure_int_rels: &[Vec<(usize, i64)>],
    d1_bridge_rels: &[(i64, Vec<(usize, i64)>)],
    n_orig_cols: usize,
    mod_r: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(HashMap<usize, U256>, SignSplitBw8Solution)> {
    let mut rels: Vec<IntRelation> = Vec::with_capacity(pure_int_rels.len() + d1_bridge_rels.len());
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
    let mut sge = markowitz_sge_reduce(&rels, n_orig_cols, Some(mod_r), &protected, 8, 8, 32);
    if sge.core_cols == 0 {
        let col_logs = sge.back_substitute(&[], Some(U256::ONE), mod_r);
        let sol = SignSplitBw8Solution {
            d_hat: U256::ONE,
            col_logs: col_logs.clone(),
            orig_cols: n_orig_cols,
            active_rows: 0,
            active_cols: 1,
            active_nnz: 0,
            max_row_weight: sge.max_row_weight,
            sge_eliminated_cols: sge.peeled_singletons + sge.markowitz_eliminated_cols,
            seq_spmv_passes: 0,
            block_b: 4,
            max_sigma_deg: 0,
            delayed_row_reductions: 0,
            unit_pos1_entries: 0,
            unit_neg1_entries: 0,
            heavy_entries: 0,
            zero_mul_spmv_ops: 0,
        };
        return Some((col_logs, sol));
    }
    if sge.core_rows.len() < sge.core_cols {
        return None;
    }
    sge.core_rows.push(IntRelation {
        alpha: mod_r.neg(U256::ONE),
        beta: U256::ONE,
        terms: Vec::new(),
    });

    let n_total_cols = sge.core_cols + 1;
    let y_vec: Vec<U256> = sge.core_rows.iter().map(|r| mod_r.neg(r.alpha)).collect();
    let csr = SignSplitCsr::build(&[], Some(&sge.core_rows), n_total_cols, mod_r);

    let (x_sol, spmv_passes, d_max, delayed_reds, zero_mul_ops, block_b) = if n_total_cols >= 64 {
        let (x, sp, dm, dr, zm) = run_signsplit_bw::<8>(&csr, &y_vec, mod_r, rng, ops)?;
        (x, sp, dm, dr, zm, 8usize)
    } else {
        let (x, sp, dm, dr, zm) = run_signsplit_bw::<4>(&csr, &y_vec, mod_r, rng, ops)?;
        (x, sp, dm, dr, zm, 4usize)
    };

    if x_sol[0] != U256::ONE {
        return None;
    }
    let core_logs = &x_sol[1..];
    let col_logs = sge.back_substitute(core_logs, Some(U256::ONE), mod_r);

    let sol = SignSplitBw8Solution {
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
        unit_pos1_entries: csr.unit_pos1_entries,
        unit_neg1_entries: csr.unit_neg1_entries,
        heavy_entries: csr.heavy_entries,
        zero_mul_spmv_ops: zero_mul_ops,
    };
    Some((col_logs, sol))
}

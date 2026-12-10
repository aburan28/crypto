//! Lead R3-L4: Pure-Rust Block Wiedemann (`b = 4` Multi-Sequence Krylov + Beckermann-Labahn
//! Matrix Berlekamp-Massey over `F_r^{4x4}[x]`) and Order-Free (`r = None`) Full-Kernel
//! Multi-Target (`K in {1, 4, 16}`) Algebraic Descent on `Jac(C_3)(F_p)`.
//!
//! - Cuts sequential `SpMV` Krylov depth by `~4x` (`L_seq ~ n/2` vs `2n` for scalar Wiedemann)
//!   and recovers the ENTIRE discrete-log vector `ell in (Z/rZ)^n` in one solve.
//! - Enables `O(1)`-LA multi-target solving: build relations + Order-Free CRT `ord(D_1)` +
//!   Block Wiedemann FB/LP discrete-log table ONCE, then descend `K in {1, 4, 16}` coordinate-only
//!   targets `[d_k] D_1 == Q_k` with zero additional linear algebra!

use std::collections::{HashMap, VecDeque};

use crate::curve::{Genus3Curve, MumfordDiv3};
use crate::field::{
    add_mod_u128, inv_mod_u128, mul_mod_u128, neg_mod_u128, sub_mod_u128, Fp, OpCount, QuadTable,
    Rng64,
};
use crate::linalg::{
    build_rows_bounded_2core, build_rows_spanning_tree, peel_1core,
    recover_order_from_integer_lattice, solve_relation_system, LaStats, LaVariant, RawRel,
    SparseRow,
};
use crate::solvers::fb_size_g3;
use crate::splitting::solve_quadratic;

const B: usize = 4;
const NONE_COL: u32 = u32::MAX;

/// Telemetry for Block Wiedemann (`b = 4`) vs Scalar Wiedemann head-to-head benchmarking.
#[derive(Clone, Debug, Default)]
pub struct BlockWiedemannStats {
    pub active_rows: usize,
    pub active_cols: usize,
    pub matrix_nnz: usize,
    pub contracted_lp_cols: usize,
    pub block_width: usize,
    pub krylov_seq_len: usize,
    pub horner_spmv_steps: usize,
    pub total_seq_spmv_passes: usize,
    pub scalar_equiv_spmv_passes: usize,
    pub solved: bool,
    pub residual_verified: bool,
    pub la_ops: OpCount,
}

#[inline]
fn spmv_block(
    rows: &[SparseRow],
    v: &[[u128; B]],
    out: &mut [[u128; B]],
    r: u128,
    r_minus_1: u128,
    ops: &mut OpCount,
) {
    for ((terms, _), dst) in rows.iter().zip(out.iter_mut()) {
        let mut acc = [0u128; B];
        for &(c, val) in terms {
            let vc = v[c as usize];
            if val == 1 {
                for l in 0..B {
                    ops.fadd += 1;
                    acc[l] = add_mod_u128(acc[l], vc[l], r);
                }
            } else if val == r_minus_1 {
                for l in 0..B {
                    ops.fadd += 1;
                    acc[l] = sub_mod_u128(acc[l], vc[l], r);
                }
            } else {
                for l in 0..B {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    acc[l] = add_mod_u128(acc[l], mul_mod_u128(val, vc[l], r), r);
                }
            }
        }
        *dst = acc;
    }
}

#[inline]
fn spmv_transpose_block(
    rows: &[SparseRow],
    u: &[[u128; B]],
    out: &mut [[u128; B]],
    r: u128,
    r_minus_1: u128,
    ops: &mut OpCount,
) {
    for x in out.iter_mut() {
        *x = [0u128; B];
    }
    for ((terms, _), &ui) in rows.iter().zip(u.iter()) {
        if ui == [0u128; B] {
            continue;
        }
        for &(c, val) in terms {
            let dst = &mut out[c as usize];
            if val == 1 {
                for l in 0..B {
                    ops.fadd += 1;
                    dst[l] = add_mod_u128(dst[l], ui[l], r);
                }
            } else if val == r_minus_1 {
                for l in 0..B {
                    ops.fadd += 1;
                    dst[l] = sub_mod_u128(dst[l], ui[l], r);
                }
            } else {
                for l in 0..B {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    dst[l] = add_mod_u128(dst[l], mul_mod_u128(val, ui[l], r), r);
                }
            }
        }
    }
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn apply_m_block(
    rows: &[SparseRow],
    diag: &[u128],
    v: &[[u128; B]],
    tmp: &mut [[u128; B]],
    out: &mut [[u128; B]],
    r: u128,
    r_minus_1: u128,
    ops: &mut OpCount,
) {
    spmv_block(rows, v, tmp, r, r_minus_1, ops);
    for (t, &di) in tmp.iter_mut().zip(diag.iter()) {
        for x in t.iter_mut() {
            ops.fmul += 1;
            *x = mul_mod_u128(*x, di, r);
        }
    }
    spmv_transpose_block(rows, tmp, out, r, r_minus_1, ops);
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn apply_m_vec(
    rows: &[SparseRow],
    diag: &[u128],
    v: &[u128],
    tmp: &mut [u128],
    out: &mut [u128],
    r: u128,
    r_minus_1: u128,
    ops: &mut OpCount,
) {
    for ((terms, _), dst) in rows.iter().zip(tmp.iter_mut()) {
        let mut acc = 0u128;
        for &(c, val) in terms {
            let vc = v[c as usize];
            if val == 1 {
                ops.fadd += 1;
                acc = add_mod_u128(acc, vc, r);
            } else if val == r_minus_1 {
                ops.fadd += 1;
                acc = sub_mod_u128(acc, vc, r);
            } else {
                ops.fmul += 1;
                ops.fadd += 1;
                acc = add_mod_u128(acc, mul_mod_u128(val, vc, r), r);
            }
        }
        *dst = acc;
    }
    for (t, &di) in tmp.iter_mut().zip(diag.iter()) {
        ops.fmul += 1;
        *t = mul_mod_u128(*t, di, r);
    }
    for x in out.iter_mut() {
        *x = 0;
    }
    for ((terms, _), &ui) in rows.iter().zip(tmp.iter()) {
        if ui == 0 {
            continue;
        }
        for &(c, val) in terms {
            let dst = &mut out[c as usize];
            if val == 1 {
                ops.fadd += 1;
                *dst = add_mod_u128(*dst, ui, r);
            } else if val == r_minus_1 {
                ops.fadd += 1;
                *dst = sub_mod_u128(*dst, ui, r);
            } else {
                ops.fmul += 1;
                ops.fadd += 1;
                *dst = add_mod_u128(*dst, mul_mod_u128(val, ui, r), r);
            }
        }
    }
}

/// Solve `4x4` linear system `mat * w = rhs (mod r)` via Gaussian elimination.
fn solve_4x4_mod_r(
    mut mat: [[u128; B]; B],
    mut rhs: [u128; B],
    r: u128,
    ops: &mut OpCount,
) -> Option<[u128; B]> {
    for col in 0..B {
        let piv = (col..B).find(|&row| mat[row][col] != 0)?;
        if piv != col {
            mat.swap(col, piv);
            rhs.swap(col, piv);
        }
        ops.finv += 1;
        let inv = inv_mod_u128(mat[col][col], r);
        for cell in mat[col].iter_mut().skip(col) {
            ops.fmul += 1;
            *cell = mul_mod_u128(*cell, inv, r);
        }
        ops.fmul += 1;
        rhs[col] = mul_mod_u128(rhs[col], inv, r);

        for row in 0..B {
            if row == col || mat[row][col] == 0 {
                continue;
            }
            let f = mat[row][col];
            for j in col..B {
                ops.fmul += 1;
                ops.fadd += 1;
                mat[row][j] = sub_mod_u128(mat[row][j], mul_mod_u128(f, mat[col][j], r), r);
            }
            ops.fmul += 1;
            ops.fadd += 1;
            rhs[row] = sub_mod_u128(rhs[row], mul_mod_u128(f, rhs[col], r), r);
        }
    }
    Some(rhs)
}

/// Beckermann-Labahn Matrix Berlekamp-Massey (`sigma`-basis) over `F_r^{4x4}[z]`.
/// Given `S_0, ..., S_{L-1} in F_r^{4x4}`, computes 4 minimal-degree right-generator columns
/// `F^{(m)}(z) = sum_{j=0}^{d_m} f^{(m)}_j z^j` satisfying `sum_{j=0}^{d_m} S_{k-j} f^{(m)}_j = 0`
/// for all `k in d_m .. L - 1`.
fn matrix_berlekamp_massey_b4(
    seq: &[[[u128; B]; B]],
    r: u128,
    ops: &mut OpCount,
) -> [(Vec<[u128; B]>, usize); B] {
    let l_seq = seq.len();
    let cols = 2 * B;
    let mut top: Vec<Vec<[u128; B]>> = vec![Vec::new(); cols];
    let mut bot: Vec<Vec<[u128; B]>> = vec![Vec::new(); cols];
    let mut delta: [i32; 2 * B] = [0, 0, 0, 0, 1, 1, 1, 1];

    for i in 0..B {
        let mut e = [0u128; B];
        e[i] = 1;
        top[i].push(e);
        bot[B + i].push(e);
    }

    for k in 0..l_seq {
        // Compute 4-vector discrepancy at order k: [z^k](S(z) * top[c](z) - bot[c](z))
        let mut disc = [[0u128; B]; 2 * B];
        for c in 0..cols {
            let mut acc = [0u128; B];
            let max_j = k.min(top[c].len().saturating_sub(1));
            if !top[c].is_empty() {
                for j in 0..=max_j {
                    let tj = top[c][j];
                    if tj == [0u128; B] {
                        continue;
                    }
                    let sm = &seq[k - j];
                    for row in 0..B {
                        for col_s in 0..B {
                            let tv = tj[col_s];
                            if tv != 0 {
                                ops.fmul += 1;
                                ops.fadd += 1;
                                acc[row] =
                                    add_mod_u128(acc[row], mul_mod_u128(sm[row][col_s], tv, r), r);
                            }
                        }
                    }
                }
            }
            if k < bot[c].len() {
                for row in 0..B {
                    let bv = bot[c][k][row];
                    if bv != 0 {
                        ops.fadd += 1;
                        acc[row] = sub_mod_u128(acc[row], bv, r);
                    }
                }
            }
            disc[c] = acc;
        }

        // Eliminate each of the B rows in order, selecting minimum-delta pivot:
        for row in 0..B {
            let mut piv_opt: Option<usize> = None;
            for c in 0..cols {
                if disc[c][row] != 0 {
                    match piv_opt {
                        None => piv_opt = Some(c),
                        Some(best) if delta[c] < delta[best] => piv_opt = Some(c),
                        _ => {}
                    }
                }
            }
            let Some(p_c) = piv_opt else {
                continue;
            };
            ops.finv += 1;
            let piv_inv = inv_mod_u128(disc[p_c][row], r);

            for c in 0..cols {
                if c == p_c || disc[c][row] == 0 {
                    continue;
                }
                ops.fmul += 1;
                let fac = mul_mod_u128(disc[c][row], piv_inv, r);

                // top[c] -= fac * top[p_c]
                let p_top_len = top[p_c].len();
                if top[c].len() < p_top_len {
                    top[c].resize(p_top_len, [0u128; B]);
                }
                for j in 0..p_top_len {
                    for e in 0..B {
                        let pv = top[p_c][j][e];
                        if pv != 0 {
                            ops.fmul += 1;
                            ops.fadd += 1;
                            top[c][j][e] = sub_mod_u128(top[c][j][e], mul_mod_u128(fac, pv, r), r);
                        }
                    }
                }
                // bot[c] -= fac * bot[p_c]
                let p_bot_len = bot[p_c].len();
                if bot[c].len() < p_bot_len {
                    bot[c].resize(p_bot_len, [0u128; B]);
                }
                for j in 0..p_bot_len {
                    for e in 0..B {
                        let pv = bot[p_c][j][e];
                        if pv != 0 {
                            ops.fmul += 1;
                            ops.fadd += 1;
                            bot[c][j][e] = sub_mod_u128(bot[c][j][e], mul_mod_u128(fac, pv, r), r);
                        }
                    }
                }
                // disc[c] -= fac * disc[p_c]
                for rr in row..B {
                    let pv = disc[p_c][rr];
                    if pv != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        disc[c][rr] = sub_mod_u128(disc[c][rr], mul_mod_u128(fac, pv, r), r);
                    }
                }
            }

            // Multiply pivot column by z and increment delta:
            top[p_c].insert(0, [0u128; B]);
            bot[p_c].insert(0, [0u128; B]);
            delta[p_c] += 1;
            disc[p_c] = [0u128; B];
        }
    }

    // Select the 4 columns with minimal delta:
    let mut order: Vec<usize> = (0..cols).collect();
    order.sort_by_key(|&c| delta[c]);
    let mut out: [(Vec<[u128; B]>, usize); B] = Default::default();
    for m in 0..B {
        let c = order[m];
        let dm = delta[c].max(0) as usize;
        let mut poly = std::mem::take(&mut top[c]);
        if poly.len() <= dm {
            poly.resize(dm + 1, [0u128; B]);
        }
        out[m] = (poly, dm);
    }
    out
}

/// Pure-Rust Block Wiedemann (`b = 4`) full-vector solver for overdetermined consistent
/// sparse linear systems `A * x = rhs (mod r)` (`rows.len() >= ncols`).
/// Recovers the COMPLETE solution vector `x in F_r^{ncols}` and verifies `A * x == rhs`.
pub fn solve_block_wiedemann_full(
    rows: &[SparseRow],
    ncols: usize,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> (Option<Vec<u128>>, BlockWiedemannStats) {
    let nr = rows.len();
    let nnz: usize = rows.iter().map(|(t, _)| t.len()).sum();
    let mut st = BlockWiedemannStats {
        active_rows: nr,
        active_cols: ncols,
        matrix_nnz: nnz,
        block_width: B,
        scalar_equiv_spmv_passes: 2 * ncols + 4,
        ..Default::default()
    };
    if nr < ncols || ncols == 0 {
        return (None, st);
    }

    let r_minus_1 = r - 1;
    let l_seq = 2 * ncols.div_ceil(B) + 12;
    let op_start = *ops;

    for _attempt in 0..2 {
        let diag: Vec<u128> = (0..nr).map(|_| rng.gen_nonzero_u128(r)).collect();
        // Compute y_0 = A^T D rhs:
        let mut tmp_v = vec![0u128; nr];
        for ((dst, (_, rhs)), &di) in tmp_v.iter_mut().zip(rows.iter()).zip(diag.iter()) {
            ops.fmul += 1;
            *dst = mul_mod_u128(*rhs, di, r);
        }
        let mut y0 = vec![0u128; ncols];
        for ((terms, _), &ui) in rows.iter().zip(tmp_v.iter()) {
            if ui == 0 {
                continue;
            }
            for &(c, val) in terms {
                if val == 1 {
                    ops.fadd += 1;
                    y0[c as usize] = add_mod_u128(y0[c as usize], ui, r);
                } else if val == r_minus_1 {
                    ops.fadd += 1;
                    y0[c as usize] = sub_mod_u128(y0[c as usize], ui, r);
                } else {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    y0[c as usize] = add_mod_u128(y0[c as usize], mul_mod_u128(val, ui, r), r);
                }
            }
        }
        if y0.iter().all(|&x| x == 0) {
            st.solved = true;
            st.residual_verified = true;
            st.la_ops = *ops - op_start;
            return (Some(vec![0u128; ncols]), st);
        }

        // Build Y = [y_0 | rand | rand | rand] and random projection X in F_r^{ncols x 4}:
        let mut y_blk = vec![[0u128; B]; ncols];
        let mut x_proj = vec![[0u128; B]; ncols];
        for i in 0..ncols {
            y_blk[i][0] = y0[i];
            for cell in y_blk[i].iter_mut().skip(1) {
                *cell = rng.gen_nonzero_u128(r);
            }
            for cell in x_proj[i].iter_mut() {
                *cell = rng.gen_nonzero_u128(r);
            }
        }

        // Generate 4x4 Krylov sequence S_k = X^T M^k Y for k = 0 .. l_seq:
        let mut seq = Vec::with_capacity(l_seq);
        let mut cur = y_blk.clone();
        let mut nxt = vec![[0u128; B]; ncols];
        let mut tmp_blk = vec![[0u128; B]; nr];
        for k in 0..l_seq {
            let mut sk = [[0u128; B]; B];
            for i in 0..ncols {
                let xi = x_proj[i];
                let ci = cur[i];
                for a in 0..B {
                    let xa = xi[a];
                    for b in 0..B {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        sk[a][b] = add_mod_u128(sk[a][b], mul_mod_u128(xa, ci[b], r), r);
                    }
                }
            }
            seq.push(sk);
            if k + 1 < l_seq {
                apply_m_block(rows, &diag, &cur, &mut tmp_blk, &mut nxt, r, r_minus_1, ops);
                std::mem::swap(&mut cur, &mut nxt);
            }
        }

        // Matrix Berlekamp-Massey over F_r^{4x4}[z]:
        let basis = matrix_berlekamp_massey_b4(&seq, r, ops);

        // Extract leading-term matrix L_mat[:, m] = f^{(m)}_{d_m} and solve L_mat * w = e_0:
        let mut l_mat = [[0u128; B]; B];
        let mut d_max = 0usize;
        for m in 0..B {
            let (ref poly, dm) = basis[m];
            d_max = d_max.max(dm);
            for row in 0..B {
                l_mat[row][m] = poly[dm][row];
            }
        }
        let Some(w) = solve_4x4_mod_r(l_mat, [1, 0, 0, 0], r, ops) else {
            continue;
        };
        if d_max == 0 {
            continue;
        }

        // Combine coefficient vectors c_t = sum_{m: d_m >= t+1} w_m * f^{(m)}_{d_m - 1 - t}
        // and evaluate x = -sum_{t=0}^{d_max - 1} M^t (Y * c_t) by Horner's rule:
        let mut coeff_t = vec![[0u128; B]; d_max];
        for m in 0..B {
            let wm = w[m];
            if wm == 0 {
                continue;
            }
            let (ref poly, dm) = basis[m];
            for (j, poly_j) in poly.iter().enumerate().take(dm) {
                let t = dm - 1 - j;
                for (e, &v) in poly_j.iter().enumerate() {
                    if v != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        coeff_t[t][e] = add_mod_u128(coeff_t[t][e], mul_mod_u128(wm, v, r), r);
                    }
                }
            }
        }

        let mut acc = vec![0u128; ncols];
        let mut nxt_v = vec![0u128; ncols];
        for t in (0..d_max).rev() {
            if t + 1 < d_max {
                apply_m_vec(rows, &diag, &acc, &mut tmp_v, &mut nxt_v, r, r_minus_1, ops);
                std::mem::swap(&mut acc, &mut nxt_v);
            }
            let ct = coeff_t[t];
            for i in 0..ncols {
                let yi = y_blk[i];
                let mut s = acc[i];
                for e in 0..B {
                    if ct[e] != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        s = add_mod_u128(s, mul_mod_u128(yi[e], ct[e], r), r);
                    }
                }
                acc[i] = s;
            }
        }
        for v in &mut acc {
            *v = neg_mod_u128(*v, r);
        }

        // Exact residual check A * acc == rhs (mod r):
        let mut all_ok = true;
        for (terms, rhs) in rows {
            let mut s = 0u128;
            for &(c, val) in terms {
                ops.fmul += 1;
                ops.fadd += 1;
                s = add_mod_u128(s, mul_mod_u128(val, acc[c as usize], r), r);
            }
            if s != *rhs {
                all_ok = false;
                break;
            }
        }

        st.krylov_seq_len = l_seq;
        st.horner_spmv_steps = d_max.saturating_sub(1);
        st.total_seq_spmv_passes = l_seq + st.horner_spmv_steps;
        st.la_ops = *ops - op_start;
        if all_ok {
            st.solved = true;
            st.residual_verified = true;
            return (Some(acc), st);
        }
    }

    st.la_ops = *ops - op_start;
    (None, st)
}

/// Unified Block-Wiedemann (`b = 4`) solver on a `RawRel` system (supporting `SpanningTreeGttd`,
/// `Implicit2Core`, and `Bounded2Core { d_cap }`) returning `(d_opt, BlockWiedemannStats)`.
pub fn solve_relation_system_block_wiedemann(
    variant: LaVariant,
    rels: &[RawRel],
    fb_cols: usize,
    n_lp_verts: usize,
    r: u128,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> (Option<u128>, BlockWiedemannStats) {
    let op_start = *ops;
    let (core_rows, core_cols, core_tcol, contracted) = match variant {
        LaVariant::SpanningTreeGttd => {
            let tcol = fb_cols as u32;
            let cyc = build_rows_spanning_tree(rels, n_lp_verts, tcol, r, ops);
            let (rows, cols, tc) = peel_1core(&cyc, fb_cols + 1, tcol, ops);
            (rows, cols, tc, 0)
        }
        LaVariant::Implicit2Core => build_rows_bounded_2core(rels, fb_cols, n_lp_verts, 1, r, ops),
        LaVariant::Bounded2Core { d_cap } => {
            build_rows_bounded_2core(rels, fb_cols, n_lp_verts, d_cap, r, ops)
        }
    };
    let (sol_opt, mut st) = solve_block_wiedemann_full(&core_rows, core_cols, r, rng, ops);
    st.contracted_lp_cols = contracted;
    st.la_ops = *ops - op_start;
    let d_opt = sol_opt.map(|x| x[core_tcol as usize]);
    (d_opt, st)
}

// ── Lead R3-L4b: Order-Free Full-Kernel Multi-Target (K in {1, 4, 16}) Descent ──

#[derive(Clone, Debug, Default)]
pub struct MultiTargetOrderFreeReceipt {
    pub p: u64,
    pub num_targets: usize,
    pub targets_verified: usize,
    pub r_recovered: Option<u128>,
    pub crt_primes_used: usize,
    pub fb_size: usize,
    pub relations_collected: usize,
    pub setup_ops: OpCount,
    pub rel_ops: OpCount,
    pub crt_order_ops: OpCount,
    pub kernel_bw_ops: OpCount,
    pub descent_ops: OpCount,
    pub verify_ops: OpCount,
    pub total_ops: OpCount,
    pub bw_stats: BlockWiedemannStats,
    pub scalar_wiedemann_equiv_la_fpm: u64,
    pub recovered_ds: Vec<u128>,
}

impl MultiTargetOrderFreeReceipt {
    pub fn total_fpm(&self) -> u64 {
        self.total_ops.fpm()
    }

    pub fn fpm_per_target(&self) -> f64 {
        if self.num_targets == 0 {
            0.0
        } else {
            (self.total_fpm() as f64) / (self.num_targets as f64)
        }
    }
}

/// Build spanning-tree expressions `beta[v]` over `Z/rZ` for every component-0 LP vertex `v`
/// so once Block Wiedemann recovers `ell_fb`, every LP vertex's discrete log `ell_lp[v]` is
/// immediately available for `O(1)`-LA multi-target descent!
fn compute_lp_logs_from_fb(
    hom_rels: &[RawRel],
    n_lp_verts: usize,
    ell_fb: &[u128],
    r: u128,
    ops: &mut OpCount,
) -> Vec<Option<u128>> {
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n_lp_verts];
    for (idx, rel) in hom_rels.iter().enumerate() {
        if rel.nlp > 0 {
            let (a, _, b, _) = rel.lp_endpoints();
            if a != b {
                adj[a as usize].push(idx);
                adj[b as usize].push(idx);
            }
        }
    }
    let mut ell_lp: Vec<Option<u128>> = vec![None; n_lp_verts];
    ell_lp[0] = Some(0);
    let mut q = VecDeque::new();
    q.push_back(0u32);

    while let Some(u) = q.pop_front() {
        let lu = ell_lp[u as usize].unwrap();
        for &ei in &adj[u as usize] {
            let rel = &hom_rels[ei];
            let (a, sa, b, sb) = rel.lp_endpoints();
            if a == b {
                continue;
            }
            let (v, sv, su) = if a == u { (b, sb, sa) } else { (a, sa, sb) };
            if ell_lp[v as usize].is_some() {
                continue;
            }
            // Relation: sum_{fb} m_c ell_c + su * lu + sv * lv == 0 (mod r)
            let mut s = 0u128;
            for &(c, m) in &rel.fb {
                let ec = ell_fb[c as usize];
                if m > 0 {
                    for _ in 0..m {
                        ops.fadd += 1;
                        s = add_mod_u128(s, ec, r);
                    }
                } else {
                    for _ in 0..(-m) {
                        ops.fadd += 1;
                        s = sub_mod_u128(s, ec, r);
                    }
                }
            }
            if u != 0 {
                ops.fadd += 1;
                s = if su > 0 {
                    add_mod_u128(s, lu, r)
                } else {
                    sub_mod_u128(s, lu, r)
                };
            }
            // sv * lv = -s => lv = -s if sv > 0 else +s
            let lv = if sv > 0 { neg_mod_u128(s, r) } else { s };
            ell_lp[v as usize] = Some(lv);
            q.push_back(v);
        }
    }
    ell_lp
}

struct SimpleFb {
    xs: Vec<u32>,
    ys: Vec<u32>,
    col_of_x: Vec<u32>,
}

impl SimpleFb {
    fn build(curve: &Genus3Curve, target: usize, qt: &QuadTable, ops: &mut OpCount) -> Self {
        let p = curve.p;
        let half = (p - 1) / 2;
        let mut xs = Vec::with_capacity(target);
        let mut ys = Vec::with_capacity(target);
        let mut col_of_x = vec![NONE_COL; p as usize];
        for x in 0..p {
            let fx = curve.eval_f(x, ops);
            if fx == 0 {
                continue;
            }
            if let Some(mut y) = qt.sqrt_opt(fx, ops) {
                if y > half {
                    y = p - y;
                }
                let col = xs.len() as u32;
                xs.push(x as u32);
                ys.push(y as u32);
                col_of_x[x as usize] = col;
                if xs.len() >= target {
                    break;
                }
            }
        }
        Self { xs, ys, col_of_x }
    }
}

/// Sieve one degree-3 divisor `[u, v]` on odd-model `y^2 = f_7(x)` to express it as a
/// linear combination over `FB U LP_comp0` (returning `Some((fb_terms, lp_terms))`).
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn descend_single_divisor_odd_pencil(
    curve: &Genus3Curve,
    div: &MumfordDiv3,
    fb: &SimpleFb,
    qt: &QuadTable,
    lp_map: &HashMap<u32, u32>,
    ell_lp: &[Option<u128>],
    ops: &mut OpCount,
) -> Option<(Vec<(u32, i8)>, Vec<(u32, i8)>)> {
    if div.deg != 3 {
        return None;
    }
    let p = curve.p;
    let fp = Fp::new(p);
    let inv2 = p.div_ceil(2);
    let half = (p - 1) / 2;
    let u = [div.u[0], div.u[1], div.u[2], 1];
    let v = div.v;
    let q3 = fp.sub(curve.f[6], u[2], ops);
    let q2 = fp.sub(fp.sub(curve.f[5], fp.mul(u[2], q3, ops), ops), u[1], ops);

    let m = fb.xs.len();
    let mut cols = Vec::with_capacity(m);
    let mut u_vals = Vec::with_capacity(m);
    let mut v_vals = Vec::with_capacity(m);
    for (ci, &x_u32) in fb.xs.iter().enumerate() {
        let x = x_u32 as u64;
        let ux = fp.add(
            fp.mul(
                fp.add(fp.mul(fp.add(x, u[2], ops), x, ops), u[1], ops),
                x,
                ops,
            ),
            u[0],
            ops,
        );
        if ux == 0 {
            continue;
        }
        let vx = fp.add(
            fp.mul(fp.add(fp.mul(v[2], x, ops), v[1], ops), x, ops),
            v[0],
            ops,
        );
        cols.push(ci as u32);
        u_vals.push(ux);
        v_vals.push(vx);
    }
    if u_vals.is_empty() {
        return None;
    }
    let mut u_invs = vec![0u64; u_vals.len()];
    fp.batch_inv(&u_vals, &mut u_invs, ops);

    let mut buckets: HashMap<u64, Vec<(u32, bool)>> = HashMap::new();
    let mut cands = Vec::new();
    for i in 0..u_vals.len() {
        let col = cols[i];
        let y = fb.ys[col as usize] as u64;
        let vx = v_vals[i];
        let ui = u_invs[i];
        let tp = fp.mul(fp.sub(y, vx, ops), ui, ops);
        let tm = fp.neg(fp.mul(fp.add(y, vx, ops), ui, ops), ops);
        for (t, neg) in [(tp, false), (tm, true)] {
            let e = buckets.entry(t).or_default();
            e.push((col, neg));
            if e.len() == 2 {
                cands.push(t);
            }
        }
    }

    for t in cands {
        let hits = &buckets[&t];
        let nh = hits.len();
        if !(2..=4).contains(&nh) {
            continue;
        }
        let nl = 4 - nh;
        let mut hit_xs = Vec::with_capacity(nh);
        let mut fb_terms = Vec::with_capacity(nh);
        let mut dup = false;
        for &(col, neg) in hits {
            let x = fb.xs[col as usize] as u64;
            if hit_xs.contains(&x) {
                dup = true;
                break;
            }
            hit_xs.push(x);
            fb_terms.push((col, if neg { -1i8 } else { 1i8 }));
        }
        if dup {
            continue;
        }
        if nl == 0 {
            return Some((fb_terms, Vec::new()));
        }
        let t_sq = fp.sqr(t, ops);
        let e1 = fp.sub(t_sq, q3, ops);
        let mut sum_h = 0u64;
        for &hx in &hit_xs {
            sum_h = fp.add(sum_h, hx, ops);
        }
        let s_rem = fp.sub(e1, sum_h, ops);
        let lp_roots = if nl == 1 {
            vec![s_rem]
        } else {
            let e2 = fp.sub(
                fp.sub(q2, fp.dbl(fp.mul(t, v[2], ops), ops), ops),
                fp.mul(t_sq, u[2], ops),
                ops,
            );
            let prod_h = fp.mul(hit_xs[0], hit_xs[1], ops);
            let p_rem = fp.sub(fp.sub(e2, prod_h, ops), fp.mul(sum_h, s_rem, ops), ops);
            let Some((r1, r2)) = solve_quadratic(fp, fp.neg(s_rem, ops), p_rem, inv2, qt, ops)
            else {
                continue;
            };
            vec![r1, r2]
        };

        let mut lp_terms = Vec::with_capacity(lp_roots.len());
        let mut ok = true;
        for rx in lp_roots {
            if fb.col_of_x[rx as usize] != NONE_COL || hit_xs.contains(&rx) {
                ok = false;
                break;
            }
            let ux = fp.add(
                fp.mul(
                    fp.add(fp.mul(fp.add(rx, u[2], ops), rx, ops), u[1], ops),
                    rx,
                    ops,
                ),
                u[0],
                ops,
            );
            if ux == 0 {
                ok = false;
                break;
            }
            let vx = fp.add(
                fp.mul(fp.add(fp.mul(v[2], rx, ops), v[1], ops), rx, ops),
                v[0],
                ops,
            );
            let vt = fp.add(vx, fp.mul(t, ux, ops), ops);
            if vt == 0 {
                ok = false;
                break;
            }
            let Some(&vid) = lp_map.get(&(rx as u32)) else {
                ok = false;
                break;
            };
            if ell_lp[vid as usize].is_none() {
                ok = false;
                break;
            }
            let eps: i8 = if vt <= half { 1 } else { -1 };
            lp_terms.push((vid, eps));
        }
        if ok {
            return Some((fb_terms, lp_terms));
        }
    }
    None
}

/// Lead R3-L4b: Order-Free (`r = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`) HECDLP!
/// Takes ONLY `(curve, d1, targets, seed, c_base)` with ZERO supplied subgroup order:
/// 1. Harvests exact integer homogeneous relations via odd-model pencil sieve.
/// 2. Recovers exact `r = ord(D_1)` purely from the Z-relation lattice via 60-bit CRT Wiedemann.
/// 3. Runs `b = 4` Block Wiedemann ONCE on the `D_1`-anchored spanning-tree matrix to recover
///    the FULL FB + component-0 LP discrete-log table `ell`.
/// 4. Descends all `K` targets `Q_1, ..., Q_K` with zero extra LA and verifies `[d_k] D_1 == Q_k`!
pub fn solve_order_free_multi_target(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    targets: &[MumfordDiv3],
    seed: u64,
    c_base: f64,
) -> MultiTargetOrderFreeReceipt {
    let p = curve.p;
    let fp = Fp::new(p);
    let inv2 = p.div_ceil(2);
    let half = (p - 1) / 2;
    let mut rng = Rng64::new(seed ^ 0xB10C_4F0E_2026_1209);

    let mut rec = MultiTargetOrderFreeReceipt {
        p,
        num_targets: targets.len(),
        ..Default::default()
    };

    if !curve.is_valid_divisor(d1, &mut rec.verify_ops) || d1.is_identity() {
        return rec;
    }

    let qt = QuadTable::new_counted(p, &mut rec.setup_ops);
    let fb = SimpleFb::build(
        curve,
        fb_size_g3(p, c_base).clamp(12, 64),
        &qt,
        &mut rec.setup_ops,
    );
    let n_fb = fb.xs.len();
    rec.fb_size = n_fb;

    // Step 1: Collect exact integer homogeneous relations (ZERO r used!)
    let mut hom_rels: Vec<RawRel> = Vec::new();
    let mut lp_map: HashMap<u32, u32> = HashMap::new();
    let mut parent: Vec<u32> = vec![0];
    let mut edges: Vec<u32> = vec![0];
    let mut verts: Vec<u32> = vec![1];
    let mut zero_lp = 0usize;

    let find = |par: &mut [u32], mut x: u32| -> u32 {
        while par[x as usize] != x {
            let gp = par[par[x as usize] as usize];
            par[x as usize] = gp;
            x = gp;
        }
        x
    };

    let target_cycles = n_fb + 28 + n_fb / 3;
    let max_fams = (p * 10).max(1000);
    let mut fams = 0u64;

    while fams < max_fams {
        let r0 = find(&mut parent, 0) as usize;
        let cyc = zero_lp + ((edges[r0] as isize) - (verts[r0] as isize) + 1).max(0) as usize;
        if cyc >= target_cycles {
            break;
        }
        let c0 = rng.gen_range_u64(n_fb as u64) as usize;
        let mut c1 = rng.gen_range_u64(n_fb as u64) as usize;
        while c1 == c0 {
            c1 = rng.gen_range_u64(n_fb as u64) as usize;
        }
        let mut c2 = rng.gen_range_u64(n_fb as u64) as usize;
        while c2 == c0 || c2 == c1 {
            c2 = rng.gen_range_u64(n_fb as u64) as usize;
        }
        let cols3 = [c0 as u32, c1 as u32, c2 as u32];
        let mut signs3 = [1i8; 3];
        let mut ys3 = [0u64; 3];
        for k in 0..3 {
            let yp = fb.ys[cols3[k] as usize] as u64;
            if (rng.next_u64() & 1) == 1 {
                signs3[k] = -1;
                ys3[k] = p - yp;
            } else {
                signs3[k] = 1;
                ys3[k] = yp;
            }
        }
        let (x0, x1, x2) = (fb.xs[c0] as u64, fb.xs[c1] as u64, fb.xs[c2] as u64);
        let s01 = fp.add(x0, x1, &mut rec.rel_ops);
        let p01 = fp.mul(x0, x1, &mut rec.rel_ops);
        let u2 = fp.neg(fp.add(s01, x2, &mut rec.rel_ops), &mut rec.rel_ops);
        let u1 = fp.add(p01, fp.mul(s01, x2, &mut rec.rel_ops), &mut rec.rel_ops);
        let u0 = fp.neg(fp.mul(p01, x2, &mut rec.rel_ops), &mut rec.rel_ops);

        let d01 = fp.sub(x0, x1, &mut rec.rel_ops);
        let d02 = fp.sub(x0, x2, &mut rec.rel_ops);
        let d12 = fp.sub(x1, x2, &mut rec.rel_ops);
        let inv_all = fp.inv(
            fp.mul(fp.mul(d01, d02, &mut rec.rel_ops), d12, &mut rec.rel_ops),
            &mut rec.rel_ops,
        );
        let l0 = fp.mul(
            ys3[0],
            fp.mul(d12, inv_all, &mut rec.rel_ops),
            &mut rec.rel_ops,
        );
        let l1 = fp.mul(
            ys3[1],
            fp.neg(fp.mul(d02, inv_all, &mut rec.rel_ops), &mut rec.rel_ops),
            &mut rec.rel_ops,
        );
        let l2 = fp.mul(
            ys3[2],
            fp.mul(d01, inv_all, &mut rec.rel_ops),
            &mut rec.rel_ops,
        );
        let s12 = fp.add(x1, x2, &mut rec.rel_ops);
        let p12 = fp.mul(x1, x2, &mut rec.rel_ops);
        let s02 = fp.add(x0, x2, &mut rec.rel_ops);
        let p02 = fp.mul(x0, x2, &mut rec.rel_ops);
        let v2 = fp.add(fp.add(l0, l1, &mut rec.rel_ops), l2, &mut rec.rel_ops);
        let v1 = fp.neg(
            fp.add(
                fp.add(
                    fp.mul(l0, s12, &mut rec.rel_ops),
                    fp.mul(l1, s02, &mut rec.rel_ops),
                    &mut rec.rel_ops,
                ),
                fp.mul(l2, s01, &mut rec.rel_ops),
                &mut rec.rel_ops,
            ),
            &mut rec.rel_ops,
        );
        let v0 = fp.add(
            fp.add(
                fp.mul(l0, p12, &mut rec.rel_ops),
                fp.mul(l1, p02, &mut rec.rel_ops),
                &mut rec.rel_ops,
            ),
            fp.mul(l2, p01, &mut rec.rel_ops),
            &mut rec.rel_ops,
        );
        let q3 = fp.sub(curve.f[6], u2, &mut rec.rel_ops);
        let q2 = fp.sub(
            fp.sub(
                curve.f[5],
                fp.mul(u2, q3, &mut rec.rel_ops),
                &mut rec.rel_ops,
            ),
            u1,
            &mut rec.rel_ops,
        );
        fams += 1;

        let mut cols = Vec::with_capacity(n_fb);
        let mut u_vals = Vec::with_capacity(n_fb);
        let mut v_vals = Vec::with_capacity(n_fb);
        for (ci, &x_u32) in fb.xs.iter().enumerate() {
            let x = x_u32 as u64;
            let ux = fp.add(
                fp.mul(
                    fp.add(
                        fp.mul(fp.add(x, u2, &mut rec.rel_ops), x, &mut rec.rel_ops),
                        u1,
                        &mut rec.rel_ops,
                    ),
                    x,
                    &mut rec.rel_ops,
                ),
                u0,
                &mut rec.rel_ops,
            );
            if ux == 0 {
                continue;
            }
            let vx = fp.add(
                fp.mul(
                    fp.add(fp.mul(v2, x, &mut rec.rel_ops), v1, &mut rec.rel_ops),
                    x,
                    &mut rec.rel_ops,
                ),
                v0,
                &mut rec.rel_ops,
            );
            cols.push(ci as u32);
            u_vals.push(ux);
            v_vals.push(vx);
        }
        let mut u_invs = vec![0u64; u_vals.len()];
        fp.batch_inv(&u_vals, &mut u_invs, &mut rec.rel_ops);

        let mut buckets: HashMap<u64, Vec<(u32, bool)>> = HashMap::new();
        let mut cands = Vec::new();
        for i in 0..u_vals.len() {
            let col = cols[i];
            let y = fb.ys[col as usize] as u64;
            let vx = v_vals[i];
            let ui = u_invs[i];
            let tp = fp.mul(fp.sub(y, vx, &mut rec.rel_ops), ui, &mut rec.rel_ops);
            let tm = fp.neg(
                fp.mul(fp.add(y, vx, &mut rec.rel_ops), ui, &mut rec.rel_ops),
                &mut rec.rel_ops,
            );
            for (t, neg) in [(tp, false), (tm, true)] {
                let e = buckets.entry(t).or_default();
                e.push((col, neg));
                if e.len() == 2 {
                    cands.push(t);
                }
            }
        }

        for t in cands {
            let hits = &buckets[&t];
            let nh = hits.len();
            if !(2..=4).contains(&nh) {
                continue;
            }
            let nl = 4 - nh;
            let mut hit_xs = Vec::with_capacity(nh);
            let mut fb_terms = vec![
                (cols3[0], signs3[0]),
                (cols3[1], signs3[1]),
                (cols3[2], signs3[2]),
            ];
            let mut dup = false;
            for &(col, neg) in hits {
                let x = fb.xs[col as usize] as u64;
                if hit_xs.contains(&x) {
                    dup = true;
                    break;
                }
                hit_xs.push(x);
                fb_terms.push((col, if neg { -1i8 } else { 1i8 }));
            }
            if dup {
                continue;
            }
            let mut lp_arr = [(0u32, 0i8); 2];
            let mut nlp = 0usize;
            let mut ok = true;
            if nl > 0 {
                let t_sq = fp.sqr(t, &mut rec.rel_ops);
                let e1 = fp.sub(t_sq, q3, &mut rec.rel_ops);
                let mut sum_h = 0u64;
                for &hx in &hit_xs {
                    sum_h = fp.add(sum_h, hx, &mut rec.rel_ops);
                }
                let s_rem = fp.sub(e1, sum_h, &mut rec.rel_ops);
                let lp_roots = if nl == 1 {
                    vec![s_rem]
                } else {
                    let e2 = fp.sub(
                        fp.sub(
                            q2,
                            fp.dbl(fp.mul(t, v2, &mut rec.rel_ops), &mut rec.rel_ops),
                            &mut rec.rel_ops,
                        ),
                        fp.mul(t_sq, u2, &mut rec.rel_ops),
                        &mut rec.rel_ops,
                    );
                    let prod_h = fp.mul(hit_xs[0], hit_xs[1], &mut rec.rel_ops);
                    let p_rem = fp.sub(
                        fp.sub(e2, prod_h, &mut rec.rel_ops),
                        fp.mul(sum_h, s_rem, &mut rec.rel_ops),
                        &mut rec.rel_ops,
                    );
                    let Some((r1, r2)) = solve_quadratic(
                        fp,
                        fp.neg(s_rem, &mut rec.rel_ops),
                        p_rem,
                        inv2,
                        &qt,
                        &mut rec.rel_ops,
                    ) else {
                        continue;
                    };
                    vec![r1, r2]
                };
                for rx in lp_roots {
                    if fb.col_of_x[rx as usize] != NONE_COL || hit_xs.contains(&rx) {
                        ok = false;
                        break;
                    }
                    let ux = fp.add(
                        fp.mul(
                            fp.add(
                                fp.mul(fp.add(rx, u2, &mut rec.rel_ops), rx, &mut rec.rel_ops),
                                u1,
                                &mut rec.rel_ops,
                            ),
                            rx,
                            &mut rec.rel_ops,
                        ),
                        u0,
                        &mut rec.rel_ops,
                    );
                    if ux == 0 {
                        ok = false;
                        break;
                    }
                    let vx = fp.add(
                        fp.mul(
                            fp.add(fp.mul(v2, rx, &mut rec.rel_ops), v1, &mut rec.rel_ops),
                            rx,
                            &mut rec.rel_ops,
                        ),
                        v0,
                        &mut rec.rel_ops,
                    );
                    let vt = fp.add(vx, fp.mul(t, ux, &mut rec.rel_ops), &mut rec.rel_ops);
                    if vt == 0 {
                        ok = false;
                        break;
                    }
                    let eps: i8 = if vt <= half { 1 } else { -1 };
                    let vid = if let Some(&v) = lp_map.get(&(rx as u32)) {
                        v
                    } else {
                        let v = parent.len() as u32;
                        lp_map.insert(rx as u32, v);
                        parent.push(v);
                        edges.push(0);
                        verts.push(1);
                        v
                    };
                    lp_arr[nlp] = (vid, eps);
                    nlp += 1;
                }
            }
            if !ok {
                continue;
            }
            let mut rel = RawRel {
                fb: fb_terms,
                lp: lp_arr,
                nlp: nlp as u8,
                tcoef: 0,
                rhs: 0,
            };
            rel.canonicalize(None);
            if !rel.fb.is_empty() || rel.nlp > 0 {
                if rel.nlp == 0 {
                    zero_lp += 1;
                } else {
                    let (a, _, b, _) = rel.lp_endpoints();
                    let ra = find(&mut parent, a);
                    let rb = find(&mut parent, b);
                    if ra == rb {
                        edges[ra as usize] += 1;
                    } else if rb == 0 {
                        parent[ra as usize] = 0;
                        edges[0] += edges[ra as usize] + 1;
                        verts[0] += verts[ra as usize];
                    } else {
                        parent[rb as usize] = ra;
                        edges[ra as usize] += edges[rb as usize] + 1;
                        verts[ra as usize] += verts[rb as usize];
                    }
                }
                hom_rels.push(rel);
            }
        }
    }
    rec.relations_collected = hom_rels.len();

    // Step 2: Order-Free CRT Subgroup-Order Recovery (ZERO prior knowledge of r!)
    let Some((r_exact, crt_primes)) = recover_order_from_integer_lattice(
        curve,
        d1,
        &hom_rels,
        n_fb,
        parent.len(),
        &mut rng,
        &mut rec.crt_order_ops,
        &mut rec.verify_ops,
    ) else {
        rec.total_ops = rec.setup_ops + rec.rel_ops + rec.crt_order_ops + rec.verify_ops;
        return rec;
    };
    rec.r_recovered = Some(r_exact);
    rec.crt_primes_used = crt_primes;

    // Build dummy comp0 LP presence map (`Some(0)` for comp0 vertices) to anchor D_1:
    let comp0_mask: Vec<Option<u128>> = (0..parent.len())
        .map(|v| {
            if find(&mut parent, v as u32) == 0 {
                Some(0)
            } else {
                None
            }
        })
        .collect();

    // Step 3: Descend D_1 ONCE (2 independent `[a] D_1` anchor rows) + solve FULL FB vector
    // `ell_fb` via Block Wiedemann (`b = 4`) ONCE!
    let mut anchored_rels = hom_rels.clone();
    let mut gen_a = 0u128;
    let mut gen_div = MumfordDiv3::IDENTITY;
    let mut d1_anchors = 0usize;
    for _ in 0..256 {
        gen_a = add_mod_u128(gen_a, 1, r_exact);
        gen_div = if gen_a == 1 {
            *d1
        } else {
            curve.cantor_add(&gen_div, d1, &mut rec.kernel_bw_ops)
        };
        if let Some((fb_hits, lp_hits)) = descend_single_divisor_odd_pencil(
            curve,
            &gen_div,
            &fb,
            &qt,
            &lp_map,
            &comp0_mask,
            &mut rec.kernel_bw_ops,
        ) {
            let mut lp_arr = [(0u32, 0i8); 2];
            for (k, &lv) in lp_hits.iter().enumerate() {
                lp_arr[k] = lv;
            }
            let mut rel = RawRel {
                fb: fb_hits,
                lp: lp_arr,
                nlp: lp_hits.len() as u8,
                tcoef: 0,
                rhs: neg_mod_u128(gen_a % r_exact, r_exact),
            };
            rel.canonicalize(Some(r_exact));
            anchored_rels.push(rel);
            d1_anchors += 1;
            if d1_anchors >= 2 {
                break;
            }
        }
    }

    // Build FB-only spanning-tree matrix (eliminating all LP vertices so `x` is exactly `ell_fb[0..n_fb]`!):
    let cyc_rows = build_rows_spanning_tree(
        &anchored_rels,
        parent.len(),
        n_fb as u32,
        r_exact,
        &mut rec.kernel_bw_ops,
    );
    // Keep only columns 0..n_fb (tcol was unused since tcoef == 0 on all rows):
    let (sol_opt, bw_stats) =
        solve_block_wiedemann_full(&cyc_rows, n_fb, r_exact, &mut rng, &mut rec.kernel_bw_ops);
    rec.bw_stats = bw_stats;

    let Some(ell_fb) = sol_opt else {
        rec.total_ops =
            rec.setup_ops + rec.rel_ops + rec.crt_order_ops + rec.kernel_bw_ops + rec.verify_ops;
        return rec;
    };

    // Recover discrete logs of EVERY component-0 LP vertex in O(nnz) from `ell_fb`:
    let ell_lp = compute_lp_logs_from_fb(
        &hom_rels,
        parent.len(),
        &ell_fb,
        r_exact,
        &mut rec.kernel_bw_ops,
    );

    // Also measure what a single scalar Wiedemann solve would cost on the same system for comparison:
    let mut scalar_cmp_ops = OpCount::ZERO;
    let mut dummy_rng = Rng64::new(seed ^ 0x5CA1_A400);
    let _ = solve_relation_system(
        LaVariant::SpanningTreeGttd,
        &anchored_rels,
        n_fb,
        parent.len(),
        r_exact,
        &mut dummy_rng,
        &mut scalar_cmp_ops,
    );
    rec.scalar_wiedemann_equiv_la_fpm = scalar_cmp_ops.fpm();

    // Step 4: Descend ALL K targets `Q_0, ..., Q_{K-1}` using the shared `ell_fb + ell_lp` table
    // with ZERO extra linear algebra, and verify `[d_k] D_1 == Q_k` on Jac(C_3)!
    for tgt in targets {
        if !curve.is_valid_divisor(tgt, &mut rec.verify_ops) {
            continue;
        }
        if tgt.is_identity() {
            rec.recovered_ds.push(0);
            rec.targets_verified += 1;
            continue;
        }
        let mut cur_b = 0u128;
        let mut cur_div = *tgt;
        for _ in 0..256 {
            cur_b = add_mod_u128(cur_b, 1, r_exact);
            cur_div = curve.cantor_add(&cur_div, d1, &mut rec.descent_ops);
            if let Some((fb_hits, lp_hits)) = descend_single_divisor_odd_pencil(
                curve,
                &cur_div,
                &fb,
                &qt,
                &lp_map,
                &ell_lp,
                &mut rec.descent_ops,
            ) {
                // Relation: (d_k + cur_b) + sum m_c ell_fb[c] + sum s_v ell_lp[v] == 0 (mod r_exact)
                let mut sum_log = cur_b % r_exact;
                for &(c, m) in &fb_hits {
                    let ec = ell_fb[c as usize];
                    if m > 0 {
                        for _ in 0..m {
                            rec.descent_ops.fadd += 1;
                            sum_log = add_mod_u128(sum_log, ec, r_exact);
                        }
                    } else {
                        for _ in 0..(-m) {
                            rec.descent_ops.fadd += 1;
                            sum_log = sub_mod_u128(sum_log, ec, r_exact);
                        }
                    }
                }
                for &(vid, s) in &lp_hits {
                    let lv = ell_lp[vid as usize].unwrap();
                    rec.descent_ops.fadd += 1;
                    sum_log = if s > 0 {
                        add_mod_u128(sum_log, lv, r_exact)
                    } else {
                        sub_mod_u128(sum_log, lv, r_exact)
                    };
                }
                let d_hat = neg_mod_u128(sum_log, r_exact);
                if curve.scalar_mul(d1, d_hat, &mut rec.verify_ops) == *tgt {
                    rec.recovered_ds.push(d_hat);
                    rec.targets_verified += 1;
                    break;
                }
            }
        }
    }

    rec.total_ops = rec.setup_ops
        + rec.rel_ops
        + rec.crt_order_ops
        + rec.kernel_bw_ops
        + rec.descent_ops
        + rec.verify_ops;
    rec
}

/// Expose `LaStats` helper for Block Wiedemann head-to-head comparison on any `RawRel` set.
pub fn benchmark_block_vs_scalar_wiedemann(
    rels: &[RawRel],
    fb_cols: usize,
    n_lp_verts: usize,
    variant: LaVariant,
    r: u128,
    seed: u64,
) -> (
    Option<u128>,
    BlockWiedemannStats,
    Option<u128>,
    LaStats,
    OpCount,
) {
    let mut rng_bw = Rng64::new(seed ^ 0xB4B4_0001);
    let mut bw_ops = OpCount::ZERO;
    let (d_bw, bw_st) = solve_relation_system_block_wiedemann(
        variant,
        rels,
        fb_cols,
        n_lp_verts,
        r,
        &mut rng_bw,
        &mut bw_ops,
    );

    let mut rng_sc = Rng64::new(seed ^ 0x5C5C_0001);
    let mut sc_ops = OpCount::ZERO;
    let (d_sc, sc_st) = solve_relation_system(
        variant,
        rels,
        fb_cols,
        n_lp_verts,
        r,
        &mut rng_sc,
        &mut sc_ops,
    );

    (d_bw, bw_st, d_sc, sc_st, sc_ops)
}

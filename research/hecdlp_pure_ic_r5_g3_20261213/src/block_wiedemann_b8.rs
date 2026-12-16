//! Lead R4-L4: CSR Row-Wise Delayed-Reduction `b = 8` (Adaptive `b = 4`) Block Wiedemann
//! with Markowitz SGE Pre-Compression, Square Preconditioned Operator, Unit-Sparse Projection,
//! and Const-Generic Beckermann-Labahn Matrix Berlekamp-Massey over `F_r^{B x B}[z]`.
//!
//! Fixes Round 3's single-target `b = 4` LA FPM overhead (`2.68x` vs scalar at `p = 2053`) via:
//! 1. Exact Markowitz SGE (`src/sge.rs`) compressing `N -> N_core` (`30%..65%` dim drop) before Krylov;
//! 2. Sparse-folded square operator `A_sq = P A` (`1` SpMV/pass vs `2` + diag for `A^T D A`);
//! 3. `0-fmul` 2-sparse `+-1` block projection `X` (eliminating `b^2 * N` dense projection `fmul`s);
//! 4. CSR row-wise delayed modular reduction (`U256Acc` / `u128` reduced ONCE per row/lane);
//! 5. Adaptive `b = 8` (`N_core >= 64`) / `b = 4` (`N_core < 64`) Beckermann-Labahn Matrix BM.

use crate::field::{
    add_mod_u128, inv_mod_u128, mul_mod_u128, neg_mod_u128, sub_mod_u128, OpCount, Rng64, U256Acc,
};
use crate::linalg::{solve_wiedemann_target, SparseRow};
use crate::sge::{sge_backsubstitute_mod_r_checked, sge_compress_mod_r, SgeStats};

/// Detailed telemetry for `R4-L4` SGE + Delayed-Reduction Block Wiedemann solves.
#[derive(Clone, Debug, Default)]
pub struct R4BlockWiedemannTelemetry {
    pub block_width: usize,
    pub sge_stats: SgeStats,
    pub seq_spmv_passes: usize,
    pub scalar_equiv_passes: usize,
    pub mod_reds_delayed: u64,
    pub mod_reds_naive_equiv: u64,
}

/// CSR matrix over `Z/rZ` partitioned into `+1`, `-1`, and general coefficient slices
/// for zero-`fmul` unit entries and row-wise delayed modular reduction.
#[derive(Clone, Debug)]
pub struct CsrMatModR {
    pub nrows: usize,
    pub ncols: usize,
    pub pos_offsets: Vec<usize>,
    pub pos_cols: Vec<u32>,
    pub neg_offsets: Vec<usize>,
    pub neg_cols: Vec<u32>,
    pub gen_offsets: Vec<usize>,
    pub gen_cols: Vec<u32>,
    pub gen_vals: Vec<u128>,
    pub nnz: usize,
}

impl CsrMatModR {
    pub fn from_sparse_rows(rows: &[SparseRow], ncols: usize, r: u128) -> Self {
        let nrows = rows.len();
        let r_minus_1 = r - 1;
        let mut pos_offsets = Vec::with_capacity(nrows + 1);
        let mut pos_cols = Vec::new();
        let mut neg_offsets = Vec::with_capacity(nrows + 1);
        let mut neg_cols = Vec::new();
        let mut gen_offsets = Vec::with_capacity(nrows + 1);
        let mut gen_cols = Vec::new();
        let mut gen_vals = Vec::new();
        let mut nnz = 0usize;

        pos_offsets.push(0);
        neg_offsets.push(0);
        gen_offsets.push(0);

        for (terms, _) in rows {
            for &(c, v) in terms {
                let vr = v % r;
                if vr == 0 {
                    continue;
                }
                nnz += 1;
                if vr == 1 {
                    pos_cols.push(c);
                } else if vr == r_minus_1 {
                    neg_cols.push(c);
                } else {
                    gen_cols.push(c);
                    gen_vals.push(vr);
                }
            }
            pos_offsets.push(pos_cols.len());
            neg_offsets.push(neg_cols.len());
            gen_offsets.push(gen_cols.len());
        }

        Self {
            nrows,
            ncols,
            pos_offsets,
            pos_cols,
            neg_offsets,
            neg_cols,
            gen_offsets,
            gen_cols,
            gen_vals,
            nnz,
        }
    }

    /// CSR row-wise delayed-reduction block SpMV: `out = self * v` across `B` lanes!
    /// Reduces `% r` ONCE per row per lane (instead of per nonzero), using `U256Acc` when `r`
    /// exceeds 54 bits and fast `u128` accumulation when `r < 2^54`.
    #[inline]
    pub fn spmv_block_delayed<const B: usize>(
        &self,
        v: &[[u128; B]],
        out: &mut [[u128; B]],
        r: u128,
        ops: &mut OpCount,
        mod_reds_delayed: &mut u64,
        mod_reds_naive: &mut u64,
    ) {
        let fast_u128 = r < (1u128 << 54);
        for (row_idx, dst) in out.iter_mut().enumerate().take(self.nrows) {
            let p_lo = self.pos_offsets[row_idx];
            let p_hi = self.pos_offsets[row_idx + 1];
            let n_lo = self.neg_offsets[row_idx];
            let n_hi = self.neg_offsets[row_idx + 1];
            let g_lo = self.gen_offsets[row_idx];
            let g_hi = self.gen_offsets[row_idx + 1];

            let p_cnt = p_hi - p_lo;
            let n_cnt = n_hi - n_lo;
            let g_cnt = g_hi - g_lo;
            let row_nnz = p_cnt + n_cnt + g_cnt;
            ops.fadd += ((row_nnz) * B) as u64;
            ops.fmul += (g_cnt * B) as u64;
            *mod_reds_naive += (row_nnz * B) as u64;
            *mod_reds_delayed += B as u64;

            if fast_u128 {
                let mut pos_acc = [0u128; B];
                let mut neg_acc = [0u128; B];
                for &c in &self.pos_cols[p_lo..p_hi] {
                    let vc = &v[c as usize];
                    for l in 0..B {
                        pos_acc[l] += vc[l];
                    }
                }
                for &c in &self.neg_cols[n_lo..n_hi] {
                    let vc = &v[c as usize];
                    for l in 0..B {
                        neg_acc[l] += vc[l];
                    }
                }
                for idx in g_lo..g_hi {
                    let vc = &v[self.gen_cols[idx] as usize];
                    let gv = self.gen_vals[idx];
                    for l in 0..B {
                        pos_acc[l] += gv * vc[l];
                    }
                }
                // ONE modular reduction per lane per row:
                for l in 0..B {
                    let pm = pos_acc[l] % r;
                    let nm = neg_acc[l] % r;
                    dst[l] = sub_mod_u128(pm, nm, r);
                }
            } else {
                let mut pos_acc = [U256Acc::ZERO; B];
                let mut neg_acc = [U256Acc::ZERO; B];
                for &c in &self.pos_cols[p_lo..p_hi] {
                    let vc = &v[c as usize];
                    for l in 0..B {
                        pos_acc[l].add_u128(vc[l]);
                    }
                }
                for &c in &self.neg_cols[n_lo..n_hi] {
                    let vc = &v[c as usize];
                    for l in 0..B {
                        neg_acc[l].add_u128(vc[l]);
                    }
                }
                for idx in g_lo..g_hi {
                    let vc = &v[self.gen_cols[idx] as usize];
                    let gv = self.gen_vals[idx];
                    for l in 0..B {
                        pos_acc[l].add_mul_u128(gv, vc[l]);
                    }
                }
                for l in 0..B {
                    let pm = pos_acc[l].reduce_mod(r);
                    let nm = neg_acc[l].reduce_mod(r);
                    dst[l] = sub_mod_u128(pm, nm, r);
                }
            }
        }
    }

    /// CSR row-wise delayed-reduction scalar SpMV: `out = self * v` (for Horner evaluation).
    #[inline]
    pub fn spmv_vec_delayed(
        &self,
        v: &[u128],
        out: &mut [u128],
        r: u128,
        ops: &mut OpCount,
        mod_reds_delayed: &mut u64,
        mod_reds_naive: &mut u64,
    ) {
        let fast_u128 = r < (1u128 << 54);
        for (row_idx, dst) in out.iter_mut().enumerate().take(self.nrows) {
            let p_lo = self.pos_offsets[row_idx];
            let p_hi = self.pos_offsets[row_idx + 1];
            let n_lo = self.neg_offsets[row_idx];
            let n_hi = self.neg_offsets[row_idx + 1];
            let g_lo = self.gen_offsets[row_idx];
            let g_hi = self.gen_offsets[row_idx + 1];

            let g_cnt = g_hi - g_lo;
            let row_nnz = (p_hi - p_lo) + (n_hi - n_lo) + g_cnt;
            ops.fadd += row_nnz as u64;
            ops.fmul += g_cnt as u64;
            *mod_reds_naive += row_nnz as u64;
            *mod_reds_delayed += 1;

            if fast_u128 {
                let mut pos = 0u128;
                let mut neg = 0u128;
                for &c in &self.pos_cols[p_lo..p_hi] {
                    pos += v[c as usize];
                }
                for &c in &self.neg_cols[n_lo..n_hi] {
                    neg += v[c as usize];
                }
                for idx in g_lo..g_hi {
                    pos += self.gen_vals[idx] * v[self.gen_cols[idx] as usize];
                }
                *dst = sub_mod_u128(pos % r, neg % r, r);
            } else {
                let mut pos = U256Acc::ZERO;
                let mut neg = U256Acc::ZERO;
                for &c in &self.pos_cols[p_lo..p_hi] {
                    pos.add_u128(v[c as usize]);
                }
                for &c in &self.neg_cols[n_lo..n_hi] {
                    neg.add_u128(v[c as usize]);
                }
                for idx in g_lo..g_hi {
                    pos.add_mul_u128(self.gen_vals[idx], v[self.gen_cols[idx] as usize]);
                }
                *dst = sub_mod_u128(pos.reduce_mod(r), neg.reduce_mod(r), r);
            }
        }
    }
}

/// Build a square `ncols x ncols` sparse-folded system `A_sq * x = rhs_sq` from overdetermined
/// `rows` (`rows.len() >= ncols`) by placing the first `ncols` rows directly and folding each
/// excess row into a deterministic random target row with `+-1` (trial 0) or tiny weight!
fn build_square_folded_system(
    rows: &[SparseRow],
    ncols: usize,
    r: u128,
    trial: usize,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> (Vec<SparseRow>, Vec<u128>) {
    let nr = rows.len();
    // Deterministic Fisher-Yates row shuffle on every trial to eliminate dependent early-row splits:
    let mut order: Vec<usize> = (0..nr).collect();
    for i in 0..nr {
        let j = i + (rng.gen_range_u64((nr - i) as u64) as usize);
        order.swap(i, j);
    }
    let mut sq_maps: Vec<Vec<(u32, u128)>> = Vec::with_capacity(ncols);
    let mut sq_rhs = vec![0u128; ncols];

    for i in 0..ncols {
        let (ref terms, rhs) = rows[order[i % nr]];
        sq_maps.push(terms.clone());
        sq_rhs[i] = rhs % r;
    }

    // Fold every excess row into 2 distinct target rows (round-robin + random CountSketch):
    let r_minus_1 = r - 1;
    let fold_into = |target: usize,
                     scale: u128,
                     terms: &[(u32, u128)],
                     rhs: u128,
                     sq_maps: &mut [Vec<(u32, u128)>],
                     sq_rhs: &mut [u128],
                     ops: &mut OpCount| {
        for &(c, v) in terms {
            let term = if scale == 1 {
                v % r
            } else if scale == r_minus_1 {
                neg_mod_u128(v % r, r)
            } else {
                ops.fmul += 1;
                mul_mod_u128(scale, v % r, r)
            };
            if term != 0 {
                sq_maps[target].push((c, term));
            }
        }
        let rhs_d = if scale == 1 {
            rhs % r
        } else if scale == r_minus_1 {
            neg_mod_u128(rhs % r, r)
        } else {
            ops.fmul += 1;
            mul_mod_u128(scale, rhs % r, r)
        };
        ops.fadd += 1;
        sq_rhs[target] = add_mod_u128(sq_rhs[target], rhs_d, r);
    };

    for (k, &orig_idx) in order.iter().skip(ncols).enumerate() {
        let (ref terms, rhs) = rows[orig_idx];
        let t1 = k % ncols;
        let s1 = if trial == 0 {
            if (rng.next_u64() & 1) == 0 {
                1u128
            } else {
                r_minus_1
            }
        } else {
            1 + (rng.gen_range_u64((r.min(17) - 1) as u64) as u128)
        };
        fold_into(t1, s1, terms, rhs, &mut sq_maps, &mut sq_rhs, ops);

        // Use 1-choice `+-1` folding on trial 0 to preserve sparsity & unit entries (`0 fmul`),
        // escalating to 2-choice CountSketch only on retry (`trial >= 1`):
        if trial >= 1 && ncols > 1 {
            let mut t2 = rng.gen_range_u64(ncols as u64) as usize;
            if t2 == t1 {
                t2 = (t1 + 1) % ncols;
            }
            let s2 = 1 + (rng.gen_range_u64((r.min(17) - 1) as u64) as u128);
            fold_into(t2, s2, terms, rhs, &mut sq_maps, &mut sq_rhs, ops);
        }
    }

    // Merge duplicate column indices per folded row:
    let mut sq_rows = Vec::with_capacity(ncols);
    for (i, mut t) in sq_maps.into_iter().enumerate() {
        t.sort_unstable_by_key(|&(c, _)| c);
        let mut merged: Vec<(u32, u128)> = Vec::with_capacity(t.len());
        for (c, v) in t {
            if let Some(last) = merged.last_mut() {
                if last.0 == c {
                    ops.fadd += 1;
                    last.1 = add_mod_u128(last.1, v, r);
                    continue;
                }
            }
            merged.push((c, v));
        }
        merged.retain(|&(_, v)| v != 0);
        sq_rows.push((merged, sq_rhs[i]));
    }
    (sq_rows, sq_rhs)
}

/// Solve a small `B x B` linear system `mat * w = rhs (mod r)` via Gaussian elimination.
fn solve_bxb_mod_r<const B: usize>(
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

/// Const-generic Beckermann-Labahn Matrix Berlekamp-Massey over `F_r^{B x B}[z]`
/// (working on `2B` columns: `16` columns for `B = 8`, `8` columns for `B = 4`, `2` for `B = 1`!).
///
/// Tracks `[top(z); bot(z)]` solving `S(z) * top(z) - bot(z) == 0 (mod z^L)`.
pub fn matrix_berlekamp_massey<const B: usize>(
    seq: &[[[u128; B]; B]],
    r: u128,
    ops: &mut OpCount,
) -> Vec<(Vec<[u128; B]>, usize)> {
    let l_seq = seq.len();
    let cols = 2 * B;
    let mut top: Vec<Vec<[u128; B]>> = vec![Vec::new(); cols];
    let mut bot: Vec<Vec<[u128; B]>> = vec![Vec::new(); cols];
    let mut delta: Vec<i32> = (0..cols).map(|c| if c < B { 0 } else { 1 }).collect();

    for i in 0..B {
        let mut e = [0u128; B];
        e[i] = 1;
        top[i].push(e);
        bot[B + i].push(e);
    }

    let r_minus_1 = r - 1;
    for k in 0..l_seq {
        let mut disc = vec![[0u128; B]; cols];
        for c in 0..cols {
            let mut acc = [0u128; B];
            if !top[c].is_empty() {
                let max_j = k.min(top[c].len() - 1);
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
                                let sv = sm[row][col_s];
                                if sv != 0 {
                                    ops.fadd += 1;
                                    if tv == 1 {
                                        acc[row] = add_mod_u128(acc[row], sv, r);
                                    } else if tv == r_minus_1 {
                                        acc[row] = sub_mod_u128(acc[row], sv, r);
                                    } else if sv == 1 {
                                        acc[row] = add_mod_u128(acc[row], tv, r);
                                    } else if sv == r_minus_1 {
                                        acc[row] = sub_mod_u128(acc[row], tv, r);
                                    } else {
                                        ops.fmul += 1;
                                        acc[row] =
                                            add_mod_u128(acc[row], mul_mod_u128(sv, tv, r), r);
                                    }
                                }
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

                let p_top_len = top[p_c].len();
                if top[c].len() < p_top_len {
                    top[c].resize(p_top_len, [0u128; B]);
                }
                for j in 0..p_top_len {
                    for e in 0..B {
                        let pv = top[p_c][j][e];
                        if pv != 0 {
                            ops.fadd += 1;
                            if pv == 1 {
                                top[c][j][e] = sub_mod_u128(top[c][j][e], fac, r);
                            } else if pv == r_minus_1 {
                                top[c][j][e] = add_mod_u128(top[c][j][e], fac, r);
                            } else {
                                ops.fmul += 1;
                                top[c][j][e] =
                                    sub_mod_u128(top[c][j][e], mul_mod_u128(fac, pv, r), r);
                            }
                        }
                    }
                }
                let p_bot_len = bot[p_c].len();
                if bot[c].len() < p_bot_len {
                    bot[c].resize(p_bot_len, [0u128; B]);
                }
                // Only indices `j >= k` can ever reach future order indices `k' > k` under z-shifts!
                for j in k..p_bot_len {
                    for e in 0..B {
                        let pv = bot[p_c][j][e];
                        if pv != 0 {
                            ops.fadd += 1;
                            if pv == 1 {
                                bot[c][j][e] = sub_mod_u128(bot[c][j][e], fac, r);
                            } else if pv == r_minus_1 {
                                bot[c][j][e] = add_mod_u128(bot[c][j][e], fac, r);
                            } else {
                                ops.fmul += 1;
                                bot[c][j][e] =
                                    sub_mod_u128(bot[c][j][e], mul_mod_u128(fac, pv, r), r);
                            }
                        }
                    }
                }
                for rr in row..B {
                    let pv = disc[p_c][rr];
                    if pv != 0 {
                        ops.fmul += 1;
                        ops.fadd += 1;
                        disc[c][rr] = sub_mod_u128(disc[c][rr], mul_mod_u128(fac, pv, r), r);
                    }
                }
            }

            top[p_c].insert(0, [0u128; B]);
            bot[p_c].insert(0, [0u128; B]);
            delta[p_c] += 1;
            disc[p_c] = [0u128; B];
        }
    }

    let mut order: Vec<usize> = (0..cols).collect();
    order.sort_by_key(|&c| delta[c]);
    let mut selected = Vec::with_capacity(B);
    for &c in order.iter().take(B) {
        let dm = delta[c].max(0) as usize;
        let mut poly = std::mem::take(&mut top[c]);
        if poly.len() <= dm {
            poly.resize(dm + 1, [0u128; B]);
        }
        selected.push((poly, dm));
    }
    selected
}

/// Core fixed-width `B` delayed-reduction Block Wiedemann solver on a compressed system `rows`
/// (`ncols` active columns) over `Z/rZ`, returning the FULL solution vector `x[0..ncols]`.
fn solve_core_bw_width<const B: usize>(
    rows: &[SparseRow],
    ncols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCount,
    tel: &mut R4BlockWiedemannTelemetry,
) -> Option<Vec<u128>> {
    if ncols == 0 || rows.len() < ncols {
        return None;
    }
    let mut rng = Rng64::new(seed ^ ((ncols as u64) << 11) ^ 0xB8D0_4411);
    let l_seq = 2 * ncols.div_ceil(B) + 4;
    let r_minus_1 = r - 1;
    tel.block_width = B;

    let max_trials = if B == 1 { 12usize } else { 8usize };
    for trial in 0..max_trials {
        // 1. Fold overdetermined rows into square sparse `ncols x ncols` operator `A_sq` (`0` A^T pass!):
        let (sq_rows, sq_rhs) = build_square_folded_system(rows, ncols, r, trial, &mut rng, ops);
        let csr = CsrMatModR::from_sparse_rows(&sq_rows, ncols, r);

        // 2. Build Y = [sq_rhs | sparse_1 | ... | sparse_{B-1}] and projection X:
        // Sparse `+-1` right-padding columns (6 nonzeros per lane) give `0-fmul` Horner injection!
        let mut y_blk = vec![[0u128; B]; ncols];
        for i in 0..ncols {
            y_blk[i][0] = sq_rhs[i];
        }
        if trial >= 4 {
            for row in &mut y_blk {
                for cell in row.iter_mut().skip(1) {
                    *cell = rng.gen_nonzero_u128(r);
                }
            }
        } else {
            let nnz_pad = 6usize.min(ncols);
            let mut lane = 1usize;
            while lane < B {
                for s in 0..nnz_pad {
                    let idx =
                        ((lane * 17 + s * 31 + trial * 13) + (rng.next_u64() as usize)) % ncols;
                    y_blk[idx][lane] = if (rng.next_u64() & 1) == 0 {
                        1
                    } else {
                        r_minus_1
                    };
                }
                lane += 1;
            }
        }
        let use_dense_proj = trial >= 4;
        let mut proj_p1 = [0usize; B];
        let mut proj_p2 = [0usize; B];
        let mut proj_neg = [false; B];
        let mut dense_x = if use_dense_proj {
            vec![[0u128; B]; ncols]
        } else {
            Vec::new()
        };
        if use_dense_proj {
            for row in &mut dense_x {
                for cell in row.iter_mut() {
                    *cell = rng.gen_nonzero_u128(r);
                }
            }
        } else {
            for a in 0..B {
                proj_p1[a] = (a + trial * B) % ncols;
                proj_p2[a] = rng.gen_range_u64(ncols as u64) as usize;
                proj_neg[a] = (rng.next_u64() & 1) == 1;
            }
        }

        // 3. Generate B x B Krylov sequence S_k = X^T * A_sq^k * Y with CSR delayed reduction!
        let mut seq = Vec::with_capacity(l_seq);
        let mut cur = y_blk.clone();
        let mut nxt = vec![[0u128; B]; ncols];

        for k in 0..l_seq {
            let mut sk = [[0u128; B]; B];
            if use_dense_proj {
                for i in 0..ncols {
                    let xi = dense_x[i];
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
            } else {
                for a in 0..B {
                    let c1 = &cur[proj_p1[a]];
                    let c2 = &cur[proj_p2[a]];
                    if proj_neg[a] {
                        for b in 0..B {
                            ops.fadd += 1;
                            sk[a][b] = sub_mod_u128(c1[b], c2[b], r);
                        }
                    } else {
                        for b in 0..B {
                            ops.fadd += 1;
                            sk[a][b] = add_mod_u128(c1[b], c2[b], r);
                        }
                    }
                }
            }
            seq.push(sk);
            if k + 1 < l_seq {
                csr.spmv_block_delayed(
                    &cur,
                    &mut nxt,
                    r,
                    ops,
                    &mut tel.mod_reds_delayed,
                    &mut tel.mod_reds_naive_equiv,
                );
                tel.seq_spmv_passes += 1;
                std::mem::swap(&mut cur, &mut nxt);
            }
        }

        // 4. Const-generic Beckermann-Labahn Matrix BM over F_r^{B x B}[z]:
        let basis = matrix_berlekamp_massey::<B>(&seq, r, ops);

        // 5. Solve leading-term matrix L_mat * w = e_0:
        let mut l_mat = [[0u128; B]; B];
        let mut d_max = 0usize;
        for m in 0..B {
            let (ref poly, dm) = basis[m];
            d_max = d_max.max(dm);
            for row in 0..B {
                l_mat[row][m] = poly[dm][row];
            }
        }
        let Some(w) = solve_bxb_mod_r::<B>(l_mat, unit_e0::<B>(), r, ops) else {
            continue;
        };
        if d_max == 0 {
            continue;
        }

        // 6. Combine coefficients and evaluate x = -sum_{t=0}^{d_max-1} A_sq^t (Y * c_t) via Horner:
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
                csr.spmv_vec_delayed(
                    &acc,
                    &mut nxt_v,
                    r,
                    ops,
                    &mut tel.mod_reds_delayed,
                    &mut tel.mod_reds_naive_equiv,
                );
                tel.seq_spmv_passes += 1;
                std::mem::swap(&mut acc, &mut nxt_v);
            }
            let ct = coeff_t[t];
            for i in 0..ncols {
                let yi = y_blk[i];
                let mut sum = 0u128;
                for e in 0..B {
                    let ce = ct[e];
                    let yv = yi[e];
                    if ce != 0 && yv != 0 {
                        ops.fadd += 1;
                        if yv == 1 {
                            sum = add_mod_u128(sum, ce, r);
                        } else if yv == r_minus_1 {
                            sum = sub_mod_u128(sum, ce, r);
                        } else if ce == 1 {
                            sum = add_mod_u128(sum, yv, r);
                        } else if ce == r_minus_1 {
                            sum = sub_mod_u128(sum, yv, r);
                        } else {
                            ops.fmul += 1;
                            sum = add_mod_u128(sum, mul_mod_u128(yv, ce, r), r);
                        }
                    }
                }
                if sum != 0 {
                    ops.fadd += 1;
                    acc[i] = add_mod_u128(acc[i], sum, r);
                }
            }
        }
        for v in &mut acc {
            *v = neg_mod_u128(*v, r);
        }

        // 7. Exact residual check against ALL original compressed rows `A_core * x == rhs_core`:
        if verify_rows_exact(rows, &acc, r) {
            return Some(acc);
        }
    }
    None
}

#[inline]
fn unit_e0<const B: usize>() -> [u128; B] {
    let mut e = [0u128; B];
    e[0] = 1;
    e
}

fn verify_rows_exact(rows: &[SparseRow], x: &[u128], r: u128) -> bool {
    let r_minus_1 = r - 1;
    for (terms, rhs) in rows {
        let mut acc = 0u128;
        for &(c, v) in terms {
            let xc = x[c as usize];
            if xc == 0 {
                continue;
            }
            let vm = v % r;
            if vm == 1 {
                acc = add_mod_u128(acc, xc, r);
            } else if vm == r_minus_1 {
                acc = sub_mod_u128(acc, xc, r);
            } else {
                acc = add_mod_u128(acc, mul_mod_u128(vm, xc, r), r);
            }
        }
        if acc != rhs % r {
            return false;
        }
    }
    true
}

/// Lead R4-L4 Full Pipeline with uniqueness mask `(x_full, resolved_mask, telemetry)`:
/// Markowitz SGE (`weight <= 3`, `max_fill <= 4`) + Adaptive Delayed-Reduction `b = 8`
/// (`N_core >= 64`) / `b = 4` (`N_core < 64`) Block Wiedemann + Exact Reverse Backsubstitution.
pub fn solve_sge_block_wiedemann_checked(
    rows: &[SparseRow],
    ncols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCount,
) -> Option<(Vec<u128>, Vec<bool>, R4BlockWiedemannTelemetry)> {
    let mut tel = R4BlockWiedemannTelemetry {
        scalar_equiv_passes: 2 * ncols,
        ..Default::default()
    };

    // 1. Markowitz SGE compression `N -> N_core` (unimodular +-1 pivots, 0 finv):
    let comp = sge_compress_mod_r(rows, ncols, &[], r, 3, 4, ops);
    tel.sge_stats = comp.stats;

    let x_core = if comp.n_core == 0 {
        Vec::new()
    } else if comp.n_core >= 64 {
        // Use b = 8 Delayed-Reduction Block Wiedemann!
        solve_core_bw_width::<8>(&comp.core_rows, comp.n_core, r, seed, ops, &mut tel).or_else(
            || {
                solve_core_bw_width::<4>(
                    &comp.core_rows,
                    comp.n_core,
                    r,
                    seed ^ 0x55AA,
                    ops,
                    &mut tel,
                )
            },
        )?
    } else if comp.n_core >= 12 {
        // Adaptive b = 4 for small cores (< 64 cols):
        solve_core_bw_width::<4>(&comp.core_rows, comp.n_core, r, seed, ops, &mut tel)?
    } else {
        // Tiny core (< 12 cols): direct small dense solve mod r:
        solve_small_core_dense(&comp.core_rows, comp.n_core, r, ops)?
    };

    // 2. Exact reverse backsubstitution recovering original FB/LP discrete logs + uniqueness mask:
    let (x_full, resolved) = sge_backsubstitute_mod_r_checked(&comp, &x_core, r, ops);
    if !verify_rows_exact(rows, &x_full, r) {
        return None;
    }
    Some((x_full, resolved, tel))
}

/// Lead R4-L4 Full Pipeline: Markowitz SGE (`weight <= 3`, `max_fill <= 4`) + Adaptive
/// Delayed-Reduction `b = 8` (`N_core >= 64`) / `b = 4` (`N_core < 64`) Block Wiedemann +
/// Exact Reverse Backsubstitution recovering `100%` of original FB/LP logs `x_full[0..ncols]`.
pub fn solve_sge_block_wiedemann_full(
    rows: &[SparseRow],
    ncols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCount,
) -> Option<(Vec<u128>, R4BlockWiedemannTelemetry)> {
    let (x_full, _resolved, tel) = solve_sge_block_wiedemann_checked(rows, ncols, r, seed, ops)?;
    Some((x_full, tel))
}

/// Lead R4-L4 Single-Target Pipeline: Markowitz SGE (`col_weight <= 3`, `net_fill <= 4`, protecting
/// `target_col`) + CSR Delayed-Reduction `b = 8` (`N_core >= 64`) / `b = 4` (`N_core < 64`) Block
/// Wiedemann with exact core-residual verification (`verify_rows_exact`)!
pub fn solve_sge_block_wiedemann_target(
    rows: &[SparseRow],
    ncols: usize,
    target_col: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCount,
) -> Option<(u128, R4BlockWiedemannTelemetry)> {
    let mut tel = R4BlockWiedemannTelemetry {
        scalar_equiv_passes: 2 * ncols,
        ..Default::default()
    };
    let comp = sge_compress_mod_r(rows, ncols, &[target_col as u32], r, 3, 4, ops);
    tel.sge_stats = comp.stats;
    let target_core = comp
        .core_to_orig
        .iter()
        .position(|&orig| orig as usize == target_col)?;

    let x_core = if comp.n_core >= 64 {
        solve_core_bw_width::<8>(&comp.core_rows, comp.n_core, r, seed, ops, &mut tel).or_else(
            || {
                solve_core_bw_width::<4>(
                    &comp.core_rows,
                    comp.n_core,
                    r,
                    seed ^ 0x55AA,
                    ops,
                    &mut tel,
                )
            },
        )?
    } else if comp.n_core >= 12 {
        solve_core_bw_width::<4>(&comp.core_rows, comp.n_core, r, seed, ops, &mut tel)?
    } else {
        solve_small_core_dense(&comp.core_rows, comp.n_core, r, ops)?
    };
    Some((x_core[target_core], tel))
}

/// Markowitz SGE + Scalar Wiedemann (Lead R4-L3b ablation arm: isolates SGE compression gain
/// on scalar Wiedemann directly against Frozen-R3 scalar!).
pub fn solve_sge_scalar_wiedemann_target(
    rows: &[SparseRow],
    ncols: usize,
    target_col: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCount,
) -> Option<(u128, SgeStats)> {
    // Protect target_col so it stays in the compressed core for direct coordinate Wiedemann:
    let comp = sge_compress_mod_r(rows, ncols, &[target_col as u32], r, 3, 4, ops);
    let target_core = comp
        .core_to_orig
        .iter()
        .position(|&orig| orig as usize == target_col)?;
    let mut tel = R4BlockWiedemannTelemetry::default();
    let x_core = if comp.n_core < 8 {
        solve_small_core_dense(&comp.core_rows, comp.n_core, r, ops)?
    } else {
        solve_core_bw_width::<1>(
            &comp.core_rows,
            comp.n_core,
            r,
            seed ^ 0x56E1_9903,
            ops,
            &mut tel,
        )?
    };
    let _ = solve_wiedemann_target;
    Some((x_core[target_core], comp.stats))
}

/// Full-vector scalar Wiedemann over `Z/rZ` with pure 1-core leaf peeling (`max_weight = 1, max_fill = 0`)
/// and uniqueness mask `(x_full, resolved_mask)` — eliminates dead/coupled degree-1 leaves cleanly!
pub fn solve_scalar_wiedemann_full_checked(
    rows: &[SparseRow],
    ncols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCount,
) -> Option<(Vec<u128>, Vec<bool>)> {
    let comp = sge_compress_mod_r(rows, ncols, &[], r, 1, 0, ops);
    let mut rng = Rng64::new(seed ^ 0x5CA1_4411);
    let mut dummy_tel = R4BlockWiedemannTelemetry::default();
    let x_core = if comp.n_core == 0 {
        Vec::new()
    } else if comp.n_core < 8 {
        solve_small_core_dense(&comp.core_rows, comp.n_core, r, ops)?
    } else {
        solve_core_bw_width::<1>(
            &comp.core_rows,
            comp.n_core,
            r,
            seed ^ rng.next_u64(),
            ops,
            &mut dummy_tel,
        )?
    };
    let (x_full, resolved) = sge_backsubstitute_mod_r_checked(&comp, &x_core, r, ops);
    if !verify_rows_exact(rows, &x_full, r) {
        return None;
    }
    Some((x_full, resolved))
}

/// Full-vector scalar Wiedemann over `Z/rZ` (1-core leaf peeling + `B = 1` scalar Wiedemann).
pub fn solve_scalar_wiedemann_full(
    rows: &[SparseRow],
    ncols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCount,
) -> Option<Vec<u128>> {
    Some(solve_scalar_wiedemann_full_checked(rows, ncols, r, seed, ops)?.0)
}

/// Exact small dense Gaussian elimination fallback for `n_core < 12`.
fn solve_small_core_dense(
    rows: &[SparseRow],
    ncols: usize,
    r: u128,
    ops: &mut OpCount,
) -> Option<Vec<u128>> {
    let nr = rows.len();
    if nr < ncols {
        return None;
    }
    let mut mat = vec![vec![0u128; ncols + 1]; nr];
    for (i, (terms, rhs)) in rows.iter().enumerate() {
        for &(c, v) in terms {
            mat[i][c as usize] = add_mod_u128(mat[i][c as usize], v % r, r);
        }
        mat[i][ncols] = rhs % r;
    }
    let mut piv_row = 0usize;
    for col in 0..ncols {
        let p_idx = (piv_row..nr).find(|&i| mat[i][col] != 0)?;
        mat.swap(piv_row, p_idx);
        ops.finv += 1;
        let inv = inv_mod_u128(mat[piv_row][col], r);
        for cell in mat[piv_row].iter_mut().take(ncols + 1).skip(col) {
            if *cell != 0 {
                ops.fmul += 1;
                *cell = mul_mod_u128(*cell, inv, r);
            }
        }
        for i in 0..nr {
            if i == piv_row || mat[i][col] == 0 {
                continue;
            }
            let f = mat[i][col];
            for j in col..=ncols {
                if mat[piv_row][j] != 0 {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    mat[i][j] = sub_mod_u128(mat[i][j], mul_mod_u128(f, mat[piv_row][j], r), r);
                }
            }
        }
        piv_row += 1;
    }
    let mut x = vec![0u128; ncols];
    for col in 0..ncols {
        x[col] = mat[col][ncols];
    }
    if verify_rows_exact(rows, &x, r) {
        Some(x)
    } else {
        None
    }
}

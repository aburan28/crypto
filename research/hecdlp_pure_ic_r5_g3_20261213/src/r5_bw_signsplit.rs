//! Round-5 Advance #3: True Sign-Split (`+1 / -1 / +2 / -2 / gen`) Zero-Mul CSR Delayed-Reduction
//! Adaptive `b = 8` / `b = 4` Block Wiedemann + Markowitz SGE closing Round-4's `K = 1` scalar gap!

use crate::block_wiedemann_b8::R4BlockWiedemannTelemetry;
use crate::curve::{Genus3Curve, MumfordDiv3};
use crate::field::{
    add_mod_u128, inv_mod_u128, mul_mod_u128, neg_mod_u128, sub_mod_u128, OpCount, QuadTable,
    Rng64, U256Acc,
};
use crate::linalg::SparseRow;
use crate::r4_bigray_sieve::{
    build_z_cycles_and_lp_tree_pub, collect_bigray_split_even_relations,
    collect_odd_gray_sieve_relations, decompose_pair_zero_walk_pub, BiGrayEvenFb, OddFb,
};
use crate::sge::{sge_compress_mod_r, SgeStats};
use crate::solvers::SolveReceipt;

#[derive(Clone, Debug)]
pub struct SignSplitCsrModR {
    pub nrows: usize,
    pub ncols: usize,
    pub pos1_ptr: Vec<usize>,
    pub pos1_cols: Vec<u32>,
    pub neg1_ptr: Vec<usize>,
    pub neg1_cols: Vec<u32>,
    pub pos2_ptr: Vec<usize>,
    pub pos2_cols: Vec<u32>,
    pub neg2_ptr: Vec<usize>,
    pub neg2_cols: Vec<u32>,
    pub gen_ptr: Vec<usize>,
    pub gen_cols: Vec<u32>,
    pub gen_vals: Vec<u128>,
    pub nnz_unit: usize,
    pub nnz_two: usize,
    pub nnz_gen: usize,
}

impl SignSplitCsrModR {
    pub fn from_sparse_rows(rows: &[SparseRow], ncols: usize, r: u128) -> Self {
        let nrows = rows.len();
        let r_m1 = r - 1;
        let r_m2 = r.saturating_sub(2);
        let mut pos1_ptr = Vec::with_capacity(nrows + 1);
        let mut pos1_cols = Vec::new();
        let mut neg1_ptr = Vec::with_capacity(nrows + 1);
        let mut neg1_cols = Vec::new();
        let mut pos2_ptr = Vec::with_capacity(nrows + 1);
        let mut pos2_cols = Vec::new();
        let mut neg2_ptr = Vec::with_capacity(nrows + 1);
        let mut neg2_cols = Vec::new();
        let mut gen_ptr = Vec::with_capacity(nrows + 1);
        let mut gen_cols = Vec::new();
        let mut gen_vals = Vec::new();
        pos1_ptr.push(0);
        neg1_ptr.push(0);
        pos2_ptr.push(0);
        neg2_ptr.push(0);
        gen_ptr.push(0);

        for (terms, _) in rows {
            for &(c, v) in terms {
                let vm = v % r;
                if vm == 0 {
                    continue;
                }
                if vm == 1 {
                    pos1_cols.push(c);
                } else if vm == r_m1 {
                    neg1_cols.push(c);
                } else if vm == 2 {
                    pos2_cols.push(c);
                } else if vm == r_m2 {
                    neg2_cols.push(c);
                } else {
                    gen_cols.push(c);
                    gen_vals.push(vm);
                }
            }
            pos1_ptr.push(pos1_cols.len());
            neg1_ptr.push(neg1_cols.len());
            pos2_ptr.push(pos2_cols.len());
            neg2_ptr.push(neg2_cols.len());
            gen_ptr.push(gen_cols.len());
        }
        let nnz_unit = pos1_cols.len() + neg1_cols.len();
        let nnz_two = pos2_cols.len() + neg2_cols.len();
        let nnz_gen = gen_cols.len();
        Self {
            nrows,
            ncols,
            pos1_ptr,
            pos1_cols,
            neg1_ptr,
            neg1_cols,
            pos2_ptr,
            pos2_cols,
            neg2_ptr,
            neg2_cols,
            gen_ptr,
            gen_cols,
            gen_vals,
            nnz_unit,
            nnz_two,
            nnz_gen,
        }
    }

    pub fn nnz(&self) -> usize {
        self.nnz_unit + self.nnz_two + self.nnz_gen
    }

    pub fn zero_mul_fraction(&self) -> f64 {
        let tot = self.nnz();
        if tot == 0 {
            1.0
        } else {
            ((self.nnz_unit + self.nnz_two) as f64) / (tot as f64)
        }
    }

    pub fn spmv_block_delayed<const B: usize>(
        &self,
        v: &[[u128; B]],
        out: &mut [[u128; B]],
        r: u128,
        ops: &mut OpCount,
        mod_reds_delayed: &mut u64,
        mod_reds_naive: &mut u64,
    ) {
        let total_nnz = self.nnz() as u64;
        ops.fmul += (self.nnz_gen as u64) * (B as u64);
        ops.fadd += (total_nnz + (self.nnz_two as u64)) * (B as u64);
        *mod_reds_delayed += (self.nrows as u64) * (B as u64);
        *mod_reds_naive += total_nnz * (B as u64);

        let r_small = r < (1u128 << 54);
        for (row, dst) in out.iter_mut().enumerate().take(self.nrows) {
            let p1 = &self.pos1_cols[self.pos1_ptr[row]..self.pos1_ptr[row + 1]];
            let n1 = &self.neg1_cols[self.neg1_ptr[row]..self.neg1_ptr[row + 1]];
            let p2 = &self.pos2_cols[self.pos2_ptr[row]..self.pos2_ptr[row + 1]];
            let n2 = &self.neg2_cols[self.neg2_ptr[row]..self.neg2_ptr[row + 1]];
            let g_lo = self.gen_ptr[row];
            let g_hi = self.gen_ptr[row + 1];

            if r_small {
                let mut pos = [0u128; B];
                let mut neg = [0u128; B];
                for &c in p1 {
                    let vc = &v[c as usize];
                    for b in 0..B {
                        pos[b] += vc[b];
                    }
                }
                for &c in n1 {
                    let vc = &v[c as usize];
                    for b in 0..B {
                        neg[b] += vc[b];
                    }
                }
                for &c in p2 {
                    let vc = &v[c as usize];
                    for b in 0..B {
                        pos[b] += vc[b] << 1;
                    }
                }
                for &c in n2 {
                    let vc = &v[c as usize];
                    for b in 0..B {
                        neg[b] += vc[b] << 1;
                    }
                }
                for idx in g_lo..g_hi {
                    let gv = self.gen_vals[idx];
                    let vc = &v[self.gen_cols[idx] as usize];
                    for b in 0..B {
                        pos[b] += gv * vc[b];
                    }
                }
                for b in 0..B {
                    dst[b] = sub_mod_u128(pos[b] % r, neg[b] % r, r);
                }
            } else {
                let mut pos = [U256Acc::ZERO; B];
                let mut neg = [U256Acc::ZERO; B];
                for &c in p1 {
                    let vc = &v[c as usize];
                    for b in 0..B {
                        pos[b].add_u128(vc[b]);
                    }
                }
                for &c in n1 {
                    let vc = &v[c as usize];
                    for b in 0..B {
                        neg[b].add_u128(vc[b]);
                    }
                }
                for &c in p2 {
                    let vc = &v[c as usize];
                    for b in 0..B {
                        pos[b].add_u128(vc[b]);
                        pos[b].add_u128(vc[b]);
                    }
                }
                for &c in n2 {
                    let vc = &v[c as usize];
                    for b in 0..B {
                        neg[b].add_u128(vc[b]);
                        neg[b].add_u128(vc[b]);
                    }
                }
                for idx in g_lo..g_hi {
                    let gv = self.gen_vals[idx];
                    let vc = &v[self.gen_cols[idx] as usize];
                    for b in 0..B {
                        pos[b].add_mul_u128(gv, vc[b]);
                    }
                }
                for b in 0..B {
                    dst[b] = sub_mod_u128(pos[b].reduce_mod(r), neg[b].reduce_mod(r), r);
                }
            }
        }
    }

    pub fn spmv_vec_delayed(
        &self,
        v: &[u128],
        out: &mut [u128],
        r: u128,
        ops: &mut OpCount,
        mod_reds_delayed: &mut u64,
        mod_reds_naive: &mut u64,
    ) {
        let total_nnz = self.nnz() as u64;
        ops.fmul += self.nnz_gen as u64;
        ops.fadd += total_nnz + (self.nnz_two as u64);
        *mod_reds_delayed += self.nrows as u64;
        *mod_reds_naive += total_nnz;

        let r_small = r < (1u128 << 54);
        for (row, dst) in out.iter_mut().enumerate().take(self.nrows) {
            let p1 = &self.pos1_cols[self.pos1_ptr[row]..self.pos1_ptr[row + 1]];
            let n1 = &self.neg1_cols[self.neg1_ptr[row]..self.neg1_ptr[row + 1]];
            let p2 = &self.pos2_cols[self.pos2_ptr[row]..self.pos2_ptr[row + 1]];
            let n2 = &self.neg2_cols[self.neg2_ptr[row]..self.neg2_ptr[row + 1]];
            let g_lo = self.gen_ptr[row];
            let g_hi = self.gen_ptr[row + 1];

            if r_small {
                let mut pos = 0u128;
                let mut neg = 0u128;
                for &c in p1 {
                    pos += v[c as usize];
                }
                for &c in n1 {
                    neg += v[c as usize];
                }
                for &c in p2 {
                    pos += v[c as usize] << 1;
                }
                for &c in n2 {
                    neg += v[c as usize] << 1;
                }
                for idx in g_lo..g_hi {
                    pos += self.gen_vals[idx] * v[self.gen_cols[idx] as usize];
                }
                *dst = sub_mod_u128(pos % r, neg % r, r);
            } else {
                let mut pos = U256Acc::ZERO;
                let mut neg = U256Acc::ZERO;
                for &c in p1 {
                    pos.add_u128(v[c as usize]);
                }
                for &c in n1 {
                    neg.add_u128(v[c as usize]);
                }
                for &c in p2 {
                    pos.add_u128(v[c as usize]);
                    pos.add_u128(v[c as usize]);
                }
                for &c in n2 {
                    neg.add_u128(v[c as usize]);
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

fn build_signsplit_square_system(
    rows: &[SparseRow],
    ncols: usize,
    r: u128,
    trial: usize,
    rng: &mut Rng64,
    ops: &mut OpCount,
) -> (Vec<SparseRow>, Vec<u128>) {
    let nr = rows.len();
    let mut order: Vec<usize> = (0..nr).collect();
    if trial == 0 {
        order.sort_by_key(|&i| {
            (
                if rows[i].1 != 0 { 0usize } else { 1usize },
                rows[i].0.len(),
            )
        });
    } else {
        for i in 0..nr {
            let j = i + (rng.gen_range_u64((nr - i) as u64) as usize);
            order.swap(i, j);
        }
    }

    let mut sq_maps: Vec<Vec<(u32, u128)>> = Vec::with_capacity(ncols);
    let mut sq_rhs = vec![0u128; ncols];
    for i in 0..ncols {
        let (ref terms, rhs) = rows[order[i % nr]];
        sq_maps.push(terms.clone());
        sq_rhs[i] = rhs % r;
    }

    let r_m1 = r - 1;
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
            } else if scale == r_m1 {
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
        } else if scale == r_m1 {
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
                1
            } else {
                r_m1
            }
        } else {
            1 + (rng.gen_range_u64((r.min(17) - 1) as u64) as u128)
        };
        fold_into(t1, s1, terms, rhs, &mut sq_maps, &mut sq_rhs, ops);
        if trial >= 1 && ncols > 1 {
            let mut t2 = rng.gen_range_u64(ncols as u64) as usize;
            if t2 == t1 {
                t2 = (t1 + 1) % ncols;
            }
            let s2 = 1 + (rng.gen_range_u64((r.min(17) - 1) as u64) as u128);
            fold_into(t2, s2, terms, rhs, &mut sq_maps, &mut sq_rhs, ops);
        }
    }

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

fn solve_bxb<const B: usize>(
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

fn verify_rows_exact(rows: &[SparseRow], x: &[u128], r: u128) -> bool {
    let r_m1 = r - 1;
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
            } else if vm == r_m1 {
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

pub fn solve_signsplit_core_bw<const B: usize>(
    rows: &[SparseRow],
    ncols: usize,
    r: u128,
    seed: u64,
    ops: &mut OpCount,
    tel: &mut R4BlockWiedemannTelemetry,
) -> Option<(Vec<u128>, f64)> {
    if ncols == 0 || rows.len() < ncols {
        return None;
    }
    let mut rng = Rng64::new(seed ^ ((ncols as u64) << 11) ^ 0x55B8_9011);
    let l_seq = 2 * ncols.div_ceil(B) + 4;
    let r_m1 = r - 1;
    tel.block_width = B;

    for trial in 0..8usize {
        let (sq_rows, sq_rhs) = build_signsplit_square_system(rows, ncols, r, trial, &mut rng, ops);
        let csr = SignSplitCsrModR::from_sparse_rows(&sq_rows, ncols, r);
        let zm_frac = csr.zero_mul_fraction();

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
                    y_blk[idx][lane] = if (rng.next_u64() & 1) == 0 { 1 } else { r_m1 };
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
                        for b in 0..B {
                            ops.fmul += 1;
                            ops.fadd += 1;
                            sk[a][b] = add_mod_u128(sk[a][b], mul_mod_u128(xi[a], ci[b], r), r);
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

        let basis = crate::block_wiedemann_b8::matrix_berlekamp_massey::<B>(&seq, r, ops);
        let mut l_mat = [[0u128; B]; B];
        let mut d_max = 0usize;
        for m in 0..B {
            let (ref poly, dm) = basis[m];
            d_max = d_max.max(dm);
            for row in 0..B {
                l_mat[row][m] = poly[dm][row];
            }
        }
        let mut e0 = [0u128; B];
        e0[0] = 1;
        let Some(w) = solve_bxb::<B>(l_mat, e0, r, ops) else {
            continue;
        };
        if d_max == 0 {
            continue;
        }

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
                        } else if yv == r_m1 {
                            sum = sub_mod_u128(sum, ce, r);
                        } else if ce == 1 {
                            sum = add_mod_u128(sum, yv, r);
                        } else if ce == r_m1 {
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
        if verify_rows_exact(rows, &acc, r) {
            return Some((acc, zm_frac));
        }
    }
    None
}

#[derive(Clone, Debug, Default)]
pub struct R5SignSplitTelemetry {
    pub bw: R4BlockWiedemannTelemetry,
    pub zero_mul_entry_frac: f64,
}

#[allow(clippy::too_many_arguments)]
pub fn solve_r5_hyperelliptic_signsplit(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    d2: &MumfordDiv3,
    r: u128,
    seed: u64,
    c_base: f64,
    use_bigray_split_even: bool,
    force_b8_threshold: usize,
    label: &str,
) -> (SolveReceipt, R5SignSplitTelemetry) {
    let mut rec = SolveReceipt {
        method: label.to_string(),
        p: curve.p,
        r_supplied: Some(r),
        seed,
        ..Default::default()
    };
    let mut tel = R5SignSplitTelemetry::default();

    if d1.is_identity()
        || !curve.is_valid_divisor(d1, &mut rec.verify_ops)
        || !curve.is_valid_divisor(d2, &mut rec.verify_ops)
    {
        rec.rejected_reason = Some("invalid input divisor");
        rec.finalize_totals();
        return (rec, tel);
    }
    if !curve.scalar_mul(d1, r, &mut rec.verify_ops).is_identity() {
        rec.rejected_reason = Some("[r]D_1 != 0");
        rec.finalize_totals();
        return (rec, tel);
    }

    let qt = QuadTable::new_counted(curve.p, &mut rec.setup_ops);
    let (odd_fb, harvest) = if use_bigray_split_even {
        let Ok(efb) = BiGrayEvenFb::build(curve, c_base, &qt, &mut rec.setup_ops) else {
            rec.rejected_reason = Some("split-even build failed");
            rec.finalize_totals();
            return (rec, tel);
        };
        let n_fb = efb.odd_fb.xs.len();
        rec.fb_size = n_fb;
        if (n_fb as f64) >= 0.5 * (r as f64).sqrt() {
            rec.rejected_reason = Some("|B| >= 0.5*sqrt(r)");
            rec.finalize_totals();
            return (rec, tel);
        }
        let h =
            collect_bigray_split_even_relations(curve, &efb, &qt, n_fb + 16, &mut rec.split_ops);
        (efb.odd_fb, h)
    } else {
        let fb = OddFb::build(curve, c_base, &qt, &mut rec.setup_ops);
        let n_fb = fb.xs.len();
        rec.fb_size = n_fb;
        if (n_fb as f64) >= 0.5 * (r as f64).sqrt() {
            rec.rejected_reason = Some("|B| >= 0.5*sqrt(r)");
            rec.finalize_totals();
            return (rec, tel);
        }
        let h = collect_odd_gray_sieve_relations(curve, &fb, &qt, n_fb + 16, &mut rec.split_ops);
        (fb, h)
    };
    let n_fb = odd_fb.xs.len();
    rec.relations_collected = harvest.rels.len();

    let (z_rows, lp_tree) = build_z_cycles_and_lp_tree_pub(&harvest.rels, harvest.n_lp_verts);
    let Some((d1_expr, d2_expr)) = decompose_pair_zero_walk_pub(
        curve,
        d1,
        d2,
        &odd_fb,
        &harvest,
        &lp_tree,
        &qt,
        &mut rec.ind_ops,
    ) else {
        rec.rejected_reason = Some("zero-walk algebraic descent failed");
        rec.finalize_totals();
        return (rec, tel);
    };

    let tcol_raw = n_fb as u32;
    let mut sys_rows: Vec<SparseRow> = Vec::with_capacity(z_rows.len() + 2);
    for zr in &z_rows {
        let mut terms = Vec::with_capacity(zr.len());
        for &(c, v) in zr {
            let vm = if v >= 0 {
                (v as u128) % r
            } else {
                let a = (v.unsigned_abs() as u128) % r;
                if a == 0 {
                    0
                } else {
                    r - a
                }
            };
            if vm != 0 {
                terms.push((c, vm));
            }
        }
        if !terms.is_empty() {
            sys_rows.push((terms, 0));
        }
    }
    let to_terms = |expr: &[(u32, i64)]| -> Vec<(u32, u128)> {
        expr.iter()
            .filter_map(|&(c, v)| {
                let vm = if v >= 0 {
                    (v as u128) % r
                } else {
                    let a = (v.unsigned_abs() as u128) % r;
                    if a == 0 {
                        0
                    } else {
                        r - a
                    }
                };
                if vm != 0 {
                    Some((c, vm))
                } else {
                    None
                }
            })
            .collect()
    };
    let d1_terms = to_terms(&d1_expr);
    let mut d2_terms = to_terms(&d2_expr);
    d2_terms.push((tcol_raw, r - 1));
    sys_rows.push((d1_terms, 1));
    sys_rows.push((d2_terms, 0));

    let mut used = vec![false; n_fb + 1];
    for (terms, _) in &sys_rows {
        for &(c, _) in terms {
            used[c as usize] = true;
        }
    }
    let mut map_col = vec![u32::MAX; n_fb + 1];
    let mut ncols = 0u32;
    for (c, &u) in used.iter().enumerate() {
        if u {
            map_col[c] = ncols;
            ncols += 1;
        }
    }
    let comp_tcol = map_col[tcol_raw as usize];
    let compact_rows: Vec<SparseRow> = sys_rows
        .iter()
        .map(|(t, rhs)| {
            (
                t.iter().map(|&(c, v)| (map_col[c as usize], v)).collect(),
                *rhs,
            )
        })
        .collect();
    let ncols = ncols as usize;

    // Markowitz SGE (`max_weight = 3, max_fill = 4`) + Sign-Split `+1 / -1 / +2 / -2` CSR BW!
    let comp = sge_compress_mod_r(&compact_rows, ncols, &[comp_tcol], r, 3, 4, &mut rec.la_ops);
    let Some(target_core) = comp.core_to_orig.iter().position(|&o| o == comp_tcol) else {
        rec.rejected_reason = Some("target_core missing");
        rec.finalize_totals();
        return (rec, tel);
    };
    tel.bw.sge_stats = comp.stats;
    tel.bw.scalar_equiv_passes = 2 * ncols;

    let solved = if comp.n_core >= force_b8_threshold {
        solve_signsplit_core_bw::<8>(
            &comp.core_rows,
            comp.n_core,
            r,
            seed,
            &mut rec.la_ops,
            &mut tel.bw,
        )
        .or_else(|| {
            solve_signsplit_core_bw::<4>(
                &comp.core_rows,
                comp.n_core,
                r,
                seed ^ 0x55AA,
                &mut rec.la_ops,
                &mut tel.bw,
            )
        })
    } else if comp.n_core >= 12 {
        solve_signsplit_core_bw::<4>(
            &comp.core_rows,
            comp.n_core,
            r,
            seed,
            &mut rec.la_ops,
            &mut tel.bw,
        )
    } else {
        solve_signsplit_core_bw::<1>(
            &comp.core_rows,
            comp.n_core,
            r,
            seed,
            &mut rec.la_ops,
            &mut tel.bw,
        )
    };
    let Some((x_core, zm_frac)) = solved else {
        rec.rejected_reason = Some("R5 sign-split BW failed");
        rec.finalize_totals();
        return (rec, tel);
    };
    tel.zero_mul_entry_frac = zm_frac;
    let d_hat = x_core[target_core];
    rec.la_stats.active_cols = comp.stats.core_cols;
    rec.la_stats.active_rows = comp.stats.core_rows;
    rec.la_stats.matrix_nnz = comp.stats.core_nnz;
    rec.la_stats.mean_row_weight =
        (comp.stats.core_nnz as f64) / (comp.stats.core_rows.max(1) as f64);

    rec.recovered_d = Some(d_hat);
    rec.verified = curve.scalar_mul(d1, d_hat, &mut rec.verify_ops) == *d2;
    if !rec.verified {
        rec.rejected_reason = Some("[d_hat]D_1 != D_2");
    }
    let _ = SgeStats::default();
    rec.finalize_totals();
    (rec, tel)
}

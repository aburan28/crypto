//! **Lead R4-L4**: CSR Row-Wise Delayed-Reduction `b = 8` Block Wiedemann (`16 x 16`
//! Beckermann-Labahn Popov `sigma`-basis Matrix Berlekamp-Massey over `(Z/rZ)^{8 x 8}[x]`,
//! with adaptive `b = 4` fallback when `N_core < 64`) paired with **Lead R4-L3** Reverse-Backsubstituted
//! Markowitz Structured Gaussian Elimination (`markowitz_sge_mod_r`).
//!
//! ### Key Round-4 Algorithmic Advances
//! 1. **Contiguous CSR + `U256` Row-Wise Delayed Modular Reduction**:
//!    Packs sparse rows into contiguous CSR arrays (`row_ptr`, `col_idx`, `vals`) and accumulates
//!    signed dot products (`+-1` and `+-2` handled multiplication-free; general weights via widening
//!    `u128 x u128 -> U256` multiply-accumulate) in stack `U256` accumulators, reducing `% r` **once
//!    per row/lane** instead of per nonzero entry.
//! 2. **`b = 8` Multi-Sequence Krylov + `16 x 16` Beckermann-Labahn Matrix BM**:
//!    Evolves `8` right Krylov lanes simultaneously and projects onto `8` sparse left functionals,
//!    halving sequential `SpMV` passes relative to Frozen Round-3 `b = 4` (`~0.375 N` vs `~0.75 N`,
//!    and `~8x` fewer passes than Scalar `b = 1`) while handling arbitrary rank drops in `8 x 8`
//!    discrepancy blocks via an exact `16 x 16` Popov `sigma`-basis generator.
//! 3. **Markowitz SGE + Adaptive `b = 8 / b = 4` Pipeline**:
//!    First compresses `[A_FB | B_LP]` via `markowitz_sge_mod_r` (`N -> N_core`), solves the compressed
//!    core with `b = 8` (`N_core >= 64`) or `b = 4` (`N_core < 64`), and recovers `100%` of FB and LP
//!    discrete logarithms via `MarkowitzSgeSystem::reconstruct_full_logs`.

use crate::field::{ModR, OpCounter, Rng64, U256};
use crate::sge::{
    compact_and_solve_scalar_wiedemann, markowitz_sge_mod_r, MarkowitzSgeStats, SparseRow,
    WiedemannKrylovStats,
};

pub const BLOCK_B4: usize = 4;
pub const BLOCK_B8: usize = 8;
pub const BLOCK_B16: usize = 16;
pub const ADAPTIVE_B8_MIN_COLS: usize = 64;
pub const R5_ADAPTIVE_B8_MIN_COLS: usize = 180;
pub const R5_ADAPTIVE_B16_MIN_COLS: usize = 2048;

pub type Block4 = [u128; BLOCK_B4];
pub type Block8 = [u128; BLOCK_B8];
pub type Block16 = [u128; BLOCK_B16];

/// **Round-5 Sign-Split `+-1` Zero-Multiply CSR Matrix** over `Z/rZ`:
/// Separates every sparse row into contiguous `+1`, `-1`, `+2`, `-2` unit-incidence column lists
/// (`0 fmul`, pure `U256` add/sub) and general heavy `(col, w)` entries (`add_mul_u128`), eliminating
/// per-entry tag branching and charging `0 fmul` on all `+-1, +-2` entries.
#[derive(Clone, Debug)]
pub struct SignSplitCsrMatrix {
    pub n_rows: usize,
    pub n_cols: usize,
    pub pos1_ptr: Vec<usize>,
    pub pos1_cols: Vec<u32>,
    pub neg1_ptr: Vec<usize>,
    pub neg1_cols: Vec<u32>,
    pub pos2_ptr: Vec<usize>,
    pub pos2_cols: Vec<u32>,
    pub neg2_ptr: Vec<usize>,
    pub neg2_cols: Vec<u32>,
    pub heavy_ptr: Vec<usize>,
    pub heavy_cols: Vec<u32>,
    pub heavy_vals: Vec<u128>,
}

impl SignSplitCsrMatrix {
    pub fn from_sparse_rows(rows: &[SparseRow], n_cols: usize, r: u128) -> Self {
        let m = rows.len();
        let mut pos1_ptr = Vec::with_capacity(m + 1);
        let mut neg1_ptr = Vec::with_capacity(m + 1);
        let mut pos2_ptr = Vec::with_capacity(m + 1);
        let mut neg2_ptr = Vec::with_capacity(m + 1);
        let mut heavy_ptr = Vec::with_capacity(m + 1);
        let mut pos1_cols = Vec::new();
        let mut neg1_cols = Vec::new();
        let mut pos2_cols = Vec::new();
        let mut neg2_cols = Vec::new();
        let mut heavy_cols = Vec::new();
        let mut heavy_vals = Vec::new();
        let neg_one = r - 1;
        let neg_two = r.saturating_sub(2);
        pos1_ptr.push(0);
        neg1_ptr.push(0);
        pos2_ptr.push(0);
        neg2_ptr.push(0);
        heavy_ptr.push(0);
        for row in rows {
            for &(c, val) in row {
                let vm = val % r;
                if vm == 0 {
                    continue;
                }
                let cu = c as u32;
                if vm == 1 {
                    pos1_cols.push(cu);
                } else if vm == neg_one {
                    neg1_cols.push(cu);
                } else if vm == 2 && r > 3 {
                    pos2_cols.push(cu);
                } else if vm == neg_two && r > 3 {
                    neg2_cols.push(cu);
                } else {
                    heavy_cols.push(cu);
                    heavy_vals.push(vm);
                }
            }
            pos1_ptr.push(pos1_cols.len());
            neg1_ptr.push(neg1_cols.len());
            pos2_ptr.push(pos2_cols.len());
            neg2_ptr.push(neg2_cols.len());
            heavy_ptr.push(heavy_cols.len());
        }
        Self {
            n_rows: m,
            n_cols,
            pos1_ptr,
            pos1_cols,
            neg1_ptr,
            neg1_cols,
            pos2_ptr,
            pos2_cols,
            neg2_ptr,
            neg2_cols,
            heavy_ptr,
            heavy_cols,
            heavy_vals,
        }
    }

    #[inline]
    pub fn unit_nnz(&self) -> usize {
        self.pos1_cols.len() + self.neg1_cols.len() + self.pos2_cols.len() + self.neg2_cols.len()
    }

    #[inline]
    pub fn heavy_nnz(&self) -> usize {
        self.heavy_cols.len()
    }

    #[inline]
    pub fn nnz(&self) -> usize {
        self.unit_nnz() + self.heavy_nnz()
    }

    /// Simultaneous `B`-lane Sign-Split Zero-Multiply CSR `SpMV` (`out = M * x`) with row-wise
    /// `U256` delayed modular reduction (`0 fmul` across all `+1, -1, +2, -2` entries).
    pub fn spmv_sign_split_delayed<const B: usize>(
        &self,
        x: &[[u128; B]],
        out: &mut [[u128; B]],
        mr: &ModR,
        ops: &mut OpCounter,
    ) {
        assert_eq!(out.len(), self.n_rows);
        for i in 0..self.n_rows {
            let mut pos_acc = [U256::ZERO; B];
            let mut neg_acc = [U256::ZERO; B];
            let mut pos_dirty = [false; B];
            let mut neg_dirty = [false; B];

            for &cu in &self.pos1_cols[self.pos1_ptr[i]..self.pos1_ptr[i + 1]] {
                let xc = x[cu as usize];
                for lane in 0..B {
                    let v = xc[lane];
                    if v != 0 {
                        pos_acc[lane].add_u128(v);
                        pos_dirty[lane] = true;
                        ops.fadd += 1;
                    }
                }
            }
            for &cu in &self.neg1_cols[self.neg1_ptr[i]..self.neg1_ptr[i + 1]] {
                let xc = x[cu as usize];
                for lane in 0..B {
                    let v = xc[lane];
                    if v != 0 {
                        neg_acc[lane].add_u128(v);
                        neg_dirty[lane] = true;
                        ops.fadd += 1;
                    }
                }
            }
            for &cu in &self.pos2_cols[self.pos2_ptr[i]..self.pos2_ptr[i + 1]] {
                let xc = x[cu as usize];
                for lane in 0..B {
                    let v = xc[lane];
                    if v != 0 {
                        pos_acc[lane].add_u128(v);
                        pos_acc[lane].add_u128(v);
                        pos_dirty[lane] = true;
                        ops.fadd += 2;
                    }
                }
            }
            for &cu in &self.neg2_cols[self.neg2_ptr[i]..self.neg2_ptr[i + 1]] {
                let xc = x[cu as usize];
                for lane in 0..B {
                    let v = xc[lane];
                    if v != 0 {
                        neg_acc[lane].add_u128(v);
                        neg_acc[lane].add_u128(v);
                        neg_dirty[lane] = true;
                        ops.fadd += 2;
                    }
                }
            }
            let h_s = self.heavy_ptr[i];
            let h_e = self.heavy_ptr[i + 1];
            for idx in h_s..h_e {
                let xc = x[self.heavy_cols[idx] as usize];
                let w = self.heavy_vals[idx];
                for lane in 0..B {
                    let v = xc[lane];
                    if v != 0 {
                        pos_acc[lane].add_mul_u128(w, v);
                        pos_dirty[lane] = true;
                        ops.fmul += 1;
                        ops.fadd += 1;
                    }
                }
            }

            let mut row_out = [0u128; B];
            for lane in 0..B {
                let p_rem = if pos_dirty[lane] {
                    pos_acc[lane].rem_mod_r(mr.r)
                } else {
                    0
                };
                let n_rem = if neg_dirty[lane] {
                    neg_acc[lane].rem_mod_r(mr.r)
                } else {
                    0
                };
                row_out[lane] = if n_rem == 0 {
                    p_rem
                } else {
                    mr.sub(p_rem, n_rem, ops)
                };
            }
            out[i] = row_out;
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum CoeffTag {
    PosOne,
    NegOne,
    PosTwo,
    NegTwo,
    General(u128),
}

/// Cache-coherent Compressed Sparse Row (CSR) matrix over `Z/rZ` with pre-classified `+-1, +-2`
/// multiplication-free tags for `U256` row-wise delayed modular reduction.
#[derive(Clone, Debug)]
pub struct CsrMatrix {
    pub n_rows: usize,
    pub n_cols: usize,
    pub row_ptr: Vec<usize>,
    pub col_idx: Vec<u32>,
    tags: Vec<CoeffTag>,
}

impl CsrMatrix {
    pub fn from_sparse_rows(rows: &[SparseRow], n_cols: usize, r: u128) -> Self {
        let total_nnz: usize = rows.iter().map(|row| row.len()).sum();
        let mut row_ptr = Vec::with_capacity(rows.len() + 1);
        let mut col_idx = Vec::with_capacity(total_nnz);
        let mut tags = Vec::with_capacity(total_nnz);
        let neg_one = r - 1;
        let neg_two = r.saturating_sub(2);
        row_ptr.push(0);
        for row in rows {
            for &(c, val) in row {
                let vm = val % r;
                if vm == 0 {
                    continue;
                }
                col_idx.push(c as u32);
                let tag = if vm == 1 {
                    CoeffTag::PosOne
                } else if vm == neg_one {
                    CoeffTag::NegOne
                } else if vm == 2 && r > 3 {
                    CoeffTag::PosTwo
                } else if vm == neg_two && r > 3 {
                    CoeffTag::NegTwo
                } else {
                    CoeffTag::General(vm)
                };
                tags.push(tag);
            }
            row_ptr.push(col_idx.len());
        }
        Self {
            n_rows: rows.len(),
            n_cols,
            row_ptr,
            col_idx,
            tags,
        }
    }

    #[inline]
    pub fn nnz(&self) -> usize {
        self.col_idx.len()
    }

    /// Simultaneous `B`-lane CSR `SpMV` (`out = M * x`) with `U256` row-wise delayed modular reduction:
    /// accumulates positive and negative terms across the entire row in stack `U256` registers and
    /// reduces `% r` **once per row/lane**.
    pub fn spmv_delayed<const B: usize>(
        &self,
        x: &[[u128; B]],
        out: &mut [[u128; B]],
        mr: &ModR,
        ops: &mut OpCounter,
    ) {
        assert_eq!(out.len(), self.n_rows);
        for i in 0..self.n_rows {
            let start = self.row_ptr[i];
            let end = self.row_ptr[i + 1];
            if start == end {
                out[i] = [0u128; B];
                continue;
            }
            let mut pos_acc = [U256::ZERO; B];
            let mut neg_acc = [U256::ZERO; B];
            let mut pos_dirty = [false; B];
            let mut neg_dirty = [false; B];

            for idx in start..end {
                let xc = x[self.col_idx[idx] as usize];
                match self.tags[idx] {
                    CoeffTag::PosOne => {
                        for lane in 0..B {
                            let v = xc[lane];
                            if v != 0 {
                                pos_acc[lane].add_u128(v);
                                pos_dirty[lane] = true;
                                ops.fadd += 1;
                            }
                        }
                    }
                    CoeffTag::NegOne => {
                        for lane in 0..B {
                            let v = xc[lane];
                            if v != 0 {
                                neg_acc[lane].add_u128(v);
                                neg_dirty[lane] = true;
                                ops.fadd += 1;
                            }
                        }
                    }
                    CoeffTag::PosTwo => {
                        for lane in 0..B {
                            let v = xc[lane];
                            if v != 0 {
                                pos_acc[lane].add_u128(v);
                                pos_acc[lane].add_u128(v);
                                pos_dirty[lane] = true;
                                ops.fadd += 2;
                            }
                        }
                    }
                    CoeffTag::NegTwo => {
                        for lane in 0..B {
                            let v = xc[lane];
                            if v != 0 {
                                neg_acc[lane].add_u128(v);
                                neg_acc[lane].add_u128(v);
                                neg_dirty[lane] = true;
                                ops.fadd += 2;
                            }
                        }
                    }
                    CoeffTag::General(w) => {
                        for lane in 0..B {
                            let v = xc[lane];
                            if v != 0 {
                                pos_acc[lane].add_mul_u128(w, v);
                                pos_dirty[lane] = true;
                                ops.fmul += 1;
                                ops.fadd += 1;
                            }
                        }
                    }
                }
            }

            let mut row_out = [0u128; B];
            for lane in 0..B {
                let p_rem = if pos_dirty[lane] {
                    pos_acc[lane].rem_mod_r(mr.r)
                } else {
                    0
                };
                let n_rem = if neg_dirty[lane] {
                    neg_acc[lane].rem_mod_r(mr.r)
                } else {
                    0
                };
                row_out[lane] = if n_rem == 0 {
                    p_rem
                } else {
                    mr.sub(p_rem, n_rem, ops)
                };
            }
            out[i] = row_out;
        }
    }
}

/// Candidate polynomial relation row `A_i(x) = sum_{j=0}^{j_max} coeffs[j] x^j` over `(Z/rZ)^B`.
#[derive(Clone, Debug)]
pub struct MatrixBmCandidate<const B: usize> {
    pub nom_deg: usize,
    pub j_max: usize,
    pub coeffs: Vec<[u128; B]>,
}

/// Frozen Round-3 `b = 4` immediate-reduction `SpMV` (preserved verbatim for IC-vs-IC baseline parity).
pub fn spmv_block4_frozen_r3(
    rows: &[SparseRow],
    x: &[Block4],
    out: &mut [Block4],
    mr: &ModR,
    ops: &mut OpCounter,
) {
    assert_eq!(out.len(), rows.len());
    let neg_one = mr.r - 1;
    for (i, row) in rows.iter().enumerate() {
        let mut acc = [0u128; BLOCK_B4];
        for &(col, val) in row {
            let xc = x[col];
            if val == 1 {
                for lane in 0..BLOCK_B4 {
                    if xc[lane] != 0 {
                        acc[lane] = mr.add(acc[lane], xc[lane], ops);
                    }
                }
            } else if val == neg_one {
                for lane in 0..BLOCK_B4 {
                    if xc[lane] != 0 {
                        acc[lane] = mr.sub(acc[lane], xc[lane], ops);
                    }
                }
            } else if val != 0 {
                for lane in 0..BLOCK_B4 {
                    if xc[lane] != 0 {
                        let prod = mr.mul(val, xc[lane], ops);
                        acc[lane] = mr.add(acc[lane], prod, ops);
                    }
                }
            }
        }
        out[i] = acc;
    }
}

/// Exact `2B x 2B` Beckermann-Labahn / Coppersmith Popov `sigma`-basis Matrix Berlekamp-Massey
/// generator over `(Z/rZ)^{B x B}[x]` with `U256` delayed-reduction discrepancy convolution.
///
/// Instantiated at `B = 8` (`TWO_B = 16`, **`16 x 16` Popov `sigma`-basis** for Lead R4-L4) and
/// `B = 4` (`TWO_B = 8`, `8 x 8` Popov `sigma`-basis for adaptive small-core fallback).
pub fn matrix_berlekamp_massey_delayed<const B: usize, const TWO_B: usize>(
    seq: &[[[u128; B]; B]],
    mr: &ModR,
    ops: &mut OpCounter,
) -> Vec<MatrixBmCandidate<B>> {
    assert_eq!(TWO_B, 2 * B);
    let t_len = seq.len();
    if t_len == 0 {
        return Vec::new();
    }

    let mut s_trans = vec![[[0u128; B]; B]; t_len];
    for t in 0..t_len {
        for a in 0..B {
            for b in 0..B {
                s_trans[t][a][b] = seq[t][b][a];
            }
        }
    }

    let mut a_poly: Vec<Vec<[u128; B]>> = vec![Vec::new(); TWO_B];
    let mut b_poly: Vec<Vec<[u128; B]>> = vec![Vec::new(); TWO_B];
    let mut nom_deg = [0usize; TWO_B];

    for i in 0..B {
        let mut unit = [0u128; B];
        unit[i] = 1;
        a_poly[i].push(unit);
        b_poly[i].push([0u128; B]);

        a_poly[B + i].push([0u128; B]);
        b_poly[B + i].push(unit);
    }

    for t in 0..t_len {
        // 1. Discrepancy matrix `delta in (Z/rZ)^{TWO_B x B}` accumulated in `U256` per `(i, col)`:
        let mut delta = [[0u128; B]; TWO_B];
        for i in 0..TWO_B {
            let mut acc_row = [U256::ZERO; B];
            let mut dirty = [false; B];
            if let Some(&bt) = b_poly[i].get(t) {
                for col in 0..B {
                    if bt[col] != 0 {
                        acc_row[col].add_u128(bt[col]);
                        dirty[col] = true;
                    }
                }
            }
            let k_lim = a_poly[i].len().min(t + 1);
            for k in 0..k_lim {
                let ak = a_poly[i][k];
                if ak == [0u128; B] {
                    continue;
                }
                let st = &s_trans[t - k];
                for a_lane in 0..B {
                    let c_val = ak[a_lane];
                    if c_val == 0 {
                        continue;
                    }
                    for col in 0..B {
                        let sv = st[a_lane][col];
                        if sv != 0 {
                            acc_row[col].add_mul_u128(c_val, sv);
                            dirty[col] = true;
                            ops.fmul += 1;
                            ops.fadd += 1;
                        }
                    }
                }
            }
            for col in 0..B {
                if dirty[col] {
                    delta[i][col] = acc_row[col].rem_mod_r(mr.r);
                }
            }
        }

        // 2. Minimal-degree Popov pivot elimination across the `B` discrepancy columns:
        let mut used_piv = [false; TWO_B];
        for col in 0..B {
            let mut best_piv: Option<usize> = None;
            for i in 0..TWO_B {
                if !used_piv[i] && delta[i][col] != 0 {
                    match best_piv {
                        None => best_piv = Some(i),
                        Some(cur_best) => {
                            if nom_deg[i] < nom_deg[cur_best] {
                                best_piv = Some(i);
                            }
                        }
                    }
                }
            }
            let Some(piv) = best_piv else {
                continue;
            };
            used_piv[piv] = true;
            let inv_pv = mr.inv(delta[piv][col], ops);

            let piv_delta = delta[piv];
            let piv_a = a_poly[piv].clone();
            let piv_b = b_poly[piv].clone();

            for i in 0..TWO_B {
                if used_piv[i] || delta[i][col] == 0 {
                    continue;
                }
                let mu = mr.mul(delta[i][col], inv_pv, ops);
                delta[i][col] = 0;
                for c2 in (col + 1)..B {
                    if piv_delta[c2] != 0 {
                        let sub = mr.mul(mu, piv_delta[c2], ops);
                        delta[i][c2] = mr.sub(delta[i][c2], sub, ops);
                    }
                }
                if a_poly[i].len() < piv_a.len() {
                    a_poly[i].resize(piv_a.len(), [0u128; B]);
                }
                for (k, &pak) in piv_a.iter().enumerate() {
                    for lane in 0..B {
                        if pak[lane] != 0 {
                            let sub = mr.mul(mu, pak[lane], ops);
                            a_poly[i][k][lane] = mr.sub(a_poly[i][k][lane], sub, ops);
                        }
                    }
                }
                if b_poly[i].len() < piv_b.len() {
                    b_poly[i].resize(piv_b.len(), [0u128; B]);
                }
                for (k, &pbk) in piv_b.iter().enumerate() {
                    for lane in 0..B {
                        if pbk[lane] != 0 {
                            let sub = mr.mul(mu, pbk[lane], ops);
                            b_poly[i][k][lane] = mr.sub(b_poly[i][k][lane], sub, ops);
                        }
                    }
                }
            }
        }

        // 3. Shift pivot rows by `x`:
        for piv in 0..TWO_B {
            if used_piv[piv] {
                if a_poly[piv].iter().any(|&v| v != [0u128; B]) {
                    a_poly[piv].insert(0, [0u128; B]);
                }
                if b_poly[piv].iter().any(|&v| v != [0u128; B]) {
                    b_poly[piv].insert(0, [0u128; B]);
                }
                nom_deg[piv] += 1;
            }
        }
    }

    let mut cands = Vec::new();
    for i in 0..TWO_B {
        if nom_deg[i] + 1 >= t_len {
            continue;
        }
        let mut coeffs = a_poly[i].clone();
        while coeffs.last() == Some(&[0u128; B]) {
            coeffs.pop();
        }
        if coeffs.is_empty() {
            continue;
        }
        let j_max = coeffs.len() - 1;
        cands.push(MatrixBmCandidate {
            nom_deg: nom_deg[i],
            j_max,
            coeffs,
        });
    }
    cands.sort_by_key(|c| (c.nom_deg, c.j_max));
    cands
}

/// Explicit `32 x 32` Beckermann-Labahn Popov `sigma`-basis Matrix Berlekamp-Massey over `(Z/rZ)^{16 x 16}[x]`.
#[inline]
pub fn matrix_berlekamp_massey_b16(
    seq: &[[Block16; BLOCK_B16]],
    mr: &ModR,
    ops: &mut OpCounter,
) -> Vec<MatrixBmCandidate<BLOCK_B16>> {
    matrix_berlekamp_massey_delayed::<BLOCK_B16, 32>(seq, mr, ops)
}

/// Explicit `16 x 16` Beckermann-Labahn Popov `sigma`-basis Matrix Berlekamp-Massey over `(Z/rZ)^{8 x 8}[x]`.
#[inline]
pub fn matrix_berlekamp_massey_b8(
    seq: &[[Block8; BLOCK_B8]],
    mr: &ModR,
    ops: &mut OpCounter,
) -> Vec<MatrixBmCandidate<BLOCK_B8>> {
    matrix_berlekamp_massey_delayed::<BLOCK_B8, 16>(seq, mr, ops)
}

/// Explicit `8 x 8` Beckermann-Labahn Popov `sigma`-basis Matrix Berlekamp-Massey over `(Z/rZ)^{4 x 4}[x]`.
#[inline]
pub fn matrix_berlekamp_massey_b4(
    seq: &[[Block4; BLOCK_B4]],
    mr: &ModR,
    ops: &mut OpCounter,
) -> Vec<MatrixBmCandidate<BLOCK_B4>> {
    matrix_berlekamp_massey_delayed::<BLOCK_B4, 8>(seq, mr, ops)
}

/// Generic `B`-lane (`B in {4, 8}`) CSR Delayed-Reduction Block Wiedemann right-kernel solver on
/// compacted `rows` (`n_cols` active columns).
fn block_wiedemann_delayed_right_kernel_generic<const B: usize, const TWO_B: usize>(
    csr: &CsrMatrix,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, WiedemannKrylovStats)> {
    if csr.n_rows == 0 || csr.n_cols == 0 {
        return None;
    }
    let m_rows = csr.n_rows;
    let n_cols = csr.n_cols;
    let mut krylov_passes = 0usize;
    let mut eval_passes = 0usize;

    for _attempt in 0..8 {
        // Sparse row-mixing preconditioner `C in (Z/rZ)^{n_cols x m_rows}` guaranteeing every row
        // `0..m_rows` is deterministically wired into `C` (`ri % n_cols`) plus two random links/row.
        let mut c_rows: Vec<Vec<(usize, u128)>> = vec![Vec::with_capacity(4); n_cols];
        for ri in 0..m_rows {
            let tc = ri % n_cols;
            let w = if ri < n_cols {
                1u128
            } else {
                1 + rng.gen_range_u128(mr.r - 1)
            };
            c_rows[tc].push((ri, w));
        }
        for crow in &mut c_rows {
            for _ in 0..2 {
                let r_rand = (rng.next_u64() as usize) % m_rows;
                if crow.iter().all(|&(r0, _)| r0 != r_rand) {
                    let w = 1 + rng.gen_range_u128(mr.r - 1);
                    crow.push((r_rand, w));
                }
            }
        }
        let d1: Vec<u128> = (0..n_cols)
            .map(|_| 1 + rng.gen_range_u128(mr.r - 1))
            .collect();

        // Sparse weight-2 unit/weighted left projection `U^T in (Z/rZ)^{B x n_cols}`:
        let mut u_proj: Vec<Vec<(usize, u128)>> = vec![Vec::with_capacity(3); B];
        for (lane, u_lane) in u_proj.iter_mut().enumerate() {
            for k in 0..3usize.min(n_cols) {
                let col = ((rng.next_u64() as usize) + lane * 19 + k * 37) % n_cols;
                if u_lane.iter().all(|&(c, _)| c != col) {
                    let w = if k == 0 {
                        1u128
                    } else {
                        1 + rng.gen_range_u128(mr.r - 1)
                    };
                    u_lane.push((col, w));
                }
            }
        }

        // Random `B`-lane right starting block `Z in (Z/rZ)^{n_cols x B}`:
        let z_block: Vec<[u128; B]> = (0..n_cols)
            .map(|_| std::array::from_fn(|_| 1 + rng.gen_range_u128(mr.r - 1)))
            .collect();

        let mut tmp_m = vec![[0u128; B]; m_rows];
        let mut scaled = vec![[0u128; B]; n_cols];
        let mut apply_b = |v_in: &[[u128; B]], v_out: &mut [[u128; B]], ops: &mut OpCounter| {
            for j in 0..n_cols {
                let dj = d1[j];
                for lane in 0..B {
                    let v = v_in[j][lane];
                    scaled[j][lane] = if v == 0 { 0 } else { mr.mul(dj, v, ops) };
                }
            }
            csr.spmv_delayed::<B>(&scaled, &mut tmp_m, mr, ops);
            for (i, crow) in c_rows.iter().enumerate() {
                let mut acc = [U256::ZERO; B];
                let mut dirty = [false; B];
                for &(ri, wi) in crow {
                    let tr = tmp_m[ri];
                    if wi == 1 {
                        for lane in 0..B {
                            if tr[lane] != 0 {
                                acc[lane].add_u128(tr[lane]);
                                dirty[lane] = true;
                                ops.fadd += 1;
                            }
                        }
                    } else {
                        for lane in 0..B {
                            if tr[lane] != 0 {
                                acc[lane].add_mul_u128(wi, tr[lane]);
                                dirty[lane] = true;
                                ops.fmul += 1;
                                ops.fadd += 1;
                            }
                        }
                    }
                }
                let mut row_res = [0u128; B];
                for lane in 0..B {
                    if dirty[lane] {
                        row_res[lane] = acc[lane].rem_mod_r(mr.r);
                    }
                }
                v_out[i] = row_res;
            }
        };

        let q_ceil = n_cols.div_ceil(B);
        let seq_len = 2 * q_ceil + 6;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = z_block.clone();
        let mut nxt = vec![[0u128; B]; n_cols];

        for step in 0..seq_len {
            let mut s_mat = [[0u128; B]; B];
            for (l_row, u_lane) in u_proj.iter().enumerate() {
                let mut acc = [U256::ZERO; B];
                let mut dirty = [false; B];
                for &(col, weight) in u_lane {
                    let c_vec = cur[col];
                    if weight == 1 {
                        for r_col in 0..B {
                            if c_vec[r_col] != 0 {
                                acc[r_col].add_u128(c_vec[r_col]);
                                dirty[r_col] = true;
                                ops.fadd += 1;
                            }
                        }
                    } else {
                        for r_col in 0..B {
                            if c_vec[r_col] != 0 {
                                acc[r_col].add_mul_u128(weight, c_vec[r_col]);
                                dirty[r_col] = true;
                                ops.fmul += 1;
                                ops.fadd += 1;
                            }
                        }
                    }
                }
                for r_col in 0..B {
                    if dirty[r_col] {
                        s_mat[l_row][r_col] = acc[r_col].rem_mod_r(mr.r);
                    }
                }
            }
            seq.push(s_mat);
            if step + 1 < seq_len {
                apply_b(&cur, &mut nxt, ops);
                krylov_passes += 1;
                std::mem::swap(&mut cur, &mut nxt);
            }
        }

        let cands = matrix_berlekamp_massey_delayed::<B, TWO_B>(&seq, mr, ops);
        if cands.is_empty() {
            continue;
        }

        // Simultaneously evaluate up to `B` candidate polynomial rows in ONE shared block-Krylov pass,
        // accumulating `w_vecs[idx][col]` in `U256` per step:
        let num_try = cands.len().min(B);
        let max_j = cands[..num_try].iter().map(|c| c.j_max).max().unwrap_or(0);
        let mut w_acc = vec![vec![U256::ZERO; n_cols]; num_try];
        let mut bk_z = z_block;

        for k in 0..=max_j {
            for idx in 0..num_try {
                let cand = &cands[idx];
                if k <= cand.j_max {
                    let cb = cand.coeffs[cand.j_max - k];
                    if cb != [0u128; B] {
                        let w_out = &mut w_acc[idx];
                        for col in 0..n_cols {
                            let zc = bk_z[col];
                            for lane in 0..B {
                                if cb[lane] != 0 && zc[lane] != 0 {
                                    w_out[col].add_mul_u128(cb[lane], zc[lane]);
                                    ops.fmul += 1;
                                    ops.fadd += 1;
                                }
                            }
                        }
                    }
                }
            }
            if k < max_j {
                apply_b(&bk_z, &mut nxt, ops);
                eval_passes += 1;
                std::mem::swap(&mut bk_z, &mut nxt);
            }
        }

        let max_shifts = cands[..num_try]
            .iter()
            .map(|c| (c.nom_deg + 2).saturating_sub(c.j_max).max(1))
            .max()
            .unwrap_or(2)
            .min(6);

        let mut packed_cand = vec![[0u128; B]; n_cols];
        for col in 0..n_cols {
            for idx in 0..num_try {
                packed_cand[col][idx] = w_acc[idx][col].rem_mod_r(mr.r);
            }
        }
        let mut cand_scaled = vec![[0u128; B]; n_cols];
        let mut check_block = vec![[0u128; B]; m_rows];

        for shift in 0..max_shifts {
            for col in 0..n_cols {
                let dj = d1[col];
                for idx in 0..num_try {
                    cand_scaled[col][idx] = if packed_cand[col][idx] == 0 {
                        0
                    } else {
                        mr.mul(dj, packed_cand[col][idx], ops)
                    };
                }
            }
            csr.spmv_delayed::<B>(&cand_scaled, &mut check_block, mr, ops);
            eval_passes += 1;

            for idx in 0..num_try {
                let non_zero = (0..n_cols).any(|col| cand_scaled[col][idx] != 0);
                if !non_zero {
                    continue;
                }
                let in_kernel = (0..m_rows).all(|r_i| check_block[r_i][idx] == 0);
                if in_kernel {
                    let v: Vec<u128> = (0..n_cols).map(|col| cand_scaled[col][idx]).collect();
                    let stats = WiedemannKrylovStats {
                        krylov_spmv_passes: krylov_passes,
                        eval_spmv_passes: eval_passes,
                        total_spmv_passes: krylov_passes + eval_passes,
                        generator_deg: cands[idx].nom_deg,
                    };
                    return Some((v, stats));
                }
            }
            if shift + 1 < max_shifts {
                apply_b(&packed_cand, &mut nxt, ops);
                eval_passes += 1;
                std::mem::swap(&mut packed_cand, &mut nxt);
            }
        }
    }
    None
}

/// Explicit `b = 8` CSR Delayed-Reduction Block Wiedemann right-kernel solver (`16 x 16` Matrix BM).
pub fn block_wiedemann_delayed_right_kernel_b8(
    rows: &[SparseRow],
    n_cols: usize,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, WiedemannKrylovStats)> {
    let csr = CsrMatrix::from_sparse_rows(rows, n_cols, mr.r);
    block_wiedemann_delayed_right_kernel_generic::<BLOCK_B8, 16>(&csr, mr, rng, ops)
}

/// Explicit `b = 4` CSR Delayed-Reduction Block Wiedemann right-kernel solver (`8 x 8` Matrix BM).
pub fn block_wiedemann_delayed_right_kernel_b4(
    rows: &[SparseRow],
    n_cols: usize,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, WiedemannKrylovStats)> {
    let csr = CsrMatrix::from_sparse_rows(rows, n_cols, mr.r);
    block_wiedemann_delayed_right_kernel_generic::<BLOCK_B4, 8>(&csr, mr, rng, ops)
}

/// Frozen Round-3 `b = 4` immediate-reduction Block Wiedemann right-kernel solver (`PR #7588` baseline).
pub fn block_wiedemann_frozen_r3_b4(
    rows: &[SparseRow],
    n_cols: usize,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, WiedemannKrylovStats)> {
    if rows.is_empty() || n_cols == 0 {
        return None;
    }
    let m_rows = rows.len();
    let mut krylov_passes = 0usize;
    let mut eval_passes = 0usize;

    for _attempt in 0..8 {
        let mut c_rows: Vec<Vec<(usize, u128)>> = vec![Vec::with_capacity(4); n_cols];
        for ri in 0..m_rows {
            let tc = ri % n_cols;
            let w = 1 + rng.gen_range_u128(mr.r - 1);
            c_rows[tc].push((ri, w));
        }
        for crow in &mut c_rows {
            for _ in 0..2 {
                let r_rand = (rng.next_u64() as usize) % m_rows;
                if crow.iter().all(|&(r0, _)| r0 != r_rand) {
                    let w = 1 + rng.gen_range_u128(mr.r - 1);
                    crow.push((r_rand, w));
                }
            }
        }
        let d1: Vec<u128> = (0..n_cols)
            .map(|_| 1 + rng.gen_range_u128(mr.r - 1))
            .collect();

        let mut u_proj: [Vec<(usize, u128)>; BLOCK_B4] = [
            Vec::with_capacity(3),
            Vec::with_capacity(3),
            Vec::with_capacity(3),
            Vec::with_capacity(3),
        ];
        for (lane, u_lane) in u_proj.iter_mut().enumerate() {
            for k in 0..3usize.min(n_cols) {
                let col = ((rng.next_u64() as usize) + lane * 17 + k * 31) % n_cols;
                if u_lane.iter().all(|&(c, _)| c != col) {
                    let w = 1 + rng.gen_range_u128(mr.r - 1);
                    u_lane.push((col, w));
                }
            }
        }

        let z_block: Vec<Block4> = (0..n_cols)
            .map(|_| {
                [
                    1 + rng.gen_range_u128(mr.r - 1),
                    1 + rng.gen_range_u128(mr.r - 1),
                    1 + rng.gen_range_u128(mr.r - 1),
                    1 + rng.gen_range_u128(mr.r - 1),
                ]
            })
            .collect();

        let mut tmp_m = vec![[0u128; BLOCK_B4]; m_rows];
        let mut scaled = vec![[0u128; BLOCK_B4]; n_cols];
        let mut apply_b_block4 = |v_in: &[Block4], v_out: &mut [Block4], ops: &mut OpCounter| {
            for j in 0..n_cols {
                let dj = d1[j];
                for lane in 0..BLOCK_B4 {
                    scaled[j][lane] = mr.mul(dj, v_in[j][lane], ops);
                }
            }
            spmv_block4_frozen_r3(rows, &scaled, &mut tmp_m, mr, ops);
            for (i, crow) in c_rows.iter().enumerate() {
                let mut acc = [0u128; BLOCK_B4];
                for &(ri, wi) in crow {
                    let tr = tmp_m[ri];
                    for lane in 0..BLOCK_B4 {
                        if tr[lane] != 0 {
                            let prod = mr.mul(wi, tr[lane], ops);
                            acc[lane] = mr.add(acc[lane], prod, ops);
                        }
                    }
                }
                v_out[i] = acc;
            }
        };

        let q_ceil = n_cols.div_ceil(BLOCK_B4);
        let seq_len = 2 * q_ceil + 6;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = z_block.clone();
        let mut nxt = vec![[0u128; BLOCK_B4]; n_cols];

        for step in 0..seq_len {
            let mut s_mat = [[0u128; BLOCK_B4]; BLOCK_B4];
            for l_row in 0..BLOCK_B4 {
                for &(col, weight) in &u_proj[l_row] {
                    let c_vec = cur[col];
                    for r_col in 0..BLOCK_B4 {
                        if c_vec[r_col] != 0 {
                            let prod = mr.mul(weight, c_vec[r_col], ops);
                            s_mat[l_row][r_col] = mr.add(s_mat[l_row][r_col], prod, ops);
                        }
                    }
                }
            }
            seq.push(s_mat);
            if step + 1 < seq_len {
                apply_b_block4(&cur, &mut nxt, ops);
                krylov_passes += 1;
                std::mem::swap(&mut cur, &mut nxt);
            }
        }

        let cands = matrix_berlekamp_massey_b4(&seq, mr, ops);
        if cands.is_empty() {
            continue;
        }

        let num_try = cands.len().min(BLOCK_B4);
        let max_j = cands[..num_try].iter().map(|c| c.j_max).max().unwrap_or(0);
        let mut w_vecs = vec![vec![0u128; n_cols]; num_try];
        let mut bk_z = z_block;

        for k in 0..=max_j {
            for idx in 0..num_try {
                let cand = &cands[idx];
                if k <= cand.j_max {
                    let c4 = cand.coeffs[cand.j_max - k];
                    if c4 != [0u128; BLOCK_B4] {
                        let w_out = &mut w_vecs[idx];
                        for col in 0..n_cols {
                            let zc = bk_z[col];
                            let mut s = w_out[col];
                            for lane in 0..BLOCK_B4 {
                                if c4[lane] != 0 && zc[lane] != 0 {
                                    let prod = mr.mul(c4[lane], zc[lane], ops);
                                    s = mr.add(s, prod, ops);
                                }
                            }
                            w_out[col] = s;
                        }
                    }
                }
            }
            if k < max_j {
                apply_b_block4(&bk_z, &mut nxt, ops);
                eval_passes += 1;
                std::mem::swap(&mut bk_z, &mut nxt);
            }
        }

        let max_shifts = cands[..num_try]
            .iter()
            .map(|c| (c.nom_deg + 2).saturating_sub(c.j_max).max(1))
            .max()
            .unwrap_or(2)
            .min(6);

        let mut packed_cand = vec![[0u128; BLOCK_B4]; n_cols];
        for col in 0..n_cols {
            for idx in 0..num_try {
                packed_cand[col][idx] = w_vecs[idx][col];
            }
        }
        let mut cand_scaled = vec![[0u128; BLOCK_B4]; n_cols];
        let mut check_block = vec![[0u128; BLOCK_B4]; m_rows];

        for shift in 0..max_shifts {
            for col in 0..n_cols {
                let dj = d1[col];
                for idx in 0..num_try {
                    cand_scaled[col][idx] = if packed_cand[col][idx] == 0 {
                        0
                    } else {
                        mr.mul(dj, packed_cand[col][idx], ops)
                    };
                }
            }
            spmv_block4_frozen_r3(rows, &cand_scaled, &mut check_block, mr, ops);
            eval_passes += 1;

            for idx in 0..num_try {
                let non_zero = (0..n_cols).any(|col| cand_scaled[col][idx] != 0);
                if !non_zero {
                    continue;
                }
                let in_kernel = (0..m_rows).all(|r_i| check_block[r_i][idx] == 0);
                if in_kernel {
                    let v: Vec<u128> = (0..n_cols).map(|col| cand_scaled[col][idx]).collect();
                    let stats = WiedemannKrylovStats {
                        krylov_spmv_passes: krylov_passes,
                        eval_spmv_passes: eval_passes,
                        total_spmv_passes: krylov_passes + eval_passes,
                        generator_deg: cands[idx].nom_deg,
                    };
                    return Some((v, stats));
                }
            }
            if shift + 1 < max_shifts {
                apply_b_block4(&packed_cand, &mut nxt, ops);
                eval_passes += 1;
                std::mem::swap(&mut packed_cand, &mut nxt);
            }
        }
    }
    None
}

/// Strip 0-nnz unused columns and solve via Frozen-R3 `b = 4` Block Wiedemann (`v[d1_col] == 1`).
pub fn block_wiedemann_full_logs_frozen_r3_b4(
    rows: &[SparseRow],
    total_cols: usize,
    d1_col: usize,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, WiedemannKrylovStats)> {
    let (mut v, st) = compact_and_solve_with_mode(
        rows,
        total_cols,
        &[d1_col],
        mr,
        rng,
        ops,
        KernelMode::FrozenR3B4,
    )?;
    let scale = mr.inv(v[d1_col], ops);
    for slot in &mut v {
        if *slot != 0 {
            *slot = mr.mul(*slot, scale, ops);
        }
    }
    Some((v, st))
}

/// Recover `d_hat = v[d2_col] / v[d1_col] mod r` via Frozen-R3 `b = 4` Block Wiedemann.
pub fn block_wiedemann_target_ratio_frozen_r3_b4(
    rows: &[SparseRow],
    total_cols: usize,
    d1_col: usize,
    d2_col: usize,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(u128, WiedemannKrylovStats)> {
    let (v, st) = compact_and_solve_with_mode(
        rows,
        total_cols,
        &[d1_col],
        mr,
        rng,
        ops,
        KernelMode::FrozenR3B4,
    )?;
    let inv_v1 = mr.inv(v[d1_col], ops);
    Some((mr.mul(v[d2_col], inv_v1, ops), st))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum KernelMode {
    FrozenR3B4,
    DelayedB8Fixed,
    DelayedAdaptiveB8B4,
}

fn compact_and_solve_with_mode(
    rows: &[SparseRow],
    total_cols: usize,
    required_nonzero_cols: &[usize],
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
    mode: KernelMode,
) -> Option<(Vec<u128>, WiedemannKrylovStats)> {
    let mut col_used = vec![false; total_cols];
    for row in rows {
        for &(c, val) in row {
            if c < total_cols && val != 0 {
                col_used[c] = true;
            }
        }
    }
    for &req in required_nonzero_cols {
        if req >= total_cols || !col_used[req] {
            return None;
        }
    }
    let mut remap = vec![usize::MAX; total_cols];
    let mut unmap = Vec::with_capacity(total_cols);
    for (c, &u) in col_used.iter().enumerate() {
        if u {
            remap[c] = unmap.len();
            unmap.push(c);
        }
    }
    let compact_cols = unmap.len();
    let work_rows: Vec<SparseRow> = if compact_cols == total_cols {
        rows.to_vec()
    } else {
        rows.iter()
            .map(|r| r.iter().map(|&(c, val)| (remap[c], val)).collect())
            .collect()
    };
    let csr_opt = if mode != KernelMode::FrozenR3B4 {
        Some(CsrMatrix::from_sparse_rows(&work_rows, compact_cols, mr.r))
    } else {
        None
    };

    let mut acc_stats = WiedemannKrylovStats::default();
    for _ in 0..8 {
        let (v_comp, st) = match mode {
            KernelMode::FrozenR3B4 => {
                block_wiedemann_frozen_r3_b4(&work_rows, compact_cols, mr, rng, ops)?
            }
            KernelMode::DelayedB8Fixed => block_wiedemann_delayed_right_kernel_generic::<
                BLOCK_B8,
                16,
            >(
                csr_opt.as_ref().expect("csr"), mr, rng, ops
            )?,
            KernelMode::DelayedAdaptiveB8B4 => {
                let csr = csr_opt.as_ref().expect("csr");
                if compact_cols >= ADAPTIVE_B8_MIN_COLS {
                    block_wiedemann_delayed_right_kernel_generic::<BLOCK_B8, 16>(csr, mr, rng, ops)?
                } else {
                    block_wiedemann_delayed_right_kernel_generic::<BLOCK_B4, 8>(csr, mr, rng, ops)?
                }
            }
        };
        acc_stats.krylov_spmv_passes += st.krylov_spmv_passes;
        acc_stats.eval_spmv_passes += st.eval_spmv_passes;
        acc_stats.total_spmv_passes += st.total_spmv_passes;
        acc_stats.generator_deg = st.generator_deg;
        if required_nonzero_cols
            .iter()
            .all(|&req| v_comp[remap[req]] != 0)
        {
            let mut full = vec![0u128; total_cols];
            for (ci, &orig_c) in unmap.iter().enumerate() {
                full[orig_c] = v_comp[ci];
            }
            return Some((full, acc_stats));
        }
    }
    None
}

/// Telemetry for the combined **Lead R4-L3 + R4-L4** `Markowitz SGE + Delayed-Reduction b = 8 / b = 4`
/// linear algebra pipeline.
#[derive(Clone, Copy, Debug, Default)]
pub struct R4SgeBwStats {
    pub sge: MarkowitzSgeStats,
    pub krylov: WiedemannKrylovStats,
    pub block_width_used: usize,
}

/// **Lead R4-L3 + R4-L4**: Compress `[A_FB | B_LP]` via `markowitz_sge_mod_r`, solve the compressed
/// core with CSR Row-Wise Delayed-Reduction `b = 8` Block Wiedemann (`b = 4` fallback if `N_core < 64`),
/// and reconstruct `100%` of normalized FB & LP discrete logarithms (`full_v[d1_col] == 1`) via reverse
/// chronological back-substitution.
pub fn solve_sge_delayed_bw_full_logs(
    rows: &[SparseRow],
    total_cols: usize,
    base_cols: usize,
    d1_col: usize,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, R4SgeBwStats)> {
    let sge_sys = markowitz_sge_mod_r(rows, total_cols, base_cols, &[d1_col], 16, 12, mr, ops);
    let core_d1 = sge_sys.orig_to_core_col[d1_col];
    if core_d1 == usize::MAX || sge_sys.core_rows.is_empty() {
        return None;
    }
    let block_width_used = if sge_sys.stats.cols_after >= ADAPTIVE_B8_MIN_COLS {
        BLOCK_B8
    } else {
        BLOCK_B4
    };
    let (mut core_v, krylov) = compact_and_solve_with_mode(
        &sge_sys.core_rows,
        sge_sys.stats.cols_after,
        &[core_d1],
        mr,
        rng,
        ops,
        KernelMode::DelayedAdaptiveB8B4,
    )?;
    let scale = mr.inv(core_v[core_d1], ops);
    for slot in &mut core_v {
        if *slot != 0 {
            *slot = mr.mul(*slot, scale, ops);
        }
    }
    let full_v = sge_sys.reconstruct_full_logs(&core_v, mr, ops);
    Some((
        full_v,
        R4SgeBwStats {
            sge: sge_sys.stats,
            krylov,
            block_width_used,
        },
    ))
}

/// Explicit un-compressed `b = 8` CSR Delayed-Reduction Block Wiedemann full-log solver (`v[d1_col] == 1`),
/// used in the 4-way identical-matrix comparator to isolate `b = 8` delayed-reduction gains from SGE gains.
pub fn block_wiedemann_delayed_full_logs_b8(
    rows: &[SparseRow],
    total_cols: usize,
    d1_col: usize,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, WiedemannKrylovStats)> {
    let (mut v, st) = compact_and_solve_with_mode(
        rows,
        total_cols,
        &[d1_col],
        mr,
        rng,
        ops,
        KernelMode::DelayedB8Fixed,
    )?;
    let scale = mr.inv(v[d1_col], ops);
    for slot in &mut v {
        if *slot != 0 {
            *slot = mr.mul(*slot, scale, ops);
        }
    }
    Some((v, st))
}

/// 4-way identical-matrix linear-algebra comparator (`Scalar-b1`, `Frozen-R3-BW4`, `R4-DelayedBW8-Raw`,
/// `R4-SGE+AdaptiveBW8`) asserting `100%` normalized FB discrete-log vector parity across all 4 arms.
#[derive(Clone, Debug)]
pub struct FourWayLaComparison {
    pub active_cols_before: usize,
    pub active_rows_before: usize,
    pub total_nnz_before: usize,
    pub sge_cols_after: usize,
    pub sge_rows_after: usize,
    pub sge_col_shrink_pct: f64,
    pub sge_adaptive_block_width: usize,
    pub scalar_total_passes: usize,
    pub scalar_fpm: u64,
    pub frozen_r3_bw4_total_passes: usize,
    pub frozen_r3_bw4_fpm: u64,
    pub r4_delayed_bw8_raw_total_passes: usize,
    pub r4_delayed_bw8_raw_fpm: u64,
    pub r4_sge_bw_total_passes: usize,
    pub r4_sge_bw_fpm: u64,
    pub pass_reduction_vs_r3_bw4: f64,
    pub pass_reduction_vs_scalar: f64,
    pub fpm_speedup_vs_r3_bw4: f64,
    pub fpm_speedup_vs_scalar: f64,
    pub exact_fb_log_parity_all4: bool,
}

pub fn compare_four_way_la_on_system(
    rows: &[SparseRow],
    n_fb: usize,
    total_cols: usize,
    d1_col: usize,
    r: u128,
    seed: u64,
) -> Option<FourWayLaComparison> {
    let mr = ModR::new(r);
    let total_nnz_before: usize = rows.iter().map(|row| row.len()).sum();

    // 1. Frozen-R2 Scalar Wiedemann (`b = 1`):
    let mut ops_scalar = OpCounter::default();
    let mut rng_s = Rng64::new(seed ^ 0x5343_414C_4152_0001);
    let (mut v_scalar, st_scalar) = compact_and_solve_scalar_wiedemann(
        rows,
        total_cols,
        &[d1_col],
        &mr,
        &mut rng_s,
        &mut ops_scalar,
    )?;
    let inv_s = mr.inv(v_scalar[d1_col], &mut ops_scalar);
    for slot in &mut v_scalar {
        if *slot != 0 {
            *slot = mr.mul(*slot, inv_s, &mut ops_scalar);
        }
    }

    // 2. Frozen-R3 Immediate-Reduction `b = 4` Block Wiedemann:
    let mut ops_r3 = OpCounter::default();
    let mut rng_r3 = Rng64::new(seed ^ 0x5233_4257_3400_0002);
    let (v_r3, st_r3) = block_wiedemann_full_logs_frozen_r3_b4(
        rows,
        total_cols,
        d1_col,
        &mr,
        &mut rng_r3,
        &mut ops_r3,
    )?;

    // 3. R4 Raw CSR Delayed-Reduction `b = 8` Block Wiedemann (`16 x 16` Matrix BM):
    let mut ops_bw8 = OpCounter::default();
    let mut rng_bw8 = Rng64::new(seed ^ 0x5234_4257_3800_0003);
    let (v_bw8, st_bw8) = block_wiedemann_delayed_full_logs_b8(
        rows,
        total_cols,
        d1_col,
        &mr,
        &mut rng_bw8,
        &mut ops_bw8,
    )?;

    // 4. R4 Markowitz SGE + Adaptive Delayed-Reduction `b = 8 / b = 4` + Reverse Back-Substitution:
    let mut ops_sge_bw = OpCounter::default();
    let mut rng_sge = Rng64::new(seed ^ 0x5234_5347_4542_0004);
    let (v_sge_bw, st_sge_bw) = solve_sge_delayed_bw_full_logs(
        rows,
        total_cols,
        n_fb,
        d1_col,
        &mr,
        &mut rng_sge,
        &mut ops_sge_bw,
    )?;

    let parity = v_scalar[..n_fb] == v_r3[..n_fb]
        && v_scalar[..n_fb] == v_bw8[..n_fb]
        && v_scalar[..n_fb] == v_sge_bw[..n_fb];

    Some(FourWayLaComparison {
        active_cols_before: st_sge_bw.sge.active_cols_before,
        active_rows_before: st_sge_bw.sge.rows_before,
        total_nnz_before,
        sge_cols_after: st_sge_bw.sge.cols_after,
        sge_rows_after: st_sge_bw.sge.rows_after,
        sge_col_shrink_pct: st_sge_bw.sge.col_shrink_pct,
        sge_adaptive_block_width: st_sge_bw.block_width_used,
        scalar_total_passes: st_scalar.total_spmv_passes,
        scalar_fpm: ops_scalar.fpm(),
        frozen_r3_bw4_total_passes: st_r3.total_spmv_passes,
        frozen_r3_bw4_fpm: ops_r3.fpm(),
        r4_delayed_bw8_raw_total_passes: st_bw8.total_spmv_passes,
        r4_delayed_bw8_raw_fpm: ops_bw8.fpm(),
        r4_sge_bw_total_passes: st_sge_bw.krylov.total_spmv_passes,
        r4_sge_bw_fpm: ops_sge_bw.fpm(),
        pass_reduction_vs_r3_bw4: (st_r3.total_spmv_passes as f64)
            / (st_sge_bw.krylov.total_spmv_passes.max(1) as f64),
        pass_reduction_vs_scalar: (st_scalar.total_spmv_passes as f64)
            / (st_sge_bw.krylov.total_spmv_passes.max(1) as f64),
        fpm_speedup_vs_r3_bw4: (ops_r3.fpm() as f64) / (ops_sge_bw.fpm().max(1) as f64),
        fpm_speedup_vs_scalar: (ops_scalar.fpm() as f64) / (ops_sge_bw.fpm().max(1) as f64),
        exact_fb_log_parity_all4: parity,
    })
}

/// **Round-5 Sign-Split `+-1` Zero-Multiply CSR `U256` Delayed-Reduction Block Wiedemann**
/// (`B in {4, 8, 16}`): uses `SignSplitCsrMatrix` (`0 fmul` on `+-1, +-2`), sparse `{+-1}`
/// row-mixing preconditioner `C` (`0 fmul`), sparse `{+-1}` left projection `U^T` (`0 fmul`),
/// random `d_rand` diagonal for `100%` first-attempt minimal polynomial, and compact Pass-2 evaluation.
fn block_wiedemann_sign_split_right_kernel_generic<const B: usize, const TWO_B: usize>(
    csr: &SignSplitCsrMatrix,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, WiedemannKrylovStats)> {
    if csr.n_rows == 0 || csr.n_cols == 0 {
        return None;
    }
    let m_rows = csr.n_rows;
    let n_cols = csr.n_cols;
    let mut krylov_passes = 0usize;
    let mut eval_passes = 0usize;

    for attempt in 0..8usize {
        let fast_unit_precond = attempt < 3 && mr.r > 5;
        let mut c_pos: Vec<Vec<usize>> = vec![Vec::with_capacity(4); n_cols];
        let mut c_neg: Vec<Vec<usize>> = vec![Vec::with_capacity(4); n_cols];
        let mut c_heavy: Vec<Vec<(usize, u128)>> = vec![Vec::new(); n_cols];

        for ri in 0..m_rows {
            let tc = ri % n_cols;
            if fast_unit_precond || ri < n_cols {
                if ri < n_cols || (rng.next_u64() & 1) == 0 {
                    c_pos[tc].push(ri);
                } else {
                    c_neg[tc].push(ri);
                }
            } else {
                let w = 1 + rng.gen_range_u128(mr.r - 1);
                c_heavy[tc].push((ri, w));
            }
        }
        for i in 0..n_cols {
            for _ in 0..2 {
                let r_rand = (rng.next_u64() as usize) % m_rows;
                let dup = c_pos[i].contains(&r_rand)
                    || c_neg[i].contains(&r_rand)
                    || c_heavy[i].iter().any(|&(r0, _)| r0 == r_rand);
                if !dup {
                    if fast_unit_precond {
                        if (rng.next_u64() & 1) == 0 {
                            c_pos[i].push(r_rand);
                        } else {
                            c_neg[i].push(r_rand);
                        }
                    } else {
                        let w = 1 + rng.gen_range_u128(mr.r - 1);
                        c_heavy[i].push((r_rand, w));
                    }
                }
            }
        }

        let d_rand: Vec<u128> = (0..n_cols)
            .map(|_| 1 + rng.gen_range_u128(mr.r - 1))
            .collect();

        let mut u_pos: Vec<Vec<usize>> = vec![Vec::with_capacity(3); B];
        let mut u_neg: Vec<Vec<usize>> = vec![Vec::with_capacity(3); B];
        let mut u_heavy: Vec<Vec<(usize, u128)>> = vec![Vec::new(); B];
        for lane in 0..B {
            for k in 0..3usize.min(n_cols) {
                let col = ((rng.next_u64() as usize) + lane * 19 + k * 37) % n_cols;
                let dup = u_pos[lane].contains(&col)
                    || u_neg[lane].contains(&col)
                    || u_heavy[lane].iter().any(|&(c0, _)| c0 == col);
                if !dup {
                    if fast_unit_precond || k == 0 {
                        if k == 0 || (rng.next_u64() & 1) == 0 {
                            u_pos[lane].push(col);
                        } else {
                            u_neg[lane].push(col);
                        }
                    } else {
                        let w = 1 + rng.gen_range_u128(mr.r - 1);
                        u_heavy[lane].push((col, w));
                    }
                }
            }
        }

        let z_block: Vec<[u128; B]> = (0..n_cols)
            .map(|_| std::array::from_fn(|_| 1 + rng.gen_range_u128(mr.r - 1)))
            .collect();

        let mut tmp_m = vec![[0u128; B]; m_rows];
        let mut scaled = vec![[0u128; B]; n_cols];
        let mut apply_b = |v_in: &[[u128; B]], v_out: &mut [[u128; B]], ops: &mut OpCounter| {
            for j in 0..n_cols {
                let dj = d_rand[j];
                for lane in 0..B {
                    let v = v_in[j][lane];
                    scaled[j][lane] = if v == 0 { 0 } else { mr.mul(dj, v, ops) };
                }
            }
            csr.spmv_sign_split_delayed::<B>(&scaled, &mut tmp_m, mr, ops);
            for i in 0..n_cols {
                let mut pos_acc = [U256::ZERO; B];
                let mut neg_acc = [U256::ZERO; B];
                let mut pos_dirty = [false; B];
                let mut neg_dirty = [false; B];
                for &ri in &c_pos[i] {
                    let tr = tmp_m[ri];
                    for lane in 0..B {
                        if tr[lane] != 0 {
                            pos_acc[lane].add_u128(tr[lane]);
                            pos_dirty[lane] = true;
                            ops.fadd += 1;
                        }
                    }
                }
                for &ri in &c_neg[i] {
                    let tr = tmp_m[ri];
                    for lane in 0..B {
                        if tr[lane] != 0 {
                            neg_acc[lane].add_u128(tr[lane]);
                            neg_dirty[lane] = true;
                            ops.fadd += 1;
                        }
                    }
                }
                for &(ri, wi) in &c_heavy[i] {
                    let tr = tmp_m[ri];
                    for lane in 0..B {
                        if tr[lane] != 0 {
                            pos_acc[lane].add_mul_u128(wi, tr[lane]);
                            pos_dirty[lane] = true;
                            ops.fmul += 1;
                            ops.fadd += 1;
                        }
                    }
                }
                let mut row_res = [0u128; B];
                for lane in 0..B {
                    let p_rem = if pos_dirty[lane] {
                        pos_acc[lane].rem_mod_r(mr.r)
                    } else {
                        0
                    };
                    let n_rem = if neg_dirty[lane] {
                        neg_acc[lane].rem_mod_r(mr.r)
                    } else {
                        0
                    };
                    row_res[lane] = if n_rem == 0 {
                        p_rem
                    } else {
                        mr.sub(p_rem, n_rem, ops)
                    };
                }
                v_out[i] = row_res;
            }
        };

        let q_ceil = n_cols.div_ceil(B);
        let seq_len = 2 * q_ceil + 6;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = z_block.clone();
        let mut nxt = vec![[0u128; B]; n_cols];

        for step in 0..seq_len {
            let mut s_mat = [[0u128; B]; B];
            for l_row in 0..B {
                let mut pos_acc = [U256::ZERO; B];
                let mut neg_acc = [U256::ZERO; B];
                let mut pos_dirty = [false; B];
                let mut neg_dirty = [false; B];
                for &col in &u_pos[l_row] {
                    let c_vec = cur[col];
                    for r_col in 0..B {
                        if c_vec[r_col] != 0 {
                            pos_acc[r_col].add_u128(c_vec[r_col]);
                            pos_dirty[r_col] = true;
                            ops.fadd += 1;
                        }
                    }
                }
                for &col in &u_neg[l_row] {
                    let c_vec = cur[col];
                    for r_col in 0..B {
                        if c_vec[r_col] != 0 {
                            neg_acc[r_col].add_u128(c_vec[r_col]);
                            neg_dirty[r_col] = true;
                            ops.fadd += 1;
                        }
                    }
                }
                for &(col, weight) in &u_heavy[l_row] {
                    let c_vec = cur[col];
                    for r_col in 0..B {
                        if c_vec[r_col] != 0 {
                            pos_acc[r_col].add_mul_u128(weight, c_vec[r_col]);
                            pos_dirty[r_col] = true;
                            ops.fmul += 1;
                            ops.fadd += 1;
                        }
                    }
                }
                for r_col in 0..B {
                    let p_rem = if pos_dirty[r_col] {
                        pos_acc[r_col].rem_mod_r(mr.r)
                    } else {
                        0
                    };
                    let n_rem = if neg_dirty[r_col] {
                        neg_acc[r_col].rem_mod_r(mr.r)
                    } else {
                        0
                    };
                    s_mat[l_row][r_col] = if n_rem == 0 {
                        p_rem
                    } else {
                        mr.sub(p_rem, n_rem, ops)
                    };
                }
            }
            seq.push(s_mat);
            if step + 1 < seq_len {
                apply_b(&cur, &mut nxt, ops);
                krylov_passes += 1;
                std::mem::swap(&mut cur, &mut nxt);
            }
        }

        let cands = matrix_berlekamp_massey_delayed::<B, TWO_B>(&seq, mr, ops);
        if cands.is_empty() {
            continue;
        }

        let num_try = cands.len().min(B);
        let max_j = cands[..num_try].iter().map(|c| c.j_max).max().unwrap_or(0);
        let mut w_acc = vec![vec![U256::ZERO; n_cols]; num_try];
        let mut bk_z = z_block;

        for k in 0..=max_j {
            for idx in 0..num_try {
                let cand = &cands[idx];
                if k <= cand.j_max {
                    let cb = cand.coeffs[cand.j_max - k];
                    if cb != [0u128; B] {
                        let w_out = &mut w_acc[idx];
                        for col in 0..n_cols {
                            let zc = bk_z[col];
                            for lane in 0..B {
                                if cb[lane] != 0 && zc[lane] != 0 {
                                    w_out[col].add_mul_u128(cb[lane], zc[lane]);
                                    ops.fmul += 1;
                                    ops.fadd += 1;
                                }
                            }
                        }
                    }
                }
            }
            if k < max_j {
                apply_b(&bk_z, &mut nxt, ops);
                eval_passes += 1;
                std::mem::swap(&mut bk_z, &mut nxt);
            }
        }

        let max_shifts = cands[..num_try]
            .iter()
            .map(|c| (c.nom_deg + 2).saturating_sub(c.j_max).max(1))
            .max()
            .unwrap_or(2)
            .min(6);

        let mut packed_cand = vec![[0u128; B]; n_cols];
        for col in 0..n_cols {
            for idx in 0..num_try {
                packed_cand[col][idx] = w_acc[idx][col].rem_mod_r(mr.r);
            }
        }
        let mut cand_scaled = vec![[0u128; B]; n_cols];
        let mut check_block = vec![[0u128; B]; m_rows];

        for shift in 0..max_shifts {
            for col in 0..n_cols {
                let dj = d_rand[col];
                for idx in 0..num_try {
                    cand_scaled[col][idx] = if packed_cand[col][idx] == 0 {
                        0
                    } else {
                        mr.mul(dj, packed_cand[col][idx], ops)
                    };
                }
            }
            csr.spmv_sign_split_delayed::<B>(&cand_scaled, &mut check_block, mr, ops);
            eval_passes += 1;

            for idx in 0..num_try {
                let non_zero = (0..n_cols).any(|col| cand_scaled[col][idx] != 0);
                if !non_zero {
                    continue;
                }
                let in_kernel = (0..m_rows).all(|r_i| check_block[r_i][idx] == 0);
                if in_kernel {
                    let v: Vec<u128> = (0..n_cols).map(|col| cand_scaled[col][idx]).collect();
                    let stats = WiedemannKrylovStats {
                        krylov_spmv_passes: krylov_passes,
                        eval_spmv_passes: eval_passes,
                        total_spmv_passes: krylov_passes + eval_passes,
                        generator_deg: cands[idx].nom_deg,
                    };
                    return Some((v, stats));
                }
            }
            if shift + 1 < max_shifts {
                apply_b(&packed_cand, &mut nxt, ops);
                eval_passes += 1;
                std::mem::swap(&mut packed_cand, &mut nxt);
            }
        }
    }
    None
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum R5SignSplitBwMode {
    FixedB4,
    FixedB8,
    FixedB16,
    AdaptiveB4B8B16,
}

fn compact_and_solve_sign_split(
    rows: &[SparseRow],
    total_cols: usize,
    required_nonzero_cols: &[usize],
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
    mode: R5SignSplitBwMode,
) -> Option<(Vec<u128>, WiedemannKrylovStats, usize, f64)> {
    let mut col_used = vec![false; total_cols];
    for row in rows {
        for &(c, val) in row {
            if c < total_cols && val != 0 {
                col_used[c] = true;
            }
        }
    }
    for &req in required_nonzero_cols {
        if req >= total_cols || !col_used[req] {
            return None;
        }
    }
    let mut remap = vec![usize::MAX; total_cols];
    let mut unmap = Vec::with_capacity(total_cols);
    for (c, &u) in col_used.iter().enumerate() {
        if u {
            remap[c] = unmap.len();
            unmap.push(c);
        }
    }
    let compact_cols = unmap.len();
    let work_rows: Vec<SparseRow> = if compact_cols == total_cols {
        rows.to_vec()
    } else {
        rows.iter()
            .map(|r| r.iter().map(|&(c, val)| (remap[c], val)).collect())
            .collect()
    };
    let csr = SignSplitCsrMatrix::from_sparse_rows(&work_rows, compact_cols, mr.r);
    let unit_frac = if csr.nnz() == 0 {
        1.0
    } else {
        (csr.unit_nnz() as f64) / (csr.nnz() as f64)
    };
    let bw = match mode {
        R5SignSplitBwMode::FixedB4 => BLOCK_B4,
        R5SignSplitBwMode::FixedB8 => BLOCK_B8,
        R5SignSplitBwMode::FixedB16 => BLOCK_B16,
        R5SignSplitBwMode::AdaptiveB4B8B16 => {
            if compact_cols >= R5_ADAPTIVE_B16_MIN_COLS {
                BLOCK_B16
            } else if compact_cols >= R5_ADAPTIVE_B8_MIN_COLS {
                BLOCK_B8
            } else {
                BLOCK_B4
            }
        }
    };

    let mut acc_stats = WiedemannKrylovStats::default();
    for _ in 0..8 {
        let (v_comp, st) = match bw {
            BLOCK_B16 => block_wiedemann_sign_split_right_kernel_generic::<BLOCK_B16, 32>(
                &csr, mr, rng, ops,
            )?,
            BLOCK_B8 => {
                block_wiedemann_sign_split_right_kernel_generic::<BLOCK_B8, 16>(&csr, mr, rng, ops)?
            }
            _ => {
                block_wiedemann_sign_split_right_kernel_generic::<BLOCK_B4, 8>(&csr, mr, rng, ops)?
            }
        };
        acc_stats.krylov_spmv_passes += st.krylov_spmv_passes;
        acc_stats.eval_spmv_passes += st.eval_spmv_passes;
        acc_stats.total_spmv_passes += st.total_spmv_passes;
        acc_stats.generator_deg = st.generator_deg;
        if required_nonzero_cols
            .iter()
            .all(|&req| v_comp[remap[req]] != 0)
        {
            let mut full = vec![0u128; total_cols];
            for (ci, &orig_c) in unmap.iter().enumerate() {
                full[orig_c] = v_comp[ci];
            }
            return Some((full, acc_stats, bw, unit_frac));
        }
    }
    None
}

/// **Round-5 Sign-Split `+-1` Zero-Mul Markowitz SGE + Adaptive `b = 4 / 8 / 16` Block Wiedemann**.
pub fn solve_r5_sge_sign_split_bw_full_logs(
    rows: &[SparseRow],
    total_cols: usize,
    base_cols: usize,
    d1_col: usize,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(Vec<u128>, R4SgeBwStats, f64)> {
    let sge_sys = markowitz_sge_mod_r(rows, total_cols, base_cols, &[d1_col], 16, 12, mr, ops);
    let core_d1 = sge_sys.orig_to_core_col[d1_col];
    if core_d1 == usize::MAX || sge_sys.core_rows.is_empty() {
        return None;
    }
    let (mut core_v, krylov, bw_used, unit_frac) = compact_and_solve_sign_split(
        &sge_sys.core_rows,
        sge_sys.stats.cols_after,
        &[core_d1],
        mr,
        rng,
        ops,
        R5SignSplitBwMode::AdaptiveB4B8B16,
    )?;
    let scale = mr.inv(core_v[core_d1], ops);
    for slot in &mut core_v {
        if *slot != 0 {
            *slot = mr.mul(*slot, scale, ops);
        }
    }
    let full_v = sge_sys.reconstruct_full_logs(&core_v, mr, ops);
    Some((
        full_v,
        R4SgeBwStats {
            sge: sge_sys.stats,
            krylov,
            block_width_used: bw_used,
        },
        unit_frac,
    ))
}

/// Fixed-width Sign-Split `+-1` Zero-Mul CSR Delayed Block Wiedemann full-log solver (`v[d1_col] == 1`).
pub fn block_wiedemann_sign_split_full_logs_mode(
    rows: &[SparseRow],
    total_cols: usize,
    d1_col: usize,
    mr: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
    mode: R5SignSplitBwMode,
) -> Option<(Vec<u128>, WiedemannKrylovStats, usize, f64)> {
    let (mut v, st, bw, uf) =
        compact_and_solve_sign_split(rows, total_cols, &[d1_col], mr, rng, ops, mode)?;
    let scale = mr.inv(v[d1_col], ops);
    for slot in &mut v {
        if *slot != 0 {
            *slot = mr.mul(*slot, scale, ops);
        }
    }
    Some((v, st, bw, uf))
}

/// 5-way identical-matrix linear-algebra comparator (`Scalar-b1`, `Frozen-R4-SGE+BW8`,
/// `R5-SignSplit-BW8-Raw`, `R5-SignSplit-BW16-Raw`, `R5-SGE+SignSplit-AdaptiveBW`) asserting `100%`
/// normalized FB discrete-log vector parity across all 5 arms.
#[derive(Clone, Debug)]
pub struct FiveWayR5LaComparison {
    pub active_cols_before: usize,
    pub active_rows_before: usize,
    pub total_nnz_before: usize,
    pub unit_incidence_pct: f64,
    pub sge_cols_after: usize,
    pub sge_rows_after: usize,
    pub sge_col_shrink_pct: f64,
    pub r5_adaptive_block_width: usize,
    pub scalar_total_passes: usize,
    pub scalar_fpm: u64,
    pub frozen_r4_sge_bw_passes: usize,
    pub frozen_r4_sge_bw_fpm: u64,
    pub r5_sign_split_bw8_raw_passes: usize,
    pub r5_sign_split_bw8_raw_fpm: u64,
    pub r5_sign_split_bw16_raw_passes: usize,
    pub r5_sign_split_bw16_raw_fpm: u64,
    pub r5_sge_sign_split_bw_passes: usize,
    pub r5_sge_sign_split_bw_fpm: u64,
    pub fpm_speedup_vs_frozen_r4: f64,
    pub fpm_speedup_vs_scalar: f64,
    pub bw16_pass_reduction_vs_scalar: f64,
    pub exact_fb_log_parity_all5: bool,
}

pub fn compare_five_way_r5_la_on_system(
    rows: &[SparseRow],
    n_fb: usize,
    total_cols: usize,
    d1_col: usize,
    r: u128,
    seed: u64,
) -> Option<FiveWayR5LaComparison> {
    let mr = ModR::new(r);
    let total_nnz_before: usize = rows.iter().map(|row| row.len()).sum();

    // 1. Scalar Wiedemann (`b = 1`):
    let mut ops_scalar = OpCounter::default();
    let mut rng_s = Rng64::new(seed ^ 0x5343_414C_4152_0001);
    let (mut v_scalar, st_scalar) = compact_and_solve_scalar_wiedemann(
        rows,
        total_cols,
        &[d1_col],
        &mr,
        &mut rng_s,
        &mut ops_scalar,
    )?;
    let inv_s = mr.inv(v_scalar[d1_col], &mut ops_scalar);
    for slot in &mut v_scalar {
        if *slot != 0 {
            *slot = mr.mul(*slot, inv_s, &mut ops_scalar);
        }
    }

    // 2. Frozen Round-4 Markowitz SGE + Delayed `b = 8 / b = 4` BW:
    let mut ops_r4 = OpCounter::default();
    let mut rng_r4 = Rng64::new(seed ^ 0x5234_5347_4542_0002);
    let (v_r4, st_r4) = solve_sge_delayed_bw_full_logs(
        rows,
        total_cols,
        n_fb,
        d1_col,
        &mr,
        &mut rng_r4,
        &mut ops_r4,
    )?;

    // 3. Round-5 Raw Sign-Split `+-1` Zero-Mul CSR `b = 8` BW:
    let mut ops_ss8 = OpCounter::default();
    let mut rng_ss8 = Rng64::new(seed ^ 0x5235_5353_3800_0003);
    let (v_ss8, st_ss8, _, uf_raw) = block_wiedemann_sign_split_full_logs_mode(
        rows,
        total_cols,
        d1_col,
        &mr,
        &mut rng_ss8,
        &mut ops_ss8,
        R5SignSplitBwMode::FixedB8,
    )?;

    // 4. Round-5 Raw Sign-Split `+-1` Zero-Mul CSR `b = 16` (`32x32` Matrix BM) BW:
    let mut ops_ss16 = OpCounter::default();
    let mut rng_ss16 = Rng64::new(seed ^ 0x5235_5353_3136_0004);
    let (v_ss16, st_ss16, _, _) = block_wiedemann_sign_split_full_logs_mode(
        rows,
        total_cols,
        d1_col,
        &mr,
        &mut rng_ss16,
        &mut ops_ss16,
        R5SignSplitBwMode::FixedB16,
    )?;

    // 5. Round-5 Markowitz SGE + Sign-Split `+-1` Zero-Mul CSR Adaptive `b = 4 / 8 / 16` BW:
    let mut ops_r5 = OpCounter::default();
    let mut rng_r5 = Rng64::new(seed ^ 0x5235_5347_4553_0005);
    let (v_r5, st_r5, _) = solve_r5_sge_sign_split_bw_full_logs(
        rows,
        total_cols,
        n_fb,
        d1_col,
        &mr,
        &mut rng_r5,
        &mut ops_r5,
    )?;

    let parity = v_scalar[..n_fb] == v_r4[..n_fb]
        && v_scalar[..n_fb] == v_ss8[..n_fb]
        && v_scalar[..n_fb] == v_ss16[..n_fb]
        && v_scalar[..n_fb] == v_r5[..n_fb];

    Some(FiveWayR5LaComparison {
        active_cols_before: st_r5.sge.active_cols_before,
        active_rows_before: st_r5.sge.rows_before,
        total_nnz_before,
        unit_incidence_pct: 100.0 * uf_raw,
        sge_cols_after: st_r5.sge.cols_after,
        sge_rows_after: st_r5.sge.rows_after,
        sge_col_shrink_pct: st_r5.sge.col_shrink_pct,
        r5_adaptive_block_width: st_r5.block_width_used,
        scalar_total_passes: st_scalar.total_spmv_passes,
        scalar_fpm: ops_scalar.fpm(),
        frozen_r4_sge_bw_passes: st_r4.krylov.total_spmv_passes,
        frozen_r4_sge_bw_fpm: ops_r4.fpm(),
        r5_sign_split_bw8_raw_passes: st_ss8.total_spmv_passes,
        r5_sign_split_bw8_raw_fpm: ops_ss8.fpm(),
        r5_sign_split_bw16_raw_passes: st_ss16.total_spmv_passes,
        r5_sign_split_bw16_raw_fpm: ops_ss16.fpm(),
        r5_sge_sign_split_bw_passes: st_r5.krylov.total_spmv_passes,
        r5_sge_sign_split_bw_fpm: ops_r5.fpm(),
        fpm_speedup_vs_frozen_r4: (ops_r4.fpm() as f64) / (ops_r5.fpm().max(1) as f64),
        fpm_speedup_vs_scalar: (ops_scalar.fpm() as f64) / (ops_r5.fpm().max(1) as f64),
        bw16_pass_reduction_vs_scalar: (st_scalar.total_spmv_passes as f64)
            / (st_ss16.total_spmv_passes.max(1) as f64),
        exact_fb_log_parity_all5: parity,
    })
}

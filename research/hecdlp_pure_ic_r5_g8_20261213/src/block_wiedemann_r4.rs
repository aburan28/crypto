//! Lead R4-L4: Delayed-Reduction (`u128` / `U320` / `U512`) CSR SpMV + `b = 8` Block Wiedemann
//! (`16x16` Beckermann-Labahn Matrix Berlekamp-Massey over `F_r^{8x8}[x]`, with adaptive `b = 4`
//! fallback when `N_core < 48`).
//!
//! 1. **Row-Wise Delayed Modular Reduction**:
//!    For sparse integer relation matrices `rows_int: &[IntRow]` (mostly `+-1, +-2` entries from
//!    pure-IC sieving & unimodular Markowitz SGE), every row dot product across all `B` lanes is
//!    accumulated into a wide unreduced `(pos, neg)` accumulator (`u128` when `r < 2^62`, exact
//!    320-bit `[u64; 5]` when `r >= 2^62`), performing **ONLY ONE modular reduction (`% r`) per
//!    row per lane** instead of per nonzero!
//!    **Honest Cost Accounting**:
//!    - `|coeff| == 1`: `1 fadd`, `0 fmul`
//!    - `|coeff| == 2`: `2 fadd`, `0 fmul`
//!    - `|coeff| > 2`: `1 fmul` + `1 fadd`
//!    - Row-end modular reduction (`% r`): **`1 fmul` + `1 fadd` per active row per lane**
//!    - All `extra_weights` projection muls, `U * V` projections, Matrix BM muls/invs, and Horner
//!      vector combinations are charged 1-for-1 into `k.ops`.
//!
//! 2. **Const-Generic `b = 8` & `b = 4` Block Wiedemann**:
//!    - `b = 8`: sequence length `L_8 = 2 * ceil(N / 8) + 6 ~ N / 4 + 6` block-8 passes +
//!      `d ~ N / 8` Horner passes = **`~3N / 8` sequential SpMV passes** (`~8x` fewer passes than
//!      scalar Wiedemann `3N`, and `~2x` fewer than Round-3 `b = 4`!).
//!    - Adaptive selection uses `b = 8` when `N >= 48` (or when forced in ablations) and `b = 4`
//!      when `N < 48` so small SGE cores never pay `16x16` BM overhead.

use crate::bigint::{Prng, U256};
use crate::field::{Fp, OpCounter};
use crate::linalg::{IntRow, ModRow};

/// Receipt from a Round-4 Delayed-Reduction Block Wiedemann solve (`b = 8` or `b = 4`).
#[derive(Clone, Debug)]
pub struct DelayedBwReceipt {
    pub nullvec: Vec<U256>,
    pub block_size: usize,
    pub n_cols: usize,
    pub sequence_len: usize,
    pub generator_deg: usize,
    pub sequential_spmv_passes: u64,
    pub delayed_row_reductions: u64,
    pub total_nonzeros_touched: u64,
    pub ops: OpCounter,
}

/// Exact 320-bit unsigned accumulator `[u64; 5]` for zero-overflow delayed modular reduction
/// when `r >= 2^62` (handles arbitrary 256-bit `r` and up to `2^64` nonzeros per row!).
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

    /// Exact reduction `self mod r` for any 256-bit modulus `r > 0`.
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

/// Check if `r < 2^62` so we can use the blazing-fast `u128` delayed accumulator.
#[inline]
fn fits_u62(r: U256) -> Option<u128> {
    if r.0[1] == 0 && r.0[2] == 0 && r.0[3] == 0 && r.0[0] < (1u64 << 62) {
        Some(r.0[0] as u128)
    } else {
        None
    }
}

/// Verify `M * w == 0 (mod r)` on integer sparse rows `rows_int`.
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

/// Delayed-reduction block-`B` square operator `A = P * M` on integer sparse rows `rows_int`:
/// accumulates every row across all `B` lanes unreduced, then performs ONLY ONE modular
/// reduction per row per lane!
#[allow(clippy::too_many_arguments)]
fn apply_square_op_delayed_block<const B: usize>(
    rows: &[IntRow],
    n: usize,
    extra_weights: &[(usize, usize, U256)],
    v_in: &[[U256; B]],
    r: U256,
    k: &Fp,
    row_reductions: &mut u64,
    nonzeros_touched: &mut u64,
) -> Vec<[U256; B]> {
    let m = rows.len();
    let mut y = vec![[U256::ZERO; B]; m];
    let mut muls = 0u64;
    let mut adds = 0u64;

    if let Some(r128) = fits_u62(r) {
        for (ri, row) in rows.iter().enumerate() {
            let mut pos = [0u128; B];
            let mut neg = [0u128; B];
            for &(col, coeff) in row {
                let vc = &v_in[col];
                *nonzeros_touched += B as u64;
                if coeff == 1 {
                    for lane in 0..B {
                        pos[lane] += vc[lane].0[0] as u128;
                    }
                    adds += B as u64;
                } else if coeff == -1 {
                    for lane in 0..B {
                        neg[lane] += vc[lane].0[0] as u128;
                    }
                    adds += B as u64;
                } else if coeff == 2 {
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
                } else if coeff < 0 {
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
            // Charge 1 fmul + 1 fadd per row per lane for the single delayed modular reduction!
            *row_reductions += B as u64;
            muls += B as u64;
            adds += B as u64;
        }
    } else {
        for (ri, row) in rows.iter().enumerate() {
            let mut pos = [U320::default(); B];
            let mut neg = [U320::default(); B];
            for &(col, coeff) in row {
                let vc = &v_in[col];
                *nonzeros_touched += B as u64;
                if coeff == 1 {
                    for lane in 0..B {
                        pos[lane].add_u256(vc[lane]);
                    }
                    adds += B as u64;
                } else if coeff == -1 {
                    for lane in 0..B {
                        neg[lane].add_u256(vc[lane]);
                    }
                    adds += B as u64;
                } else if coeff == 2 {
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
                } else if coeff < 0 {
                    let c = (-coeff) as u64;
                    for lane in 0..B {
                        neg[lane].add_u256_mul_u64(vc[lane], c);
                    }
                    muls += B as u64;
                    adds += B as u64;
                }
            }
            for lane in 0..B {
                let p_mod = pos[lane].rem_mod(r);
                let n_mod = neg[lane].rem_mod(r);
                y[ri][lane] = p_mod.sub_mod(n_mod, r);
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

/// Delayed-reduction single-vector square operator `A * v` for Horner evaluation.
#[allow(clippy::too_many_arguments)]
fn apply_square_op_delayed_single(
    rows: &[IntRow],
    n: usize,
    extra_weights: &[(usize, usize, U256)],
    v_in: &[U256],
    r: U256,
    k: &Fp,
    row_reductions: &mut u64,
    nonzeros_touched: &mut u64,
) -> Vec<U256> {
    let m = rows.len();
    let mut y = vec![U256::ZERO; m];
    let mut muls = 0u64;
    let mut adds = 0u64;

    if let Some(r128) = fits_u62(r) {
        for (ri, row) in rows.iter().enumerate() {
            let mut pos = 0u128;
            let mut neg = 0u128;
            for &(col, coeff) in row {
                let v = v_in[col].0[0] as u128;
                *nonzeros_touched += 1;
                if coeff == 1 {
                    pos += v;
                    adds += 1;
                } else if coeff == -1 {
                    neg += v;
                    adds += 1;
                } else if coeff == 2 {
                    pos += v << 1;
                    adds += 2;
                } else if coeff == -2 {
                    neg += v << 1;
                    adds += 2;
                } else if coeff > 0 {
                    pos += v * (coeff as u128);
                    muls += 1;
                    adds += 1;
                } else if coeff < 0 {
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
        for (ri, row) in rows.iter().enumerate() {
            let mut pos = U320::default();
            let mut neg = U320::default();
            for &(col, coeff) in row {
                let v = v_in[col];
                *nonzeros_touched += 1;
                if coeff == 1 {
                    pos.add_u256(v);
                    adds += 1;
                } else if coeff == -1 {
                    neg.add_u256(v);
                    adds += 1;
                } else if coeff == 2 {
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
                } else if coeff < 0 {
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

/// Const-generic Beckermann-Labahn Iterative Matrix Berlekamp-Massey over `F_r^{B x B}[x]`
/// (`B = 8` gives `16x16` working basis; `B = 4` gives `8x8` working basis!).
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

            // Shift pivot column by x and mark used in this order step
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

/// Const-generic Delayed-Reduction Block Wiedemann solver (`B = 8` or `B = 4`) on integer
/// sparse rows `rows_int` modulo arbitrary `U256` prime `r`.
pub fn solve_bw_delayed_const<const B: usize>(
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
    let mut rng = Prng::new(seed ^ 0xB800_4444);

    let seq_len = (2 * n.div_ceil(B) + 6).max(12);
    let mut total_passes = 0u64;
    let mut row_reductions = 0u64;
    let mut nonzeros_touched = 0u64;

    for attempt in 0..8u64 {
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

        // Sparse left projection `X` (B rows x 4 nonzeros each!) and right starting block `Z` (n x B)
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

        // Phase 1: Krylov sequence `S[t] = X * A^{t+1} * Z` (so `A * sum A^j Z F_j = 0`!)
        let mut cur = apply_square_op_delayed_block::<B>(
            rows_int,
            n,
            &extra_weights,
            &z_block,
            r,
            k,
            &mut row_reductions,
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
                cur = apply_square_op_delayed_block::<B>(
                    rows_int,
                    n,
                    &extra_weights,
                    &cur,
                    r,
                    k,
                    &mut row_reductions,
                    &mut nonzeros_touched,
                );
                total_passes += 1;
            }
        }

        // Phase 2: Beckermann-Labahn Matrix Berlekamp-Massey over `F_r^{B x B}[x]`
        let candidates = matrix_berlekamp_massey::<B>(&seq, r, k);

        // Phase 3: Reversed Horner evaluation `w = sum_{j=0}^d A^j (Z * F_j)` where `F_j = Q_{d-j}`!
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
                    w = apply_square_op_delayed_single(
                        rows_int,
                        n,
                        &extra_weights,
                        &w,
                        r,
                        k,
                        &mut row_reductions,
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
            // Strip any remaining factor of A: while A * w != 0, replace w <- A * w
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
                        total_nonzeros_touched: nonzeros_touched,
                        ops: k.ops().delta_since(ops0),
                    });
                }
                let next_w = apply_square_op_delayed_single(
                    rows_int,
                    n,
                    &extra_weights,
                    &cand,
                    r,
                    k,
                    &mut row_reductions,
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
                            total_nonzeros_touched: nonzeros_touched,
                            ops: k.ops().delta_since(ops0),
                        });
                    }
                    break;
                }
                cand = next_w;
            }
        }
        let _ = attempt;
    }

    None
}

/// Adaptive Delayed-Reduction Block Wiedemann: uses `b = 8` when `n >= 48` (or `force_b8`)
/// and `b = 4` when `n < 48` for minimal LA FPM across both compressed SGE cores and large matrices!
pub fn solve_right_nullvector_bw_r4(
    rows_int: &[IntRow],
    n: usize,
    r: U256,
    seed: u64,
    force_b8: bool,
    k: &Fp,
) -> Option<DelayedBwReceipt> {
    if force_b8 || n >= 48 {
        if let Some(res) = solve_bw_delayed_const::<8>(rows_int, n, r, seed, k) {
            return Some(res);
        }
    }
    solve_bw_delayed_const::<4>(rows_int, n, r, seed ^ 0x4444, k)
}

/// Convenience helper converting `ModRow` back to small signed `IntRow` when entries fit in `[-64, 64]`,
/// for direct apples-to-apples benchmarking on `ContractedSystem`.
pub fn mod_rows_to_small_int_rows(rows_mod: &[ModRow], r: U256) -> Option<Vec<IntRow>> {
    let mut out = Vec::with_capacity(rows_mod.len());
    for row in rows_mod {
        let mut ir = IntRow::with_capacity(row.len());
        for &(col, val) in row {
            if val.0[1] == 0 && val.0[2] == 0 && val.0[3] == 0 && val.0[0] <= 1024 {
                ir.push((col, val.0[0] as i64));
            } else {
                let neg = r.sub(val);
                if neg.0[1] == 0 && neg.0[2] == 0 && neg.0[3] == 0 && neg.0[0] <= 1024 {
                    ir.push((col, -(neg.0[0] as i64)));
                } else {
                    return None;
                }
            }
        }
        out.push(ir);
    }
    Some(out)
}

//! Lead R5-L3/L4: Sign-Split `+-1` Zero-Multiply CSR Delayed-Reduction `b = 1 / 4 / 8 / 16`
//! Block Wiedemann (`8x8`, `16x16`, and `32x32` Beckermann-Labahn Matrix Berlekamp-Massey over
//! `F_r^{b x b}[x]`) with Adaptive Small-Matrix Dispatch.
//!
//! 1. **Sign-Split `+-1` Zero-Multiply CSR (`SignSplitCsr`)**:
//!    Partitions every integer sparse relation row ONCE into three contiguous CSR arrays:
//!    - `pos1_cols` (`coeff == +1`, **0 `fmul`**, pure unreduced addition into `pos[lane]`),
//!    - `neg1_cols` (`coeff == -1`, **0 `fmul`**, pure unreduced addition into `neg[lane]`),
//!    - `heavy_cols / heavy_vals` (`|coeff| >= 2`, with `+-2` shifted `<< 1` [`0 fmul`] and
//!      `|coeff| > 2` charged `1 fmul`).
//!
//!    Performs ONLY ONE delayed modular reduction (`% r`) per active row per lane (`u128` for
//!    `r < 2^62`, exact 320-bit `[u64; 5]` for `r >= 2^62`).
//!
//! 2. **Adaptive Block-Size Dispatch (Fixing Round-4's `p = 31` `0.177x` Small-Matrix Overhead)**:
//!    - `N < 24`: delayed-reduction sign-split scalar Wiedemann (`b = 1`, zero Matrix BM overhead),
//!    - `24 <= N < 48`: `b = 4` (`8x8` Matrix BM),
//!    - `48 <= N < 180`: `b = 8` (`16x16` Matrix BM),
//!    - `N >= 180`: `b = 16` (`32x32` Matrix BM, `~15x` fewer sequential SpMV passes than scalar!).

use crate::bigint::{Prng, U256};
use crate::block_wiedemann_r4::verify_right_nullvector_int;
use crate::field::{Fp, OpCounter};
use crate::linalg::IntRow;

/// Exact 320-bit unsigned accumulator `[u64; 5]` for zero-overflow delayed modular reduction
/// when `r >= 2^62`.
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

/// Sign-split `+-1` zero-multiply CSR representation of an integer sparse matrix `M`.
#[derive(Clone, Debug)]
pub struct SignSplitCsr {
    pub n_rows: usize,
    pub n_cols: usize,
    pub pos1_offsets: Vec<usize>,
    pub pos1_cols: Vec<u32>,
    pub neg1_offsets: Vec<usize>,
    pub neg1_cols: Vec<u32>,
    pub heavy_offsets: Vec<usize>,
    pub heavy_cols: Vec<u32>,
    pub heavy_vals: Vec<i64>,
    pub total_nonzeros: usize,
    pub unit_pm1_nonzeros: usize,
}

impl SignSplitCsr {
    /// Partition `rows` ONCE into `+1`, `-1`, and `|coeff| >= 2` CSR slices.
    pub fn from_int_rows(rows: &[IntRow], n_cols: usize) -> Self {
        let n_rows = rows.len();
        let mut pos1_offsets = Vec::with_capacity(n_rows + 1);
        let mut neg1_offsets = Vec::with_capacity(n_rows + 1);
        let mut heavy_offsets = Vec::with_capacity(n_rows + 1);
        let mut pos1_cols = Vec::new();
        let mut neg1_cols = Vec::new();
        let mut heavy_cols = Vec::new();
        let mut heavy_vals = Vec::new();

        pos1_offsets.push(0);
        neg1_offsets.push(0);
        heavy_offsets.push(0);

        for row in rows {
            for &(col, coeff) in row {
                if coeff == 1 {
                    pos1_cols.push(col as u32);
                } else if coeff == -1 {
                    neg1_cols.push(col as u32);
                } else if coeff != 0 {
                    heavy_cols.push(col as u32);
                    heavy_vals.push(coeff);
                }
            }
            pos1_offsets.push(pos1_cols.len());
            neg1_offsets.push(neg1_cols.len());
            heavy_offsets.push(heavy_cols.len());
        }

        let unit_pm1_nonzeros = pos1_cols.len() + neg1_cols.len();
        let total_nonzeros = unit_pm1_nonzeros + heavy_cols.len();
        Self {
            n_rows,
            n_cols,
            pos1_offsets,
            pos1_cols,
            neg1_offsets,
            neg1_cols,
            heavy_offsets,
            heavy_cols,
            heavy_vals,
            total_nonzeros,
            unit_pm1_nonzeros,
        }
    }

    pub fn unit_pm1_pct(&self) -> f64 {
        if self.total_nonzeros == 0 {
            100.0
        } else {
            100.0 * (self.unit_pm1_nonzeros as f64) / (self.total_nonzeros as f64)
        }
    }
}

/// Receipt from Round-5 Sign-Split `+-1` Zero-Multiply CSR Delayed-Reduction Block Wiedemann.
#[derive(Clone, Debug)]
pub struct SignSplitBwReceipt {
    pub nullvec: Vec<U256>,
    pub block_size: usize,
    pub n_cols: usize,
    pub sequence_len: usize,
    pub generator_deg: usize,
    pub sequential_spmv_passes: u64,
    pub delayed_row_reductions: u64,
    pub zero_mul_pm1_ops: u64,
    pub unit_pm1_pct: f64,
    pub ops: OpCounter,
}

/// Apply sign-split `+-1` zero-multiply CSR square operator `A = P * M` to `B` lanes.
#[allow(clippy::too_many_arguments)]
fn apply_sign_split_block<const B: usize>(
    csr: &SignSplitCsr,
    extra_weights: &[(usize, usize, U256)],
    v_in: &[[U256; B]],
    r: U256,
    k: &Fp,
    row_reductions: &mut u64,
    zero_mul_ops: &mut u64,
) -> Vec<[U256; B]> {
    let m = csr.n_rows;
    let n = csr.n_cols;
    let mut y = vec![[U256::ZERO; B]; m];
    let mut muls = 0u64;
    let mut adds = 0u64;

    if let Some(r128) = fits_u62(r) {
        for (ri, y_row) in y.iter_mut().enumerate() {
            let p_slice = &csr.pos1_cols[csr.pos1_offsets[ri]..csr.pos1_offsets[ri + 1]];
            let n_slice = &csr.neg1_cols[csr.neg1_offsets[ri]..csr.neg1_offsets[ri + 1]];
            let h_start = csr.heavy_offsets[ri];
            let h_end = csr.heavy_offsets[ri + 1];

            let mut pos = [0u128; B];
            let mut neg = [0u128; B];

            for &col in p_slice {
                let vc = &v_in[col as usize];
                for lane in 0..B {
                    pos[lane] += vc[lane].0[0] as u128;
                }
            }
            for &col in n_slice {
                let vc = &v_in[col as usize];
                for lane in 0..B {
                    neg[lane] += vc[lane].0[0] as u128;
                }
            }
            let pm1_cnt = (p_slice.len() + n_slice.len()) as u64 * (B as u64);
            *zero_mul_ops += pm1_cnt;
            adds += pm1_cnt;

            for idx in h_start..h_end {
                let vc = &v_in[csr.heavy_cols[idx] as usize];
                let coeff = csr.heavy_vals[idx];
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

            let has_neg = !n_slice.is_empty() || h_start < h_end;
            for lane in 0..B {
                let p_mod = pos[lane] % r128;
                let diff = if has_neg && neg[lane] != 0 {
                    let n_mod = neg[lane] % r128;
                    if p_mod >= n_mod {
                        p_mod - n_mod
                    } else {
                        r128 + p_mod - n_mod
                    }
                } else {
                    p_mod
                };
                y_row[lane] = U256::from_u64(diff as u64);
            }
            *row_reductions += B as u64;
            muls += B as u64;
            adds += B as u64;
        }
    } else {
        for (ri, y_row) in y.iter_mut().enumerate() {
            let p_slice = &csr.pos1_cols[csr.pos1_offsets[ri]..csr.pos1_offsets[ri + 1]];
            let n_slice = &csr.neg1_cols[csr.neg1_offsets[ri]..csr.neg1_offsets[ri + 1]];
            let h_start = csr.heavy_offsets[ri];
            let h_end = csr.heavy_offsets[ri + 1];

            let mut pos = [U320::default(); B];
            let mut neg = [U320::default(); B];

            for &col in p_slice {
                let vc = &v_in[col as usize];
                for lane in 0..B {
                    pos[lane].add_u256(vc[lane]);
                }
            }
            for &col in n_slice {
                let vc = &v_in[col as usize];
                for lane in 0..B {
                    neg[lane].add_u256(vc[lane]);
                }
            }
            let pm1_cnt = (p_slice.len() + n_slice.len()) as u64 * (B as u64);
            *zero_mul_ops += pm1_cnt;
            adds += pm1_cnt;

            for idx in h_start..h_end {
                let vc = &v_in[csr.heavy_cols[idx] as usize];
                let coeff = csr.heavy_vals[idx];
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
                let p_mod = pos[lane].rem_mod(r);
                let n_mod = neg[lane].rem_mod(r);
                y_row[lane] = p_mod.sub_mod(n_mod, r);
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
        if w == U256::ONE {
            for lane in 0..B {
                if !ys[lane].is_zero() {
                    out[dst][lane] = out[dst][lane].add_mod(ys[lane], r);
                    adds += 1;
                }
            }
        } else if w == r.sub_mod(U256::ONE, r) {
            for lane in 0..B {
                if !ys[lane].is_zero() {
                    out[dst][lane] = out[dst][lane].sub_mod(ys[lane], r);
                    adds += 1;
                }
            }
        } else {
            for lane in 0..B {
                if !ys[lane].is_zero() {
                    out[dst][lane] = out[dst][lane].add_mod(w.mul_mod(ys[lane], r), r);
                    muls += 1;
                    adds += 1;
                }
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

/// Apply sign-split `+-1` zero-multiply CSR square operator `A * v` to a single vector.
fn apply_sign_split_single(
    csr: &SignSplitCsr,
    extra_weights: &[(usize, usize, U256)],
    v_in: &[U256],
    r: U256,
    k: &Fp,
    row_reductions: &mut u64,
    zero_mul_ops: &mut u64,
) -> Vec<U256> {
    let m = csr.n_rows;
    let n = csr.n_cols;
    let mut y = vec![U256::ZERO; m];
    let mut muls = 0u64;
    let mut adds = 0u64;

    if let Some(r128) = fits_u62(r) {
        for (ri, y_slot) in y.iter_mut().enumerate() {
            let p_slice = &csr.pos1_cols[csr.pos1_offsets[ri]..csr.pos1_offsets[ri + 1]];
            let n_slice = &csr.neg1_cols[csr.neg1_offsets[ri]..csr.neg1_offsets[ri + 1]];
            let h_start = csr.heavy_offsets[ri];
            let h_end = csr.heavy_offsets[ri + 1];

            let mut pos = 0u128;
            let mut neg = 0u128;
            for &col in p_slice {
                pos += v_in[col as usize].0[0] as u128;
            }
            for &col in n_slice {
                neg += v_in[col as usize].0[0] as u128;
            }
            let pm1_cnt = (p_slice.len() + n_slice.len()) as u64;
            *zero_mul_ops += pm1_cnt;
            adds += pm1_cnt;

            for idx in h_start..h_end {
                let v = v_in[csr.heavy_cols[idx] as usize].0[0] as u128;
                let coeff = csr.heavy_vals[idx];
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
            let diff = if neg != 0 {
                let n_mod = neg % r128;
                if p_mod >= n_mod {
                    p_mod - n_mod
                } else {
                    r128 + p_mod - n_mod
                }
            } else {
                p_mod
            };
            *y_slot = U256::from_u64(diff as u64);
            *row_reductions += 1;
            muls += 1;
            adds += 1;
        }
    } else {
        for (ri, y_slot) in y.iter_mut().enumerate() {
            let p_slice = &csr.pos1_cols[csr.pos1_offsets[ri]..csr.pos1_offsets[ri + 1]];
            let n_slice = &csr.neg1_cols[csr.neg1_offsets[ri]..csr.neg1_offsets[ri + 1]];
            let h_start = csr.heavy_offsets[ri];
            let h_end = csr.heavy_offsets[ri + 1];

            let mut pos = U320::default();
            let mut neg = U320::default();
            for &col in p_slice {
                pos.add_u256(v_in[col as usize]);
            }
            for &col in n_slice {
                neg.add_u256(v_in[col as usize]);
            }
            let pm1_cnt = (p_slice.len() + n_slice.len()) as u64;
            *zero_mul_ops += pm1_cnt;
            adds += pm1_cnt;

            for idx in h_start..h_end {
                let v = v_in[csr.heavy_cols[idx] as usize];
                let coeff = csr.heavy_vals[idx];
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
            *y_slot = pos.rem_mod(r).sub_mod(neg.rem_mod(r), r);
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
            if w == U256::ONE {
                out[dst] = out[dst].add_mod(y[src], r);
                adds += 1;
            } else if w == r.sub_mod(U256::ONE, r) {
                out[dst] = out[dst].sub_mod(y[src], r);
                adds += 1;
            } else {
                out[dst] = out[dst].add_mod(w.mul_mod(y[src], r), r);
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

/// Scalar Berlekamp-Massey over `F_r` returning connection polynomial `c[0..=L]` (`c[0] = 1`).
fn scalar_berlekamp_massey(seq: &[U256], r: U256, k: &Fp) -> Vec<U256> {
    let n = seq.len();
    let mut c = vec![U256::ZERO; n + 1];
    let mut b = vec![U256::ZERO; n + 1];
    c[0] = U256::ONE;
    b[0] = U256::ONE;
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_disc = U256::ONE;
    let mut muls = 0u64;
    let mut adds = 0u64;
    let mut invs = 0u64;

    for i in 0..n {
        let mut d = seq[i];
        for j in 1..=l {
            if !c[j].is_zero() && !seq[i - j].is_zero() {
                d = d.add_mod(c[j].mul_mod(seq[i - j], r), r);
                muls += 1;
                adds += 1;
            }
        }
        if d.is_zero() {
            m += 1;
        } else {
            let t = c[..=l].to_vec();
            let inv_b = match b_disc.inv_mod(r) {
                Some(v) => v,
                None => return vec![U256::ONE],
            };
            invs += 1;
            let coef = d.mul_mod(inv_b, r);
            muls += 1;
            for j in 0..=n.saturating_sub(m) {
                if !b[j].is_zero() {
                    c[j + m] = c[j + m].sub_mod(coef.mul_mod(b[j], r), r);
                    muls += 1;
                    adds += 1;
                }
            }
            if 2 * l <= i {
                l = i + 1 - l;
                b.fill(U256::ZERO);
                b[..t.len()].copy_from_slice(&t);
                b_disc = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    k.charge(OpCounter {
        fmul: muls,
        fsqr: 0,
        fadd: adds,
        finv: invs,
    });
    c.truncate(l + 1);
    c
}

/// Sign-split `+-1` zero-multiply delayed-reduction Scalar Wiedemann (`b = 1`) for tiny SGE cores
/// (`N < 24`), eliminating Matrix BM overhead while retaining zero-multiply `+-1` SpMV!
pub fn solve_scalar_sign_split_delayed(
    rows_int: &[IntRow],
    n_cols: usize,
    r: U256,
    seed: u64,
    k: &Fp,
) -> Option<SignSplitBwReceipt> {
    if n_cols == 0 || rows_int.is_empty() {
        return None;
    }
    let ops0 = k.ops();
    let csr = SignSplitCsr::from_int_rows(rows_int, n_cols);
    let mut rng = Prng::new(seed ^ 0x51A1_0001);
    let mut row_reductions = 0u64;
    let mut zero_mul_ops = 0u64;
    let mut total_passes = 0u64;

    let neg_one = r.sub_mod(U256::ONE, r);
    for attempt in 0..6 {
        let mut extra_weights: Vec<(usize, usize, U256)> = Vec::new();
        for src in n_cols..csr.n_rows {
            if attempt == 0 {
                let dst1 = (rng.next_u64() as usize) % n_cols;
                let dst2 =
                    (dst1 + 1 + ((rng.next_u64() as usize) % (n_cols.saturating_sub(1).max(1))))
                        % n_cols;
                extra_weights.push((dst1, src, U256::ONE));
                extra_weights.push((dst2, src, neg_one));
            } else {
                let dst = (rng.next_u64() as usize) % n_cols;
                let w = rng.next_nonzero_u256_below(r);
                extra_weights.push((dst, src, w));
            }
        }
        // Sparse `+-1` zero-mul left projection vector `x` on attempt 0 (2 unit entries, 0 fmul!)
        let x_pos = (rng.next_u64() as usize) % n_cols;
        let x_neg =
            (x_pos + 1 + ((rng.next_u64() as usize) % (n_cols.saturating_sub(1).max(1)))) % n_cols;
        let x_vec: Vec<U256> = if attempt == 0 {
            Vec::new()
        } else {
            (0..n_cols)
                .map(|_| rng.next_nonzero_u256_below(r))
                .collect()
        };
        let z_vec: Vec<U256> = (0..n_cols)
            .map(|_| rng.next_nonzero_u256_below(r))
            .collect();

        let seq_len = 2 * n_cols + 4;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = apply_sign_split_single(
            &csr,
            &extra_weights,
            &z_vec,
            r,
            k,
            &mut row_reductions,
            &mut zero_mul_ops,
        );
        total_passes += 1;

        for t in 0..seq_len {
            let dot = if attempt == 0 {
                k.charge(OpCounter {
                    fmul: 0,
                    fsqr: 0,
                    fadd: 1,
                    finv: 0,
                });
                cur[x_pos].sub_mod(cur[x_neg], r)
            } else {
                let mut acc = U256::ZERO;
                let mut dm = 0u64;
                let mut da = 0u64;
                for j in 0..n_cols {
                    if !cur[j].is_zero() {
                        acc = acc.add_mod(x_vec[j].mul_mod(cur[j], r), r);
                        dm += 1;
                        da += 1;
                    }
                }
                k.charge(OpCounter {
                    fmul: dm,
                    fsqr: 0,
                    fadd: da,
                    finv: 0,
                });
                acc
            };
            seq.push(dot);
            if t + 1 < seq_len {
                cur = apply_sign_split_single(
                    &csr,
                    &extra_weights,
                    &cur,
                    r,
                    k,
                    &mut row_reductions,
                    &mut zero_mul_ops,
                );
                total_passes += 1;
            }
        }

        let conn = scalar_berlekamp_massey(&seq, r, k);
        let deg = conn.len().saturating_sub(1);
        if deg == 0 {
            continue;
        }
        // f(t) = sum_{j=0}^deg conn[deg - j] t^j satisfies f(A)(A z) = A(f(A) z) = 0; strip t^k factors
        let mut f_poly: Vec<U256> = (0..=deg).map(|j| conn[deg - j]).collect();
        while f_poly.len() > 1 && f_poly[0].is_zero() {
            f_poly.remove(0);
        }
        let d_eff = f_poly.len().saturating_sub(1);
        if d_eff == 0 {
            continue;
        }
        // Evaluate w = f(A) * z_vec via Horner from d_eff down to 0 inclusive!
        let mut w: Vec<U256> = z_vec.iter().map(|&z| f_poly[d_eff].mul_mod(z, r)).collect();
        k.charge(OpCounter {
            fmul: n_cols as u64,
            fsqr: 0,
            fadd: 0,
            finv: 0,
        });
        for j in (0..d_eff).rev() {
            let aw = apply_sign_split_single(
                &csr,
                &extra_weights,
                &w,
                r,
                k,
                &mut row_reductions,
                &mut zero_mul_ops,
            );
            total_passes += 1;
            let cj = f_poly[j];
            for i in 0..n_cols {
                w[i] = aw[i].add_mod(cj.mul_mod(z_vec[i], r), r);
            }
            k.charge(OpCounter {
                fmul: n_cols as u64,
                fsqr: 0,
                fadd: n_cols as u64,
                finv: 0,
            });
        }
        for _ in 0..4 {
            if w.iter().all(|v| v.is_zero()) {
                break;
            }
            if verify_right_nullvector_int(rows_int, &w, r) {
                return Some(SignSplitBwReceipt {
                    nullvec: w,
                    block_size: 1,
                    n_cols,
                    sequence_len: seq_len,
                    generator_deg: d_eff,
                    sequential_spmv_passes: total_passes,
                    delayed_row_reductions: row_reductions,
                    zero_mul_pm1_ops: zero_mul_ops,
                    unit_pm1_pct: csr.unit_pm1_pct(),
                    ops: k.ops().delta_since(ops0),
                });
            }
            w = apply_sign_split_single(
                &csr,
                &extra_weights,
                &w,
                r,
                k,
                &mut row_reductions,
                &mut zero_mul_ops,
            );
            total_passes += 1;
        }
    }
    None
}

/// Const-generic Beckermann-Labahn Matrix Berlekamp-Massey over `F_r^{B x B}[x]`
/// (exact order-basis recurrence supporting `B = 4` [`8x8`], `B = 8` [`16x16`], and `B = 16` [`32x32`]).
fn beckermann_labahn_matrix_bm_generic<const B: usize>(
    seq: &[[[U256; B]; B]],
    r: U256,
    k: &Fp,
) -> Vec<(usize, Vec<[U256; B]>)> {
    let seq_len = seq.len();
    let cols = 2 * B;
    let mut p_poly: Vec<Vec<[U256; B]>> = vec![Vec::new(); cols];
    let mut q_poly: Vec<Vec<[U256; B]>> = vec![Vec::new(); cols];
    let mut degs = vec![0usize; cols];

    for c in 0..B {
        let mut e = [U256::ZERO; B];
        e[c] = U256::ONE;
        p_poly[c].push(e);
        q_poly[c].push([U256::ZERO; B]);
        degs[c] = 0;

        p_poly[B + c].push([U256::ZERO; B]);
        q_poly[B + c].push(e);
        degs[B + c] = 0;
    }

    let mut muls = 0u64;
    let mut adds = 0u64;
    let mut invs = 0u64;

    for t in 0..seq_len {
        let mut disc = vec![[U256::ZERO; B]; cols];
        for c in 0..cols {
            let qlen = q_poly[c].len();
            let mut dvec = [U256::ZERO; B];
            for j in 0..qlen.min(t + 1) {
                let qj = q_poly[c][j];
                if qj.iter().all(|x| x.is_zero()) {
                    continue;
                }
                let stj = &seq[t - j];
                for row_i in 0..B {
                    let mut sum = dvec[row_i];
                    for col_k in 0..B {
                        if !qj[col_k].is_zero() && !stj[row_i][col_k].is_zero() {
                            sum = sum.add_mod(stj[row_i][col_k].mul_mod(qj[col_k], r), r);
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

/// Const-generic Sign-Split `+-1` Zero-Multiply CSR Delayed-Reduction Block Wiedemann
/// for `B in {4, 8, 16}`!
pub fn solve_bw_sign_split_const<const B: usize>(
    rows_int: &[IntRow],
    n_cols: usize,
    r: U256,
    seed: u64,
    k: &Fp,
) -> Option<SignSplitBwReceipt> {
    if n_cols == 0 || rows_int.is_empty() {
        return None;
    }
    let ops0 = k.ops();
    let csr = SignSplitCsr::from_int_rows(rows_int, n_cols);
    let mut rng = Prng::new(seed ^ 0xB505_0000 ^ (B as u64));
    let mut row_reductions = 0u64;
    let mut zero_mul_ops = 0u64;
    let mut total_passes = 0u64;

    let seq_len = (2 * n_cols.div_ceil(B) + 6).max(12);
    let attempts = if B >= 16 { 4 } else { 6 };
    let neg_one = r.sub_mod(U256::ONE, r);
    for attempt in 0..attempts {
        let mut extra_weights: Vec<(usize, usize, U256)> = Vec::new();
        for src in n_cols..csr.n_rows {
            if attempt == 0 {
                let dst1 = (rng.next_u64() as usize) % n_cols;
                let dst2 =
                    (dst1 + 1 + ((rng.next_u64() as usize) % (n_cols.saturating_sub(1).max(1))))
                        % n_cols;
                extra_weights.push((dst1, src, U256::ONE));
                extra_weights.push((dst2, src, neg_one));
            } else {
                let dst = (rng.next_u64() as usize) % n_cols;
                let w = rng.next_nonzero_u256_below(r);
                extra_weights.push((dst, src, w));
            }
        }

        // Coppersmith zero-mul sparse `+-1` left projection `X` on attempt 0 (2 unit entries per row, 0 fmul!),
        // falling back to 4-nonzero random `U256` projection on retries.
        let mut left_unit_pairs: Vec<(usize, usize)> = Vec::with_capacity(B);
        let mut left_proj: Vec<Vec<(usize, U256)>> = Vec::with_capacity(B);
        for row_i in 0..B {
            if attempt == 0 {
                let c1 = row_i % n_cols;
                let c2 = (row_i + B + ((rng.next_u64() as usize) % n_cols.max(1))) % n_cols;
                left_unit_pairs.push((c1, c2));
            } else {
                let mut entries = Vec::with_capacity(4);
                for j in 0..4usize {
                    let col = ((rng.next_u64() as usize) + row_i * 7 + j) % n_cols;
                    let w = rng.next_nonzero_u256_below(r);
                    entries.push((col, w));
                }
                left_proj.push(entries);
            }
        }
        let mut z_block: Vec<[U256; B]> = vec![[U256::ZERO; B]; n_cols];
        for row in z_block.iter_mut() {
            for lane in row.iter_mut() {
                *lane = rng.next_nonzero_u256_below(r);
            }
        }

        let mut seq: Vec<[[U256; B]; B]> = Vec::with_capacity(seq_len);
        let mut cur = apply_sign_split_block::<B>(
            &csr,
            &extra_weights,
            &z_block,
            r,
            k,
            &mut row_reductions,
            &mut zero_mul_ops,
        );
        total_passes += 1;

        for t in 0..seq_len {
            let mut s_t = [[U256::ZERO; B]; B];
            if attempt == 0 {
                for (r_i, &(c1, c2)) in left_unit_pairs.iter().enumerate() {
                    for c_i in 0..B {
                        s_t[r_i][c_i] = cur[c1][c_i].sub_mod(cur[c2][c_i], r);
                    }
                }
                k.charge(OpCounter {
                    fmul: 0,
                    fsqr: 0,
                    fadd: (B * B) as u64,
                    finv: 0,
                });
            } else {
                for r_i in 0..B {
                    for &(col, w) in &left_proj[r_i] {
                        for c_i in 0..B {
                            s_t[r_i][c_i] = s_t[r_i][c_i].add_mod(w.mul_mod(cur[col][c_i], r), r);
                        }
                    }
                }
                k.charge(OpCounter {
                    fmul: (B * 4 * B) as u64,
                    fsqr: 0,
                    fadd: (B * 4 * B) as u64,
                    finv: 0,
                });
            }
            seq.push(s_t);

            if t + 1 < seq_len {
                cur = apply_sign_split_block::<B>(
                    &csr,
                    &extra_weights,
                    &cur,
                    r,
                    k,
                    &mut row_reductions,
                    &mut zero_mul_ops,
                );
                total_passes += 1;
            }
        }

        let gens = beckermann_labahn_matrix_bm_generic::<B>(&seq, r, k);
        for (_, q_vec) in gens {
            let deg = q_vec.len().saturating_sub(1);
            if deg == 0 {
                continue;
            }
            let mut f_col: Vec<[U256; B]> = (0..=deg).map(|j| q_vec[deg - j]).collect();
            while f_col.len() > 1 && f_col[0].iter().all(|x| x.is_zero()) {
                f_col.remove(0);
            }
            let d_eff = f_col.len().saturating_sub(1);

            let mut w = vec![U256::ZERO; n_cols];
            for (step, coeff_vec) in f_col.iter().rev().enumerate() {
                if step > 0 {
                    w = apply_sign_split_single(
                        &csr,
                        &extra_weights,
                        &w,
                        r,
                        k,
                        &mut row_reductions,
                        &mut zero_mul_ops,
                    );
                    total_passes += 1;
                }
                let mut hmuls = 0u64;
                let mut hadds = 0u64;
                for i in 0..n_cols {
                    let mut acc = w[i];
                    for lane in 0..B {
                        let cv = coeff_vec[lane];
                        if !cv.is_zero() {
                            acc = acc.add_mod(z_block[i][lane].mul_mod(cv, r), r);
                            hmuls += 1;
                            hadds += 1;
                        }
                    }
                    w[i] = acc;
                }
                k.charge(OpCounter {
                    fmul: hmuls,
                    fsqr: 0,
                    fadd: hadds,
                    finv: 0,
                });
            }

            for _ in 0..4 {
                if w.iter().all(|x| x.is_zero()) {
                    break;
                }
                if verify_right_nullvector_int(rows_int, &w, r) {
                    return Some(SignSplitBwReceipt {
                        nullvec: w,
                        block_size: B,
                        n_cols,
                        sequence_len: seq_len,
                        generator_deg: d_eff,
                        sequential_spmv_passes: total_passes,
                        delayed_row_reductions: row_reductions,
                        zero_mul_pm1_ops: zero_mul_ops,
                        unit_pm1_pct: csr.unit_pm1_pct(),
                        ops: k.ops().delta_since(ops0),
                    });
                }
                w = apply_sign_split_single(
                    &csr,
                    &extra_weights,
                    &w,
                    r,
                    k,
                    &mut row_reductions,
                    &mut zero_mul_ops,
                );
                total_passes += 1;
            }
        }
    }
    None
}

/// Adaptive Round-5 Sign-Split `+-1` Zero-Multiply CSR Delayed-Reduction Block Wiedemann:
/// - `N < 24` -> `b = 1` delayed scalar (eliminates R4's `p = 31` `0.177x` small-matrix overhead!),
/// - `24 <= N < 48` -> `b = 4`,
/// - `48 <= N < 180` -> `b = 8`,
/// - `N >= 180` -> `b = 16` (`32x32` Beckermann-Labahn Matrix BM).
pub fn solve_right_nullvector_sign_split_adaptive(
    rows_int: &[IntRow],
    n_cols: usize,
    r: U256,
    seed: u64,
    k: &Fp,
) -> Option<SignSplitBwReceipt> {
    if n_cols < 24 {
        if let Some(res) = solve_scalar_sign_split_delayed(rows_int, n_cols, r, seed, k) {
            return Some(res);
        }
        return solve_bw_sign_split_const::<4>(rows_int, n_cols, r, seed ^ 0x14, k);
    }
    if n_cols < 48 {
        if let Some(res) = solve_bw_sign_split_const::<4>(rows_int, n_cols, r, seed, k) {
            return Some(res);
        }
        return solve_scalar_sign_split_delayed(rows_int, n_cols, r, seed ^ 0x41, k);
    }
    if n_cols < 180 {
        if let Some(res) = solve_bw_sign_split_const::<8>(rows_int, n_cols, r, seed, k) {
            return Some(res);
        }
        return solve_bw_sign_split_const::<4>(rows_int, n_cols, r, seed ^ 0x84, k);
    }
    if let Some(res) = solve_bw_sign_split_const::<16>(rows_int, n_cols, r, seed, k) {
        return Some(res);
    }
    if let Some(res) = solve_bw_sign_split_const::<8>(rows_int, n_cols, r, seed ^ 0x168, k) {
        return Some(res);
    }
    solve_bw_sign_split_const::<4>(rows_int, n_cols, r, seed ^ 0x164, k)
}

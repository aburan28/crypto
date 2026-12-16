//! Lead R3-L4: Block Wiedemann (`b = 4` Multi-Sequence Krylov + Beckermann-Labahn Matrix
//! Berlekamp-Massey over `F_r^{4x4}[x]`) & Order-Free Full-Kernel Multi-Target (`K in {1, 4, 16}`)
//! Algebraic Descent.
//!
//! Cuts sequential sparse matrix-vector (`SpMV`) passes by `~4x` vs scalar Wiedemann
//! (`L_4 = ceil(N/4) + ceil(N/4) + 6 ~ N/2` block-4 passes + `d ~ N/4` Horner passes vs
//! `2N + N = 3N` sequential passes for scalar Wiedemann!), recovering the exact full-kernel
//! right nullvector `w in ker(M) subset (Z/rZ)^N` over `U256`.

use crate::bigint::{Prng, U256};
use crate::field::{Fp, OpCounter};
use crate::linalg::{verify_right_nullvector, ModRow};

pub const BLOCK_B: usize = 4;

/// Receipt from a Block Wiedemann (`b = 4`) right-nullvector solve over `U256 mod r`.
#[derive(Clone, Debug)]
pub struct BlockWiedemannReceipt {
    pub nullvec: Vec<U256>,
    pub n_cols: usize,
    pub sequence_len: usize,
    pub generator_deg: usize,
    pub sequential_spmv_passes: u64,
    pub scalar_wiedemann_equiv_passes: u64,
    pub ops: OpCounter,
}

/// Apply the `n x n` square operator `A = P * M` to a block of `BLOCK_B = 4` vectors
/// simultaneously (1 sequential read of `rows`!), charging exact `U256` multiplications
/// honestly into `k.ops`.
fn apply_square_op_block4(
    rows: &[ModRow],
    n: usize,
    extra_weights: &[(usize, usize, U256)],
    v_in: &[[U256; BLOCK_B]],
    r: U256,
    k: &Fp,
) -> Vec<[U256; BLOCK_B]> {
    let m = rows.len();
    let mut y = vec![[U256::ZERO; BLOCK_B]; m];
    let mut muls = 0u64;
    let mut adds = 0u64;

    for (ri, row) in rows.iter().enumerate() {
        let mut acc = [U256::ZERO; BLOCK_B];
        for &(col, coeff) in row {
            let v_col = v_in[col];
            for lane in 0..BLOCK_B {
                if !v_col[lane].is_zero() {
                    let prod = coeff.mul_mod(v_col[lane], r);
                    acc[lane] = acc[lane].add_mod(prod, r);
                    muls += 1;
                    adds += 1;
                }
            }
        }
        y[ri] = acc;
    }

    let mut out = vec![[U256::ZERO; BLOCK_B]; n];
    for (i, slot) in out.iter_mut().enumerate().take(n.min(m)) {
        *slot = y[i];
    }
    for &(dst, src, w) in extra_weights {
        let ys = y[src];
        for lane in 0..BLOCK_B {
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

/// Single-vector square operator `A * v` for Horner evaluation of the winning polynomial column.
fn apply_square_op_single(
    rows: &[ModRow],
    n: usize,
    extra_weights: &[(usize, usize, U256)],
    v_in: &[U256],
    r: U256,
    k: &Fp,
) -> Vec<U256> {
    let m = rows.len();
    let mut y = vec![U256::ZERO; m];
    let mut muls = 0u64;
    let mut adds = 0u64;

    for (ri, row) in rows.iter().enumerate() {
        let mut acc = U256::ZERO;
        for &(col, coeff) in row {
            let vc = v_in[col];
            if !vc.is_zero() {
                acc = acc.add_mod(coeff.mul_mod(vc, r), r);
                muls += 1;
                adds += 1;
            }
        }
        y[ri] = acc;
    }

    let mut out = vec![U256::ZERO; n];
    for (i, slot) in out.iter_mut().enumerate().take(n.min(m)) {
        *slot = y[i];
    }
    for &(dst, src, w) in extra_weights {
        let ys = y[src];
        if !ys.is_zero() {
            out[dst] = out[dst].add_mod(w.mul_mod(ys, r), r);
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

/// Beckermann-Labahn Iterative Matrix Berlekamp-Massey / Order-`L` Matrix Padé Approximant
/// over `F_r^{4 x 4}[x]`.
///
/// Given matrix sequence `S[0..L]` (`4 x 4` matrices over `F_r`), finds minimal-degree
/// polynomial columns `(Q^{(c)}(x))` of length `4` (`deg <= delta_c`) satisfying
/// `sum_{j=0}^{delta_c} S[t - j] * Q_j^{(c)} == 0` for all `delta_c < t < L`.
/// Returns all 8 columns sorted by increasing degree `(deg, Q_coeffs)` where
/// `Q_coeffs[j]` is a 4-vector `[U256; 4]`.
pub fn matrix_berlekamp_massey_b4(
    seq: &[[[U256; BLOCK_B]; BLOCK_B]],
    r: U256,
    k: &Fp,
) -> Vec<(usize, Vec<[U256; BLOCK_B]>)> {
    let l_len = seq.len();
    const COLS: usize = 2 * BLOCK_B; // 8 columns: 4 for P, 4 for Q

    // p_poly[c][j][row], q_poly[c][j][row]
    let mut p_poly: Vec<Vec<[U256; BLOCK_B]>> = Vec::with_capacity(COLS);
    let mut q_poly: Vec<Vec<[U256; BLOCK_B]>> = Vec::with_capacity(COLS);
    let mut degs = [0usize; COLS];

    for c in 0..BLOCK_B {
        let mut e = [U256::ZERO; BLOCK_B];
        e[c] = U256::ONE;
        p_poly.push(vec![e]);
        q_poly.push(vec![[U256::ZERO; BLOCK_B]]);
    }
    for c in 0..BLOCK_B {
        let mut e = [U256::ZERO; BLOCK_B];
        e[c] = U256::ONE;
        p_poly.push(vec![[U256::ZERO; BLOCK_B]]);
        q_poly.push(vec![e]);
    }

    let mut muls = 0u64;
    let mut adds = 0u64;
    let mut invs = 0u64;

    for ord in 0..l_len {
        // Compute 4 x 8 residual matrix R[row][col] = coeff_{x^ord}(S(x) * Q^{(col)}(x) - P^{(col)}(x))
        let mut res = [[U256::ZERO; COLS]; BLOCK_B];
        for c in 0..COLS {
            let mut acc = [U256::ZERO; BLOCK_B];
            let q_len = q_poly[c].len();
            let max_j = ord.min(q_len.saturating_sub(1));
            for j in 0..=max_j {
                let s_mat = &seq[ord - j];
                let q_vec = &q_poly[c][j];
                for row in 0..BLOCK_B {
                    for col in 0..BLOCK_B {
                        if !q_vec[col].is_zero() && !s_mat[row][col].is_zero() {
                            acc[row] = acc[row].add_mod(s_mat[row][col].mul_mod(q_vec[col], r), r);
                            muls += 1;
                            adds += 1;
                        }
                    }
                }
            }
            if ord < p_poly[c].len() {
                for row in 0..BLOCK_B {
                    if !p_poly[c][ord][row].is_zero() {
                        acc[row] = acc[row].sub_mod(p_poly[c][ord][row], r);
                        adds += 1;
                    }
                }
            }
            for row in 0..BLOCK_B {
                res[row][c] = acc[row];
            }
        }

        // Row-by-row minimum-degree pivot elimination across the 4 rows
        let mut used_piv = [false; COLS];
        for row in 0..BLOCK_B {
            // Find minimum-degree unpivoted column with non-zero res[row][c]
            let mut piv: Option<usize> = None;
            for c in 0..COLS {
                if !used_piv[c]
                    && !res[row][c].is_zero()
                    && piv.is_none_or(|p_cur| degs[c] < degs[p_cur])
                {
                    piv = Some(c);
                }
            }
            let Some(p_col) = piv else {
                continue;
            };
            let Some(inv_piv) = res[row][p_col].inv_mod(r) else {
                continue;
            };
            invs += 1;

            // Eliminate row in all other unpivoted columns
            let p_piv_snap = p_poly[p_col].clone();
            let q_piv_snap = q_poly[p_col].clone();
            let mut res_piv_snap = [U256::ZERO; BLOCK_B];
            for rr in row..BLOCK_B {
                res_piv_snap[rr] = res[rr][p_col];
            }

            for c in 0..COLS {
                if c == p_col || used_piv[c] || res[row][c].is_zero() {
                    continue;
                }
                let factor = res[row][c].mul_mod(inv_piv, r);
                muls += 1;
                for rr in row..BLOCK_B {
                    if !res_piv_snap[rr].is_zero() {
                        res[rr][c] = res[rr][c].sub_mod(factor.mul_mod(res_piv_snap[rr], r), r);
                        muls += 1;
                        adds += 1;
                    }
                }
                if p_poly[c].len() < p_piv_snap.len() {
                    p_poly[c].resize(p_piv_snap.len(), [U256::ZERO; BLOCK_B]);
                }
                for (j, pv) in p_piv_snap.iter().enumerate() {
                    for rr in 0..BLOCK_B {
                        if !pv[rr].is_zero() {
                            p_poly[c][j][rr] =
                                p_poly[c][j][rr].sub_mod(factor.mul_mod(pv[rr], r), r);
                            muls += 1;
                            adds += 1;
                        }
                    }
                }
                if q_poly[c].len() < q_piv_snap.len() {
                    q_poly[c].resize(q_piv_snap.len(), [U256::ZERO; BLOCK_B]);
                }
                for (j, qv) in q_piv_snap.iter().enumerate() {
                    for rr in 0..BLOCK_B {
                        if !qv[rr].is_zero() {
                            q_poly[c][j][rr] =
                                q_poly[c][j][rr].sub_mod(factor.mul_mod(qv[rr], r), r);
                            muls += 1;
                            adds += 1;
                        }
                    }
                }
            }

            // Shift pivot column by x (degree increases by 1)
            p_poly[p_col].insert(0, [U256::ZERO; BLOCK_B]);
            q_poly[p_col].insert(0, [U256::ZERO; BLOCK_B]);
            degs[p_col] += 1;
            used_piv[p_col] = true;
        }
    }

    k.charge(OpCounter {
        fmul: muls,
        fsqr: 0,
        fadd: adds,
        finv: invs,
    });

    let mut out: Vec<(usize, Vec<[U256; BLOCK_B]>)> = (0..COLS)
        .map(|c| {
            let mut qc = q_poly[c].clone();
            while qc.len() > 1 && qc.last().unwrap().iter().all(|v| v.is_zero()) {
                qc.pop();
            }
            (degs[c], qc)
        })
        .collect();
    out.sort_by_key(|(d, _)| *d);
    out
}

/// Solve for a non-zero right nullvector `w` (`M * w == 0 mod r`) using pure-Rust
/// **Block Wiedemann (`b = 4`)** with Beckermann-Labahn Matrix Berlekamp-Massey.
///
/// Reduces sequential `SpMV` passes by `~4x` (`~3N/4` vs `~3N` for scalar Wiedemann).
pub fn solve_right_nullvector_block_wiedemann(
    rows: &[ModRow],
    n: usize,
    r: U256,
    seed: u64,
    k: &Fp,
) -> Option<BlockWiedemannReceipt> {
    if n == 0 || rows.is_empty() {
        return None;
    }
    let ops0 = k.ops();
    let m = rows.len();
    let mut rng = Prng::new(seed ^ 0xB10C_44ED);

    for _attempt in 0..6 {
        // Build sparse square combining operator A = P * M (1 sequential pass over `rows`!)
        // Every row index >= n is folded into a random target row in 0..n, plus 1 extra mix
        // so ker(A) == ker(M) with probability >= 1 - O(1/r).
        let mut extra_weights: Vec<(usize, usize, U256)> = Vec::new();
        for src in n..m {
            let dst = (rng.next_u64() as usize) % n;
            let w = rng.next_nonzero_u256_below(r);
            extra_weights.push((dst, src, w));
        }
        // Also mix a few random extra row combinations if m > n
        if m > n {
            for dst in 0..n {
                let src = n + ((rng.next_u64() as usize) % (m - n));
                let w = rng.next_nonzero_u256_below(r);
                extra_weights.push((dst, src, w));
            }
        }
        // Left projection block X: 4 random sparse rows (each picks 4 coordinates -> fast O(1) dot)
        let mut left_proj: [[(usize, U256); 4]; BLOCK_B] = [[(0, U256::ZERO); 4]; BLOCK_B];
        for (row_idx, slot) in left_proj.iter_mut().enumerate() {
            for (t, pair) in slot.iter_mut().enumerate() {
                let col = (row_idx * 7 + t * 13 + (rng.next_u64() as usize)) % n;
                *pair = (col, rng.next_nonzero_u256_below(r));
            }
        }

        // Right starting block Z in F_r^{n x 4}, and Y = A * Z
        let mut z_block = vec![[U256::ZERO; BLOCK_B]; n];
        for row in z_block.iter_mut() {
            for lane in row.iter_mut() {
                *lane = rng.next_nonzero_u256_below(r);
            }
        }
        let mut cur_block = apply_square_op_block4(rows, n, &extra_weights, &z_block, r, k);
        let mut seq_passes = 1u64;

        // Sequence length L = ceil(n / 4) + ceil(n / 4) + 6  (~n/2 passes, 4x fewer than 2n!)
        let seq_len = 2 * n.div_ceil(BLOCK_B) + 6;
        let mut seq = Vec::with_capacity(seq_len);

        for step in 0..seq_len {
            // S_step = X * cur_block (4 x 4 matrix)
            let mut s_mat = [[U256::ZERO; BLOCK_B]; BLOCK_B];
            for r_i in 0..BLOCK_B {
                for &(col, w) in &left_proj[r_i] {
                    for c_i in 0..BLOCK_B {
                        s_mat[r_i][c_i] =
                            s_mat[r_i][c_i].add_mod(w.mul_mod(cur_block[col][c_i], r), r);
                    }
                }
            }
            k.charge(OpCounter {
                fmul: (BLOCK_B * 4 * BLOCK_B) as u64,
                fsqr: 0,
                fadd: (BLOCK_B * 4 * BLOCK_B) as u64,
                finv: 0,
            });
            seq.push(s_mat);
            if step + 1 < seq_len {
                cur_block = apply_square_op_block4(rows, n, &extra_weights, &cur_block, r, k);
                seq_passes += 1;
            }
        }

        // Matrix Berlekamp-Massey over F_r^{4 x 4}[x]
        let cands = matrix_berlekamp_massey_b4(&seq, r, k);

        // Evaluate candidate columns Q^{(c)}(x) in reversed order via Horner's method!
        // Since sum_{j=0}^d S_{t-j} Q_j == 0, setting F_j = Q_{d-j} gives sum_{j=0}^d A^j Y F_j = 0
        // => A * (sum_{j=0}^d A^j Z F_j) == 0!
        for (_deg_bound, q_coeffs) in cands {
            if q_coeffs.iter().all(|v| v.iter().all(|x| x.is_zero())) {
                continue;
            }
            // Reverse: f_coeffs[j] = q_coeffs[d - j]
            let mut f_coeffs: Vec<[U256; BLOCK_B]> = q_coeffs.into_iter().rev().collect();
            // Strip trailing zeros in f_coeffs
            while f_coeffs.len() > 1 && f_coeffs.last().unwrap().iter().all(|x| x.is_zero()) {
                f_coeffs.pop();
            }
            // Strip leading zero powers of x (factoring out x^e so f_coeffs[0] != 0)
            let first_nz = f_coeffs
                .iter()
                .position(|v| v.iter().any(|x| !x.is_zero()))
                .unwrap_or(0);
            let f_trim = &f_coeffs[first_nz..];
            if f_trim.is_empty() {
                continue;
            }

            // Horner evaluation: w = sum_{j=0}^{d} A^j (Z * f_trim[j])
            let d_eval = f_trim.len() - 1;
            let mut w = vec![U256::ZERO; n];
            for j in (0..=d_eval).rev() {
                if j < d_eval {
                    w = apply_square_op_single(rows, n, &extra_weights, &w, r, k);
                    seq_passes += 1;
                }
                let fv = &f_trim[j];
                let mut horner_muls = 0u64;
                for i in 0..n {
                    for lane in 0..BLOCK_B {
                        if !fv[lane].is_zero() {
                            w[i] = w[i].add_mod(z_block[i][lane].mul_mod(fv[lane], r), r);
                            horner_muls += 1;
                        }
                    }
                }
                k.charge(OpCounter {
                    fmul: horner_muls,
                    fsqr: 0,
                    fadd: horner_muls,
                    finv: 0,
                });
            }

            // Check w, A*w, A^2*w (handles multiplicity of zero eigenvalue cleanly!)
            let mut probe = w;
            for _ in 0..4 {
                if probe.iter().all(|x| x.is_zero()) {
                    break;
                }
                if verify_right_nullvector(rows, &probe, r) {
                    let ops = k.ops().delta_since(ops0);
                    return Some(BlockWiedemannReceipt {
                        nullvec: probe,
                        n_cols: n,
                        sequence_len: seq_len,
                        generator_deg: d_eval,
                        sequential_spmv_passes: seq_passes,
                        scalar_wiedemann_equiv_passes: (3 * n) as u64,
                        ops,
                    });
                }
                let next_p = apply_square_op_single(rows, n, &extra_weights, &probe, r, k);
                seq_passes += 1;
                if next_p.iter().all(|x| x.is_zero()) {
                    if verify_right_nullvector(rows, &probe, r) {
                        let ops = k.ops().delta_since(ops0);
                        return Some(BlockWiedemannReceipt {
                            nullvec: probe,
                            n_cols: n,
                            sequence_len: seq_len,
                            generator_deg: d_eval,
                            sequential_spmv_passes: seq_passes,
                            scalar_wiedemann_equiv_passes: (3 * n) as u64,
                            ops,
                        });
                    }
                    break;
                }
                probe = next_p;
            }
        }
    }

    None
}

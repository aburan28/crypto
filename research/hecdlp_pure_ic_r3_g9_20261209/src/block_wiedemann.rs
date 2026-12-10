//! Round-3 Lead R3-L4:
//! 1. **Pure-Rust Block Wiedemann (`b = 4`) with Exact Matrix Berlekamp–Massey / Beckermann–Labahn
//!    Sigma-Basis (`M-Padé`) over `F_r^{4 x 4}[x]`**:
//!    Runs on `D_cap`-contracted 2-core sparse matrices (`S = M^T W M` unmaterialized!), cutting
//!    sequential `SpMV` passes by `~3x–4x` vs Frozen Round-2 Scalar Wiedemann (`b = 1`) AND recovering
//!    the **full factor-base discrete-log vector** `l in (Z/rZ)^{|B|}` in a single solve!
//! 2. **Order-Free (`r_opt = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`) Algebraic Descent**:
//!    Builds ONE cold pure-FB integer relation lattice over `Z`, recovers the exact prime subgroup
//!    order `r` via Multi-Prime CRT Sparse Wiedemann determinant GCD + `[N/q] D_1 == 0`, solves the
//!    full FB discrete-log database via Block Wiedemann (`b = 4`) mod `r`, and algebraically descends
//!    `K in {1, 4, 16}` independent coordinate-only targets `[d_k] D_1 == Q_k`!

use std::collections::{HashMap, VecDeque};

use crate::field::OpCounter;
use crate::u256::{ModR, Rng64, U256};
use crate::wiedemann::{peel_and_contract_system, SparseRelation};

pub const BLOCK_B: usize = 4;

#[derive(Clone, Debug)]
pub struct BlockWiedemannSolution {
    pub d_hat: U256,
    /// Full recovered log vector `col_idx (original) -> log mod r` for ALL surviving core columns
    /// (including all factor-base columns)!
    pub col_logs: HashMap<usize, U256>,
    pub active_rows: usize,
    pub active_cols: usize,
    pub active_nnz: usize,
    pub max_row_weight: usize,
    pub contracted_lp_cols: usize,
    pub seq_spmv_passes: usize,
    pub block_b: usize,
    pub max_sigma_deg: usize,
}

/// Solve `M x = -alpha (mod r)` using `D_cap` bounded 2-core contraction + **Block Wiedemann (`b = 4`)**
/// with exact Beckermann–Labahn matrix sigma-basis (`M-Padé`) over `F_r^{4 x 4}[x]`, recovering
/// BOTH `d_hat` (`col 0`) AND the full discrete-log vector across all active columns!
pub fn solve_block_wiedemann_b4(
    relations: &[SparseRelation],
    num_protected_fb_cols: usize,
    d_cap: usize,
    mod_r: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<BlockWiedemannSolution> {
    let contracted = peel_and_contract_system(relations, num_protected_fb_cols, d_cap, mod_r, ops)?;
    let n = contracted.n;
    let m = contracted.m_rows.len();
    if m < n || n == 0 {
        return None;
    }

    let limb_w = (mod_r.r.bits().div_ceil(64).max(1) as u64).pow(2);
    let m_rows = &contracted.m_rows;
    let y_vec = &contracted.y_vec;

    // Tiny-dimension fallback (`n <= 4`): direct 4x4 Gaussian solve on `S = M^T W M`!
    if n <= BLOCK_B {
        let mut w_diag = Vec::with_capacity(m);
        for _ in 0..m {
            w_diag.push(rng.next_nonzero_mod_r(&mod_r.r));
        }
        let b_rhs = apply_mt_w(m_rows, &w_diag, y_vec, n, mod_r, ops, limb_w);
        let mut s_dense = vec![vec![U256::ZERO; n]; n];
        for col in 0..n {
            let mut e = vec![U256::ZERO; n];
            e[col] = U256::ONE;
            let mv = apply_m(m_rows, &e, mod_r, ops, limb_w);
            let sv = apply_mt_w(m_rows, &w_diag, &mv, n, mod_r, ops, limb_w);
            for row in 0..n {
                s_dense[row][col] = sv[row];
            }
        }
        let x = solve_dense_mod_r(s_dense, b_rhs, mod_r, ops, limb_w)?;
        if !verify_mx_eq_y(m_rows, &x, y_vec, mod_r, ops, limb_w) {
            return None;
        }
        let col_logs = map_solution_to_orig(&x, &contracted.col_remap);
        return Some(BlockWiedemannSolution {
            d_hat: x[0],
            col_logs,
            active_rows: m,
            active_cols: n,
            active_nnz: contracted.nnz,
            max_row_weight: contracted.max_row_weight,
            contracted_lp_cols: contracted.contracted_lp_cols,
            seq_spmv_passes: n,
            block_b: BLOCK_B,
            max_sigma_deg: 1,
        });
    }

    // Krylov sequence length: `L = 2 * ceil(n / 4) + 6` (~n/2 sequential block SpMV passes vs 2n scalar!).
    let d_est = n.div_ceil(BLOCK_B);
    let seq_len = 2 * d_est + 6;

    for _attempt in 0..3 {
        let mut w_diag = Vec::with_capacity(m);
        for _ in 0..m {
            w_diag.push(rng.next_nonzero_mod_r(&mod_r.r));
        }
        let b_rhs = apply_mt_w(m_rows, &w_diag, y_vec, n, mod_r, ops, limb_w);
        if b_rhs.iter().all(U256::is_zero) {
            let zeros = vec![U256::ZERO; n];
            if verify_mx_eq_y(m_rows, &zeros, y_vec, mod_r, ops, limb_w) {
                let col_logs = map_solution_to_orig(&zeros, &contracted.col_remap);
                return Some(BlockWiedemannSolution {
                    d_hat: U256::ZERO,
                    col_logs,
                    active_rows: m,
                    active_cols: n,
                    active_nnz: contracted.nnz,
                    max_row_weight: contracted.max_row_weight,
                    contracted_lp_cols: contracted.contracted_lp_cols,
                    seq_spmv_passes: 1,
                    block_b: BLOCK_B,
                    max_sigma_deg: 0,
                });
            }
            continue;
        }

        // Left projection block `X in F_r^{4 x n}` and right starting block `Y in F_r^{n x 4}` (`Y[:,0] = b_rhs`).
        let mut x_proj = vec![vec![U256::ZERO; n]; BLOCK_B];
        for row in &mut x_proj {
            for slot in row.iter_mut() {
                *slot = rng.next_nonzero_mod_r(&mod_r.r);
            }
        }
        let mut y_block = vec![[U256::ZERO; BLOCK_B]; n];
        for i in 0..n {
            y_block[i][0] = b_rhs[i];
            for slot in y_block[i].iter_mut().take(BLOCK_B).skip(1) {
                *slot = rng.next_nonzero_mod_r(&mod_r.r);
            }
        }

        // Pass 1: Generate block matrix sequence `A_k = X * S^k * Y in F_r^{4 x 4}` for `k = 0..seq_len`.
        let mut seq_a: Vec<[[U256; BLOCK_B]; BLOCK_B]> = Vec::with_capacity(seq_len);
        let mut v_cur = y_block.clone();
        let mut spmv_passes = 0usize;
        for step in 0..seq_len {
            seq_a.push(project_x_v(&x_proj, &v_cur, mod_r, ops, limb_w));
            if step + 1 < seq_len {
                v_cur = apply_s_block(m_rows, &w_diag, &v_cur, n, mod_r, ops, limb_w);
                spmv_passes += 1;
            }
        }

        // Exact Beckermann–Labahn right sigma-basis (`M-Padé`) over `F_r^{4 x 4}[x]`!
        let (min_cols, min_degs) = beckermann_labahn_b4(&seq_a, mod_r, ops, limb_w);
        if min_cols.len() < BLOCK_B {
            continue;
        }

        // Form the `4 x 4` trailing coefficient matrix `C[:, k] = F^{(k)}_{d_k}` and solve `C * alpha = [-1, 0, 0, 0]^T`.
        let mut c_mat = vec![vec![U256::ZERO; BLOCK_B]; BLOCK_B];
        for k in 0..BLOCK_B {
            let dk = min_degs[k];
            let coeff = min_cols[k]
                .get(dk)
                .copied()
                .unwrap_or([U256::ZERO; BLOCK_B]);
            for row in 0..BLOCK_B {
                c_mat[row][k] = coeff[row];
            }
        }
        let mut rhs_4 = vec![U256::ZERO; BLOCK_B];
        rhs_4[0] = mod_r.neg(U256::ONE);
        let Some(alpha) = solve_dense_mod_r(c_mat, rhs_4, mod_r, ops, limb_w) else {
            continue;
        };

        // Pass 2: Reconstruct the FULL solution vector `x = sum_k alpha_k * sum_{j=0}^{d_k-1} S^{d_k-1-j} Y F^{(k)}_j`
        // in ONE single Krylov pass of length `d_max = max_k d_k`!
        let d_max = min_degs.iter().copied().max().unwrap_or(0);
        if d_max == 0 {
            continue;
        }
        let mut u_weights = vec![[U256::ZERO; BLOCK_B]; d_max];
        for k in 0..BLOCK_B {
            let dk = min_degs[k];
            let ak = alpha[k];
            if ak.is_zero() {
                continue;
            }
            for step in 0..dk {
                let f_coeff = min_cols[k][dk - 1 - step];
                for c in 0..BLOCK_B {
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
        let mut v_rec = y_block;
        for (step, uw) in u_weights.iter().enumerate() {
            for i in 0..n {
                for c in 0..BLOCK_B {
                    if !uw[c].is_zero() && !v_rec[i][c].is_zero() {
                        x_sol[i] = mod_r.add(x_sol[i], mod_r.mul(v_rec[i][c], uw[c]));
                        ops.charge_la_mul(1, limb_w);
                        ops.charge_la_add(1, limb_w);
                    }
                }
            }
            if step + 1 < d_max {
                v_rec = apply_s_block(m_rows, &w_diag, &v_rec, n, mod_r, ops, limb_w);
                spmv_passes += 1;
            }
        }

        if verify_mx_eq_y(m_rows, &x_sol, y_vec, mod_r, ops, limb_w) {
            let col_logs = map_solution_to_orig(&x_sol, &contracted.col_remap);
            return Some(BlockWiedemannSolution {
                d_hat: x_sol[0],
                col_logs,
                active_rows: m,
                active_cols: n,
                active_nnz: contracted.nnz,
                max_row_weight: contracted.max_row_weight,
                contracted_lp_cols: contracted.contracted_lp_cols,
                seq_spmv_passes: spmv_passes,
                block_b: BLOCK_B,
                max_sigma_deg: d_max,
            });
        }
    }
    None
}

/// Solve a homogeneous/anchored full-FB discrete-log system `M * l = rhs (mod r)` (where `col 0` is
/// any known anchor, e.g. `D_1` with `log = 1`, and ALL factor-base + core columns are recovered!)
/// using Block Wiedemann (`b = 4`), then back-substitute peeled degree-1 LP columns so every reachable
/// LP/FB place gets its exact discrete log mod `r`!
pub fn solve_full_fb_kernel_block_wiedemann(
    pure_int_rels: &[Vec<(usize, i64)>],
    d1_bridge_rels: &[(i64, Vec<(usize, i64)>)],
    num_protected_fb_cols: usize,
    d_cap: usize,
    mod_r: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<(HashMap<usize, U256>, BlockWiedemannSolution)> {
    // Build unified `SparseRelation` system where col 0 (beta) represents an artificial constant `1`
    // (`beta = 1` on `D_1`-anchored rows, or even cleaner: pick one non-zero `D_1` bridge row
    // `a * D_1 + sum c_i P_i == 0` -> `sum c_i log(P_i) = -a (mod r)`!).
    // To reuse `solve_block_wiedemann_b4`, set `beta = 1` on a dummy equation `1 * x_0 = 1` (`alpha = -1, beta = 1, terms = []`)
    // so `col 0` is anchored to `1`, and every `D_1`-bridging row has `alpha = a`, `beta = 0`!
    // Wait: `col 0` must be connected to the component of FB cols! So instead set `beta = a` on `D_1`-bridging rows
    // (`a * x_0 + sum c_i log(P_i) == 0`, with `x_0 = 1` enforced by adding 1 anchor row `x_0 = 1` -> `alpha = -1, beta = 1`)!
    // Check:
    // - On pure FB relation `sum c_i log(P_i) == 0`: `alpha = 0, beta = 0, terms = [(i, c_i)]`.
    // - On `D_1` bridge relation `a * D_1 + sum c_i P_i == 0`: `alpha = 0, beta = a, terms = [(i, c_i)]` (since `x_0 = log(D_1) = 1`!).
    // - Anchor row: `alpha = -1, beta = 1, terms = []` -> forces `x_0 == 1 mod r`!
    // Wait: in `solve_block_wiedemann_b4`, `x_0 = 1` is col 0, and `x_{c+1} = log(P_c) mod r`!
    let mut sparse = Vec::with_capacity(pure_int_rels.len() + d1_bridge_rels.len() + 1);
    sparse.push(SparseRelation {
        alpha: mod_r.neg(U256::ONE),
        beta: U256::ONE,
        terms: Vec::new(),
    });
    for row in pure_int_rels {
        let terms: Vec<(usize, U256)> = row
            .iter()
            .map(|&(c, v)| (c, mod_r.from_i64(v)))
            .filter(|&(_, v)| !v.is_zero())
            .collect();
        if !terms.is_empty() {
            sparse.push(SparseRelation {
                alpha: U256::ZERO,
                beta: U256::ZERO,
                terms,
            });
        }
    }
    for (a_d1, row) in d1_bridge_rels {
        let terms: Vec<(usize, U256)> = row
            .iter()
            .map(|&(c, v)| (c, mod_r.from_i64(v)))
            .filter(|&(_, v)| !v.is_zero())
            .collect();
        if !terms.is_empty() {
            sparse.push(SparseRelation {
                alpha: U256::ZERO,
                beta: mod_r.from_i64(*a_d1),
                terms,
            });
        }
    }

    let sol = solve_block_wiedemann_b4(&sparse, num_protected_fb_cols, d_cap, mod_r, rng, ops)?;
    if sol.d_hat != U256::ONE {
        return None;
    }

    // Recover logs for ALL remaining columns (peeled / contracted LP cols) by iterative 1-unknown back-substitution!
    let mut known: HashMap<usize, U256> = HashMap::new();
    for (&orig_col_plus1, &val) in &sol.col_logs {
        if orig_col_plus1 >= 1 {
            known.insert(orig_col_plus1 - 1, val);
        }
    }
    let mut all_eqs: Vec<(U256, Vec<(usize, U256)>)> = Vec::new();
    for rel in &sparse[1..] {
        // rel.alpha + rel.beta * 1 + sum c_i log_i == 0 => sum c_i log_i == -(alpha + beta)
        let rhs = mod_r.neg(mod_r.add(rel.alpha, rel.beta));
        all_eqs.push((rhs, rel.terms.clone()));
    }
    loop {
        let mut progress = false;
        for (rhs, terms) in &all_eqs {
            let mut unk_col = None;
            let mut unk_val = U256::ZERO;
            let mut unk_cnt = 0usize;
            let mut acc = U256::ZERO;
            for &(c, v) in terms {
                if let Some(&lv) = known.get(&c) {
                    acc = mod_r.add(acc, mod_r.mul(v, lv));
                } else {
                    unk_col = Some(c);
                    unk_val = v;
                    unk_cnt += 1;
                    if unk_cnt > 1 {
                        break;
                    }
                }
            }
            if unk_cnt == 1 {
                if let (Some(uc), Some(inv_v)) = (unk_col, mod_r.inv(unk_val)) {
                    let lv = mod_r.mul(mod_r.sub(*rhs, acc), inv_v);
                    known.insert(uc, lv);
                    progress = true;
                }
            }
        }
        if !progress {
            break;
        }
    }

    Some((known, sol))
}

/// Exact **Beckermann–Labahn** right sigma-basis (`M-Padé`) for `A(x) in F_r^{4 x 4}[x]`!
/// Computes 8 polynomial columns `F^{(c)}(x) in F_r^4[x]` with residuals `R^{(c)}(x) = A(x) F^{(c)}(x) - G^{(c)}(x) == 0 mod x^L`,
/// returning the 4 minimal-degree columns and their exact shifted degrees `d_c`!
fn beckermann_labahn_b4(
    seq_a: &[[[U256; BLOCK_B]; BLOCK_B]],
    mod_r: &ModR,
    ops: &mut OpCounter,
    limb_w: u64,
) -> (Vec<Vec<[U256; BLOCK_B]>>, Vec<usize>) {
    let l_len = seq_a.len();
    let m_cols = 2 * BLOCK_B; // 8 columns

    // `f_cols[c][deg]` = vector in `F_r^4` (coefficient of `x^deg` in `F^{(c)}(x)`).
    let mut f_cols: Vec<Vec<[U256; BLOCK_B]>> = vec![vec![[U256::ZERO; BLOCK_B]; 1]; m_cols];
    // `r_cols[c][deg]` = residual vector in `F_r^4` (coefficient of `x^deg` in `R^{(c)}(x)`, truncated to `< l_len`).
    let mut r_cols: Vec<Vec<[U256; BLOCK_B]>> = vec![vec![[U256::ZERO; BLOCK_B]; l_len]; m_cols];
    // Initial column degrees: `[0, 0, 0, 0, 1, 1, 1, 1]` enforces `deg(G^{(c)}) < deg(F^{(c)})`!
    let mut delta: [usize; 2 * BLOCK_B] = [0, 0, 0, 0, 1, 1, 1, 1];

    for c in 0..BLOCK_B {
        f_cols[c][0][c] = U256::ONE;
        for (t, a_t) in seq_a.iter().enumerate() {
            for r0 in 0..BLOCK_B {
                r_cols[c][t][r0] = a_t[r0][c];
            }
        }
    }
    let neg_one = mod_r.neg(U256::ONE);
    for (c, col_vec) in r_cols.iter_mut().skip(BLOCK_B).take(BLOCK_B).enumerate() {
        col_vec[0][c] = neg_one;
    }

    for t in 0..l_len {
        for r0 in 0..BLOCK_B {
            // Find pivot column with nonzero discrepancy `r_cols[c][t][r0]` and MINIMUM `delta[c]`.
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
            let Some(p_idx) = piv else {
                continue;
            };
            let piv_val = r_cols[p_idx][t][r0];
            let Some(inv_piv) = mod_r.inv(piv_val) else {
                continue;
            };
            ops.charge_la_inv(1, limb_w);

            let piv_f = f_cols[p_idx].clone();
            let piv_r_tail = r_cols[p_idx][t..l_len].to_vec();

            for c in 0..m_cols {
                if c == p_idx {
                    continue;
                }
                let disc = r_cols[c][t][r0];
                if disc.is_zero() {
                    continue;
                }
                let fac = mod_r.mul(disc, inv_piv);
                ops.charge_la_mul(1, limb_w);

                if f_cols[c].len() < piv_f.len() {
                    f_cols[c].resize(piv_f.len(), [U256::ZERO; BLOCK_B]);
                }
                for (d, pf_d) in piv_f.iter().enumerate() {
                    for k in 0..BLOCK_B {
                        if !pf_d[k].is_zero() {
                            f_cols[c][d][k] = mod_r.sub(f_cols[c][d][k], mod_r.mul(fac, pf_d[k]));
                            ops.charge_la_mul(1, limb_w);
                            ops.charge_la_add(1, limb_w);
                        }
                    }
                }
                for (off, pr_d) in piv_r_tail.iter().enumerate() {
                    let td = t + off;
                    for k in 0..BLOCK_B {
                        if !pr_d[k].is_zero() {
                            r_cols[c][td][k] = mod_r.sub(r_cols[c][td][k], mod_r.mul(fac, pr_d[k]));
                            ops.charge_la_mul(1, limb_w);
                            ops.charge_la_add(1, limb_w);
                        }
                    }
                }
            }

            // Shift pivot column by `x` (`F *= x`, `R *= x`, `delta += 1`)!
            f_cols[p_idx].insert(0, [U256::ZERO; BLOCK_B]);
            for td in ((t + 1)..l_len).rev() {
                r_cols[p_idx][td] = r_cols[p_idx][td - 1];
            }
            r_cols[p_idx][t] = [U256::ZERO; BLOCK_B];
            delta[p_idx] += 1;
        }
    }

    // Select the 4 columns with smallest `delta[c]` (the minimal right sigma-basis!).
    let mut order: Vec<usize> = (0..m_cols).collect();
    order.sort_by_key(|&c| delta[c]);

    let mut out_cols = Vec::with_capacity(BLOCK_B);
    let mut out_degs = Vec::with_capacity(BLOCK_B);
    for &c in order.iter().take(BLOCK_B) {
        let mut deg = delta[c];
        // Normalize trailing zero terms if `f_cols[c]` has lower actual degree than `delta[c]`.
        while deg > 0
            && f_cols[c]
                .get(deg)
                .is_none_or(|v| v.iter().all(U256::is_zero))
        {
            deg -= 1;
        }
        out_cols.push(f_cols[c].clone());
        out_degs.push(deg);
    }
    (out_cols, out_degs)
}

fn apply_m(
    m_rows: &[Vec<(usize, U256)>],
    v: &[U256],
    mod_r: &ModR,
    ops: &mut OpCounter,
    limb_w: u64,
) -> Vec<U256> {
    let mut out = Vec::with_capacity(m_rows.len());
    for row in m_rows {
        let mut s = U256::ZERO;
        for &(c, val) in row {
            if !v[c].is_zero() {
                s = mod_r.add(s, mod_r.mul(val, v[c]));
                ops.charge_la_mul(1, limb_w);
                ops.charge_la_add(1, limb_w);
            }
        }
        out.push(s);
    }
    out
}

fn apply_mt_w(
    m_rows: &[Vec<(usize, U256)>],
    w_diag: &[U256],
    u: &[U256],
    n: usize,
    mod_r: &ModR,
    ops: &mut OpCounter,
    limb_w: u64,
) -> Vec<U256> {
    let mut out = vec![U256::ZERO; n];
    for (ri, row) in m_rows.iter().enumerate() {
        if u[ri].is_zero() {
            continue;
        }
        let wu = mod_r.mul(w_diag[ri], u[ri]);
        ops.charge_la_mul(1, limb_w);
        for &(c, val) in row {
            out[c] = mod_r.add(out[c], mod_r.mul(val, wu));
            ops.charge_la_mul(1, limb_w);
            ops.charge_la_add(1, limb_w);
        }
    }
    out
}

/// Apply `S = M^T W M` to a 4-column block `V in F_r^{n x 4}` in one cache-friendly pass!
fn apply_s_block(
    m_rows: &[Vec<(usize, U256)>],
    w_diag: &[U256],
    v: &[[U256; BLOCK_B]],
    n: usize,
    mod_r: &ModR,
    ops: &mut OpCounter,
    limb_w: u64,
) -> Vec<[U256; BLOCK_B]> {
    let mut out = vec![[U256::ZERO; BLOCK_B]; n];
    for (ri, row) in m_rows.iter().enumerate() {
        let mut mv = [U256::ZERO; BLOCK_B];
        for &(c, val) in row {
            let vc = v[c];
            for b in 0..BLOCK_B {
                if !vc[b].is_zero() {
                    mv[b] = mod_r.add(mv[b], mod_r.mul(val, vc[b]));
                    ops.charge_la_mul(1, limb_w);
                    ops.charge_la_add(1, limb_w);
                }
            }
        }
        let w = w_diag[ri];
        let mut wmv = [U256::ZERO; BLOCK_B];
        let mut any_nz = false;
        for b in 0..BLOCK_B {
            if !mv[b].is_zero() {
                wmv[b] = mod_r.mul(w, mv[b]);
                ops.charge_la_mul(1, limb_w);
                any_nz = true;
            }
        }
        if !any_nz {
            continue;
        }
        for &(c, val) in row {
            for b in 0..BLOCK_B {
                if !wmv[b].is_zero() {
                    out[c][b] = mod_r.add(out[c][b], mod_r.mul(val, wmv[b]));
                    ops.charge_la_mul(1, limb_w);
                    ops.charge_la_add(1, limb_w);
                }
            }
        }
    }
    out
}

fn project_x_v(
    x_proj: &[Vec<U256>],
    v: &[[U256; BLOCK_B]],
    mod_r: &ModR,
    ops: &mut OpCounter,
    limb_w: u64,
) -> [[U256; BLOCK_B]; BLOCK_B] {
    let mut res = [[U256::ZERO; BLOCK_B]; BLOCK_B];
    for (i, vi) in v.iter().enumerate() {
        for r0 in 0..BLOCK_B {
            let xr = x_proj[r0][i];
            if xr.is_zero() {
                continue;
            }
            for c0 in 0..BLOCK_B {
                if !vi[c0].is_zero() {
                    res[r0][c0] = mod_r.add(res[r0][c0], mod_r.mul(xr, vi[c0]));
                    ops.charge_la_mul(1, limb_w);
                    ops.charge_la_add(1, limb_w);
                }
            }
        }
    }
    res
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
                    if !a[col][c].is_zero() {
                        a[r0][c] = mod_r.sub(a[r0][c], mod_r.mul(fac, a[col][c]));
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

fn verify_mx_eq_y(
    m_rows: &[Vec<(usize, U256)>],
    x: &[U256],
    y: &[U256],
    mod_r: &ModR,
    ops: &mut OpCounter,
    limb_w: u64,
) -> bool {
    let mx = apply_m(m_rows, x, mod_r, ops, limb_w);
    mx == y
}

fn map_solution_to_orig(x: &[U256], col_remap: &HashMap<usize, usize>) -> HashMap<usize, U256> {
    let mut out = HashMap::with_capacity(col_remap.len());
    for (&orig, &mapped) in col_remap {
        out.insert(orig, x[mapped]);
    }
    out
}

/// Also expose `estimate_2core_excess_pure_int` for Order-Free Full-Kernel readiness checks.
pub fn prune_int_2core_with_map(rows: &[Vec<(usize, i64)>]) -> (Vec<Vec<(usize, i64)>>, usize) {
    if rows.is_empty() {
        return (Vec::new(), 0);
    }
    let max_c = rows
        .iter()
        .flat_map(|r| r.iter().map(|&(c, _)| c))
        .max()
        .unwrap_or(0);
    let n_raw = max_c + 1;
    let mut active = vec![true; rows.len()];
    let mut inc: Vec<Vec<usize>> = vec![Vec::new(); n_raw];
    let mut deg = vec![0usize; n_raw];
    for (ri, r) in rows.iter().enumerate() {
        for &(c, _) in r {
            inc[c].push(ri);
            deg[c] += 1;
        }
    }
    let mut q = VecDeque::new();
    for (c, &d) in deg.iter().enumerate() {
        if d == 1 {
            q.push_back(c);
        }
    }
    while let Some(c) = q.pop_front() {
        if deg[c] != 1 {
            continue;
        }
        let Some(&ri) = inc[c].iter().find(|&&r_i| active[r_i]) else {
            deg[c] = 0;
            continue;
        };
        active[ri] = false;
        for &(c2, _) in &rows[ri] {
            deg[c2] = deg[c2].saturating_sub(1);
            if deg[c2] == 1 {
                q.push_back(c2);
            }
        }
    }
    let mut remap: HashMap<usize, usize> = HashMap::new();
    let mut next_c = 0usize;
    for (c, &d) in deg.iter().enumerate() {
        if d >= 2 {
            remap.insert(c, next_c);
            next_c += 1;
        }
    }
    let mut out = Vec::new();
    for (ri, r) in rows.iter().enumerate() {
        if active[ri] {
            let mapped: Vec<(usize, i64)> = r.iter().map(|&(c, v)| (remap[&c], v)).collect();
            if !mapped.is_empty() {
                out.push(mapped);
            }
        }
    }
    (out, next_c)
}

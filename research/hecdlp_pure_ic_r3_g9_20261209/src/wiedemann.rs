//! Round-2 Lead R2-L4:
//! 1. **Bounded-Degree `D_cap` 2-Core Graph Contraction** (`D_cap in {1, 2, 3, 4}`):
//!    Iteratively contracts surviving LP vertices of degree `<= D_cap` (with bounded row weight
//!    `<= max_row_wt`) before running Implicit Sparse Wiedemann (`S = M^T W M` + Berlekamp-Massey
//!    over `U256`), shrinking Krylov dimension toward `|B|` without spanning-tree fill-in!
//! 2. **Order-Free HECDLP via Multi-Prime CRT Sparse-Wiedemann Exact Determinants**:
//!    Computes `det(A_j) mod q_i` across 61-bit CRT primes `q_i` purely from integer relation rows
//!    (using Sparse Wiedemann Berlekamp-Massey constant term on `D_rand * A_j`), reconstructs exact
//!    `|det(A_j)|` via `BigUint::crt_signed_abs`, takes `N = gcd(|det(A_1)|, |det(A_2)|, ...)`,
//!    strips cofactor primes via `[N/q] D_1 == 0`, and solves for `d_hat` WITHOUT `#Jac` input!

use std::collections::{BTreeMap, HashMap, VecDeque};

use crate::field::OpCounter;
use crate::u256::{is_prime_u256, BigUint, ModR, Rng64, U256};

#[derive(Clone, Debug)]
pub struct SparseRelation {
    pub alpha: U256,
    pub beta: U256,
    pub terms: Vec<(usize, U256)>,
}

/// Pure integer relation over `Z` for Order-Free Multi-Prime CRT lattice solving (`R2-L4`):
/// `alpha * D_1 + beta * D_2 + sum_{(col, c)} c * V_col == 0` in `Jac(C_9)(F_p)`.
#[derive(Clone, Debug)]
pub struct IntRelation {
    pub alpha: i64,
    pub beta: i64,
    pub terms: Vec<(usize, i64)>,
}

#[derive(Clone, Debug)]
pub struct WiedemannSolution {
    pub d_hat: U256,
    pub active_rows: usize,
    pub active_cols: usize,
    pub active_nnz: usize,
    pub max_row_weight: usize,
    pub minpoly_deg: usize,
    pub d_cap_used: usize,
    pub contracted_lp_cols: usize,
    pub seq_spmv_passes: usize,
}

#[derive(Clone, Debug)]
pub struct ContractedSystem {
    pub m_rows: Vec<Vec<(usize, U256)>>,
    pub y_vec: Vec<U256>,
    pub n: usize,
    pub nnz: usize,
    pub max_row_weight: usize,
    pub contracted_lp_cols: usize,
    pub col_remap: HashMap<usize, usize>,
}

/// Perform Phase 1 (2-core peeling) + Phase 2 (`d_cap` bounded LP contraction) + Phase 3
/// (connected component of col 0) — shared identically by Scalar Wiedemann (`b=1`) and Block Wiedemann (`b=4`)!
pub fn peel_and_contract_system(
    relations: &[SparseRelation],
    num_protected_fb_cols: usize,
    d_cap: usize,
    mod_r: &ModR,
    ops: &mut OpCounter,
) -> Option<ContractedSystem> {
    if relations.is_empty() {
        return None;
    }
    let limb_w = (mod_r.r.bits().div_ceil(64).max(1) as u64).pow(2);

    // Unified matrix: col 0 = log(D_2), col (c + 1) = original col `c`.
    let mut rows: Vec<BTreeMap<usize, U256>> = Vec::with_capacity(relations.len());
    let mut rhs: Vec<U256> = Vec::with_capacity(relations.len());
    let mut max_col = 0usize;

    for rel in relations {
        let mut map: BTreeMap<usize, U256> = BTreeMap::new();
        if !rel.beta.is_zero() {
            map.insert(0, mod_r.reduce(rel.beta));
        }
        for &(c_idx, val) in &rel.terms {
            if !val.is_zero() {
                let col = c_idx + 1;
                max_col = max_col.max(col);
                let cur = map.entry(col).or_insert(U256::ZERO);
                *cur = mod_r.add(*cur, mod_r.reduce(val));
            }
        }
        map.retain(|_, v| !v.is_zero());
        if !map.is_empty() {
            rows.push(map);
            rhs.push(mod_r.neg(mod_r.reduce(rel.alpha)));
        }
    }

    let num_cols_raw = max_col + 1;
    let mut active_row = vec![true; rows.len()];
    let mut col_inc: Vec<Vec<usize>> = vec![Vec::new(); num_cols_raw];
    let mut col_deg = vec![0usize; num_cols_raw];
    for (ri, rmap) in rows.iter().enumerate() {
        for &c in rmap.keys() {
            col_inc[c].push(ri);
            col_deg[c] += 1;
        }
    }
    if col_deg[0] == 0 {
        return None;
    }

    // Phase 1: Iterative 2-core peeling (degree == 1 non-target columns).
    peel_degree1(&rows, &mut active_row, &col_inc, &mut col_deg, ops);
    if col_deg[0] == 0 {
        return None;
    }

    // Phase 2: Bounded-Degree `d_cap` Contraction (`2 <= deg(v) <= d_cap`) on LP vertices (`c > num_protected_fb_cols`),
    // keeping max row weight <= 40 so fill stays strictly bounded!
    let mut contracted_lp_cols = 0usize;
    let max_row_wt_limit = 40usize;
    if d_cap >= 2 {
        let lp_start = num_protected_fb_cols + 1;
        for deg_target in 2..=d_cap {
            let mut progress = true;
            while progress {
                progress = false;
                for c in lp_start..num_cols_raw {
                    if col_deg[c] < 2 || col_deg[c] > deg_target {
                        continue;
                    }
                    // Gather active incident rows for LP column `c`.
                    let inc_rows: Vec<usize> = col_inc[c]
                        .iter()
                        .copied()
                        .filter(|&ri| active_row[ri] && rows[ri].contains_key(&c))
                        .collect();
                    if inc_rows.len() != col_deg[c]
                        || inc_rows.len() < 2
                        || inc_rows.len() > deg_target
                    {
                        continue;
                    }
                    // Pick shortest row as pivot.
                    let piv_ri = *inc_rows.iter().min_by_key(|&&ri| rows[ri].len()).unwrap();
                    let piv_len = rows[piv_ri].len();
                    // Check bounded fill before committing contraction!
                    let fill_ok = inc_rows
                        .iter()
                        .all(|&ri| ri == piv_ri || rows[ri].len() + piv_len <= max_row_wt_limit);
                    if !fill_ok {
                        continue;
                    }
                    let piv_val = rows[piv_ri][&c];
                    let Some(inv_piv) = mod_r.inv(piv_val) else {
                        continue;
                    };
                    ops.charge_la_inv(1, limb_w);
                    let piv_row = rows[piv_ri].clone();
                    let piv_rhs = rhs[piv_ri];

                    // Deactivate pivot row.
                    active_row[piv_ri] = false;
                    for &pc in piv_row.keys() {
                        col_deg[pc] = col_deg[pc].saturating_sub(1);
                    }

                    // Eliminate column `c` from all remaining `inc_rows` (`<= d_cap - 1` rows).
                    for &ri in &inc_rows {
                        if ri == piv_ri {
                            continue;
                        }
                        let cur_v = rows[ri][&c];
                        let fac = mod_r.mul(cur_v, inv_piv);
                        ops.charge_la_mul(1, limb_w);
                        rhs[ri] = mod_r.sub(rhs[ri], mod_r.mul(fac, piv_rhs));
                        ops.charge_la_mul(1, limb_w);
                        ops.charge_la_add(1, limb_w);

                        for (&pc, &pv) in &piv_row {
                            let sub = mod_r.mul(fac, pv);
                            ops.charge_la_mul(1, limb_w);
                            ops.charge_la_add(1, limb_w);
                            let was_present = rows[ri].contains_key(&pc);
                            let new_v = if was_present {
                                mod_r.sub(rows[ri][&pc], sub)
                            } else {
                                mod_r.neg(sub)
                            };
                            if new_v.is_zero() {
                                if was_present {
                                    rows[ri].remove(&pc);
                                    col_deg[pc] = col_deg[pc].saturating_sub(1);
                                }
                            } else {
                                rows[ri].insert(pc, new_v);
                                if !was_present {
                                    col_inc[pc].push(ri);
                                    col_deg[pc] += 1;
                                }
                            }
                        }
                        if rows[ri].is_empty() {
                            active_row[ri] = false;
                        }
                    }
                    contracted_lp_cols += 1;
                    progress = true;
                    peel_degree1(&rows, &mut active_row, &col_inc, &mut col_deg, ops);
                }
            }
        }
    }

    if col_deg[0] == 0 {
        return None;
    }

    // Phase 3: Bipartite connected component containing column `0` (`log(D_2)`).
    let mut vis_col = vec![false; num_cols_raw];
    let mut vis_row = vec![false; rows.len()];
    let mut bfs = VecDeque::new();
    vis_col[0] = true;
    bfs.push_back(0usize);
    while let Some(c) = bfs.pop_front() {
        for &ri in &col_inc[c] {
            if active_row[ri] && !vis_row[ri] && rows[ri].contains_key(&c) {
                vis_row[ri] = true;
                for &c2 in rows[ri].keys() {
                    if !vis_col[c2] {
                        vis_col[c2] = true;
                        bfs.push_back(c2);
                    }
                }
            }
        }
    }

    let mut col_remap: HashMap<usize, usize> = HashMap::new();
    col_remap.insert(0, 0);
    let mut next_c = 1usize;
    for (c, &vc) in vis_col.iter().enumerate().skip(1) {
        if vc {
            col_remap.insert(c, next_c);
            next_c += 1;
        }
    }
    let n = next_c;

    let mut m_rows: Vec<Vec<(usize, U256)>> = Vec::new();
    let mut y_vec: Vec<U256> = Vec::new();
    let mut nnz = 0usize;
    let mut max_row_weight = 0usize;
    for (ri, rmap) in rows.iter().enumerate() {
        if !vis_row[ri] {
            continue;
        }
        let mapped: Vec<(usize, U256)> = rmap.iter().map(|(&c, &v)| (col_remap[&c], v)).collect();
        max_row_weight = max_row_weight.max(mapped.len());
        nnz += mapped.len();
        m_rows.push(mapped);
        y_vec.push(rhs[ri]);
    }
    let m = m_rows.len();
    if m < n || y_vec.iter().all(U256::is_zero) {
        return None;
    }
    Some(ContractedSystem {
        m_rows,
        y_vec,
        n,
        nnz,
        max_row_weight,
        contracted_lp_cols,
        col_remap,
    })
}

/// Solve `M x = -alpha (mod r)` via iterative 2-core peeling + bounded-degree `d_cap` contraction
/// (`d_cap = 1` is pure Implicit 2-Core; `d_cap in {2, 3, 4}` contracts low-degree LP vertices!)
/// + Implicit Unmaterialized Scalar Sparse Wiedemann (`b = 1`, `S = M^T W M` + Berlekamp-Massey over `U256`).
pub fn solve_bounded_2core_wiedemann(
    relations: &[SparseRelation],
    num_protected_fb_cols: usize,
    d_cap: usize,
    mod_r: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<WiedemannSolution> {
    let contracted = peel_and_contract_system(relations, num_protected_fb_cols, d_cap, mod_r, ops)?;
    let m_rows = contracted.m_rows;
    let y_vec = contracted.y_vec;
    let n = contracted.n;
    let m = m_rows.len();
    let nnz = contracted.nnz;
    let max_row_weight = contracted.max_row_weight;
    let contracted_lp_cols = contracted.contracted_lp_cols;
    let limb_w = (mod_r.r.bits().div_ceil(64).max(1) as u64).pow(2);

    // Phase 4: Implicit Unmaterialized Sparse Wiedemann on S = M^T * diag(w) * M.
    for _attempt in 0..4 {
        let mut w_diag = Vec::with_capacity(m);
        for _ in 0..m {
            w_diag.push(rng.next_nonzero_mod_r(&mod_r.r));
        }
        let mut u_proj = Vec::with_capacity(n);
        for _ in 0..n {
            u_proj.push(rng.next_nonzero_mod_r(&mod_r.r));
        }

        let mut y_tilde = vec![U256::ZERO; n];
        for i in 0..m {
            if y_vec[i].is_zero() {
                continue;
            }
            let wy = mod_r.mul(w_diag[i], y_vec[i]);
            ops.charge_la_mul(1, limb_w);
            for &(c, val) in &m_rows[i] {
                y_tilde[c] = mod_r.add(y_tilde[c], mod_r.mul(val, wy));
                ops.charge_la_mul(1, limb_w);
                ops.charge_la_add(1, limb_w);
            }
        }
        if y_tilde.iter().all(U256::is_zero) {
            continue;
        }

        let krylov_len = 2 * n;
        let mut seq = Vec::with_capacity(krylov_len);
        let mut cur = y_tilde.clone();
        let mut spmv_passes = 0usize;
        for step in 0..krylov_len {
            seq.push(dot_mod(&u_proj, &cur, mod_r, ops, limb_w));
            if step + 1 < krylov_len {
                cur = apply_sym_op(&m_rows, &w_diag, &cur, n, mod_r, ops, limb_w);
                spmv_passes += 1;
            }
        }

        let gamma = berlekamp_massey(&seq, mod_r, ops, limb_w);
        let deg_l = gamma.len().saturating_sub(1);
        if deg_l == 0 || deg_l > n {
            continue;
        }
        let gamma_l = gamma[deg_l];
        if gamma_l.is_zero() {
            continue;
        }
        let Some(inv_gamma_l) = mod_r.inv(gamma_l) else {
            continue;
        };
        ops.charge_la_inv(1, limb_w);
        let neg_inv = mod_r.neg(inv_gamma_l);

        let mut acc = vec![U256::ZERO; n];
        for &gj in gamma.iter().take(deg_l) {
            if !acc.iter().all(U256::is_zero) {
                acc = apply_sym_op(&m_rows, &w_diag, &acc, n, mod_r, ops, limb_w);
                spmv_passes += 1;
            }
            if !gj.is_zero() {
                for c in 0..n {
                    if !y_tilde[c].is_zero() {
                        acc[c] = mod_r.add(acc[c], mod_r.mul(gj, y_tilde[c]));
                        ops.charge_la_mul(1, limb_w);
                        ops.charge_la_add(1, limb_w);
                    }
                }
            }
        }
        let mut x_sol = vec![U256::ZERO; n];
        for c in 0..n {
            if !acc[c].is_zero() {
                x_sol[c] = mod_r.mul(neg_inv, acc[c]);
                ops.charge_la_mul(1, limb_w);
            }
        }

        // Verify M * x_sol == y_vec (mod r) on every row!
        let mut all_ok = true;
        for i in 0..m {
            let mut lhs = U256::ZERO;
            for &(c, val) in &m_rows[i] {
                if !x_sol[c].is_zero() {
                    lhs = mod_r.add(lhs, mod_r.mul(val, x_sol[c]));
                    ops.charge_la_mul(1, limb_w);
                    ops.charge_la_add(1, limb_w);
                }
            }
            if lhs != y_vec[i] {
                all_ok = false;
                break;
            }
        }
        if all_ok {
            return Some(WiedemannSolution {
                d_hat: x_sol[0],
                active_rows: m,
                active_cols: n,
                active_nnz: nnz,
                max_row_weight,
                minpoly_deg: deg_l,
                d_cap_used: d_cap,
                contracted_lp_cols,
                seq_spmv_passes: spmv_passes,
            });
        }
    }
    None
}

fn peel_degree1(
    rows: &[BTreeMap<usize, U256>],
    active_row: &mut [bool],
    col_inc: &[Vec<usize>],
    col_deg: &mut [usize],
    ops: &mut OpCounter,
) {
    let mut peel_q = VecDeque::new();
    for (c, &deg) in col_deg.iter().enumerate().skip(1) {
        if deg == 1 {
            peel_q.push_back(c);
        }
    }
    while let Some(c) = peel_q.pop_front() {
        if c == 0 || col_deg[c] != 1 {
            continue;
        }
        let Some(&r_kill) = col_inc[c]
            .iter()
            .find(|&&ri| active_row[ri] && rows[ri].contains_key(&c))
        else {
            col_deg[c] = 0;
            continue;
        };
        active_row[r_kill] = false;
        for &c_other in rows[r_kill].keys() {
            col_deg[c_other] = col_deg[c_other].saturating_sub(1);
            if c_other >= 1 && col_deg[c_other] == 1 {
                peel_q.push_back(c_other);
            }
        }
        ops.charge_la_add(rows[r_kill].len() as u64, 1);
    }
}

fn dot_mod(a: &[U256], b: &[U256], mod_r: &ModR, ops: &mut OpCounter, limb_w: u64) -> U256 {
    let mut acc = U256::ZERO;
    for (x, y) in a.iter().zip(b.iter()) {
        if !x.is_zero() && !y.is_zero() {
            acc = mod_r.add(acc, mod_r.mul(*x, *y));
            ops.charge_la_mul(1, limb_w);
            ops.charge_la_add(1, limb_w);
        }
    }
    acc
}

fn apply_sym_op(
    m_rows: &[Vec<(usize, U256)>],
    w_diag: &[U256],
    v: &[U256],
    n: usize,
    mod_r: &ModR,
    ops: &mut OpCounter,
    limb_w: u64,
) -> Vec<U256> {
    let mut out = vec![U256::ZERO; n];
    for (i, row) in m_rows.iter().enumerate() {
        let mut mv = U256::ZERO;
        for &(c, val) in row {
            if !v[c].is_zero() {
                mv = mod_r.add(mv, mod_r.mul(val, v[c]));
                ops.charge_la_mul(1, limb_w);
                ops.charge_la_add(1, limb_w);
            }
        }
        if mv.is_zero() {
            continue;
        }
        let w_mv = mod_r.mul(w_diag[i], mv);
        ops.charge_la_mul(1, limb_w);
        for &(c, val) in row {
            out[c] = mod_r.add(out[c], mod_r.mul(val, w_mv));
            ops.charge_la_mul(1, limb_w);
            ops.charge_la_add(1, limb_w);
        }
    }
    out
}

pub fn berlekamp_massey(seq: &[U256], mod_r: &ModR, ops: &mut OpCounter, limb_w: u64) -> Vec<U256> {
    let mut c_poly = vec![U256::ONE];
    let mut b_poly = vec![U256::ONE];
    let mut l_deg = 0usize;
    let mut m_shift = 1usize;
    let mut b_disc = U256::ONE;

    for n_idx in 0..seq.len() {
        let mut d = seq[n_idx];
        for i in 1..=l_deg {
            if !c_poly[i].is_zero() && !seq[n_idx - i].is_zero() {
                d = mod_r.add(d, mod_r.mul(c_poly[i], seq[n_idx - i]));
                ops.charge_la_mul(1, limb_w);
                ops.charge_la_add(1, limb_w);
            }
        }
        if d.is_zero() {
            m_shift += 1;
            continue;
        }
        let t_copy = c_poly.clone();
        let Some(inv_b) = mod_r.inv(b_disc) else {
            break;
        };
        ops.charge_la_inv(1, limb_w);
        let coef = mod_r.mul(d, inv_b);
        ops.charge_la_mul(1, limb_w);

        let needed_len = b_poly.len() + m_shift;
        if c_poly.len() < needed_len {
            c_poly.resize(needed_len, U256::ZERO);
        }
        for (i, &bv) in b_poly.iter().enumerate() {
            if !bv.is_zero() {
                c_poly[i + m_shift] = mod_r.sub(c_poly[i + m_shift], mod_r.mul(coef, bv));
                ops.charge_la_mul(1, limb_w);
                ops.charge_la_add(1, limb_w);
            }
        }
        if 2 * l_deg <= n_idx {
            l_deg = n_idx + 1 - l_deg;
            b_poly = t_copy;
            b_disc = d;
            m_shift = 1;
        } else {
            m_shift += 1;
        }
    }
    c_poly.truncate(l_deg + 1);
    c_poly
}

// -----------------------------------------------------------------------------
// R2-L4 Part 2: Multi-Prime CRT Sparse-Wiedemann Exact Lattice Determinant (Order-Free HECDLP)
// -----------------------------------------------------------------------------

/// Deterministic 61-bit primes descending from `2^61 - 1`, verified by 12-base Miller-Rabin.
pub fn crt_primes_61(count: usize) -> Vec<u64> {
    let mut out = Vec::with_capacity(count);
    let mut cand = (1u64 << 61) - 1;
    while out.len() < count {
        if is_prime_u256(U256::from_u64(cand)) {
            out.push(cand);
        }
        cand -= 2;
    }
    out
}

/// Compute `det(A) mod q` for a sparse `n x n` matrix `A` using Sparse Wiedemann (Wiedemann 1986):
/// multiply `A` by a random diagonal preconditioner `D` so `D * A` has cyclic minimal polynomial of
/// degree `n`, extract its constant term `gamma_n = (-1)^n det(D * A) mod q`, and divide out `prod D_i`!
pub fn det_sparse_wiedemann_mod_q(
    rows: &[Vec<(usize, i64)>],
    n: usize,
    q: u64,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<u64> {
    assert_eq!(rows.len(), n);
    let mod_q = ModR::new(U256::from_u64(q));
    let mut rows_q: Vec<Vec<(usize, U256)>> = Vec::with_capacity(n);
    for r in rows {
        let rq: Vec<(usize, U256)> = r
            .iter()
            .filter_map(|&(c, v)| {
                let mv = mod_q.from_i64(v);
                if mv.is_zero() {
                    None
                } else {
                    Some((c, mv))
                }
            })
            .collect();
        rows_q.push(rq);
    }

    for _attempt in 0..3 {
        let mut d_diag = Vec::with_capacity(n);
        let mut prod_d = U256::ONE;
        for _ in 0..n {
            let di = U256::from_u64(1 + rng.next_bounded(q - 1));
            prod_d = mod_q.mul(prod_d, di);
            ops.charge_la_mul(1, 1);
            d_diag.push(di);
        }
        let mut u_vec = Vec::with_capacity(n);
        let mut v_cur = Vec::with_capacity(n);
        for _ in 0..n {
            u_vec.push(U256::from_u64(1 + rng.next_bounded(q - 1)));
            v_cur.push(U256::from_u64(1 + rng.next_bounded(q - 1)));
        }

        let mut seq = Vec::with_capacity(2 * n);
        for step in 0..(2 * n) {
            seq.push(dot_mod(&u_vec, &v_cur, &mod_q, ops, 1));
            if step + 1 < 2 * n {
                let mut next = vec![U256::ZERO; n];
                for i in 0..n {
                    let mut s = U256::ZERO;
                    for &(c, val) in &rows_q[i] {
                        if !v_cur[c].is_zero() {
                            s = mod_q.add(s, mod_q.mul(val, v_cur[c]));
                            ops.charge_la_mul(1, 1);
                            ops.charge_la_add(1, 1);
                        }
                    }
                    next[i] = mod_q.mul(d_diag[i], s);
                    ops.charge_la_mul(1, 1);
                }
                v_cur = next;
            }
        }

        let gamma = berlekamp_massey(&seq, &mod_q, ops, 1);
        if gamma.len() != n + 1 {
            continue;
        }
        let mut det_da = gamma[n];
        if (n & 1) == 1 {
            det_da = mod_q.neg(det_da);
        }
        let inv_prod_d = mod_q.inv(prod_d)?;
        ops.charge_la_inv(1, 1);
        let det_a = mod_q.mul(det_da, inv_prod_d);
        ops.charge_la_mul(1, 1);
        return Some(det_a.0[0]);
    }
    None
}

/// Exact integer `|det(A)|` via Multi-Prime CRT + Sparse Wiedemann over 61-bit primes
/// exceeding `2 * Hadamard(A)`.
pub fn exact_abs_det_crt_wiedemann(
    rows: &[Vec<(usize, i64)>],
    n: usize,
    seed: u64,
    ops: &mut OpCounter,
) -> Option<BigUint> {
    // Compute exact log2 Hadamard bound = sum_i log2(||row_i||_2).
    let mut log2_hadamard = 1.0f64;
    for r in rows {
        let norm_sq: f64 = r.iter().map(|&(_, v)| (v as f64) * (v as f64)).sum();
        if norm_sq <= 0.0 {
            return Some(BigUint::zero());
        }
        log2_hadamard += 0.5 * norm_sq.log2();
    }
    let n_primes = (((log2_hadamard + 2.0) / 60.5).ceil() as usize).max(1);
    let primes = crt_primes_61(n_primes);

    let mut residues = Vec::with_capacity(n_primes);
    let mut rng = Rng64::new(seed ^ 0xC470_0009);
    for q in primes {
        let det_q = det_sparse_wiedemann_mod_q(rows, n, q, &mut rng, ops)?;
        residues.push((det_q, q));
    }
    Some(BigUint::crt_signed_abs(&residues))
}

/// Select `n` linearly independent rows from an overdetermined `m x n` integer matrix (`m >= n`)
/// by finding pivot rows modulo a 61-bit prime `q_sel`, then return `k_sets` distinct nonsingular
/// square `n x n` submatrices for CRT determinant gcd!
pub fn extract_nonsingular_square_submatrices(
    rows: &[Vec<(usize, i64)>],
    n: usize,
    k_sets: usize,
    seed: u64,
    ops: &mut OpCounter,
) -> Vec<Vec<Vec<(usize, i64)>>> {
    if rows.len() < n || n == 0 {
        return Vec::new();
    }
    let q = (1u64 << 61) - 1;
    let mod_q = ModR::new(U256::from_u64(q));
    let mut rng = Rng64::new(seed ^ 0x50B0_0009);
    let mut submatrices = Vec::new();

    for trial in 0..(k_sets * 3) {
        if submatrices.len() >= k_sets {
            break;
        }
        let mut perm: Vec<usize> = (0..rows.len()).collect();
        if trial > 0 {
            for i in (1..perm.len()).rev() {
                let j = (rng.next_u64() as usize) % (i + 1);
                perm.swap(i, j);
            }
        }
        // Incremental sparse Gaussian basis selection mod q (tracks independent row indices).
        let mut basis: Vec<Option<BTreeMap<usize, U256>>> = vec![None; n];
        let mut chosen_idx = Vec::with_capacity(n);
        for &ri in &perm {
            let mut cur: BTreeMap<usize, U256> = BTreeMap::new();
            for &(c, v) in &rows[ri] {
                let mv = mod_q.from_i64(v);
                if !mv.is_zero() {
                    cur.insert(c, mv);
                }
            }
            while let Some((&piv_c, &piv_v)) = cur.iter().next() {
                if let Some(ref b_row) = basis[piv_c] {
                    for (&bc, &bv) in b_row {
                        let sub = mod_q.mul(piv_v, bv);
                        ops.charge_la_mul(1, 1);
                        let nv = mod_q.sub(cur.get(&bc).copied().unwrap_or(U256::ZERO), sub);
                        if nv.is_zero() {
                            cur.remove(&bc);
                        } else {
                            cur.insert(bc, nv);
                        }
                    }
                } else {
                    let inv = mod_q.inv(piv_v).unwrap();
                    ops.charge_la_inv(1, 1);
                    for val in cur.values_mut() {
                        *val = mod_q.mul(*val, inv);
                        ops.charge_la_mul(1, 1);
                    }
                    basis[piv_c] = Some(cur);
                    chosen_idx.push(ri);
                    break;
                }
            }
            if chosen_idx.len() == n {
                break;
            }
        }
        if chosen_idx.len() == n {
            submatrices.push(chosen_idx.into_iter().map(|i| rows[i].clone()).collect());
        }
    }
    submatrices
}

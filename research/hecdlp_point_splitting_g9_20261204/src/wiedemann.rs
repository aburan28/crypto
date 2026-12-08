//! Lead G9-L4 Linear Algebra:
//! - Iterative 2-core pruning + connected-component filtering on `[A_FB | B_LP]`.
//! - Implicit 2-Core Unmaterialized Sparse Wiedemann (`S = M^T W M`, Krylov sequence +
//!   exact `U256` Berlekamp-Massey minimal polynomial over `F_r`, `O(n)` workspace, zero fill-in).
//! - Spanning-Tree Materialized `2LP-Tree` elimination comparator (`nnz` and `LA FPM` fill audit).

use std::collections::{BTreeMap, HashMap, VecDeque};

use crate::field::OpCounter;
use crate::u256::{ModR, Rng64, U256};

/// One collected relation over `Z/rZ`:
/// `alpha * log(D_1) + beta * log(D_2) + sum_{(col, c)} c * log(V_col) == 0 (mod r)`.
/// Here `col` indexes unified generator/FB/LP columns (`0..num_vars`).
#[derive(Clone, Debug)]
pub struct SparseRelation {
    pub alpha: U256,
    pub beta: U256,
    pub terms: Vec<(usize, U256)>,
}

#[derive(Clone, Debug)]
pub struct WiedemannSolution {
    pub d_hat: U256,
    pub active_rows: usize,
    pub active_cols: usize,
    pub active_nnz: usize,
    pub minpoly_deg: usize,
}

#[derive(Clone, Debug)]
pub struct TreeVsImplicitAudit {
    pub implicit_rows: usize,
    pub implicit_cols: usize,
    pub implicit_nnz: usize,
    pub implicit_la_fpm: u64,
    pub tree_rows: usize,
    pub tree_cols: usize,
    pub tree_nnz: usize,
    pub tree_la_fpm: u64,
    pub d_hat_match: bool,
}

/// Prune dangling degree-1 non-target variables (`2`-core reduction) and restrict to the
/// bipartite connected component of `col 0` (`log(D_2)`), then solve `M x = -alpha (mod r)`
/// via Implicit Unmaterialized Sparse Wiedemann (`S = M^T W M` + Berlekamp-Massey).
pub fn solve_implicit_2core_wiedemann(
    relations: &[SparseRelation],
    mod_r: &ModR,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<WiedemannSolution> {
    if relations.is_empty() {
        return None;
    }
    let limb_w = (mod_r.r.bits().div_ceil(64).max(1) as u64).pow(2);

    // Build unified rows where column 0 = log(D_2), and original `col` becomes `col + 1`.
    // Equation i: beta_i * x[0] + sum c_{i,j} * x[j + 1] == -alpha_i (mod r).
    let mut rows: Vec<Vec<(usize, U256)>> = Vec::with_capacity(relations.len());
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
        let row_vec: Vec<(usize, U256)> = map.into_iter().filter(|&(_, v)| !v.is_zero()).collect();
        if !row_vec.is_empty() {
            rows.push(row_vec);
            rhs.push(mod_r.neg(mod_r.reduce(rel.alpha)));
        }
    }

    let num_cols_raw = max_col + 1;
    let mut active_row = vec![true; rows.len()];
    let mut col_inc: Vec<Vec<usize>> = vec![Vec::new(); num_cols_raw];
    let mut col_deg = vec![0usize; num_cols_raw];
    for (r_idx, r_vec) in rows.iter().enumerate() {
        for &(c, _) in r_vec {
            col_inc[c].push(r_idx);
            col_deg[c] += 1;
        }
    }
    if col_deg[0] == 0 {
        return None;
    }

    // Step 1: Iterative 2-core peeling of all non-target variables (`c >= 1`) with degree == 1.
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
        let Some(&r_kill) = col_inc[c].iter().find(|&&ri| active_row[ri]) else {
            col_deg[c] = 0;
            continue;
        };
        // Never kill the sole remaining row touching target column 0 if col_deg[0] == 1; wait:
        // if col `c >= 1` has degree 1 in that row, then that row CANNOT determine col 0 anyway
        // because `c` is an unconstrained free variable! So killing `r_kill` is 100% exact!
        active_row[r_kill] = false;
        for &(c_other, _) in &rows[r_kill] {
            col_deg[c_other] = col_deg[c_other].saturating_sub(1);
            if c_other >= 1 && col_deg[c_other] == 1 {
                peel_q.push_back(c_other);
            }
        }
        ops.charge_la_add(rows[r_kill].len() as u64, 1);
    }

    if col_deg[0] == 0 {
        return None;
    }

    // Step 2: Restrict to the bipartite connected component containing column 0 (`log(D_2)`).
    let mut vis_col = vec![false; num_cols_raw];
    let mut vis_row = vec![false; rows.len()];
    let mut bfs = VecDeque::new();
    vis_col[0] = true;
    bfs.push_back(0usize);
    while let Some(c) = bfs.pop_front() {
        for &ri in &col_inc[c] {
            if active_row[ri] && !vis_row[ri] {
                vis_row[ri] = true;
                for &(c2, _) in &rows[ri] {
                    if !vis_col[c2] {
                        vis_col[c2] = true;
                        bfs.push_back(c2);
                    }
                }
            }
        }
    }

    // Compact active columns (`col 0` stays at compact index `0`!).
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
    for (ri, r_vec) in rows.iter().enumerate() {
        if !vis_row[ri] {
            continue;
        }
        let mapped: Vec<(usize, U256)> = r_vec.iter().map(|&(c, v)| (col_remap[&c], v)).collect();
        nnz += mapped.len();
        m_rows.push(mapped);
        y_vec.push(rhs[ri]);
    }
    let m = m_rows.len();
    if m < n || y_vec.iter().all(U256::is_zero) {
        return None;
    }

    // Step 3: Implicit Unmaterialized Sparse Wiedemann on S = M^T * diag(w) * M, S * x = M^T * diag(w) * y.
    for _attempt in 0..4 {
        let mut w_diag = Vec::with_capacity(m);
        for _ in 0..m {
            w_diag.push(rng.next_nonzero_mod_r(&mod_r.r));
        }
        let mut u_proj = Vec::with_capacity(n);
        for _ in 0..n {
            u_proj.push(rng.next_nonzero_mod_r(&mod_r.r));
        }

        // y_tilde = M^T * (w_diag .* y_vec)
        let mut y_tilde = vec![U256::ZERO; n];
        for i in 0..m {
            if y_vec[i].is_zero() {
                continue;
            }
            let wy = mod_r.mul(w_diag[i], y_vec[i]);
            ops.charge_la_mul(1, limb_w);
            for &(c, val) in &m_rows[i] {
                let prod = mod_r.mul(val, wy);
                y_tilde[c] = mod_r.add(y_tilde[c], prod);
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
        for step in 0..krylov_len {
            let dot = dot_mod(&u_proj, &cur, mod_r, ops, limb_w);
            seq.push(dot);
            if step + 1 < krylov_len {
                cur = apply_sym_op(&m_rows, &w_diag, &cur, n, mod_r, ops, limb_w);
            }
        }

        let gamma = berlekamp_massey(&seq, mod_r, ops, limb_w);
        let deg_l = gamma.len().saturating_sub(1);
        if deg_l == 0 || deg_l > n {
            continue;
        }
        let gamma_l = gamma[deg_l];
        if gamma_l.is_zero() {
            // S had a non-trivial nullspace on the Krylov vector (system underdetermined or unlucky W).
            continue;
        }
        let Some(inv_gamma_l) = mod_r.inv(gamma_l) else {
            continue;
        };
        ops.charge_la_inv(1, limb_w);
        let neg_inv = mod_r.neg(inv_gamma_l);

        // Reconstruct x = -gamma_L^{-1} * sum_{j=0}^{L-1} gamma_j * S^{L - 1 - j}(y_tilde)
        // using Horner evaluation P*(S)(y_tilde) where Q(T) = gamma_0 T^{L-1} + gamma_1 T^{L-2} + ... + gamma_{L-1}:
        // Q(S)(y_tilde) computed by iterating acc = S(acc) + gamma_j * y_tilde for j = 0..L-1!
        let mut acc = vec![U256::ZERO; n];
        for &gj in gamma.iter().take(deg_l) {
            if !acc.iter().all(U256::is_zero) {
                acc = apply_sym_op(&m_rows, &w_diag, &acc, n, mod_r, ops, limb_w);
            }
            if !gj.is_zero() {
                for c in 0..n {
                    if !y_tilde[c].is_zero() {
                        let term = mod_r.mul(gj, y_tilde[c]);
                        acc[c] = mod_r.add(acc[c], term);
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

        // Verify M * x_sol == y_vec (mod r) on ALL active rows!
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
                minpoly_deg: deg_l,
            });
        }
    }

    None
}

fn dot_mod(a: &[U256], b: &[U256], mod_r: &ModR, ops: &mut OpCounter, limb_w: u64) -> U256 {
    let mut acc = U256::ZERO;
    for (x, y) in a.iter().zip(b.iter()) {
        if !x.is_zero() && !y.is_zero() {
            let p = mod_r.mul(*x, *y);
            acc = mod_r.add(acc, p);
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
                let p = mod_r.mul(val, v[c]);
                mv = mod_r.add(mv, p);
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
            let p = mod_r.mul(val, w_mv);
            out[c] = mod_r.add(out[c], p);
            ops.charge_la_mul(1, limb_w);
            ops.charge_la_add(1, limb_w);
        }
    }
    out
}

/// Exact Berlekamp-Massey over `F_r` (`ModR`), returning connection polynomial
/// `gamma = [1, gamma_1, ..., gamma_L]` such that `sum_{j=0}^L gamma_j * s[k - j] == 0 (mod r)` for all `k >= L`.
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
                let p = mod_r.mul(c_poly[i], seq[n_idx - i]);
                d = mod_r.add(d, p);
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
                let sub = mod_r.mul(coef, bv);
                c_poly[i + m_shift] = mod_r.sub(c_poly[i + m_shift], sub);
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

/// Compare Spanning-Tree Materialized LP Elimination (`2LP-Tree`, which substitutes path sums and suffers
/// path-length fill-in) against Implicit 2-Core Unmaterialized Sparse Wiedemann on the exact same relation set!
pub fn compare_tree_vs_implicit_2core(
    relations: &[SparseRelation],
    num_dense_fb_cols: usize,
    mod_r: &ModR,
    seed: u64,
) -> Option<TreeVsImplicitAudit> {
    let mut ops_imp = OpCounter::default();
    let mut rng_imp = Rng64::new(seed);
    let imp = solve_implicit_2core_wiedemann(relations, mod_r, &mut rng_imp, &mut ops_imp)?;

    // Spanning-tree / Gaussian LP elimination (`col >= num_dense_fb_cols` are LP vertices):
    // Eliminate LP columns one by one by pivoting on the first available LP row (spanning-tree / SGE path materialization),
    // recording the fill-inflated FB matrix nnz before running Wiedemann on the reduced FB system!
    let limb_w = (mod_r.r.bits().div_ceil(64).max(1) as u64).pow(2);
    let mut ops_tree = OpCounter::default();
    let mut work_rows: Vec<(U256, U256, BTreeMap<usize, U256>)> =
        Vec::with_capacity(relations.len());
    let mut lp_cols = std::collections::BTreeSet::new();
    for rel in relations {
        let mut mp = BTreeMap::new();
        for &(c, v) in &rel.terms {
            if !v.is_zero() {
                let e = mp.entry(c).or_insert(U256::ZERO);
                *e = mod_r.add(*e, mod_r.reduce(v));
                if c >= num_dense_fb_cols {
                    lp_cols.insert(c);
                }
            }
        }
        mp.retain(|_, v| !v.is_zero());
        work_rows.push((mod_r.reduce(rel.alpha), mod_r.reduce(rel.beta), mp));
    }

    let mut used_pivot = vec![false; work_rows.len()];
    for lp_c in lp_cols {
        let mut pivot_idx = None;
        let mut best_len = usize::MAX;
        for (ri, (_, _, mp)) in work_rows.iter().enumerate() {
            if !used_pivot[ri] && mp.contains_key(&lp_c) && mp.len() < best_len {
                best_len = mp.len();
                pivot_idx = Some(ri);
            }
        }
        let Some(piv) = pivot_idx else {
            continue;
        };
        used_pivot[piv] = true;
        let piv_val = work_rows[piv].2[&lp_c];
        let Some(inv_piv) = mod_r.inv(piv_val) else {
            continue;
        };
        ops_tree.charge_la_inv(1, limb_w);
        let piv_alpha = work_rows[piv].0;
        let piv_beta = work_rows[piv].1;
        let piv_map = work_rows[piv].2.clone();

        for (ri, row_tuple) in work_rows.iter_mut().enumerate() {
            if used_pivot[ri] {
                continue;
            }
            let Some(&cur_v) = row_tuple.2.get(&lp_c) else {
                continue;
            };
            let factor = mod_r.mul(cur_v, inv_piv);
            ops_tree.charge_la_mul(1, limb_w);
            row_tuple.0 = mod_r.sub(row_tuple.0, mod_r.mul(factor, piv_alpha));
            row_tuple.1 = mod_r.sub(row_tuple.1, mod_r.mul(factor, piv_beta));
            ops_tree.charge_la_mul(2, limb_w);
            ops_tree.charge_la_add(2, limb_w);
            for (&k_col, &p_v) in &piv_map {
                let sub_v = mod_r.mul(factor, p_v);
                let e = row_tuple.2.entry(k_col).or_insert(U256::ZERO);
                *e = mod_r.sub(*e, sub_v);
                ops_tree.charge_la_mul(1, limb_w);
                ops_tree.charge_la_add(1, limb_w);
            }
            row_tuple.2.remove(&lp_c);
            row_tuple.2.retain(|_, v| !v.is_zero());
        }
    }

    let mut materialized_rels = Vec::new();
    let mut tree_nnz = 0usize;
    for (ri, (al, be, mp)) in work_rows.into_iter().enumerate() {
        if used_pivot[ri] {
            continue;
        }
        if mp.keys().any(|&c| c >= num_dense_fb_cols) {
            continue;
        }
        let terms: Vec<(usize, U256)> = mp.into_iter().collect();
        if terms.is_empty() && al.is_zero() && be.is_zero() {
            continue;
        }
        tree_nnz += terms.len() + usize::from(!be.is_zero());
        materialized_rels.push(SparseRelation {
            alpha: al,
            beta: be,
            terms,
        });
    }

    let mut rng_tree = Rng64::new(seed ^ 0xA5A5_5A5A);
    let tree_sol =
        solve_implicit_2core_wiedemann(&materialized_rels, mod_r, &mut rng_tree, &mut ops_tree)?;

    Some(TreeVsImplicitAudit {
        implicit_rows: imp.active_rows,
        implicit_cols: imp.active_cols,
        implicit_nnz: imp.active_nnz,
        implicit_la_fpm: ops_imp.fpm(),
        tree_rows: materialized_rels.len(),
        tree_cols: tree_sol.active_cols,
        tree_nnz,
        tree_la_fpm: ops_tree.fpm(),
        d_hat_match: imp.d_hat == tree_sol.d_hat,
    })
}

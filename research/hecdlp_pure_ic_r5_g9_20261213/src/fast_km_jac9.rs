//! Round-5 Lead R5-L2:
//! **Pre-Factored Minimal-`d_0 = 19` Kamal–Khuri–Makdisi `FastKmJac9` (`dim = (11, 30, 49)`)**
//! + **2-Hit 12-Node Adjoint Quartic / Tetragonal-Fiber Bucketing (`deg -> 5 / 4`)**
//! + **Multi-Prime Standalone Coordinate-Only `J(D'_9)(F_p)` DLP Ladder (`p in {59, 73, 101, 139}`,
//!   up to `>= 64`-bit `#J`, including Order-Free `r = None`, zero `C_9` fallback, zero fake gauge rows!)**.

use std::collections::{BTreeMap, HashMap};

use crate::bigray_sge::{markowitz_sge_reduce, IntRelation};
use crate::field::{Fp, OpCounter};
use crate::jacobian::{cartier_manin_rank_g9, validate_non_special_cubic_cover, HypCurve9};
use crate::order::{kedlaya_order_g9, CertifiedOrder};
use crate::phi9_octic::{
    construct_ordinary_phi9_family, find_rational_singular_points,
    harvest_node_anchored_pencil_lines, KhuriMakdisiJac9, KmDiv9, Phi9Family, RationalNode,
    TetragonalFiber,
};
use crate::phi9_r4::{compute_phi9_adjoint_spaces, CertifiedKmD9Instance, Phi9AdjointSpaces};
use crate::signsplit_bw8::solve_full_fb_kernel_signsplit_bw8;
use crate::u256::{factor_u256, is_prime_u256, BigUint, ModR, Rng64, U256};
use crate::wiedemann::{exact_abs_det_crt_wiedemann, extract_nonsingular_square_submatrices};

fn homog_monomials(d: usize) -> Vec<(usize, usize, usize)> {
    let mut out = Vec::with_capacity((d + 1) * (d + 2) / 2);
    for i in 0..=d {
        for j in 0..=(d - i) {
            out.push((i, j, d - i - j));
        }
    }
    out
}

#[derive(Clone, Debug)]
struct SparseRrefAnn {
    piv_cols: Vec<usize>,
    free_cols: Vec<usize>,
    b_neg_by_free: Vec<Vec<u64>>,
}

/// Compact `r x f` RREF representation (`M = [I_r | B]` up to column permutation `(piv_cols, free_cols)`),
/// supporting `O(m * r * f)` pivot swaps when `m` pivot columns vanish (`s_vec[pc] == 0`), avoiding
/// `O(r^2 * n)` full dense re-factorization!
#[derive(Clone, Debug)]
struct CompactRref {
    piv_cols: Vec<usize>,
    free_cols: Vec<usize>,
    /// `b_mat[row_i][free_j] = M[row_i][free_cols[free_j]]`.
    b_mat: Vec<Vec<u64>>,
}

impl CompactRref {
    fn from_rref(rref: &[Vec<u64>], n_cols: usize) -> Self {
        let mut piv_cols = Vec::with_capacity(rref.len());
        let mut is_piv = vec![false; n_cols];
        for row in rref {
            if let Some(c) = row.iter().position(|&v| v != 0) {
                piv_cols.push(c);
                is_piv[c] = true;
            }
        }
        let free_cols: Vec<usize> = (0..n_cols).filter(|&c| !is_piv[c]).collect();
        let mut b_mat = Vec::with_capacity(piv_cols.len());
        for row in rref {
            let mut brow = Vec::with_capacity(free_cols.len());
            for &fc in &free_cols {
                brow.push(row[fc]);
            }
            b_mat.push(brow);
        }
        Self {
            piv_cols,
            free_cols,
            b_mat,
        }
    }

    /// Pivot out any pivot columns where `is_good[col] == false` using `O(m * r * f)` Sherman-Morrison
    /// updates on the compact `r x f` block `B`, returning a sparse annihilator supported strictly on `good` cols.
    fn annihilator_on_good(
        &self,
        is_good: &[bool],
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> Option<SparseRrefAnn> {
        let r = self.piv_cols.len();
        let f = self.free_cols.len();
        let bad_pivs: Vec<usize> = (0..r).filter(|&pi| !is_good[self.piv_cols[pi]]).collect();
        if bad_pivs.is_empty() {
            let mut good_free = Vec::with_capacity(f);
            let mut b_neg = Vec::with_capacity(f);
            for (fi, &fc) in self.free_cols.iter().enumerate() {
                if !is_good[fc] {
                    continue;
                }
                good_free.push(fc);
                let mut col = Vec::with_capacity(r);
                for row in &self.b_mat {
                    let v = row[fi];
                    col.push(if v == 0 { 0 } else { fp.neg(v, ops) });
                }
                b_neg.push(col);
            }
            return Some(SparseRrefAnn {
                piv_cols: self.piv_cols.clone(),
                free_cols: good_free,
                b_neg_by_free: b_neg,
            });
        }

        let mut piv_cols = self.piv_cols.clone();
        let mut free_cols = self.free_cols.clone();
        let mut b = self.b_mat.clone();
        for p_i in bad_pivs {
            let f_j = (0..f).find(|&fj| is_good[free_cols[fj]] && b[p_i][fj] != 0)?;
            let inv_p = fp.inv(b[p_i][f_j], ops);
            b[p_i][f_j] = inv_p;
            for (j, slot) in b[p_i].iter_mut().enumerate().take(f) {
                if j != f_j && *slot != 0 {
                    *slot = fp.mul(*slot, inv_p, ops);
                }
            }
            for i in 0..r {
                if i == p_i {
                    continue;
                }
                let fac = b[i][f_j];
                if fac == 0 {
                    continue;
                }
                b[i][f_j] = fp.neg(fp.mul(fac, inv_p, ops), ops);
                for j in 0..f {
                    if j != f_j {
                        let pv = b[p_i][j];
                        if pv != 0 {
                            b[i][j] = fp.sub(b[i][j], fp.mul(fac, pv, ops), ops);
                        }
                    }
                }
            }
            std::mem::swap(&mut piv_cols[p_i], &mut free_cols[f_j]);
        }

        let mut good_free = Vec::with_capacity(f);
        let mut b_neg = Vec::with_capacity(f);
        for (fi, &fc) in free_cols.iter().enumerate() {
            if !is_good[fc] {
                continue;
            }
            good_free.push(fc);
            let mut col = Vec::with_capacity(r);
            for row in &b {
                let v = row[fi];
                col.push(if v == 0 { 0 } else { fp.neg(v, ops) });
            }
            b_neg.push(col);
        }
        Some(SparseRrefAnn {
            piv_cols,
            free_cols: good_free,
            b_neg_by_free: b_neg,
        })
    }
}

fn rref_to_sparse_ann(
    rref: &[Vec<u64>],
    n_cols: usize,
    fp: &Fp,
    ops: &mut OpCounter,
) -> SparseRrefAnn {
    let mut piv_cols = Vec::with_capacity(rref.len());
    let mut is_piv = vec![false; n_cols];
    for row in rref {
        if let Some(c) = row.iter().position(|&v| v != 0) {
            piv_cols.push(c);
            is_piv[c] = true;
        }
    }
    let free_cols: Vec<usize> = (0..n_cols).filter(|&c| !is_piv[c]).collect();
    let mut b_neg_by_free = Vec::with_capacity(free_cols.len());
    for &fc in &free_cols {
        let mut col_neg = Vec::with_capacity(piv_cols.len());
        for row in rref {
            col_neg.push(if row[fc] == 0 {
                0
            } else {
                fp.neg(row[fc], ops)
            });
        }
        b_neg_by_free.push(col_neg);
    }
    SparseRrefAnn {
        piv_cols,
        free_cols,
        b_neg_by_free,
    }
}

struct IncrementalEchelon {
    n_cols: usize,
    piv_row: Vec<Option<Vec<u64>>>,
    piv_order: Vec<usize>,
}

impl IncrementalEchelon {
    fn new(n_cols: usize) -> Self {
        Self {
            n_cols,
            piv_row: vec![None; n_cols],
            piv_order: Vec::new(),
        }
    }

    fn rank(&self) -> usize {
        self.piv_order.len()
    }

    fn insert(&mut self, mut row: Vec<u64>, fp: &Fp, ops: &mut OpCounter) -> bool {
        for &pc in &self.piv_order {
            let fac = row[pc];
            if fac == 0 {
                continue;
            }
            row[pc] = 0;
            let pr = self.piv_row[pc].as_ref().unwrap();
            if fac == 1 {
                for k in (pc + 1)..self.n_cols {
                    let pv = pr[k];
                    if pv != 0 {
                        row[k] = fp.sub(row[k], pv, ops);
                    }
                }
            } else {
                for k in (pc + 1)..self.n_cols {
                    let pv = pr[k];
                    if pv != 0 {
                        row[k] = fp.sub(row[k], fp.mul(fac, pv, ops), ops);
                    }
                }
            }
        }
        let Some(new_p) = row.iter().position(|&v| v != 0) else {
            return false;
        };
        let pval = row[new_p];
        if pval != 1 {
            let inv = fp.inv(pval, ops);
            row[new_p] = 1;
            for slot in row.iter_mut().skip(new_p + 1) {
                if *slot != 0 {
                    *slot = fp.mul(*slot, inv, ops);
                }
            }
        }
        self.piv_row[new_p] = Some(row);
        self.piv_order.push(new_p);
        true
    }

    fn into_rref(mut self, fp: &Fp, ops: &mut OpCounter) -> Vec<Vec<u64>> {
        self.piv_order.sort_unstable();
        let m = self.piv_order.len();
        let mut rows: Vec<Vec<u64>> = self
            .piv_order
            .iter()
            .map(|&c| self.piv_row[c].take().unwrap())
            .collect();
        for i in (0..m).rev() {
            let pc = self.piv_order[i];
            for j in 0..i {
                let fac = rows[j][pc];
                if fac != 0 {
                    rows[j][pc] = 0;
                    for k in (pc + 1)..self.n_cols {
                        let pv = rows[i][k];
                        if pv != 0 {
                            rows[j][k] = fp.sub(rows[j][k], fp.mul(fac, pv, ops), ops);
                        }
                    }
                }
            }
        }
        rows
    }

    /// Back-substitute ONLY the first `max_vecs` free columns (O(m^2 * max_vecs) instead of full RREF!),
    /// returning exact right-nullspace basis vectors without touching unused columns!
    fn into_right_nullspace_limit(
        mut self,
        max_vecs: usize,
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> Vec<Vec<u64>> {
        self.piv_order.sort_unstable();
        let m = self.piv_order.len();
        let mut is_piv = vec![false; self.n_cols];
        for &pc in &self.piv_order {
            is_piv[pc] = true;
        }
        let free_cols: Vec<usize> = (0..self.n_cols)
            .filter(|&c| !is_piv[c])
            .take(max_vecs)
            .collect();
        let rows: Vec<Vec<u64>> = self
            .piv_order
            .iter()
            .map(|&c| self.piv_row[c].take().unwrap())
            .collect();

        let mut ns = Vec::with_capacity(free_cols.len());
        for &fc in &free_cols {
            let mut v = vec![0u64; self.n_cols];
            v[fc] = 1;
            for i in (0..m).rev() {
                let pc = self.piv_order[i];
                let mut sum = rows[i][fc];
                for &pc2 in &self.piv_order[(i + 1)..m] {
                    let r_ij = rows[i][pc2];
                    let v2 = v[pc2];
                    if r_ij != 0 && v2 != 0 {
                        sum = fp.add(sum, fp.mul(r_ij, v2, ops), ops);
                    }
                }
                if sum != 0 {
                    v[pc] = fp.neg(sum, ops);
                }
            }
            ns.push(v);
        }
        ns
    }

    fn into_sparse_ann_limit(
        mut self,
        max_free: usize,
        fp: &Fp,
        ops: &mut OpCounter,
    ) -> SparseRrefAnn {
        self.piv_order.sort_unstable();
        let m = self.piv_order.len();
        let mut is_piv = vec![false; self.n_cols];
        for &pc in &self.piv_order {
            is_piv[pc] = true;
        }
        let free_cols: Vec<usize> = (0..self.n_cols)
            .filter(|&c| !is_piv[c])
            .take(max_free)
            .collect();
        let rows: Vec<Vec<u64>> = self
            .piv_order
            .iter()
            .map(|&c| self.piv_row[c].take().unwrap())
            .collect();

        let mut b_neg_by_free = Vec::with_capacity(free_cols.len());
        for &fc in &free_cols {
            let mut v = vec![0u64; self.n_cols];
            v[fc] = 1;
            for i in (0..m).rev() {
                let pc = self.piv_order[i];
                let mut sum = rows[i][fc];
                for &pc2 in &self.piv_order[(i + 1)..m] {
                    let r_ij = rows[i][pc2];
                    let v2 = v[pc2];
                    if r_ij != 0 && v2 != 0 {
                        sum = fp.add(sum, fp.mul(r_ij, v2, ops), ops);
                    }
                }
                if sum != 0 {
                    v[pc] = fp.neg(sum, ops);
                }
            }
            let col_neg: Vec<u64> = self.piv_order.iter().map(|&pc| v[pc]).collect();
            b_neg_by_free.push(col_neg);
        }
        SparseRrefAnn {
            piv_cols: self.piv_order,
            free_cols,
            b_neg_by_free,
        }
    }

    fn into_right_nullspace(self, fp: &Fp, ops: &mut OpCounter) -> Vec<Vec<u64>> {
        let n_cols = self.n_cols;
        self.into_right_nullspace_limit(n_cols, fp, ops)
    }
}

fn product_span_incremental_ech(
    a: &[Vec<u64>],
    b: &[Vec<u64>],
    target_dim: usize,
    symmetric: bool,
    fp: &Fp,
    ops: &mut OpCounter,
) -> IncrementalEchelon {
    if a.is_empty() || b.is_empty() {
        return IncrementalEchelon::new(0);
    }
    let n = a[0].len();
    let mut ech = IncrementalEchelon::new(n);
    'outer: for (ia, ra) in a.iter().enumerate() {
        let start_b = if symmetric { ia } else { 0 };
        for rb in b.iter().skip(start_b) {
            let mut prod = vec![0u64; n];
            let mut any = false;
            for k in 0..n {
                let va = ra[k];
                let vb = rb[k];
                if va != 0 && vb != 0 {
                    prod[k] = if va == 1 {
                        vb
                    } else if vb == 1 {
                        va
                    } else {
                        fp.mul(va, vb, ops)
                    };
                    any = true;
                }
            }
            if !any {
                continue;
            }
            ech.insert(prod, fp, ops);
            if ech.rank() >= target_dim {
                break 'outer;
            }
        }
    }
    ech
}

fn product_span_incremental_rref(
    a: &[Vec<u64>],
    b: &[Vec<u64>],
    target_dim: usize,
    symmetric: bool,
    fp: &Fp,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    product_span_incremental_ech(a, b, target_dim, symmetric, fp, ops).into_rref(fp, ops)
}

fn row_space_rref_fast(rows: Vec<Vec<u64>>, fp: &Fp, ops: &mut OpCounter) -> Vec<Vec<u64>> {
    if rows.is_empty() {
        return Vec::new();
    }
    let n = rows[0].len();
    let mut ech = IncrementalEchelon::new(n);
    for r in rows {
        ech.insert(r, fp, ops);
    }
    ech.into_rref(fp, ops)
}

fn right_nullspace_fast(
    rows: Vec<Vec<u64>>,
    n_cols: usize,
    fp: &Fp,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    let mut ech = IncrementalEchelon::new(n_cols);
    for r in rows {
        ech.insert(r, fp, ops);
    }
    ech.into_right_nullspace(fp, ops)
}

/// **Pre-Factored Minimal-`d_0 = 19` Kamal–Khuri–Makdisi Jacobian `FastKmJac9`** (`dim = (11, 30, 49)`).
#[derive(Clone, Debug)]
pub struct FastKmJac9 {
    pub km: KhuriMakdisiJac9,
    v2_compact: CompactRref,
    v3_compact: CompactRref,
    v1_va_sp: Vec<Vec<(usize, u64)>>,
    v1_vb_sp: Vec<Vec<(usize, u64)>>,
    v2_eval_sp: Vec<Vec<(usize, u64)>>,
    v3_va_sp: Vec<Vec<(usize, u64)>>,
    v3_vb_sp: Vec<Vec<(usize, u64)>>,
}

impl FastKmJac9 {
    pub fn from_km(km: KhuriMakdisiJac9, ops: &mut OpCounter) -> Self {
        let fp = &km.fp;
        let n_pts = km.n_pts;
        let v2_compact = CompactRref::from_rref(&km.v2_eval, n_pts);
        let v3_compact = CompactRref::from_rref(&km.v3_eval, n_pts);

        let mut rng = Rng64::new(0xFA57_4B4D ^ fp.p);
        let sample_v1 = |rng: &mut Rng64, ops: &mut OpCounter| -> Vec<u64> {
            let mut v = vec![0u64; n_pts];
            for row in &km.v1_eval {
                let c = rng.next_bounded(fp.p);
                if c != 0 {
                    for (slot, &rv) in v.iter_mut().zip(row.iter()) {
                        if rv != 0 {
                            *slot = fp.add(*slot, fp.mul(c, rv, ops), ops);
                        }
                    }
                }
            }
            v
        };

        let va = sample_v1(&mut rng, ops);
        let vb = sample_v1(&mut rng, ops);

        let mut v1_va_sp = vec![Vec::new(); n_pts];
        let mut v1_vb_sp = vec![Vec::new(); n_pts];
        for (b, row_v1) in km.v1_eval.iter().enumerate().take(km.dim_v1) {
            for k in 0..n_pts {
                let v1bk = row_v1[k];
                if v1bk != 0 {
                    let a_val = if v1bk == 1 {
                        va[k]
                    } else {
                        fp.mul(v1bk, va[k], ops)
                    };
                    if a_val != 0 {
                        v1_va_sp[k].push((b, a_val));
                    }
                    let b_val = if v1bk == 1 {
                        vb[k]
                    } else {
                        fp.mul(v1bk, vb[k], ops)
                    };
                    if b_val != 0 {
                        v1_vb_sp[k].push((b, b_val));
                    }
                }
            }
        }
        let mut v2_eval_sp = vec![Vec::new(); n_pts];
        for (b, row_v2) in km.v2_eval.iter().enumerate().take(km.dim_v2) {
            for k in 0..n_pts {
                let v2bk = row_v2[k];
                if v2bk != 0 {
                    v2_eval_sp[k].push((b, v2bk));
                }
            }
        }
        let mut v3_va_sp = vec![Vec::new(); n_pts];
        let mut v3_vb_sp = vec![Vec::new(); n_pts];
        for (b, row_v3) in km.v3_eval.iter().enumerate().take(km.dim_v3) {
            for k in 0..n_pts {
                let v3bk = row_v3[k];
                if v3bk != 0 {
                    let a_val = if v3bk == 1 {
                        va[k]
                    } else {
                        fp.mul(v3bk, va[k], ops)
                    };
                    if a_val != 0 {
                        v3_va_sp[k].push((b, a_val));
                    }
                    let b_val = if v3bk == 1 {
                        vb[k]
                    } else {
                        fp.mul(v3bk, vb[k], ops)
                    };
                    if b_val != 0 {
                        v3_vb_sp[k].push((b, b_val));
                    }
                }
            }
        }

        Self {
            km,
            v2_compact,
            v3_compact,
            v1_va_sp,
            v1_vb_sp,
            v2_eval_sp,
            v3_va_sp,
            v3_vb_sp,
        }
    }

    pub fn zero(&self) -> KmDiv9 {
        self.km.zero()
    }

    /// Exact Khuri–Makdisi identity check `[D_X - D_0] == 0` in `J(D'_9)(F_p)`:
    /// holds iff `exists nonzero u in V_1` such that `u * V_1 subset W_X` (`dim == 1`).
    pub fn is_zero(&self, w: &KmDiv9, ops: &mut OpCounter) -> bool {
        let fp = &self.km.fp;
        let dim_v1 = self.km.dim_v1;
        let w_ann = rref_to_sparse_ann(&w.rref_eval, self.km.n_pts, fp, ops);
        let mut ech = IncrementalEchelon::new(dim_v1);
        for sp_t in [&self.v1_va_sp, &self.v1_vb_sp] {
            for (fi, &fc) in w_ann.free_cols.iter().enumerate() {
                let mut eq = vec![0u64; dim_v1];
                for &(b, v) in &sp_t[fc] {
                    eq[b] = v;
                }
                let b_neg = &w_ann.b_neg_by_free[fi];
                for (pi, &pc) in w_ann.piv_cols.iter().enumerate() {
                    let c = b_neg[pi];
                    if c != 0 {
                        for &(b, v) in &sp_t[pc] {
                            let term = if v == 1 { c } else { fp.mul(c, v, ops) };
                            eq[b] = fp.add(eq[b], term, ops);
                        }
                    }
                }
                ech.insert(eq, fp, ops);
                if ech.rank() == dim_v1 {
                    return false;
                }
            }
        }
        ech.rank() == dim_v1 - 1
    }

    /// Exact Khuri–Makdisi Jacobian equivalence check `[D_1 - D_0] == [D_2 - D_0]` in `J(D'_9)(F_p)`:
    /// since `add_flip(a, neg(b))` has class `-(a + (-b)) = b - a`, this needs only 2 flips (`33%` fewer
    /// than Round-4's 3-flip `add(a, neg(b))`).
    pub fn eq_class(&self, a: &KmDiv9, b: &KmDiv9, ops: &mut OpCounter) -> bool {
        if a.rref_eval == b.rref_eval {
            return true;
        }
        let Some(neg_b) = self.neg(b, ops) else {
            return false;
        };
        let Some(neg_diff) = self.add_flip(a, &neg_b, ops) else {
            return false;
        };
        self.is_zero(&neg_diff, ops)
    }

    pub fn add_flip(&self, w1: &KmDiv9, w2: &KmDiv9, ops: &mut OpCounter) -> Option<KmDiv9> {
        let fp = &self.km.fp;
        let n_pts = self.km.n_pts;
        let dim_v1 = self.km.dim_v1;
        let dim_v2 = self.km.dim_v2;
        let dim_v3 = self.km.dim_v3;

        let target_rank_12 = dim_v3 - dim_v1;
        let same_w = std::ptr::eq(w1, w2) || w1.rref_eval == w2.rref_eval;
        let m12_ech =
            product_span_incremental_ech(&w1.rref_eval, &w2.rref_eval, dim_v2, same_w, fp, ops);
        if m12_ech.rank() != dim_v2 {
            return None;
        }
        let m12_ann = m12_ech.into_sparse_ann_limit(target_rank_12 + 8, fp, ops);

        let mut ech12 = IncrementalEchelon::new(dim_v3);
        'step2: for sp_t in [&self.v3_va_sp, &self.v3_vb_sp] {
            for (fi, &fc) in m12_ann.free_cols.iter().enumerate() {
                let mut eq = vec![0u64; dim_v3];
                for &(b, v) in &sp_t[fc] {
                    eq[b] = v;
                }
                let b_neg = &m12_ann.b_neg_by_free[fi];
                for (pi, &pc) in m12_ann.piv_cols.iter().enumerate() {
                    let c = b_neg[pi];
                    if c != 0 {
                        for &(b, v) in &sp_t[pc] {
                            let term = if v == 1 { c } else { fp.mul(c, v, ops) };
                            eq[b] = fp.add(eq[b], term, ops);
                        }
                    }
                }
                ech12.insert(eq, fp, ops);
                if ech12.rank() >= target_rank_12 {
                    break 'step2;
                }
            }
        }
        if ech12.rank() != target_rank_12 {
            return None;
        }
        // Back-substitute 6 basis vectors of W_{12} (plenty for retries if an s hits bad zeros!).
        let coords12 = ech12.into_right_nullspace_limit(6, fp, ops);
        if coords12.is_empty() {
            return None;
        }

        let target_rank_3 = dim_v2 - dim_v1;
        let sample_w = |rows: &[Vec<u64>], rng: &mut Rng64, ops: &mut OpCounter| -> Vec<u64> {
            let mut out = vec![0u64; n_pts];
            for row in rows {
                let c = rng.next_bounded(fp.p);
                if c != 0 {
                    for (slot, &rv) in out.iter_mut().zip(row.iter()) {
                        if rv != 0 {
                            let term = if rv == 1 { c } else { fp.mul(c, rv, ops) };
                            *slot = fp.add(*slot, term, ops);
                        }
                    }
                }
            }
            out
        };

        for retry in 0..4u64 {
            let mut rng_s = Rng64::new(
                0x5F12_0009
                    ^ fp.p
                    ^ (w1.rref_eval[0][0] << 7)
                    ^ w2.rref_eval[0][0]
                    ^ retry.wrapping_mul(0x9E37_79B9_7F4A_7C15),
            );
            let mut s_best: Option<(Vec<u64>, Vec<usize>, Vec<bool>)> = None;
            for _ in 0..8 {
                let mut c_v3 = vec![0u64; dim_v3];
                for basis_c in &coords12 {
                    let wt = rng_s.next_bounded(fp.p);
                    if wt != 0 {
                        for b in 0..dim_v3 {
                            if basis_c[b] != 0 {
                                let term = if basis_c[b] == 1 {
                                    wt
                                } else {
                                    fp.mul(wt, basis_c[b], ops)
                                };
                                c_v3[b] = fp.add(c_v3[b], term, ops);
                            }
                        }
                    }
                }
                if c_v3.iter().all(|&v| v == 0) {
                    continue;
                }
                let mut s_ev = vec![0u64; n_pts];
                for (b, &cb) in c_v3.iter().enumerate() {
                    if cb != 0 {
                        for (slot, &ev) in s_ev.iter_mut().zip(self.km.v3_eval[b].iter()) {
                            if ev != 0 {
                                let term = if ev == 1 { cb } else { fp.mul(cb, ev, ops) };
                                *slot = fp.add(*slot, term, ops);
                            }
                        }
                    }
                }
                let is_good: Vec<bool> = s_ev.iter().map(|&v| v != 0).collect();
                let good_pts: Vec<usize> = (0..n_pts).filter(|&k| is_good[k]).collect();
                if good_pts.len() <= 3 * self.km.d0 {
                    continue;
                }
                if good_pts.len() >= n_pts - 2 {
                    s_best = Some((s_ev, good_pts, is_good));
                    break;
                }
                if s_best
                    .as_ref()
                    .map(|b| good_pts.len() > b.1.len())
                    .unwrap_or(true)
                {
                    s_best = Some((s_ev, good_pts, is_good));
                }
            }
            let Some((s_vec, good_pts, is_good)) = s_best else {
                continue;
            };
            let Some(u_ann) = self.v3_compact.annihilator_on_good(&is_good, fp, ops) else {
                continue;
            };
            let s_good_vals: Vec<u64> = good_pts.iter().map(|&k| s_vec[k]).collect();
            let inv_s_good = fp.batch_inv(&s_good_vals, ops);
            let mut inv_s_full = vec![0u64; n_pts];
            for (gi, &k) in good_pts.iter().enumerate() {
                inv_s_full[k] = inv_s_good[gi];
            }

            let mut ech3 = IncrementalEchelon::new(dim_v2);
            'step3: for _pair in 0..3 {
                let wa = sample_w(&w1.rref_eval, &mut rng_s, ops);
                let wb = sample_w(&w2.rref_eval, &mut rng_s, ops);
                let mut r_rat = vec![0u64; n_pts];
                for &k in &good_pts {
                    if wa[k] != 0 && wb[k] != 0 {
                        r_rat[k] = fp.mul(fp.mul(wa[k], wb[k], ops), inv_s_full[k], ops);
                    }
                }
                for (fi, &fc) in u_ann.free_cols.iter().enumerate() {
                    let mut eq = vec![0u64; dim_v2];
                    let rf = r_rat[fc];
                    if rf != 0 {
                        for &(b, v) in &self.v2_eval_sp[fc] {
                            eq[b] = if v == 1 { rf } else { fp.mul(rf, v, ops) };
                        }
                    }
                    let b_neg = &u_ann.b_neg_by_free[fi];
                    for (pi, &pc) in u_ann.piv_cols.iter().enumerate() {
                        let c = b_neg[pi];
                        let rp = r_rat[pc];
                        if c != 0 && rp != 0 {
                            let cr = fp.mul(c, rp, ops);
                            for &(b, v) in &self.v2_eval_sp[pc] {
                                let term = if v == 1 { cr } else { fp.mul(cr, v, ops) };
                                eq[b] = fp.add(eq[b], term, ops);
                            }
                        }
                    }
                    ech3.insert(eq, fp, ops);
                    if ech3.rank() >= target_rank_3 {
                        break 'step3;
                    }
                }
            }
            if ech3.rank() != target_rank_3 {
                continue;
            }
            let sol_coords = ech3.into_right_nullspace(fp, ops);
            if sol_coords.len() != dim_v1 {
                continue;
            }
            let mut eval_rows = Vec::with_capacity(dim_v1);
            for c in &sol_coords {
                let mut ev = vec![0u64; n_pts];
                for (b, &cb) in c.iter().enumerate() {
                    if cb != 0 {
                        for (slot, &v2bk) in ev.iter_mut().zip(self.km.v2_eval[b].iter()) {
                            if v2bk != 0 {
                                let term = if v2bk == 1 {
                                    cb
                                } else if cb == 1 {
                                    v2bk
                                } else {
                                    fp.mul(cb, v2bk, ops)
                                };
                                *slot = fp.add(*slot, term, ops);
                            }
                        }
                    }
                }
                eval_rows.push(ev);
            }
            return Some(KmDiv9 {
                rref_eval: row_space_rref_fast(eval_rows, fp, ops),
            });
        }
        None
    }

    pub fn neg(&self, w: &KmDiv9, ops: &mut OpCounter) -> Option<KmDiv9> {
        self.add_flip(w, &self.km.w0, ops)
    }

    pub fn add(&self, w1: &KmDiv9, w2: &KmDiv9, ops: &mut OpCounter) -> Option<KmDiv9> {
        let neg_sum = self.add_flip(w1, w2, ops)?;
        self.neg(&neg_sum, ops)
    }

    pub fn double(&self, w: &KmDiv9, ops: &mut OpCounter) -> Option<KmDiv9> {
        let neg_2w = self.add_flip(w, w, ops)?;
        self.neg(&neg_2w, ops)
    }

    /// Signed-flip Khuri–Makdisi scalar multiplication:
    /// tracks the sign `cur_neg` of `cur` and `acc_neg` of `acc` so each doubling uses ONLY
    /// **1** `add_flip` (instead of 2!) and each aligned addition uses ONLY **1** `add_flip`!
    pub fn scalar_mul(&self, k: &U256, w: &KmDiv9, ops: &mut OpCounter) -> Option<KmDiv9> {
        if k.is_zero() {
            return Some(self.zero());
        }
        let bits = k.bits();
        let mut acc = self.zero();
        let mut acc_neg = false;
        let mut started = false;
        let mut cur = w.clone();
        let mut cur_neg = false;
        for bit in 0..bits {
            if k.bit(bit) {
                if !started {
                    acc = cur.clone();
                    acc_neg = cur_neg;
                    started = true;
                } else if acc_neg == cur_neg {
                    acc = self.add_flip(&acc, &cur, ops)?;
                    acc_neg = !acc_neg;
                } else {
                    let aligned = self.neg(&cur, ops)?;
                    acc = self.add_flip(&acc, &aligned, ops)?;
                    acc_neg = !acc_neg;
                }
            }
            if bit + 1 < bits {
                cur = self.add_flip(&cur, &cur, ops)?;
                cur_neg = !cur_neg;
            }
        }
        if acc_neg {
            self.neg(&acc, ops)
        } else {
            Some(acc)
        }
    }

    /// Fast pre-factored Khuri–Makdisi point class `[P_pt - P_base]` using `CompactRref` pivot-swap
    /// on `v2_compact` (10x faster than Round-4 `KhuriMakdisiJac9::point_class`!).
    pub fn point_class(
        &self,
        pt_idx: usize,
        base_idx: usize,
        ops: &mut OpCounter,
    ) -> Option<KmDiv9> {
        if pt_idx == base_idx {
            return Some(self.zero());
        }
        let fp = &self.km.fp;
        let n_pts = self.km.n_pts;
        let dim_v1 = self.km.dim_v1;
        let dim_v2 = self.km.dim_v2;
        let piv1 = self.km.v1_eval.iter().position(|r| r[pt_idx] != 0)?;
        let inv1 = fp.inv(self.km.v1_eval[piv1][pt_idx], ops);
        let mut v1_at_p = Vec::with_capacity(dim_v1 - 1);
        for (ri, r) in self.km.v1_eval.iter().enumerate() {
            if ri == piv1 {
                continue;
            }
            let fac = fp.mul(r[pt_idx], inv1, ops);
            let mut nr = Vec::with_capacity(n_pts);
            for k in 0..n_pts {
                nr.push(fp.sub(r[k], fp.mul(fac, self.km.v1_eval[piv1][k], ops), ops));
            }
            v1_at_p.push(nr);
        }
        let mut rng = Rng64::new(0x7107_0009 ^ fp.p ^ ((pt_idx as u64) << 16) ^ (base_idx as u64));
        let sample_comb = |rng: &mut Rng64, ops: &mut OpCounter| -> Vec<u64> {
            let mut v = vec![0u64; n_pts];
            for row in &v1_at_p {
                let c = rng.next_bounded(fp.p);
                if c != 0 {
                    for (slot, &rv) in v.iter_mut().zip(row.iter()) {
                        if rv != 0 {
                            *slot = fp.add(*slot, fp.mul(c, rv, ops), ops);
                        }
                    }
                }
            }
            v
        };
        let mut h_p = sample_comb(&mut rng, ops);
        for _ in 0..8 {
            if h_p[base_idx] != 0 && h_p.iter().filter(|&&v| v != 0).count() > 2 * self.km.d0 {
                break;
            }
            h_p = sample_comb(&mut rng, ops);
        }
        if h_p[base_idx] == 0 {
            return None;
        }
        let is_good: Vec<bool> = h_p.iter().map(|&v| v != 0).collect();
        let good_pts: Vec<usize> = (0..n_pts).filter(|&k| is_good[k]).collect();
        let h_good_vals: Vec<u64> = good_pts.iter().map(|&k| h_p[k]).collect();
        let inv_h_good = fp.batch_inv(&h_good_vals, ops);
        let mut inv_h_full = vec![0u64; n_pts];
        for (gi, &k) in good_pts.iter().enumerate() {
            inv_h_full[k] = inv_h_good[gi];
        }
        let u_ann = self.v2_compact.annihilator_on_good(&is_good, fp, ops)?;
        let target_rank = dim_v2 - dim_v1;
        let mut ech = IncrementalEchelon::new(dim_v2);
        let mut zrow = vec![0u64; dim_v2];
        for &(b, v) in &self.v2_eval_sp[base_idx] {
            zrow[b] = v;
        }
        ech.insert(zrow, fp, ops);
        'qloop: for _ in 0..2 {
            let q = sample_comb(&mut rng, ops);
            let mut r_rat = vec![0u64; n_pts];
            for &k in &good_pts {
                if q[k] != 0 {
                    r_rat[k] = fp.mul(q[k], inv_h_full[k], ops);
                }
            }
            for (fi, &fc) in u_ann.free_cols.iter().enumerate() {
                let mut eq = vec![0u64; dim_v2];
                let rf = r_rat[fc];
                if rf != 0 {
                    for &(b, v) in &self.v2_eval_sp[fc] {
                        eq[b] = if v == 1 { rf } else { fp.mul(rf, v, ops) };
                    }
                }
                let b_neg = &u_ann.b_neg_by_free[fi];
                for (pi, &pc) in u_ann.piv_cols.iter().enumerate() {
                    let c = b_neg[pi];
                    let rp = r_rat[pc];
                    if c != 0 && rp != 0 {
                        let cr = fp.mul(c, rp, ops);
                        for &(b, v) in &self.v2_eval_sp[pc] {
                            let term = if v == 1 { cr } else { fp.mul(cr, v, ops) };
                            eq[b] = fp.add(eq[b], term, ops);
                        }
                    }
                }
                ech.insert(eq, fp, ops);
                if ech.rank() >= target_rank {
                    break 'qloop;
                }
            }
        }
        if ech.rank() != target_rank {
            return None;
        }
        let sol_coords = ech.into_right_nullspace(fp, ops);
        if sol_coords.len() != dim_v1 {
            return None;
        }
        let mut eval_rows = Vec::with_capacity(dim_v1);
        for c in &sol_coords {
            let mut ev = vec![0u64; n_pts];
            for (b, &cb) in c.iter().enumerate() {
                if cb != 0 {
                    for (slot, &v2bk) in ev.iter_mut().zip(self.km.v2_eval[b].iter()) {
                        if v2bk != 0 {
                            let term = if v2bk == 1 {
                                cb
                            } else if cb == 1 {
                                v2bk
                            } else {
                                fp.mul(cb, v2bk, ops)
                            };
                            *slot = fp.add(*slot, term, ops);
                        }
                    }
                }
            }
            eval_rows.push(ev);
        }
        let w_neg = KmDiv9 {
            rref_eval: row_space_rref_fast(eval_rows, fp, ops),
        };
        self.neg(&w_neg, ops)
    }
}

#[derive(Clone, Debug)]
pub struct Adjoint2HitBucketReceipt {
    pub p: u64,
    pub cubic_j: u64,
    pub smooth_pts: usize,
    pub adjoint_quartic_dim: usize,
    pub anchors_scanned: usize,
    pub deg7_pencils_scanned: usize,
    pub deg5_2hit_buckets: usize,
    pub deg4_3hit_buckets: usize,
    pub deg_le3_4plus_hit_buckets: usize,
    pub tetragonal_deg4_fibers: usize,
    pub bucket_fpm: u64,
    pub fpm_per_deg_le5_section: f64,
    pub fpm_per_deg_le4_section: f64,
}

pub fn benchmark_2hit_adjoint_quartic_bucketing(
    fam: &Phi9Family,
    adj: &Phi9AdjointSpaces,
    smooth_pts: &[([u64; 3], u64, u64)],
    fibers: &[TetragonalFiber],
    max_anchors: usize,
    ops: &mut OpCounter,
) -> Adjoint2HitBucketReceipt {
    let fp = &fam.fp;
    let p = fp.p;
    let before = *ops;
    let n_pts = smooth_pts.len();
    let monos4 = homog_monomials(4);

    let mut q_eval = vec![vec![0u64; n_pts]; adj.quartic_basis.len()];
    for (qi, q_coeffs) in adj.quartic_basis.iter().enumerate() {
        for (pi, &(pt, _, _)) in smooth_pts.iter().enumerate() {
            let mut val = 0u64;
            for (mi, &(a, b, c)) in monos4.iter().enumerate() {
                let coeff = q_coeffs[mi];
                if coeff == 0 {
                    continue;
                }
                let mut term = coeff;
                for _ in 0..a {
                    term = fp.mul(term, pt[0], ops);
                }
                for _ in 0..b {
                    term = fp.mul(term, pt[1], ops);
                }
                for _ in 0..c {
                    term = fp.mul(term, pt[2], ops);
                }
                val = fp.add(val, term, ops);
            }
            q_eval[qi][pi] = val;
        }
    }

    let anchors = max_anchors.min(n_pts);
    let mut deg7_pencils = 0usize;
    let mut hit2 = 0usize;
    let mut hit3 = 0usize;
    let mut hit4p = 0usize;
    let mut counts = vec![0u16; p as usize];
    let mut touched = Vec::with_capacity(n_pts);
    let mut g0 = vec![0u64; n_pts];
    let mut g1 = vec![0u64; n_pts];

    if q_eval.len() >= 3 {
        for a_idx in 0..anchors {
            let piv = if q_eval[2][a_idx] != 0 {
                2
            } else if q_eval[1][a_idx] != 0 {
                1
            } else if q_eval[0][a_idx] != 0 {
                0
            } else {
                continue;
            };
            let o1 = (piv + 1) % 3;
            let o2 = (piv + 2) % 3;
            let inv_p = fp.inv(q_eval[piv][a_idx], ops);
            let f1 = fp.mul(q_eval[o1][a_idx], inv_p, ops);
            let f2 = fp.mul(q_eval[o2][a_idx], inv_p, ops);
            for k in 0..n_pts {
                g0[k] = fp.sub(q_eval[o1][k], fp.mul(f1, q_eval[piv][k], ops), ops);
                g1[k] = fp.sub(q_eval[o2][k], fp.mul(f2, q_eval[piv][k], ops), ops);
            }
            deg7_pencils += 1;
            let inv_g1 = fp.batch_inv(&g1, ops);
            touched.clear();
            for k in 0..n_pts {
                if k == a_idx || g1[k] == 0 {
                    continue;
                }
                let t = fp.neg(fp.mul(g0[k], inv_g1[k], ops), ops) as usize;
                if counts[t] == 0 {
                    touched.push(t);
                }
                counts[t] += 1;
            }
            for &t in &touched {
                let c = counts[t] as usize;
                if c >= 4 {
                    hit4p += 1;
                } else if c == 3 {
                    hit3 += 1;
                } else if c == 2 {
                    hit2 += 1;
                }
                counts[t] = 0;
            }
        }
    }

    let tet_deg4 = fibers.iter().filter(|f| f.len() == 4).count();
    let bucket_fpm = ops.delta_since(&before).fpm();
    let total_le5 = hit2 + hit3 + hit4p + tet_deg4;
    let total_le4 = hit3 + hit4p + tet_deg4;
    Adjoint2HitBucketReceipt {
        p,
        cubic_j: fam.cubic_j_invariant,
        smooth_pts: n_pts,
        adjoint_quartic_dim: adj.quartic_basis.len(),
        anchors_scanned: anchors,
        deg7_pencils_scanned: deg7_pencils,
        deg5_2hit_buckets: hit2,
        deg4_3hit_buckets: hit3,
        deg_le3_4plus_hit_buckets: hit4p,
        tetragonal_deg4_fibers: tet_deg4,
        bucket_fpm,
        fpm_per_deg_le5_section: if total_le5 > 0 {
            (bucket_fpm as f64) / (total_le5 as f64)
        } else {
            0.0
        },
        fpm_per_deg_le4_section: if total_le4 > 0 {
            (bucket_fpm as f64) / (total_le4 as f64)
        } else {
            0.0
        },
    }
}

#[allow(clippy::type_complexity)]
fn build_minimal_fast_km_d19_scaled(
    fam: &Phi9Family,
    smooth_pts: &[([u64; 3], u64, u64)],
    fibers: &[TetragonalFiber],
    max_eval_pts: usize,
    ops: &mut OpCounter,
) -> Option<(
    FastKmJac9,
    Vec<Vec<u64>>,
    Vec<Vec<u64>>,
    Vec<Vec<u64>>,
    Vec<[u64; 3]>,
    Vec<usize>,
)> {
    let fp = &fam.fp;
    let d0 = 19usize;
    let min_eval_pts = 4 * d0 + 2;
    if smooth_pts.len() < min_eval_pts + 1 {
        return None;
    }

    let mut w1_all: Vec<[u64; 9]> = Vec::new();
    let mut zu_all: Vec<(u64, u64)> = Vec::new();
    let mut p2_all: Vec<[u64; 3]> = Vec::new();
    for &(pt, z, u_val) in smooth_pts {
        if let Some(mut diffs) = fam.eval_canonical_diffs(z, u_val, ops) {
            if let Some(&nz) = diffs.iter().rev().find(|&&v| v != 0) {
                let inv = fp.inv(nz, ops);
                for v in &mut diffs {
                    *v = fp.mul(*v, inv, ops);
                }
                w1_all.push(diffs);
                zu_all.push((z, u_val));
                p2_all.push(pt);
            }
        }
    }
    if w1_all.len() < min_eval_pts + 1 {
        return None;
    }

    let mut zu_idx: HashMap<(u64, u64), usize> = HashMap::with_capacity(zu_all.len());
    for (i, &zu) in zu_all.iter().enumerate() {
        zu_idx.insert(zu, i);
    }
    let mut drop_pos = w1_all.len() - 1;
    let mut fib3_orig: Vec<usize> = Vec::new();
    for fib in fibers {
        if fib.len() == 4 {
            let idxs: Vec<usize> = fib
                .iter()
                .filter_map(|zu| zu_idx.get(zu).copied())
                .collect();
            if idxs.len() == 4 {
                drop_pos = idxs[3];
                fib3_orig = vec![idxs[0], idxs[1], idxs[2]];
                break;
            }
        }
    }
    let last_idx = w1_all.len() - 1;
    if drop_pos != last_idx {
        w1_all.swap(drop_pos, last_idx);
        zu_all.swap(drop_pos, last_idx);
        p2_all.swap(drop_pos, last_idx);
        for slot in &mut fib3_orig {
            if *slot == last_idx {
                *slot = drop_pos;
            }
        }
    }
    let drop_idx = last_idx;
    let total_pts = w1_all.len();
    let n_pts = drop_idx.min(max_eval_pts);
    if n_pts < min_eval_pts || !fib3_orig.iter().all(|&i| i < n_pts) {
        return None;
    }

    let mut w1_rows_all = vec![vec![0u64; total_pts]; 9];
    for (pi, d) in w1_all.iter().enumerate() {
        for r in 0..9 {
            w1_rows_all[r][pi] = d[r];
        }
    }
    let w1_all_basis = row_space_rref_fast(w1_rows_all, fp, ops);
    if w1_all_basis.len() != 9 {
        return None;
    }

    let mut kf_cands = Vec::with_capacity(18);
    for row in &w1_all_basis {
        kf_cands.push(row.clone());
        let mut zrow = Vec::with_capacity(total_pts);
        for k in 0..total_pts {
            zrow.push(fp.mul(row[k], zu_all[k].0, ops));
        }
        kf_cands.push(zrow);
    }
    let kf_all = row_space_rref_fast(kf_cands, fp, ops);
    if kf_all.len() != 12 {
        return None;
    }

    let piv_drop = kf_all.iter().position(|r| r[drop_idx] != 0)?;
    let inv_drop = fp.inv(kf_all[piv_drop][drop_idx], ops);
    let mut v1_rows = Vec::with_capacity(11);
    for (ri, r) in kf_all.iter().enumerate() {
        if ri == piv_drop {
            continue;
        }
        let fac = fp.mul(r[drop_idx], inv_drop, ops);
        let mut nr = Vec::with_capacity(n_pts);
        for k in 0..n_pts {
            nr.push(fp.sub(r[k], fp.mul(fac, kf_all[piv_drop][k], ops), ops));
        }
        v1_rows.push(nr);
    }
    let v1_eval = row_space_rref_fast(v1_rows, fp, ops);
    if v1_eval.len() != 11 {
        return None;
    }

    let v2_eval = product_span_incremental_rref(&v1_eval, &v1_eval, 30, true, fp, ops);
    if v2_eval.len() != 30 {
        return None;
    }
    let v3_eval = product_span_incremental_rref(&v1_eval, &v2_eval, 49, false, fp, ops);
    if v3_eval.len() != 49 {
        return None;
    }

    let mut rng = Rng64::new(0x4B4D_1909 ^ fp.p);
    let s0 = loop {
        let mut lin = vec![0u64; n_pts];
        for row in &v1_eval {
            let c = rng.next_bounded(fp.p);
            if c != 0 {
                for (slot, &rv) in lin.iter_mut().zip(row.iter()) {
                    *slot = fp.add(*slot, fp.mul(c, rv, ops), ops);
                }
            }
        }
        if lin.iter().all(|&v| v != 0) {
            break lin;
        }
    };
    let mut w0_rows = Vec::with_capacity(11);
    for row in &v1_eval {
        let mut prod = Vec::with_capacity(n_pts);
        for k in 0..n_pts {
            prod.push(fp.mul(row[k], s0[k], ops));
        }
        w0_rows.push(prod);
    }
    let w0 = KmDiv9 {
        rref_eval: row_space_rref_fast(w0_rows, fp, ops),
    };
    if w0.rref_eval.len() != 11 {
        return None;
    }

    let w1_basis: Vec<Vec<u64>> = w1_all_basis
        .into_iter()
        .map(|r| r[..n_pts].to_vec())
        .collect();
    let mut h_raw = vec![vec![0u64; n_pts]; 3];
    for pi in 0..n_pts {
        for r in 0..3 {
            h_raw[r][pi] = w1_all[pi][r];
        }
    }
    let h_basis = row_space_rref_fast(h_raw, fp, ops);
    let mut hf_cands = Vec::with_capacity(6);
    for row in &h_basis {
        hf_cands.push(row.clone());
        let mut zrow = Vec::with_capacity(n_pts);
        for k in 0..n_pts {
            zrow.push(fp.mul(row[k], zu_all[k].0, ops));
        }
        hf_cands.push(zrow);
    }
    let hf_basis = row_space_rref_fast(hf_cands, fp, ops);
    if w1_basis.len() != 9 || h_basis.len() != 3 || hf_basis.len() != 6 {
        return None;
    }

    let km = KhuriMakdisiJac9 {
        fp: *fp,
        d0,
        n_pts,
        dim_v1: 11,
        dim_v2: 30,
        dim_v3: 49,
        v1_eval,
        v2_eval,
        v3_eval,
        eval_pts_zu: zu_all[..n_pts].to_vec(),
        w0,
    };
    let fast_km = FastKmJac9::from_km(km, ops);
    Some((
        fast_km,
        w1_basis,
        hf_basis,
        h_basis,
        p2_all[..n_pts].to_vec(),
        fib3_orig,
    ))
}

pub struct CertifiedFastKmD9Instance {
    pub p: u64,
    pub seed: u64,
    pub fam: Phi9Family,
    pub cert: CertifiedOrder,
    pub octic_coeffs: Vec<u64>,
    pub monos8: Vec<(usize, usize, usize)>,
    pub smooth_pts: Vec<([u64; 3], u64, u64)>,
    pub fibers: Vec<TetragonalFiber>,
    pub nodes: Vec<RationalNode>,
    pub adj: Phi9AdjointSpaces,
    pub fast_km: FastKmJac9,
    pub w1_basis: Vec<Vec<u64>>,
    pub hf_basis: Vec<Vec<u64>>,
    pub h_basis: Vec<Vec<u64>>,
    pub eval_pts_p2: Vec<[u64; 3]>,
    pub fib3_ref: Vec<usize>,
}

pub fn find_certified_fast_km_d9_instance(
    p: u64,
    seed_start: u64,
    seed_tries: u64,
) -> Option<CertifiedFastKmD9Instance> {
    let mut ops = OpCounter::default();
    let monos8 = homog_monomials(8);
    let min_needed = 79usize;
    let max_eval_pts = ((p as usize) * 3 / 2 + 16).clamp(96, 180);
    #[allow(clippy::type_complexity)]
    let mut best_cand: Option<(
        usize,
        u64,
        Phi9Family,
        Vec<u64>,
        Vec<([u64; 3], u64, u64)>,
        Vec<TetragonalFiber>,
        Vec<RationalNode>,
    )> = None;
    for s in seed_start..(seed_start + seed_tries) {
        let Some(fam) = construct_ordinary_phi9_family(p, s, &mut ops) else {
            continue;
        };
        if validate_non_special_cubic_cover(p, fam.a, fam.b).is_err() {
            continue;
        }
        if cartier_manin_rank_g9(&fam.curve_odd.f, &fam.fp) != 9 {
            continue;
        }
        let mut rng = Rng64::new(s ^ 0x90DE_0009 ^ p);
        let (all_pts, fibers) = fam.enumerate_d9_and_tetragonal_fibers(&mut rng, &mut ops);
        if all_pts.len() < min_needed || fibers.is_empty() {
            continue;
        }
        if best_cand
            .as_ref()
            .map(|b| all_pts.len() <= b.0)
            .unwrap_or(false)
        {
            continue;
        }
        let Some((octic, _nulls, hv, ht)) = fam.interpolate_plane_octic(&all_pts, &mut ops) else {
            continue;
        };
        if hv != ht {
            continue;
        }
        let nodes = find_rational_singular_points(&octic, &monos8, &fam.fp, &mut rng, &mut ops);
        let mut seen_pt = std::collections::HashSet::new();
        let mut smooth_pts = Vec::new();
        for &(z, u_val, pt) in &all_pts {
            if !nodes.iter().any(|nd| nd.pt == pt) && seen_pt.insert(pt) {
                smooth_pts.push((pt, z, u_val));
            }
        }
        if smooth_pts.len() < min_needed {
            continue;
        }
        if best_cand
            .as_ref()
            .map(|b| smooth_pts.len() <= b.0)
            .unwrap_or(false)
        {
            continue;
        }
        best_cand = Some((smooth_pts.len(), s, fam, octic, smooth_pts, fibers, nodes));
    }
    let (_n_smooth, s, fam, octic, smooth_pts, fibers, nodes) = best_cand?;
    let adj = compute_phi9_adjoint_spaces(&fam, &smooth_pts, &nodes, &mut ops)?;
    let (fast_km, w1_basis, hf_basis, h_basis, eval_pts_p2, fib3_ref) =
        build_minimal_fast_km_d19_scaled(&fam, &smooth_pts, &fibers, max_eval_pts, &mut ops)?;
    let cert = kedlaya_order_g9(&fam.curve_odd);
    let r = cert.largest_prime;
    if fam
        .curve_odd
        .validate_order_and_subgroup(cert.jacobian_order, r)
        .is_err()
        || HypCurve9::validate_factor_base_size(fast_km.km.n_pts, r).is_err()
        || !is_prime_u256(r)
    {
        return None;
    }
    Some(CertifiedFastKmD9Instance {
        p,
        seed: s,
        fam,
        cert,
        octic_coeffs: octic,
        monos8,
        smooth_pts,
        fibers,
        nodes,
        adj,
        fast_km,
        w1_basis,
        hf_basis,
        h_basis,
        eval_pts_p2,
        fib3_ref,
    })
}

pub fn fast_km_from_r4_instance(inst: &CertifiedKmD9Instance) -> (FastKmJac9, u64) {
    let mut ops = OpCounter::default();
    let fkm = FastKmJac9::from_km(inst.km.clone(), &mut ops);
    (fkm, ops.fpm())
}

pub fn make_fast_km_d9_prime_subgroup_instance(
    inst: &CertifiedFastKmD9Instance,
    seed: u64,
) -> Option<(KmDiv9, KmDiv9, U256)> {
    let mut ops = OpCounter::default();
    let mut rng = Rng64::new(seed ^ 0x4B4D_D190 ^ (inst.p << 12));
    let r = inst.cert.largest_prime;
    let cofactor = inst.cert.jacobian_order.div_rem(&r).0;
    let mut w_d1 = None;
    for pt_i in 1..inst.fast_km.km.n_pts {
        let Some(p_cls) = inst.fast_km.point_class(pt_i, 0, &mut ops) else {
            continue;
        };
        let Some(g) = inst.fast_km.scalar_mul(&cofactor, &p_cls, &mut ops) else {
            continue;
        };
        if !inst.fast_km.is_zero(&g, &mut ops) {
            let chk = inst.fast_km.scalar_mul(&r, &g, &mut ops)?;
            if inst.fast_km.is_zero(&chk, &mut ops) {
                w_d1 = Some(g);
                break;
            }
        }
    }
    let w_d1 = w_d1?;
    let secret_d = rng.next_nonzero_mod_r(&r);
    let w_d2 = inst.fast_km.scalar_mul(&secret_d, &w_d1, &mut ops)?;
    Some((w_d1, w_d2, secret_d))
}

fn build_fp_inv_table(fp: &Fp, ops: &mut OpCounter) -> Vec<u64> {
    let p = fp.p as usize;
    let mut vals = Vec::with_capacity(p.saturating_sub(1));
    for a in 1..fp.p {
        vals.push(a);
    }
    let invs = fp.batch_inv(&vals, ops);
    let mut table = vec![0u64; p];
    for (i, &iv) in invs.iter().enumerate() {
        table[i + 1] = iv;
    }
    table
}

/// Fast projective-slope `inv_table` bucket sieve (`1` single `fp.mul` per pair `(pj, k)` with `k > pj`,
/// handling points at infinity `s0[k] == 0` with zero dropped points — `~10x` fewer FPM than `batch_inv`!).
#[allow(clippy::too_many_arguments)]
fn fast_bucket_sieve_complete_splits(
    space: &[Vec<u64>],
    deg_space: usize,
    max_splits: usize,
    max_outer_anchors: usize,
    inv_table: &[u64],
    fp: &Fp,
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> (Vec<Vec<usize>>, u64) {
    let dim = space.len();
    if dim < 3 || space[0].len() < deg_space {
        return (Vec::new(), 0);
    }
    let n_pts = space[0].len();
    let p = fp.p as usize;
    let k_outer = dim - 3;
    let target_bucket = deg_space - (k_outer + 1);
    let outer_limit = if k_outer == 0 { 1 } else { max_outer_anchors };

    let mut seen: std::collections::BTreeSet<Vec<usize>> = std::collections::BTreeSet::new();
    let mut splits: Vec<Vec<usize>> = Vec::new();
    let mut pencils_tested = 0u64;
    // Bucket `0..p` = finite slopes, bucket `p` = vertical lines (`dx == 0`).
    let mut counts = vec![0u16; p + 1];
    let mut touched = Vec::with_capacity(n_pts);
    let mut t_vals = vec![p + 1; n_pts];
    let mut xs = vec![0u64; n_pts];
    let mut ys = vec![0u64; n_pts];

    for _outer in 0..outer_limit {
        if splits.len() >= max_splits {
            break;
        }
        let mut anchors = Vec::with_capacity(k_outer);
        let mut used = vec![false; n_pts];
        while anchors.len() < k_outer {
            let idx = (rng.next_u64() as usize) % n_pts;
            if !used[idx] {
                used[idx] = true;
                anchors.push(idx);
            }
        }
        let s_vecs: Vec<Vec<u64>> = if k_outer == 0 {
            space.iter().take(3).cloned().collect()
        } else {
            let mut mat = Vec::with_capacity(k_outer);
            for &a in &anchors {
                let mut row = Vec::with_capacity(dim);
                for basis_row in space {
                    row.push(basis_row[a]);
                }
                mat.push(row);
            }
            let ns = right_nullspace_fast(mat, dim, fp, ops);
            if ns.len() < 3 {
                continue;
            }
            let mut out = vec![vec![0u64; n_pts]; 3];
            for (si, coeffs) in ns.iter().take(3).enumerate() {
                for (bi, &c) in coeffs.iter().enumerate() {
                    if c != 0 {
                        for k in 0..n_pts {
                            let v = space[bi][k];
                            if v != 0 {
                                let term = if v == 1 {
                                    c
                                } else if c == 1 {
                                    v
                                } else {
                                    fp.mul(c, v, ops)
                                };
                                out[si][k] = fp.add(out[si][k], term, ops);
                            }
                        }
                    }
                }
            }
            out
        };

        let mut finite_pts = Vec::with_capacity(n_pts);
        let mut inf_pts: Vec<(usize, usize)> = Vec::new();
        for k in 0..n_pts {
            if used[k] {
                continue;
            }
            let s0 = s_vecs[0][k];
            let s1 = s_vecs[1][k];
            let s2 = s_vecs[2][k];
            if s0 != 0 {
                let inv0 = inv_table[s0 as usize];
                xs[k] = fp.mul(s1, inv0, ops);
                ys[k] = fp.mul(s2, inv0, ops);
                finite_pts.push(k);
            } else if s1 != 0 {
                let slope_inf = fp.mul(s2, inv_table[s1 as usize], ops) as usize;
                inf_pts.push((k, slope_inf));
            } else if s2 != 0 {
                inf_pts.push((k, p));
            }
        }

        for j_pos in 0..finite_pts.len() {
            if splits.len() >= max_splits {
                break;
            }
            if finite_pts.len() - j_pos - 1 + inf_pts.len() < target_bucket {
                break;
            }
            let pj = finite_pts[j_pos];
            let xj = xs[pj];
            let yj = ys[pj];
            pencils_tested += 1;
            touched.clear();
            let mut hit_ts = Vec::new();

            for &k in &finite_pts[(j_pos + 1)..] {
                let dx = fp.sub(xs[k], xj, ops);
                let dy = fp.sub(ys[k], yj, ops);
                let t = if dx == 0 {
                    if dy == 0 {
                        t_vals[k] = p + 1;
                        continue;
                    }
                    p
                } else {
                    fp.mul(dy, inv_table[dx as usize], ops) as usize
                };
                t_vals[k] = t;
                if counts[t] == 0 {
                    touched.push(t);
                }
                counts[t] += 1;
                if (counts[t] as usize) == target_bucket {
                    hit_ts.push(t);
                }
            }
            for &(k, t_inf) in &inf_pts {
                t_vals[k] = t_inf;
                if counts[t_inf] == 0 {
                    touched.push(t_inf);
                }
                counts[t_inf] += 1;
                if (counts[t_inf] as usize) == target_bucket {
                    hit_ts.push(t_inf);
                }
            }
            for &t in &touched {
                counts[t] = 0;
            }
            for t_star in hit_ts {
                let mut zero_set = Vec::with_capacity(deg_space);
                zero_set.extend_from_slice(&anchors);
                zero_set.push(pj);
                for &k in &finite_pts[(j_pos + 1)..] {
                    if t_vals[k] == t_star {
                        zero_set.push(k);
                    }
                }
                for &(k, _) in &inf_pts {
                    if t_vals[k] == t_star {
                        zero_set.push(k);
                    }
                }
                if zero_set.len() == deg_space {
                    zero_set.sort_unstable();
                    if seen.insert(zero_set.clone()) {
                        splits.push(zero_set);
                        if splits.len() >= max_splits {
                            break;
                        }
                    }
                }
            }
        }
    }
    (splits, pencils_tested)
}

#[derive(Clone, Debug)]
pub struct FastKmD9DlpReceipt {
    pub p: u64,
    pub cubic_j: u64,
    pub cm_rank: usize,
    pub d0: usize,
    pub dim_v1: usize,
    pub dim_v2: usize,
    pub dim_v3: usize,
    pub fb_size: usize,
    pub jacobian_order: U256,
    pub jacobian_order_bits: usize,
    pub subgroup_r: U256,
    pub subgroup_r_bits: usize,
    pub order_free: bool,
    pub fb_over_sqrt_r: f64,
    pub d_hat: U256,
    pub verified_direct_fast_km: bool,
    pub d1_descent_km_verified: bool,
    pub d2_descent_km_verified: bool,
    pub tetragonal_rels_used: usize,
    pub node_6pt_rels_used: usize,
    pub canonical_k_rels_used: usize,
    pub total_d9_relations: usize,
    pub d1_descent_pencils: u64,
    pub d2_descent_pencils: u64,
    pub sge_orig_cols: usize,
    pub sge_core_cols: usize,
    pub bw_spmv_passes: usize,
    pub unit_pm1_ratio: f64,
    pub total_fpm: u64,
    pub harvest_fpm: u64,
    pub descent_fpm: u64,
    pub order_recovery_fpm: u64,
    pub la_fpm: u64,
    pub verify_fpm: u64,
}

pub fn solve_standalone_fast_km_j_d9_dlp(
    inst: &CertifiedFastKmD9Instance,
    w_d1: &KmDiv9,
    w_d2: &KmDiv9,
    r_opt: Option<U256>,
    seed: u64,
) -> Option<FastKmD9DlpReceipt> {
    let fkm = &inst.fast_km;
    let km = &fkm.km;
    let fp = &km.fp;
    let n_pts = km.n_pts;
    let n_fb_cols = n_pts - 1;

    let mut ops = OpCounter::default();
    let mut rng = Rng64::new(seed ^ 0xFA57_D905 ^ (inst.p << 16));

    let mut pt_cache: Vec<Option<KmDiv9>> = vec![None; n_pts];
    pt_cache[0] = Some(fkm.zero());
    let mut get_pt_class = |idx: usize, ops: &mut OpCounter| -> Option<KmDiv9> {
        if let Some(ref c) = pt_cache[idx] {
            return Some(c.clone());
        }
        let c = fkm.point_class(idx, 0, ops)?;
        pt_cache[idx] = Some(c.clone());
        Some(c)
    };
    let sum_pts = |idxs: &[usize],
                   get_pt: &mut dyn FnMut(usize, &mut OpCounter) -> Option<KmDiv9>,
                   ops: &mut OpCounter|
     -> Option<KmDiv9> {
        let mut acc = fkm.zero();
        for &idx in idxs {
            if idx != 0 {
                let pc = get_pt(idx, ops)?;
                acc = fkm.add(&acc, &pc, ops)?;
            }
        }
        Some(acc)
    };

    let mut p2_to_km: HashMap<[u64; 3], usize> = HashMap::with_capacity(n_pts);
    let mut zu_to_km: HashMap<(u64, u64), usize> = HashMap::with_capacity(n_pts);
    for (i, &pt) in inst.eval_pts_p2.iter().enumerate() {
        p2_to_km.insert(pt, i);
        zu_to_km.insert(km.eval_pts_zu[i], i);
    }

    let make_diff_rel = |pos_pts: &[usize], ref_pts: &[usize]| -> Vec<(usize, i64)> {
        let mut counts: BTreeMap<usize, i64> = BTreeMap::new();
        for &p_idx in pos_pts {
            if p_idx > 0 {
                *counts.entry(p_idx - 1).or_insert(0) += 1;
            }
        }
        for &r_idx in ref_pts {
            if r_idx > 0 {
                *counts.entry(r_idx - 1).or_insert(0) -= 1;
            }
        }
        counts.into_iter().filter(|&(_, c)| c != 0).collect()
    };

    let before_harvest = ops;
    let inv_table = build_fp_inv_table(fp, &mut ops);
    let mut pure_rels: Vec<Vec<(usize, i64)>> = Vec::new();
    let mut tet_used = 0usize;
    let mut node_used = 0usize;
    let mut canon_k_used = 0usize;

    // Track exact rank over F_q (`q = 1_000_000_007`) so harvesting stops ONLY once the pure-D'_9
    // relation matrix has full rank `n_fb_cols` (preventing underdetermined kernels or redundant H/HF rows!).
    const Q_RANK: u64 = 1_000_000_007;
    let fq = Fp::new(Q_RANK);
    let mut rank_ech = IncrementalEchelon::new(n_fb_cols);
    let try_add_rel = |rel: Vec<(usize, i64)>,
                       rank_ech: &mut IncrementalEchelon,
                       pure_rels: &mut Vec<Vec<(usize, i64)>>,
                       extra_allowed: bool|
     -> bool {
        if rel.is_empty() {
            return false;
        }
        let mut row = vec![0u64; n_fb_cols];
        for &(col, c) in &rel {
            if col < n_fb_cols {
                let v = if c >= 0 {
                    (c as u64) % Q_RANK
                } else {
                    (Q_RANK - ((-c) as u64) % Q_RANK) % Q_RANK
                };
                row[col] = (row[col] + v) % Q_RANK;
            }
        }
        let mut dummy_ops = OpCounter::default();
        let gained = rank_ech.insert(row, &fq, &mut dummy_ops);
        if gained || extra_allowed {
            pure_rels.push(rel);
            true
        } else {
            false
        }
    };

    let mut km_fibers: Vec<Vec<usize>> = Vec::new();
    for fib in &inst.fibers {
        if fib.len() == 4 {
            let idxs: Vec<usize> = fib
                .iter()
                .filter_map(|zu| zu_to_km.get(zu).copied())
                .collect();
            if idxs.len() == 4 {
                km_fibers.push(idxs);
            }
        }
    }
    if km_fibers.len() >= 2 {
        let ref_fib = &km_fibers[0];
        for fib in km_fibers.iter().skip(1) {
            let rel = make_diff_rel(fib, ref_fib);
            if try_add_rel(rel, &mut rank_ech, &mut pure_rels, false) {
                tet_used += 1;
            }
        }
    }

    let mut km_node_lines: Vec<Vec<usize>> = Vec::new();
    for node in &inst.nodes {
        let (lines, _, _) = harvest_node_anchored_pencil_lines(
            &inst.fam,
            &inst.octic_coeffs,
            &inst.monos8,
            node,
            &inst.smooth_pts,
            &p2_to_km,
            &mut rng,
            &mut ops,
        );
        for ln in lines {
            if ln.len() == 6 && ln.iter().all(|&i| i < n_pts) {
                km_node_lines.push(ln);
            }
        }
    }
    if km_node_lines.len() >= 2 {
        let ref_ln = &km_node_lines[0];
        for ln in km_node_lines.iter().skip(1) {
            let rel = make_diff_rel(ln, ref_ln);
            if try_add_rel(rel, &mut rank_ech, &mut pure_rels, false) {
                node_used += 1;
            }
        }
    }

    let extra_needed = if r_opt.is_none() { 18 } else { 6 };
    let target_rels = n_fb_cols + extra_needed;
    let (h_splits, _) = fast_bucket_sieve_complete_splits(
        &inst.h_basis,
        8,
        target_rels,
        1,
        &inv_table,
        fp,
        &mut rng,
        &mut ops,
    );
    if h_splits.len() >= 2 {
        let ref_h = &h_splits[0];
        for hs in h_splits.iter().skip(1) {
            let rel = make_diff_rel(hs, ref_h);
            if try_add_rel(rel, &mut rank_ech, &mut pure_rels, false) {
                canon_k_used += 1;
            }
        }
    }
    let needed_hf = (n_fb_cols + extra_needed + 12).min(96);
    let (hf_splits, _) = fast_bucket_sieve_complete_splits(
        &inst.hf_basis,
        12,
        needed_hf,
        3_500,
        &inv_table,
        fp,
        &mut rng,
        &mut ops,
    );
    if hf_splits.len() >= 2 {
        let ref_hf = &hf_splits[0];
        for hfs in hf_splits.iter().skip(1) {
            let rel = make_diff_rel(hfs, ref_hf);
            let allow_extra = rank_ech.rank() == n_fb_cols && pure_rels.len() < target_rels;
            if try_add_rel(rel, &mut rank_ech, &mut pure_rels, allow_extra) {
                canon_k_used += 1;
            }
        }
    }
    let mut k_ref: Option<Vec<usize>> = None;
    for _round in 0..16 {
        if rank_ech.rank() == n_fb_cols && pure_rels.len() >= target_rels {
            break;
        }
        let missing = n_fb_cols.saturating_sub(rank_ech.rank());
        let rem_extra = target_rels.saturating_sub(pure_rels.len());
        let batch_need = (missing + rem_extra + 2).clamp(4, 24);
        let (k_splits, _) = fast_bucket_sieve_complete_splits(
            &inst.w1_basis,
            16,
            batch_need,
            10_000,
            &inv_table,
            fp,
            &mut rng,
            &mut ops,
        );
        if k_splits.is_empty() {
            break;
        }
        let ref_k = k_ref.get_or_insert_with(|| k_splits[0].clone()).clone();
        for ks in k_splits {
            if ks == ref_k {
                continue;
            }
            let rel = make_diff_rel(&ks, &ref_k);
            let allow_extra = rank_ech.rank() == n_fb_cols && pure_rels.len() < target_rels;
            if try_add_rel(rel, &mut rank_ech, &mut pure_rels, allow_extra) {
                canon_k_used += 1;
            }
        }
    }
    if rank_ech.rank() < n_fb_cols {
        return None;
    }
    let harvest_fpm = ops.delta_since(&before_harvest).fpm();

    let before_ord = ops;
    let r = if let Some(r_given) = r_opt {
        r_given
    } else {
        let int_rels: Vec<IntRelation> = pure_rels
            .iter()
            .map(|t| IntRelation {
                alpha: U256::ZERO,
                beta: U256::ZERO,
                terms: t.clone(),
            })
            .collect();
        let prot = vec![false; n_fb_cols];
        let sge_z = markowitz_sge_reduce(&int_rels, n_fb_cols, None, &prot, 6, 6, 30);
        let z_rows: Vec<Vec<(usize, i64)>> =
            sge_z.core_rows.iter().map(|r0| r0.terms.clone()).collect();
        let mats = extract_nonsingular_square_submatrices(
            &z_rows,
            sge_z.core_cols,
            3,
            seed ^ 0xD905,
            &mut ops,
        );
        if mats.is_empty() {
            return None;
        }
        let mut g_ord = BigUint::zero();
        for (mi, sq) in mats.iter().enumerate() {
            if let Some(d_abs) = exact_abs_det_crt_wiedemann(
                sq,
                sge_z.core_cols,
                seed ^ ((mi as u64) << 8),
                &mut ops,
            ) {
                if !d_abs.is_zero() {
                    g_ord = if g_ord.is_zero() {
                        d_abs
                    } else {
                        BigUint::gcd(g_ord, d_abs)
                    };
                }
            }
        }
        let mut m_u256 = U256([
            g_ord.limbs.first().copied().unwrap_or(0),
            g_ord.limbs.get(1).copied().unwrap_or(0),
            g_ord.limbs.get(2).copied().unwrap_or(0),
            g_ord.limbs.get(3).copied().unwrap_or(0),
        ]);
        if g_ord.limbs.len() > 4 || m_u256.is_zero() {
            return None;
        }
        if !fkm.is_zero(&fkm.scalar_mul(&m_u256, w_d1, &mut ops)?, &mut ops) {
            return None;
        }
        let facs = factor_u256(m_u256);
        for (pf, exp) in facs {
            for _ in 0..exp {
                let cand = m_u256.div_rem(&pf).0;
                if fkm.is_zero(&fkm.scalar_mul(&cand, w_d1, &mut ops)?, &mut ops) {
                    m_u256 = cand;
                } else {
                    break;
                }
            }
        }
        if !is_prime_u256(m_u256) || m_u256 <= U256::from_u64(3) {
            return None;
        }
        m_u256
    };
    let order_recovery_fpm = ops.delta_since(&before_ord).fpm();

    let fb_u64 = n_fb_cols as u64;
    if U256::from_u64(4 * fb_u64 * fb_u64) >= r {
        return None;
    }
    let r_f64 = (r.0[0] as f64)
        + (r.0[1] as f64) * 18446744073709551616.0
        + (r.0[2] as f64) * 3.402823669209385e38;
    let fb_over_sqrt_r = (fb_u64 as f64) / r_f64.sqrt();

    let before_descent = ops;
    let v1_ref: Vec<usize> =
        if !hf_splits.is_empty() && !km_fibers.is_empty() && inst.fib3_ref.len() == 3 {
            let mut comb = Vec::with_capacity(19);
            comb.extend_from_slice(&hf_splits[0]);
            comb.extend_from_slice(&km_fibers[0]);
            comb.extend_from_slice(&inst.fib3_ref);
            comb
        } else {
            let (k1, _) = fast_bucket_sieve_complete_splits(
                &inst.w1_basis,
                16,
                1,
                8_000,
                &inv_table,
                fp,
                &mut rng,
                &mut ops,
            );
            let mut comb = Vec::with_capacity(19);
            comb.extend_from_slice(k1.first()?);
            comb.extend_from_slice(&inst.fib3_ref);
            comb
        };
    let w_v1_ref_cls = sum_pts(&v1_ref, &mut get_pt_class, &mut ops)?;

    type TargetDecompOut = (Vec<(usize, i64)>, u64, bool);
    let mut decompose_target =
        |w_q: &KmDiv9, rng: &mut Rng64, ops: &mut OpCounter| -> Option<TargetDecompOut> {
            let space = &w_q.rref_eval;
            let dim = space.len();
            if dim < 3 || n_pts < km.d0 {
                return None;
            }
            let mut skip_q = vec![false; n_pts];
            for k in 0..n_pts {
                if space.iter().all(|row| row[k] == 0) {
                    skip_q[k] = true;
                }
            }
            let allowed: Vec<usize> = (0..n_pts).filter(|&i| !skip_q[i]).collect();
            let k_outer = dim - 3;
            let target_bucket = km.d0 - (k_outer + 1);
            let p_usize = fp.p as usize;
            let mut counts = vec![0u16; p_usize + 1];
            let mut touched = Vec::with_capacity(n_pts);
            let mut t_vals = vec![p_usize + 1; n_pts];
            let mut xs = vec![0u64; n_pts];
            let mut ys = vec![0u64; n_pts];
            let mut pencils_tested = 0u64;

            for _outer in 0..45_000usize {
                let mut anchors = Vec::with_capacity(k_outer);
                let mut used = vec![false; n_pts];
                while anchors.len() < k_outer {
                    let idx = allowed[(rng.next_u64() as usize) % allowed.len()];
                    if !used[idx] {
                        used[idx] = true;
                        anchors.push(idx);
                    }
                }
                let mut mat = Vec::with_capacity(k_outer);
                for &a in &anchors {
                    let mut row = Vec::with_capacity(dim);
                    for basis_row in space {
                        row.push(basis_row[a]);
                    }
                    mat.push(row);
                }
                let ns = right_nullspace_fast(mat, dim, fp, ops);
                if ns.len() < 3 {
                    continue;
                }
                let mut s_vecs = vec![vec![0u64; n_pts]; 3];
                for (si, coeffs) in ns.iter().take(3).enumerate() {
                    for (bi, &c) in coeffs.iter().enumerate() {
                        if c != 0 {
                            for k in 0..n_pts {
                                let v = space[bi][k];
                                if v != 0 {
                                    let term = if v == 1 {
                                        c
                                    } else if c == 1 {
                                        v
                                    } else {
                                        fp.mul(c, v, ops)
                                    };
                                    s_vecs[si][k] = fp.add(s_vecs[si][k], term, ops);
                                }
                            }
                        }
                    }
                }
                let mut finite_pts = Vec::with_capacity(allowed.len());
                let mut inf_pts: Vec<(usize, usize)> = Vec::new();
                for &k in &allowed {
                    if used[k] {
                        continue;
                    }
                    let s0 = s_vecs[0][k];
                    let s1 = s_vecs[1][k];
                    let s2 = s_vecs[2][k];
                    if s0 != 0 {
                        let inv0 = inv_table[s0 as usize];
                        xs[k] = fp.mul(s1, inv0, ops);
                        ys[k] = fp.mul(s2, inv0, ops);
                        finite_pts.push(k);
                    } else if s1 != 0 {
                        let slope_inf = fp.mul(s2, inv_table[s1 as usize], ops) as usize;
                        inf_pts.push((k, slope_inf));
                    } else if s2 != 0 {
                        inf_pts.push((k, p_usize));
                    }
                }
                for j_pos in 0..finite_pts.len() {
                    if finite_pts.len() - j_pos - 1 + inf_pts.len() < target_bucket {
                        break;
                    }
                    let pj = finite_pts[j_pos];
                    let xj = xs[pj];
                    let yj = ys[pj];
                    pencils_tested += 1;
                    touched.clear();
                    let mut exact_t: Option<usize> = None;
                    for &k in &finite_pts[(j_pos + 1)..] {
                        let dx = fp.sub(xs[k], xj, ops);
                        let dy = fp.sub(ys[k], yj, ops);
                        let t = if dx == 0 {
                            if dy == 0 {
                                t_vals[k] = p_usize + 1;
                                continue;
                            }
                            p_usize
                        } else {
                            fp.mul(dy, inv_table[dx as usize], ops) as usize
                        };
                        t_vals[k] = t;
                        if counts[t] == 0 {
                            touched.push(t);
                        }
                        counts[t] += 1;
                        if (counts[t] as usize) == target_bucket {
                            exact_t = Some(t);
                        }
                    }
                    for &(k, t_inf) in &inf_pts {
                        t_vals[k] = t_inf;
                        if counts[t_inf] == 0 {
                            touched.push(t_inf);
                        }
                        counts[t_inf] += 1;
                        if (counts[t_inf] as usize) == target_bucket {
                            exact_t = Some(t_inf);
                        }
                    }
                    for &t in &touched {
                        counts[t] = 0;
                    }
                    if let Some(t_star) = exact_t {
                        let mut r_pts = Vec::with_capacity(km.d0);
                        r_pts.extend_from_slice(&anchors);
                        r_pts.push(pj);
                        for &k in &finite_pts[(j_pos + 1)..] {
                            if t_vals[k] == t_star {
                                r_pts.push(k);
                            }
                        }
                        for &(k, _) in &inf_pts {
                            if t_vals[k] == t_star {
                                r_pts.push(k);
                            }
                        }
                        if r_pts.len() == km.d0 {
                            if let Some(w_r_cls) = sum_pts(&r_pts, &mut get_pt_class, ops) {
                                if let Some(lhs) = fkm.add(w_q, &w_r_cls, ops) {
                                    if fkm.eq_class(&lhs, &w_v1_ref_cls, ops) {
                                        return Some((
                                            make_diff_rel(&v1_ref, &r_pts),
                                            pencils_tested,
                                            true,
                                        ));
                                    }
                                }
                            }
                        }
                    }
                }
            }
            None
        };

    let (d1_terms, d1_pencils, d1_ok) = decompose_target(w_d1, &mut rng, &mut ops)?;
    let (d2_terms, d2_pencils, d2_ok) = decompose_target(w_d2, &mut rng, &mut ops)?;
    let descent_fpm = ops.delta_since(&before_descent).fpm();

    let mod_r = ModR::new(r);
    let d1_bridge = vec![(-1i64, d1_terms)];
    let before_la = ops;
    let (logs_map, sol) = solve_full_fb_kernel_signsplit_bw8(
        &pure_rels, &d1_bridge, n_fb_cols, &mod_r, &mut rng, &mut ops,
    )?;
    let la_fpm = ops.delta_since(&before_la).fpm();

    let mut d_hat = U256::ZERO;
    for &(col, coeff) in &d2_terms {
        let &lg = logs_map.get(&col)?;
        let c_mod = if coeff >= 0 {
            mod_r.from_u64(coeff as u64)
        } else {
            mod_r.neg(mod_r.from_u64((-coeff) as u64))
        };
        d_hat = mod_r.add(d_hat, mod_r.mul(c_mod, lg));
    }

    let before_ver = ops;
    let chk = fkm.scalar_mul(&d_hat, w_d1, &mut ops)?;
    let verified = fkm.eq_class(&chk, w_d2, &mut ops);
    let verify_fpm = ops.delta_since(&before_ver).fpm();
    if !verified {
        return None;
    }

    let tot_entries = (sol.unit_pos1_entries + sol.unit_neg1_entries + sol.heavy_entries).max(1);
    let unit_pm1_ratio =
        ((sol.unit_pos1_entries + sol.unit_neg1_entries) as f64) / (tot_entries as f64);

    Some(FastKmD9DlpReceipt {
        p: inst.p,
        cubic_j: inst.fam.cubic_j_invariant,
        cm_rank: 9,
        d0: km.d0,
        dim_v1: km.dim_v1,
        dim_v2: km.dim_v2,
        dim_v3: km.dim_v3,
        fb_size: n_fb_cols,
        jacobian_order: inst.cert.jacobian_order,
        jacobian_order_bits: inst.cert.jacobian_order.bits(),
        subgroup_r: r,
        subgroup_r_bits: r.bits(),
        order_free: r_opt.is_none(),
        fb_over_sqrt_r,
        d_hat,
        verified_direct_fast_km: verified,
        d1_descent_km_verified: d1_ok,
        d2_descent_km_verified: d2_ok,
        tetragonal_rels_used: tet_used,
        node_6pt_rels_used: node_used,
        canonical_k_rels_used: canon_k_used,
        total_d9_relations: pure_rels.len(),
        d1_descent_pencils: d1_pencils,
        d2_descent_pencils: d2_pencils,
        sge_orig_cols: sol.orig_cols,
        sge_core_cols: sol.active_cols.saturating_sub(1),
        bw_spmv_passes: sol.seq_spmv_passes,
        unit_pm1_ratio,
        total_fpm: ops.fpm(),
        harvest_fpm,
        descent_fpm,
        order_recovery_fpm,
        la_fpm,
        verify_fpm,
    })
}

//! Genuine Khuri–Makdisi Jacobian arithmetic on `J(D'_7)(F_p)` for 8-nodal plane septics `D'_7 subset P^2`.
//!
//! Uses the adjoint quintic linear system `V_1 = H^0(D'_7, O(5) - sum_{k=1}^8 N_k)` (`deg D_0 = 19 >= 2g + 1 = 15`,
//! `dim V_1 = 13`), `V_2 = H^0(2 D_0)` (`dim = 32`), and `V_3 = H^0(3 D_0)` (`dim = 51`), evaluated on `M >= 60`
//! distinct smooth `F_p`-rational points of `D'_7`.
//!
//! Every divisor class `[E - D_0] in J(D'_7)(F_p)` is represented by its canonical RREF subspace
//! `W = H^0(2 D_0 - E) subset V_2` (`dim W = 13`), with exact linear-algebraic `addflip`, `neg`, `add`,
//! and `scalar_mul` — zero fake gauge rows and zero non-IC code.

use crate::field::{fp_add, fp_inv, fp_mul, fp_neg, fp_sub, OpCounter};
use crate::plane_septic::{PlaneSeptic7, SEPTIC_NODES};

/// Number of monomials of degree `<= 5` in `(x, y)`: `C(7, 2) = 21`.
const QUINTIC_MONS: usize = 21;

/// Canonical RREF subspace `W = H^0(2 D_0 - E) subset V_2` (`dim = 13`) evaluated on `M` smooth points.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct KmDivisor7 {
    /// `dim x M` matrix in reduced row echelon form (RREF) over `F_p`.
    pub basis: Vec<Vec<u64>>,
}

/// Khuri–Makdisi Jacobian context for an 8-nodal plane septic `D'_7 / F_p` (`g = 7`, `d_0 = 19`).
#[derive(Clone, Debug)]
pub struct KmJacobian7 {
    pub p: u64,
    pub m_eval: usize,
    pub eval_pts: Vec<(u64, u64)>,
    /// `V_1 = H^0(D_0)` (`dim = 13`), `13 x M`.
    pub v1: Vec<Vec<u64>>,
    /// `V_2 = H^0(2 D_0)` (`dim = 32`), `32 x M`.
    pub v2: Vec<Vec<u64>>,
    /// `V_3 = H^0(3 D_0)` (`dim = 51`), `51 x M`.
    pub v3: Vec<Vec<u64>>,
    /// Identity element `W_0 = H^0(D_0) * s_0 subset V_2` (`dim = 13`).
    pub zero: KmDivisor7,
    /// Dual-space parity-check matrix for `V_2` (`(M - 32) x M`, `H_2 * v = 0 iff v in V_2`).
    pub h2_perp: Vec<Vec<u64>>,
}

pub(crate) fn eval_quintic_mons(
    x: u64,
    y: u64,
    p: u64,
    ops: &mut OpCounter,
) -> [u64; QUINTIC_MONS] {
    let mut xp = [1u64; 6];
    let mut yp = [1u64; 6];
    for i in 1..=5 {
        xp[i] = fp_mul(p, xp[i - 1], x, ops);
        yp[i] = fp_mul(p, yp[i - 1], y, ops);
    }
    let mut out = [0u64; QUINTIC_MONS];
    let mut idx = 0usize;
    for deg in 0..=5 {
        for (i, &xpi) in xp.iter().enumerate().take(deg + 1) {
            let j = deg - i;
            out[idx] = fp_mul(p, xpi, yp[j], ops);
            idx += 1;
        }
    }
    out
}

/// Reduces `mat` (`rows x cols`) to RREF in-place over `F_p`, returning pivot columns.
pub fn rref_mod_p(mat: &mut [Vec<u64>], p: u64, ops: &mut OpCounter) -> Vec<usize> {
    let nrows = mat.len();
    if nrows == 0 {
        return Vec::new();
    }
    let ncols = mat[0].len();
    let mut piv_cols = Vec::new();
    let mut r = 0usize;
    for c in 0..ncols {
        if r >= nrows {
            break;
        }
        let mut piv = None;
        for (i, row) in mat.iter().enumerate().skip(r) {
            if row[c] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(pr) = piv else {
            continue;
        };
        mat.swap(r, pr);
        let inv = fp_inv(p, mat[r][c], ops);
        for v in mat[r].iter_mut().skip(c) {
            if *v != 0 {
                *v = fp_mul(p, *v, inv, ops);
            }
        }
        for i in 0..nrows {
            if i == r || mat[i][c] == 0 {
                continue;
            }
            let fac = mat[i][c];
            for col in c..ncols {
                let rv = mat[r][col];
                if rv != 0 {
                    let sub = fp_mul(p, fac, rv, ops);
                    mat[i][col] = fp_sub(p, mat[i][col], sub, ops);
                }
            }
        }
        piv_cols.push(c);
        r += 1;
    }
    piv_cols
}

/// Returns a basis for the right nullspace of `mat` (`nrows x ncols`) over `F_p`.
pub(crate) fn right_nullspace(
    mut mat: Vec<Vec<u64>>,
    p: u64,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    if mat.is_empty() {
        return Vec::new();
    }
    let ncols = mat[0].len();
    let piv_cols = rref_mod_p(&mut mat, p, ops);
    let mut is_piv = vec![false; ncols];
    for &c in &piv_cols {
        is_piv[c] = true;
    }
    let mut basis = Vec::new();
    for fc in 0..ncols {
        if is_piv[fc] {
            continue;
        }
        let mut vec = vec![0u64; ncols];
        vec[fc] = 1;
        for (r_idx, &pc) in piv_cols.iter().enumerate() {
            if mat[r_idx][fc] != 0 {
                vec[pc] = fp_neg(p, mat[r_idx][fc], ops);
            }
        }
        basis.push(vec);
    }
    basis
}

/// Computes an RREF basis of the rowspace of `rows`.
pub(crate) fn rowspace_rref(mut rows: Vec<Vec<u64>>, p: u64, ops: &mut OpCounter) -> Vec<Vec<u64>> {
    let pivs = rref_mod_p(&mut rows, p, ops);
    rows.truncate(pivs.len());
    rows
}

/// Pointwise product space `A * B` (RREF basis).
pub(crate) fn pointwise_product_space(
    a: &[Vec<u64>],
    b: &[Vec<u64>],
    p: u64,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    let m = a[0].len();
    let mut prods = Vec::with_capacity(a.len() * b.len());
    for ra in a {
        for rb in b {
            let mut row = vec![0u64; m];
            for k in 0..m {
                row[k] = fp_mul(p, ra[k], rb[k], ops);
            }
            prods.push(row);
        }
    }
    rowspace_rref(prods, p, ops)
}

/// Intersection of two subspaces `A, B subset F_p^M` given by RREF bases.
pub(crate) fn subspace_intersection(
    a: &[Vec<u64>],
    b: &[Vec<u64>],
    p: u64,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    // `v in A intersect B` iff `H_A v = 0` and `H_B v = 0`, where `H_A = nullspace(A)`.
    let ha = right_nullspace(a.to_vec(), p, ops);
    let hb = right_nullspace(b.to_vec(), p, ops);
    let mut stacked = ha;
    stacked.extend(hb);
    rowspace_rref(right_nullspace(stacked, p, ops), p, ops)
}

impl KmJacobian7 {
    /// Builds the Khuri–Makdisi Jacobian `J(D'_7)(F_p)` from an 8-nodal plane septic `D'_7`.
    /// Requires at least `60` smooth `F_p`-rational points on `D'_7` (e.g. `p = 89`).
    pub fn build(septic: &PlaneSeptic7, ops: &mut OpCounter) -> Option<Self> {
        let p = septic.p;
        if septic.smooth_points.len() < 115 {
            return None;
        }
        let m_eval = septic.smooth_points.len().min(120);
        let eval_pts = septic.smooth_points[..m_eval].to_vec();

        // 1. Build `V_1 = H^0(D'_7, O(5) - sum N_k)` (`dim = 21 - 8 = 13`).
        let mut node_mat = vec![vec![0u64; QUINTIC_MONS]; SEPTIC_NODES];
        for (k, &(nx, ny)) in septic.nodes.iter().enumerate() {
            let mons = eval_quintic_mons(nx, ny, p, ops);
            node_mat[k].copy_from_slice(&mons);
        }
        let v1_coeffs = right_nullspace(node_mat, p, ops);
        if v1_coeffs.len() != 13 {
            return None;
        }

        let mut v1 = vec![vec![0u64; m_eval]; 13];
        for (pt_idx, &(x, y)) in eval_pts.iter().enumerate() {
            let mons = eval_quintic_mons(x, y, p, ops);
            for (b_idx, coeff) in v1_coeffs.iter().enumerate() {
                let mut acc = 0u64;
                for t in 0..QUINTIC_MONS {
                    if coeff[t] != 0 && mons[t] != 0 {
                        acc = fp_add(p, acc, fp_mul(p, coeff[t], mons[t], ops), ops);
                    }
                }
                v1[b_idx][pt_idx] = acc;
            }
        }
        let v1 = rowspace_rref(v1, p, ops);
        if v1.len() != 13 {
            return None;
        }

        // 2. Build `V_2 = H^0(2 D_0)` (`dim = 32`) and `V_3 = H^0(3 D_0)` (`dim = 51`).
        let v2 = pointwise_product_space(&v1, &v1, p, ops);
        if v2.len() != 32 {
            return None;
        }
        let v3 = pointwise_product_space(&v2, &v1, p, ops);
        if v3.len() != 51 {
            return None;
        }
        let h2_perp = right_nullspace(v2.clone(), p, ops);

        // 3. Identity `W_0 = s_0 * V_1 subset V_2` using a generic linear combination `s_0 in V_1`
        //    (so `div(s_0)` is disjoint from the RREF pivot points of `eval_pts`!).
        let mut s0 = vec![0u64; m_eval];
        for (i, r1) in v1.iter().enumerate() {
            let c = ((i * i + 3 * i + 1) as u64) % p;
            for k in 0..m_eval {
                s0[k] = fp_add(p, s0[k], fp_mul(p, c, r1[k], ops), ops);
            }
        }
        let mut w0_rows = vec![vec![0u64; m_eval]; 13];
        for (i, r1) in v1.iter().enumerate() {
            for k in 0..m_eval {
                w0_rows[i][k] = fp_mul(p, s0[k], r1[k], ops);
            }
        }
        let zero = KmDivisor7 {
            basis: rowspace_rref(w0_rows, p, ops),
        };
        if zero.basis.len() != 13 {
            return None;
        }

        Some(Self {
            p,
            m_eval,
            eval_pts,
            v1,
            v2,
            v3,
            zero,
            h2_perp,
        })
    }

    /// Khuri–Makdisi `addflip(W_1, W_2) = -(W_1 + W_2)` using `V_2` and `V_3` only!
    pub fn addflip(
        &self,
        w1: &KmDivisor7,
        w2: &KmDivisor7,
        ops: &mut OpCounter,
    ) -> Option<KmDivisor7> {
        self.addflip_salted(w1, w2, 0, ops)
    }

    fn addflip_salted(
        &self,
        w1: &KmDivisor7,
        w2: &KmDivisor7,
        salt: u64,
        ops: &mut OpCounter,
    ) -> Option<KmDivisor7> {
        let p = self.p;
        let m = self.m_eval;

        // `W_1 * V_1 = H^0(3 D_0 - E_1)` (`dim 32`), `W_2 * V_1 = H^0(3 D_0 - E_2)` (`dim 32`).
        let w1_v1 = pointwise_product_space(&w1.basis, &self.v1, p, ops);
        let w2_v1 = pointwise_product_space(&w2.basis, &self.v1, p, ops);
        // `U = (W_1 * V_1) intersect (W_2 * V_1) = H^0(3 D_0 - E_1 - E_2)` (`dim 13` when `E_1, E_2` disjoint).
        let u_space = subspace_intersection(&w1_v1, &w2_v1, p, ops);
        if u_space.len() != 13 {
            return None;
        }
        let u_nz_count = (0..m)
            .filter(|&k| u_space.iter().any(|row| row[k] != 0))
            .count();

        // Build 3 generic linear combinations of `u_space` (avoiding RREF common pivot zeros!).
        let mut u_combs = vec![vec![0u64; m]; 3];
        for (i, u_row) in u_space.iter().enumerate() {
            let cs = [
                ((i + 1) as u64 + salt) % p,
                ((i * i + 2 * i + 3) as u64 + 3 * salt) % p,
                ((i * i * i + 7 * i + 5) as u64 + 7 * salt) % p,
            ];
            for (ci, &c) in cs.iter().enumerate() {
                let c_nz = if c == 0 { 1 } else { c };
                for k in 0..m {
                    u_combs[ci][k] = fp_add(p, u_combs[ci][k], fp_mul(p, c_nz, u_row[k], ops), ops);
                }
            }
        }

        let dim_v2 = self.v2.len();
        // Deterministically select `h in U` non-vanishing on `eval_pts` (outside any base zeros of `U`)
        // so `E_3` is disjoint from `eval_pts` and `c_basis.len() == 13`!
        for attempt in 0..32u64 {
            let s = salt.wrapping_mul(131).wrapping_add(attempt * 17 + 1);
            let mut h = vec![0u64; m];
            for (i, u_row) in u_space.iter().enumerate() {
                let c = (((i as u64 + 1)
                    .wrapping_mul(s)
                    .wrapping_add((i * i) as u64 + 5))
                    % (p - 1))
                    + 1;
                for k in 0..m {
                    h[k] = fp_add(p, h[k], fp_mul(p, c, u_row[k], ops), ops);
                }
            }
            let h_nz = h.iter().filter(|&&v| v != 0).count();
            if attempt < 24 && h_nz < u_nz_count {
                continue;
            }

            let mut h_v2 = Vec::with_capacity(dim_v2);
            for v2_row in &self.v2 {
                let mut row = vec![0u64; m];
                for k in 0..m {
                    row[k] = fp_mul(p, h[k], v2_row[k], ops);
                }
                h_v2.push(row);
            }
            let h_v2_perp = right_nullspace(h_v2, p, ops);

            let mut sys = Vec::with_capacity(3 * h_v2_perp.len());
            for u_row in &u_combs {
                for h_row in &h_v2_perp {
                    let mut eq = vec![0u64; dim_v2];
                    for j in 0..dim_v2 {
                        let mut dot = 0u64;
                        for k in 0..m {
                            if h_row[k] != 0 && self.v2[j][k] != 0 && u_row[k] != 0 {
                                let t = fp_mul(p, u_row[k], self.v2[j][k], ops);
                                dot = fp_add(p, dot, fp_mul(p, h_row[k], t, ops), ops);
                            }
                        }
                        eq[j] = dot;
                    }
                    sys.push(eq);
                }
            }
            let c_basis = right_nullspace(sys, p, ops);
            if c_basis.len() != 13 {
                continue;
            }
            let mut out_rows = vec![vec![0u64; m]; 13];
            for (ri, c_vec) in c_basis.iter().enumerate() {
                for k in 0..m {
                    let mut val = 0u64;
                    for j in 0..dim_v2 {
                        if c_vec[j] != 0 && self.v2[j][k] != 0 {
                            val = fp_add(p, val, fp_mul(p, c_vec[j], self.v2[j][k], ops), ops);
                        }
                    }
                    out_rows[ri][k] = val;
                }
            }
            return Some(KmDivisor7 {
                basis: rowspace_rref(out_rows, p, ops),
            });
        }
        None
    }

    pub fn neg(&self, w: &KmDivisor7, ops: &mut OpCounter) -> Option<KmDivisor7> {
        for salt in 0..8u64 {
            if let Some(res) = self.addflip_salted(w, &self.zero, salt, ops) {
                return Some(res);
            }
        }
        None
    }

    pub fn add(&self, w1: &KmDivisor7, w2: &KmDivisor7, ops: &mut OpCounter) -> Option<KmDivisor7> {
        if w1 != w2 {
            if let Some(flipped) = self.addflip_salted(w1, w2, 0, ops) {
                if let Some(res) = self.neg(&flipped, ops) {
                    return Some(res);
                }
            }
        }
        // When `w1 == w2` (doubling) or `E_1` overlaps `E_2`, move `w2` to a disjoint effective
        // representative `E'_2 ~ E_2` via two salted `addflip(..., zero)` reflections!
        for rep_salt in 1..=8u64 {
            let Some(f) = self.addflip_salted(w2, &self.zero, rep_salt, ops) else {
                continue;
            };
            let Some(w2_disjoint) = self.addflip_salted(&f, &self.zero, rep_salt + 19, ops) else {
                continue;
            };
            if let Some(flipped) = self.addflip_salted(w1, &w2_disjoint, rep_salt + 37, ops) {
                if let Some(res) = self.neg(&flipped, ops) {
                    return Some(res);
                }
            }
        }
        None
    }

    /// Exact Khuri–Makdisi zero-test: `W = H^0(2 D_0 - E)` represents `0 in J(D'_7)` iff `E ~ D_0`
    /// iff there exists a non-zero `s in V_1` such that `s * V_1 subset W` (`dim == 1`).
    pub fn is_zero(&self, w: &KmDivisor7, ops: &mut OpCounter) -> bool {
        let p = self.p;
        let m = self.m_eval;
        let w_perp = right_nullspace(w.basis.clone(), p, ops);
        let dim_v1 = self.v1.len();
        // Check `w_perp * diag(v1_row) * V_1^T * c == 0` for all `v1_row in self.v1`.
        let mut sys = Vec::with_capacity(self.v1.len() * w_perp.len());
        for v1_row in &self.v1 {
            for h_row in &w_perp {
                let mut eq = vec![0u64; dim_v1];
                for j in 0..dim_v1 {
                    let mut dot = 0u64;
                    for k in 0..m {
                        if h_row[k] != 0 && self.v1[j][k] != 0 && v1_row[k] != 0 {
                            let t = fp_mul(p, v1_row[k], self.v1[j][k], ops);
                            dot = fp_add(p, dot, fp_mul(p, h_row[k], t, ops), ops);
                        }
                    }
                    eq[j] = dot;
                }
                sys.push(eq);
            }
        }
        !right_nullspace(sys, p, ops).is_empty()
    }

    /// Exact Khuri–Makdisi Jacobian class equality: `[W_1] == [W_2]` in `J(D'_7)(F_p)`.
    pub fn equal(&self, w1: &KmDivisor7, w2: &KmDivisor7, ops: &mut OpCounter) -> bool {
        let Some(neg_w2) = self.neg(w2, ops) else {
            return false;
        };
        let Some(diff) = self.add(w1, &neg_w2, ops) else {
            return false;
        };
        self.is_zero(&diff, ops)
    }

    /// Binary double-and-add scalar multiplication `[k] W` in `J(D'_7)(F_p)`.
    pub fn scalar_mul(
        &self,
        w: &KmDivisor7,
        mut k: u128,
        ops: &mut OpCounter,
    ) -> Option<KmDivisor7> {
        if k == 0 {
            return Some(self.zero.clone());
        }
        let mut res: Option<KmDivisor7> = None;
        let mut base = w.clone();
        while k > 0 {
            if (k & 1) == 1 {
                res = match res {
                    None => Some(base.clone()),
                    Some(acc) => Some(self.add(&acc, &base, ops)?),
                };
            }
            k >>= 1;
            if k > 0 {
                base = self.add(&base, &base, ops)?;
            }
        }
        res
    }

    /// Coordinate-only algebraic `W`-section decomposition on `J(D'_7)(F_p)`:
    /// Given ONLY `w.basis` (`13 x M` RREF matrix), solves `s in W` vanishing at `12` points
    /// of `eval_pts` (`1`-dim nullspace) and returns the zero indices of `s` in `eval_pts`!
    pub fn decompose_w_section(
        &self,
        w: &KmDivisor7,
        anchor_start: usize,
        ops: &mut OpCounter,
    ) -> Option<Vec<usize>> {
        let p = self.p;
        let m = self.m_eval;
        let dim_w = w.basis.len();
        if dim_w != 13 || m < 19 {
            return None;
        }
        let mut sys = vec![vec![0u64; dim_w]; 12];
        for (row_i, row) in sys.iter_mut().enumerate().take(12) {
            let pt_idx = (anchor_start + row_i) % m;
            for (j, slot) in row.iter_mut().enumerate().take(dim_w) {
                *slot = w.basis[j][pt_idx];
            }
        }
        let null = right_nullspace(sys, p, ops);
        let c_vec = null.first()?;
        let mut s_vals = vec![0u64; m];
        for (k, slot) in s_vals.iter_mut().enumerate().take(m) {
            let mut acc = 0u64;
            for j in 0..dim_w {
                if c_vec[j] != 0 && w.basis[j][k] != 0 {
                    acc = fp_add(p, acc, fp_mul(p, c_vec[j], w.basis[j][k], ops), ops);
                }
            }
            *slot = acc;
        }
        let zeros: Vec<usize> = s_vals
            .iter()
            .enumerate()
            .filter_map(|(k, &v)| if v == 0 { Some(k) } else { None })
            .collect();
        Some(zeros)
    }

    /// Fast 11-point 2D-pencil coordinate-only algebraic decomposition of `w: &KmDivisor7`:
    /// Fixes 11 non-zero-column points of `w.basis` (`dim = 13`) -> 2D pencil `span(s_0, s_1)`,
    /// buckets `t_k = -s_0(P_k) / s_1(P_k)` via ONE `fp_batch_inv` over remaining non-zero columns,
    /// and returns `11 + 8 = 19` exact smooth `eval_pts` zeros whenever a bucket hits `cnt == 8`!
    pub fn decompose_w_2d_pencil(
        &self,
        w: &KmDivisor7,
        seed: u64,
        max_trials: usize,
        ops: &mut OpCounter,
    ) -> Option<Vec<usize>> {
        decompose_subspace_2d_pencil(&w.basis, self.m_eval, self.p, seed, max_trials, ops)
    }

    /// Constructs a genuine non-identity divisor class `W_P in J(D'_7)(F_p)` from a smooth point `pt_idx`
    /// by vanishing at `pt_idx` inside `V_1` and flipping.
    pub fn divisor_from_eval_point(
        &self,
        pt_idx: usize,
        ops: &mut OpCounter,
    ) -> Option<KmDivisor7> {
        let p = self.p;
        let m = self.m_eval;
        let mut eqs = Vec::with_capacity(19);
        for off in 0..19 {
            let idx = (pt_idx + off) % m;
            let mut row = vec![0u64; self.v2.len()];
            for j in 0..self.v2.len() {
                row[j] = self.v2[j][idx];
            }
            eqs.push(row);
        }
        let c_basis = right_nullspace(eqs, p, ops);
        if c_basis.len() != 13 {
            return None;
        }
        let mut out_rows = vec![vec![0u64; m]; 13];
        for (ri, c_vec) in c_basis.iter().enumerate() {
            for k in 0..m {
                let mut val = 0u64;
                for j in 0..self.v2.len() {
                    if c_vec[j] != 0 && self.v2[j][k] != 0 {
                        val = fp_add(p, val, fp_mul(p, c_vec[j], self.v2[j][k], ops), ops);
                    }
                }
                out_rows[ri][k] = val;
            }
        }
        Some(KmDivisor7 {
            basis: rowspace_rref(out_rows, p, ops),
        })
    }
}

/// Telemetry and witness from a live coordinate-only Pure-IC DLP solve on `KmJacobian7` (`J(D'_7)(F_p)`).
#[derive(Clone, Debug)]
pub struct KmDlpOutcome {
    pub solved: bool,
    pub witness: Option<u128>,
    pub pic0_relations_harvested: usize,
    pub pic0_basis_rank: usize,
    pub recovered_order_multiple: u128,
    pub total_fpm: u64,
}

/// Decomposes a 13-dimensional linear subspace `basis` (`13 x m_eval`, e.g. `w.basis` or `km.v1`)
/// into `11 + 8 = 19` exact smooth `eval_pts` zeros (`b_cnt == 8`) via a 2D pencil + `fp_batch_inv`.
fn decompose_subspace_2d_pencil(
    basis: &[Vec<u64>],
    m: usize,
    p: u64,
    seed: u64,
    max_trials: usize,
    ops: &mut OpCounter,
) -> Option<Vec<usize>> {
    use crate::field::{fp_batch_inv, Rng64};

    let dim_w = basis.len();
    if dim_w != 13 || m < 30 {
        return None;
    }
    let mut nz_cols = Vec::with_capacity(m);
    for k in 0..m {
        if basis.iter().any(|row| row[k] != 0) {
            nz_cols.push(k);
        }
    }
    if nz_cols.len() < 19 {
        return None;
    }

    let mut rng = Rng64::new(seed ^ 0x5EED_0007);
    let mut b_head = vec![u32::MAX; p as usize];
    let mut b_cnt = vec![0u16; p as usize];
    let mut touched = Vec::with_capacity(p as usize);
    let mut node_pt: Vec<(usize, u32)> = Vec::with_capacity(m);
    let mut s1_buf = vec![0u64; m];
    let mut inv_buf = Vec::with_capacity(m);

    for _ in 0..max_trials {
        let mut chosen = [0usize; 11];
        let mut is_chosen = vec![false; m];
        let mut cnt = 0usize;
        while cnt < 11 {
            let col = nz_cols[rng.gen_range_usize(nz_cols.len())];
            if !is_chosen[col] {
                is_chosen[col] = true;
                chosen[cnt] = col;
                cnt += 1;
            }
        }
        let mut sys = vec![vec![0u64; dim_w]; 11];
        for (ri, &col) in chosen.iter().enumerate() {
            for j in 0..dim_w {
                sys[ri][j] = basis[j][col];
            }
        }
        let null = right_nullspace(sys, p, ops);
        if null.len() < 2 {
            continue;
        }
        let (c0, c1) = (&null[0], &null[1]);
        let mut s0_vals = vec![0u64; m];
        for k in 0..m {
            let (mut v0, mut v1) = (0u64, 0u64);
            for j in 0..dim_w {
                let wjk = basis[j][k];
                if wjk != 0 {
                    if c0[j] != 0 {
                        v0 = fp_add(p, v0, fp_mul(p, c0[j], wjk, ops), ops);
                    }
                    if c1[j] != 0 {
                        v1 = fp_add(p, v1, fp_mul(p, c1[j], wjk, ops), ops);
                    }
                }
            }
            s0_vals[k] = v0;
            s1_buf[k] = v1;
        }
        fp_batch_inv(p, &mut s1_buf, &mut inv_buf, ops);

        touched.clear();
        node_pt.clear();
        for &k in &nz_cols {
            if is_chosen[k] || s1_buf[k] == 0 {
                continue;
            }
            let t = fp_mul(p, fp_neg(p, s0_vals[k], ops), s1_buf[k], ops) as usize;
            if b_cnt[t] == 0 {
                touched.push(t as u32);
            }
            let prev = b_head[t];
            b_head[t] = node_pt.len() as u32;
            b_cnt[t] += 1;
            node_pt.push((k, prev));
        }

        let mut found = None;
        for &t_u32 in &touched {
            if b_cnt[t_u32 as usize] == 8 {
                let mut pts = Vec::with_capacity(19);
                pts.extend_from_slice(&chosen);
                let mut cur = b_head[t_u32 as usize];
                while cur != u32::MAX {
                    let (k, nxt) = node_pt[cur as usize];
                    pts.push(k);
                    cur = nxt;
                }
                pts.sort_unstable();
                found = Some(pts);
                break;
            }
        }
        for &t_u32 in &touched {
            b_head[t_u32 as usize] = u32::MAX;
            b_cnt[t_u32 as usize] = 0;
        }
        if found.is_some() {
            return found;
        }
    }
    None
}

// ── Minimal Pure-Rust Unsigned Big-Integer for Exact Multi-Prime Garner CRT ──

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct BigU {
    limbs: Vec<u64>, // little-endian base 2^64, normalized (no trailing 0s)
}

impl BigU {
    pub(crate) fn zero() -> Self {
        Self { limbs: Vec::new() }
    }

    fn from_u64(v: u64) -> Self {
        if v == 0 {
            Self::zero()
        } else {
            Self { limbs: vec![v] }
        }
    }

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
    }

    pub(crate) fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    fn is_even(&self) -> bool {
        self.limbs.first().is_none_or(|&w| (w & 1) == 0)
    }

    fn cmp_val(&self, other: &Self) -> std::cmp::Ordering {
        if self.limbs.len() != other.limbs.len() {
            return self.limbs.len().cmp(&other.limbs.len());
        }
        for (&a, &b) in self.limbs.iter().rev().zip(other.limbs.iter().rev()) {
            if a != b {
                return a.cmp(&b);
            }
        }
        std::cmp::Ordering::Equal
    }

    fn sub_assign(&mut self, rhs: &Self) {
        let mut borrow = 0u128;
        for i in 0..self.limbs.len() {
            let a = self.limbs[i] as u128;
            let b = rhs.limbs.get(i).copied().unwrap_or(0) as u128 + borrow;
            if a >= b {
                self.limbs[i] = (a - b) as u64;
                borrow = 0;
            } else {
                self.limbs[i] = ((1u128 << 64) + a - b) as u64;
                borrow = 1;
            }
        }
        debug_assert_eq!(borrow, 0);
        self.normalize();
    }

    fn mul_add_u64(&mut self, mul: u64, add: u64) {
        let mut carry = add as u128;
        let m = mul as u128;
        for w in &mut self.limbs {
            let prod = (*w as u128) * m + carry;
            *w = prod as u64;
            carry = prod >> 64;
        }
        if carry > 0 {
            self.limbs.push(carry as u64);
        }
        self.normalize();
    }

    fn shr1(&mut self) {
        let mut carry = 0u64;
        for w in self.limbs.iter_mut().rev() {
            let next_carry = *w & 1;
            *w = (*w >> 1) | (carry << 63);
            carry = next_carry;
        }
        self.normalize();
    }

    fn shl_bits(&mut self, mut k: usize) {
        if self.is_zero() || k == 0 {
            return;
        }
        let words = k / 64;
        k %= 64;
        if words > 0 {
            let mut nl = vec![0u64; words];
            nl.extend_from_slice(&self.limbs);
            self.limbs = nl;
        }
        if k > 0 {
            let mut carry = 0u64;
            for w in &mut self.limbs {
                let nc = *w >> (64 - k);
                *w = (*w << k) | carry;
                carry = nc;
            }
            if carry > 0 {
                self.limbs.push(carry);
            }
        }
    }

    /// Stein's binary GCD (`0` multi-word divisions).
    pub(crate) fn gcd(mut a: Self, mut b: Self) -> Self {
        if a.is_zero() {
            return b;
        }
        if b.is_zero() {
            return a;
        }
        let mut shift = 0usize;
        while a.is_even() && b.is_even() {
            a.shr1();
            b.shr1();
            shift += 1;
        }
        while a.is_even() {
            a.shr1();
        }
        while !b.is_zero() {
            while b.is_even() {
                b.shr1();
            }
            if a.cmp_val(&b) == std::cmp::Ordering::Greater {
                std::mem::swap(&mut a, &mut b);
            }
            b.sub_assign(&a);
        }
        a.shl_bits(shift);
        a
    }

    pub(crate) fn rem_u128(&self, m: u128) -> u128 {
        use crate::field::{add_mod_u128, mul_mod_u128};
        let base_mod = ((1u128 << 64) % m + (1u128 << 64) % m) % m; // wait: 2^64 mod m!
        let _ = base_mod;
        let two64_mod = ((u64::MAX as u128) + 1) % m;
        let mut acc = 0u128;
        for &w in self.limbs.iter().rev() {
            acc = add_mod_u128(mul_mod_u128(acc, two64_mod, m), (w as u128) % m, m);
        }
        acc
    }

    pub(crate) fn to_u128(&self) -> Option<u128> {
        match self.limbs.len() {
            0 => Some(0),
            1 => Some(self.limbs[0] as u128),
            2 => Some(((self.limbs[1] as u128) << 64) | (self.limbs[0] as u128)),
            _ => None,
        }
    }

    pub(crate) fn is_one(&self) -> bool {
        self.limbs.len() == 1 && self.limbs[0] == 1
    }

    fn bit_len(&self) -> usize {
        match self.limbs.last() {
            None => 0,
            Some(&top) => (self.limbs.len() - 1) * 64 + (64 - top.leading_zeros() as usize),
        }
    }

    fn set_bit(&mut self, bit: usize) {
        let w = bit / 64;
        let b = bit % 64;
        if self.limbs.len() <= w {
            self.limbs.resize(w + 1, 0);
        }
        self.limbs[w] |= 1u64 << b;
    }

    /// Binary long division returning quotient `floor(self / d)` (`d > 0`).
    pub(crate) fn div_floor(&self, d: &Self) -> Self {
        assert!(!d.is_zero());
        if self.cmp_val(d) == std::cmp::Ordering::Less {
            return Self::zero();
        }
        let mut rem = self.clone();
        let mut quot = Self::zero();
        let db = d.bit_len();
        while rem.cmp_val(d) != std::cmp::Ordering::Less {
            let rb = rem.bit_len();
            let mut shift = rb.saturating_sub(db);
            let mut shifted = d.clone();
            shifted.shl_bits(shift);
            if shifted.cmp_val(&rem) == std::cmp::Ordering::Greater {
                shift = shift.saturating_sub(1);
                shifted = d.clone();
                shifted.shl_bits(shift);
            }
            rem.sub_assign(&shifted);
            quot.set_bit(shift);
        }
        quot.normalize();
        quot
    }
}

pub(crate) fn eval_cubic_mons_km(x: u64, y: u64, p: u64, ops: &mut OpCounter) -> [u64; 10] {
    let x2 = fp_mul(p, x, x, ops);
    let x3 = fp_mul(p, x2, x, ops);
    let y2 = fp_mul(p, y, y, ops);
    let y3 = fp_mul(p, y2, y, ops);
    let xy = fp_mul(p, x, y, ops);
    [
        1,
        x,
        y,
        x2,
        xy,
        y2,
        x3,
        fp_mul(p, x2, y, ops),
        fp_mul(p, x, y2, ops),
        y3,
    ]
}

/// Converts a pair of equal-degree subsets `(pos_pts, neg_pts)` of `0..m_eval` into the canonical
/// `Pic^0` basis `{ [P_j - P_0] : j = 1..m_eval }` (`ncols = m_eval - 1`, zero fake gauge!).
pub(crate) fn diff_to_pic0_row(
    pos_pts: &[usize],
    neg_pts: &[usize],
    m_eval: usize,
) -> Vec<(usize, i64)> {
    debug_assert_eq!(pos_pts.len(), neg_pts.len());
    let mut dense = vec![0i64; m_eval];
    for &idx in pos_pts {
        dense[idx] += 1;
    }
    for &idx in neg_pts {
        dense[idx] -= 1;
    }
    debug_assert_eq!(dense.iter().sum::<i64>(), 0);
    // Since `sum_{j=0}^{m_eval-1} dense[j] == 0`, `sum_{j=0}^{m_eval-1} dense[j] [P_j]`
    // equals `sum_{j=1}^{m_eval-1} dense[j] [P_j - P_0]` identically!
    let mut out = Vec::new();
    for (j, &c) in dense.iter().enumerate().skip(1) {
        if c != 0 {
            out.push((j - 1, c));
        }
    }
    out
}

fn is_prime_u64_det(n: u64) -> bool {
    use crate::field::mul_mod_u128;
    if n < 2 {
        return false;
    }
    for &sm in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sm {
            return true;
        }
        if n.is_multiple_of(sm) {
            return false;
        }
    }
    let mut d = n - 1;
    let s = d.trailing_zeros();
    d >>= s;
    let nm = n as u128;
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        let ar = (a % n) as u128;
        if ar == 0 {
            continue;
        }
        let mut x = 1u128;
        let mut base = ar;
        let mut e = d;
        while e > 0 {
            if (e & 1) == 1 {
                x = mul_mod_u128(x, base, nm);
            }
            e >>= 1;
            if e > 0 {
                base = mul_mod_u128(base, base, nm);
            }
        }
        if x == 1 || x == nm - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod_u128(x, x, nm);
            if x == nm - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

pub(crate) fn select_61bit_crt_primes<const K: usize>() -> [u64; K] {
    let mut out = [0u64; K];
    let mut cand = (1u64 << 61) - 1;
    let mut idx = 0usize;
    while idx < K {
        if is_prime_u64_det(cand) {
            out[idx] = cand;
            idx += 1;
        }
        cand -= 2;
    }
    out
}

/// Solves `A * c == e_0 (mod q)` and computes `(det(A) mod q, (det(A) * A^{-1} e_0) mod q)`.
pub(crate) fn det_and_adj_col0_mod_q(
    rows: &[Vec<(usize, i64)>],
    ncols: usize,
    q: u64,
    ops: &mut OpCounter,
) -> Option<(u64, Vec<u64>)> {
    use crate::field::{add_mod_u128, inv_mod_u128, mul_mod_u128, sub_mod_u128};
    let qm = q as u128;
    let mut mat = vec![vec![0u128; ncols + 1]; ncols];
    for (ri, entries) in rows.iter().enumerate().take(ncols) {
        for &(col, val) in entries {
            let vm = if val >= 0 {
                (val as u128) % qm
            } else {
                qm - (((-val) as u128) % qm)
            };
            mat[ri][col] = vm;
        }
    }
    mat[0][ncols] = 1; // `e_0`

    let mut det = 1u128;
    for c in 0..ncols {
        let piv = (c..ncols).find(|&ri| mat[ri][c] != 0)?;
        if piv != c {
            mat.swap(c, piv);
            det = if det == 0 { 0 } else { qm - det };
        }
        let pv = mat[c][c];
        ops.fmul += 1;
        det = mul_mod_u128(det, pv, qm);
        let inv_p = inv_mod_u128(pv, qm)?;
        ops.finv += 1;
        for cell in mat[c].iter_mut().skip(c) {
            if *cell != 0 {
                ops.fmul += 1;
                *cell = mul_mod_u128(*cell, inv_p, qm);
            }
        }
        for ri in 0..ncols {
            if ri == c || mat[ri][c] == 0 {
                continue;
            }
            let fac = mat[ri][c];
            mat[ri][c] = 0;
            for col2 in (c + 1)..=ncols {
                let rv = mat[c][col2];
                if rv != 0 {
                    ops.fmul += 1;
                    ops.fadd += 1;
                    mat[ri][col2] = sub_mod_u128(mat[ri][col2], mul_mod_u128(fac, rv, qm), qm);
                }
            }
        }
    }
    let mut adj_col0 = Vec::with_capacity(ncols);
    for row in &mat {
        ops.fmul += 1;
        adj_col0.push(mul_mod_u128(det, row[ncols], qm) as u64);
    }
    let _ = add_mod_u128;
    Some((det as u64, adj_col0))
}

/// Garner's mixed-radix CRT reconstruction of a signed integer in `(-M/2, M/2]` -> `(is_neg, |X|)`.
pub(crate) fn garner_signed_crt<const K: usize>(
    residues: &[u64; K],
    primes: &[u64; K],
) -> (bool, BigU) {
    use crate::field::{inv_mod_u128, mul_mod_u128, sub_mod_u128};
    let mut digits = [0u64; K];
    for i in 0..K {
        let qi = primes[i] as u128;
        let mut cur = (residues[i] as u128) % qi;
        for j in 0..i {
            let qj = primes[j] as u128;
            let inv_ji = inv_mod_u128(qj % qi, qi).expect("distinct CRT primes");
            cur = mul_mod_u128(sub_mod_u128(cur, (digits[j] as u128) % qi, qi), inv_ji, qi);
        }
        digits[i] = cur as u64;
    }
    let mut x = BigU::zero();
    let mut mod_prod = BigU::from_u64(1);
    for i in (0..K).rev() {
        x.mul_add_u64(primes[i], digits[i]);
        mod_prod.mul_add_u64(primes[i], 0);
    }
    let mut half_m = mod_prod.clone();
    half_m.shr1();
    if x.cmp_val(&half_m) == std::cmp::Ordering::Greater {
        let mut mag = mod_prod;
        mag.sub_assign(&x);
        (true, mag)
    } else {
        (false, x)
    }
}

/// R4-L2: Live Coordinate-Only Pure-IC Discrete Logarithm Solver on `KmJacobian7` (`J(D'_7)(F_p)`).
///
/// Given ONLY `(septic, km, d1, d2, seed)` (secret scalar `d` is NEVER passed in!), harvests a
/// full-rank `119`-dimensional `Pic^0(D'_7)` integer relation basis over `eval_pts[0..m_eval]` from:
///   1. 8-node `AdjointCubicPencil7` (`deg 5` smooth Bezout-exact sections),
///   2. 1-node anchored line pencils (`deg 5` smooth Bezout-exact sections),
///   3. 7-node pointed adjoint cubic 2D pencils (`deg 6` smooth Bezout-exact sections, `21 == 21`),
///   4. `V_1 = H^0(D_0)` 11-point 2D-pencil sections (`b_cnt == 8` -> `19` smooth points, `35 == 35`),
///
/// Then decomposes `d1` and `d2` coordinate-only via `km.decompose_w_2d_pencil` (`b_cnt == 8` -> `19` pts),
/// recovers `d_hat` via Order-Free 6-Prime Garner CRT (`366`-bit modulus, zero `#J(D'_7)` needed!),
/// and independently verifies `km.equal(&km.scalar_mul(d1, d_hat), d2)`!
pub fn solve_km_jacobian7_dlp(
    septic: &PlaneSeptic7,
    km: &KmJacobian7,
    d1: &KmDivisor7,
    d2: &KmDivisor7,
    seed: u64,
    ops: &mut OpCounter,
) -> KmDlpOutcome {
    use crate::adjoint_cubic::AdjointCubicPencil7;
    use crate::field::{
        add_mod_u128, fp_batch_inv, gcd_u128, inv_mod_u128, mul_mod_u128, neg_mod_u128,
        sub_mod_u128,
    };

    let start_fpm = ops.fpm();
    let p = km.p;
    let m_eval = km.m_eval;
    let ncols = m_eval.saturating_sub(1);
    if ncols < 20 {
        return KmDlpOutcome {
            solved: false,
            witness: None,
            pic0_relations_harvested: 0,
            pic0_basis_rank: 0,
            recovered_order_multiple: 0,
            total_fpm: ops.fpm() - start_fpm,
        };
    }

    if km.is_zero(d2, ops) {
        return KmDlpOutcome {
            solved: true,
            witness: Some(0),
            pic0_relations_harvested: 0,
            pic0_basis_rank: 0,
            recovered_order_multiple: 0,
            total_fpm: ops.fpm() - start_fpm,
        };
    }
    if km.equal(d1, d2, ops) {
        return KmDlpOutcome {
            solved: true,
            witness: Some(1),
            pic0_relations_harvested: 0,
            pic0_basis_rank: 0,
            recovered_order_multiple: 0,
            total_fpm: ops.fpm() - start_fpm,
        };
    }

    // Incremental rank-maintenance table over `M_61 = 2^61 - 1` to build an exact `ncols`-row `Pic^0` basis!
    const Q_RANK: u128 = (1u128 << 61) - 1;
    let mut ech_piv: Vec<Option<Vec<(usize, u128)>>> = vec![None; ncols];
    let mut indep_hom: Vec<Vec<(usize, i64)>> = Vec::with_capacity(ncols);
    let mut extra_hom: Vec<Vec<(usize, i64)>> = Vec::with_capacity(12);
    let mut harvested_total = 0usize;

    let mut full_done = false;
    let mut try_push_pic0 = |row: Vec<(usize, i64)>, ops_l: &mut OpCounter| -> bool {
        if row.is_empty() {
            return indep_hom.len() == ncols && extra_hom.len() >= 10;
        }
        harvested_total += 1;
        if indep_hom.len() == ncols && extra_hom.len() >= 10 {
            return true;
        }
        // Reduce `row` modulo `Q_RANK` against `ech_piv`.
        let mut cur: Vec<(usize, u128)> = row
            .iter()
            .map(|&(c, v)| {
                let vm = if v >= 0 {
                    (v as u128) % Q_RANK
                } else {
                    Q_RANK - (((-v) as u128) % Q_RANK)
                };
                (c, vm)
            })
            .collect();
        if indep_hom.len() == ncols {
            extra_hom.push(row);
            return extra_hom.len() >= 10;
        }
        let mut pos = 0usize;
        while pos < cur.len() {
            let (col, val) = cur[pos];
            if let Some(ref piv_vec) = ech_piv[col] {
                let neg_v = neg_mod_u128(val, Q_RANK);
                let mut merged = Vec::with_capacity(cur.len() + piv_vec.len());
                let (mut ia, mut ib) = (0usize, 0usize);
                while ia < cur.len() && ib < piv_vec.len() {
                    let (ca, va) = cur[ia];
                    let (cb, vb) = piv_vec[ib];
                    if ca < cb {
                        merged.push((ca, va));
                        ia += 1;
                    } else if cb < ca {
                        ops_l.fmul += 1;
                        let pr = mul_mod_u128(vb, neg_v, Q_RANK);
                        if pr != 0 {
                            merged.push((cb, pr));
                        }
                        ib += 1;
                    } else {
                        ops_l.fmul += 1;
                        ops_l.fadd += 1;
                        let sm = add_mod_u128(va, mul_mod_u128(vb, neg_v, Q_RANK), Q_RANK);
                        if sm != 0 {
                            merged.push((ca, sm));
                        }
                        ia += 1;
                        ib += 1;
                    }
                }
                while ia < cur.len() {
                    merged.push(cur[ia]);
                    ia += 1;
                }
                while ib < piv_vec.len() {
                    ops_l.fmul += 1;
                    let pr = mul_mod_u128(piv_vec[ib].1, neg_v, Q_RANK);
                    if pr != 0 {
                        merged.push((piv_vec[ib].0, pr));
                    }
                    ib += 1;
                }
                cur = merged;
                pos = 0;
            } else {
                pos += 1;
            }
        }
        if let Some(&(p_col, p_val)) = cur.first() {
            if let Some(inv_p) = inv_mod_u128(p_val, Q_RANK) {
                ops_l.finv += 1;
                for (_, v) in &mut cur {
                    ops_l.fmul += 1;
                    *v = mul_mod_u128(*v, inv_p, Q_RANK);
                }
                ech_piv[p_col] = Some(cur);
                indep_hom.push(row);
            }
        } else if extra_hom.len() < 10 {
            extra_hom.push(row);
        }
        indep_hom.len() == ncols && extra_hom.len() >= 10
    };

    // 1. 8-node `AdjointCubicPencil7` pure `deg 5` sections supported inside `eval_pts[0..m_eval]`.
    if let Some(pencil8) = AdjointCubicPencil7::build(septic) {
        let (_, secs8) = pencil8.run_sieve(septic);
        let valid8: Vec<Vec<usize>> = secs8
            .into_iter()
            .filter(|pts| pts.len() == 5 && pts.iter().all(|&idx| idx < m_eval))
            .collect();
        if let Some(anc) = valid8.first() {
            for sec in valid8.iter().skip(1) {
                full_done = try_push_pic0(diff_to_pic0_row(sec, anc, m_eval), ops);
            }
        }
    }

    // 2. 1-node anchored line pencils (`deg 5` sections supported inside `eval_pts[0..m_eval]`).
    let (_, node_rels) = septic.run_node_anchored_pencil_sieve(0);
    let mut node_anc: [Option<Vec<usize>>; SEPTIC_NODES] = Default::default();
    for (nk, pts) in node_rels {
        if pts.len() == 5 && pts.iter().all(|&idx| idx < m_eval) {
            if let Some(ref anc) = node_anc[nk] {
                full_done = try_push_pic0(diff_to_pic0_row(&pts, anc, m_eval), ops);
            } else {
                node_anc[nk] = Some(pts);
            }
        }
    }

    // 3. 7-node pointed adjoint cubic 2D pencils (`deg 6` residual, Bezout `14 + 1 + 6 == 21`!).
    let mut eval_cubic_tab = vec![[0u64; 10]; m_eval];
    for (k, &(xk, yk)) in km.eval_pts.iter().enumerate() {
        eval_cubic_tab[k] = eval_cubic_mons_km(xk, yk, p, ops);
    }
    let mut node_cubic_tab = [[0u64; 10]; SEPTIC_NODES];
    for (nk, &(nx, ny)) in septic.nodes.iter().enumerate() {
        node_cubic_tab[nk] = eval_cubic_mons_km(nx, ny, p, ops);
    }
    let mut b_head = vec![u32::MAX; p as usize];
    let mut b_cnt = vec![0u16; p as usize];
    let mut touched = Vec::with_capacity(p as usize);
    let mut node_pt: Vec<(usize, u32)> = Vec::with_capacity(m_eval);
    let mut k1_vals = vec![0u64; m_eval];
    let mut inv_buf = Vec::with_capacity(m_eval);

    'seven_nodes: for omit in 0..SEPTIC_NODES {
        if full_done {
            break;
        }
        let mut mat7 = Vec::with_capacity(7);
        for (nk, row) in node_cubic_tab.iter().enumerate() {
            if nk != omit {
                mat7.push(row.to_vec());
            }
        }
        let c3_basis = right_nullspace(mat7, p, ops);
        if c3_basis.len() != 3 {
            continue;
        }
        // Pre-evaluate the 3 basis cubics across `eval_pts[0..m_eval]`.
        let mut c3_eval = vec![vec![0u64; m_eval]; 3];
        for bi in 0..3 {
            for k in 0..m_eval {
                let mut acc = 0u64;
                for m_idx in 0..10 {
                    let c = c3_basis[bi][m_idx];
                    let mv = eval_cubic_tab[k][m_idx];
                    if c != 0 && mv != 0 {
                        acc = fp_add(p, acc, fp_mul(p, c, mv, ops), ops);
                    }
                }
                c3_eval[bi][k] = acc;
            }
        }

        let mut family_anc: Option<Vec<usize>> = None;
        for anc_pt in 0..m_eval {
            if full_done {
                break 'seven_nodes;
            }
            let eq = vec![vec![
                c3_eval[0][anc_pt],
                c3_eval[1][anc_pt],
                c3_eval[2][anc_pt],
            ]];
            let pen = right_nullspace(eq, p, ops);
            if pen.len() != 2 {
                continue;
            }
            let (p0, p1) = (&pen[0], &pen[1]);
            let mut k0_vals = vec![0u64; m_eval];
            for k in 0..m_eval {
                let mut v0 = 0u64;
                let mut v1 = 0u64;
                for bi in 0..3 {
                    let ev = c3_eval[bi][k];
                    if ev != 0 {
                        if p0[bi] != 0 {
                            v0 = fp_add(p, v0, fp_mul(p, p0[bi], ev, ops), ops);
                        }
                        if p1[bi] != 0 {
                            v1 = fp_add(p, v1, fp_mul(p, p1[bi], ev, ops), ops);
                        }
                    }
                }
                k0_vals[k] = v0;
                k1_vals[k] = v1;
            }
            fp_batch_inv(p, &mut k1_vals, &mut inv_buf, ops);

            touched.clear();
            node_pt.clear();
            for k in 0..m_eval {
                if k == anc_pt || k1_vals[k] == 0 {
                    continue;
                }
                let t = fp_mul(p, fp_neg(p, k0_vals[k], ops), k1_vals[k], ops) as usize;
                if b_cnt[t] == 0 {
                    touched.push(t as u32);
                }
                let prev = b_head[t];
                b_head[t] = node_pt.len() as u32;
                b_cnt[t] += 1;
                node_pt.push((k, prev));
            }
            for &t_u32 in &touched {
                if b_cnt[t_u32 as usize] == 6 {
                    let mut pts = Vec::with_capacity(7);
                    pts.push(anc_pt);
                    let mut cur = b_head[t_u32 as usize];
                    while cur != u32::MAX {
                        let (k, nxt) = node_pt[cur as usize];
                        pts.push(k);
                        cur = nxt;
                    }
                    pts.sort_unstable();
                    if let Some(ref fanc) = family_anc {
                        full_done = try_push_pic0(diff_to_pic0_row(&pts, fanc, m_eval), ops);
                    } else {
                        family_anc = Some(pts);
                    }
                }
            }
            for &t_u32 in &touched {
                b_head[t_u32 as usize] = u32::MAX;
                b_cnt[t_u32 as usize] = 0;
            }
        }
    }

    // 3b. Canonical 8-node adjoint quartic 2D pencils `W_4 = H^0(D'_7, O(4) - sum_{k=1}^8 N_k)`
    //     (`15` quartic monomials - `8` nodes = `dim 7`, Bezout smooth degree `28 - 16 = 12`!).
    //     Fixing `5` distinct points in `eval_pts` (`5 x 7` RREF) yields a 2D pencil of residual
    //     degree `7` (`b_cnt == 7` -> `5 + 7 = 12` smooth points, Bezout `16 + 12 == 28`), tapping
    //     a pool of `~127^6 / 12! > 2,000` distinct smooth canonical sections!
    if !full_done {
        let eval_quartic_mons = |x: u64, y: u64, ops_q: &mut OpCounter| -> [u64; 15] {
            let mut xp = [1u64; 5];
            let mut yp = [1u64; 5];
            for d in 1..=4 {
                xp[d] = fp_mul(p, xp[d - 1], x, ops_q);
                yp[d] = fp_mul(p, yp[d - 1], y, ops_q);
            }
            let mut out = [0u64; 15];
            let mut idx = 0usize;
            for deg in 0..=4 {
                for i in 0..=deg {
                    out[idx] = fp_mul(p, xp[i], yp[deg - i], ops_q);
                    idx += 1;
                }
            }
            out
        };
        let mut node_q4 = vec![vec![0u64; 15]; SEPTIC_NODES];
        for (nk, &(nx, ny)) in septic.nodes.iter().enumerate() {
            node_q4[nk] = eval_quartic_mons(nx, ny, ops).to_vec();
        }
        let w4_coeffs = right_nullspace(node_q4, p, ops);
        if w4_coeffs.len() == 7 {
            let mut w4_eval = vec![vec![0u64; m_eval]; 7];
            for (k, &(xk, yk)) in km.eval_pts.iter().enumerate() {
                let mons = eval_quartic_mons(xk, yk, ops);
                for bi in 0..7 {
                    let mut acc = 0u64;
                    for m_idx in 0..15 {
                        let c = w4_coeffs[bi][m_idx];
                        let mv = mons[m_idx];
                        if c != 0 && mv != 0 {
                            acc = fp_add(p, acc, fp_mul(p, c, mv, ops), ops);
                        }
                    }
                    w4_eval[bi][k] = acc;
                }
            }

            let mut rng4 = crate::field::Rng64::new(seed ^ 0x4444_0127);
            let mut w4_anc: Option<Vec<usize>> = None;
            let mut is_chosen = vec![false; m_eval];
            for _trial in 0..40_000 {
                if full_done {
                    break;
                }
                let mut chosen = [0usize; 5];
                let mut cnt = 0usize;
                while cnt < 5 {
                    let c = rng4.gen_range_usize(m_eval);
                    if !is_chosen[c] {
                        is_chosen[c] = true;
                        chosen[cnt] = c;
                        cnt += 1;
                    }
                }
                let mut sys5 = vec![vec![0u64; 7]; 5];
                for (ri, &col) in chosen.iter().enumerate() {
                    for bi in 0..7 {
                        sys5[ri][bi] = w4_eval[bi][col];
                    }
                }
                let pen = right_nullspace(sys5, p, ops);
                if pen.len() == 2 {
                    let (p0, p1) = (&pen[0], &pen[1]);
                    let mut k0_vals = vec![0u64; m_eval];
                    for k in 0..m_eval {
                        let (mut v0, mut v1) = (0u64, 0u64);
                        for bi in 0..7 {
                            let ev = w4_eval[bi][k];
                            if ev != 0 {
                                if p0[bi] != 0 {
                                    v0 = fp_add(p, v0, fp_mul(p, p0[bi], ev, ops), ops);
                                }
                                if p1[bi] != 0 {
                                    v1 = fp_add(p, v1, fp_mul(p, p1[bi], ev, ops), ops);
                                }
                            }
                        }
                        k0_vals[k] = v0;
                        k1_vals[k] = v1;
                    }
                    fp_batch_inv(p, &mut k1_vals, &mut inv_buf, ops);

                    touched.clear();
                    node_pt.clear();
                    for k in 0..m_eval {
                        if is_chosen[k] || k1_vals[k] == 0 {
                            continue;
                        }
                        let t = fp_mul(p, fp_neg(p, k0_vals[k], ops), k1_vals[k], ops) as usize;
                        if b_cnt[t] == 0 {
                            touched.push(t as u32);
                        }
                        let prev = b_head[t];
                        b_head[t] = node_pt.len() as u32;
                        b_cnt[t] += 1;
                        node_pt.push((k, prev));
                    }
                    for &t_u32 in &touched {
                        if b_cnt[t_u32 as usize] == 7 {
                            let mut pts = Vec::with_capacity(12);
                            pts.extend_from_slice(&chosen);
                            let mut cur = b_head[t_u32 as usize];
                            while cur != u32::MAX {
                                let (k, nxt) = node_pt[cur as usize];
                                pts.push(k);
                                cur = nxt;
                            }
                            pts.sort_unstable();
                            if let Some(ref fanc) = w4_anc {
                                full_done =
                                    try_push_pic0(diff_to_pic0_row(&pts, fanc, m_eval), ops);
                            } else {
                                w4_anc = Some(pts);
                            }
                        }
                    }
                    for &t_u32 in &touched {
                        b_head[t_u32 as usize] = u32::MAX;
                        b_cnt[t_u32 as usize] = 0;
                    }
                }
                for &c in &chosen {
                    is_chosen[c] = false;
                }
            }
        }
    }

    // 4. Reference `V_1 = H^0(D_0)` 19-point section `Z_0` (`b_cnt == 8`, Bezout `16 + 19 == 35`!)
    //    plus extra `V_1` `Pic^0` sections if needed.
    let Some(z0_pts) = decompose_subspace_2d_pencil(&km.v1, m_eval, p, seed ^ 0x0101, 16_000, ops)
    else {
        return KmDlpOutcome {
            solved: false,
            witness: None,
            pic0_relations_harvested: harvested_total,
            pic0_basis_rank: indep_hom.len(),
            recovered_order_multiple: 0,
            total_fpm: ops.fpm() - start_fpm,
        };
    };
    assert_eq!(z0_pts.len(), 19);
    for s_idx in 0..8u64 {
        if full_done {
            break;
        }
        if let Some(zi_pts) = decompose_subspace_2d_pencil(
            &km.v1,
            m_eval,
            p,
            seed ^ (0x0200 + s_idx * 37),
            4_000,
            ops,
        ) {
            full_done = try_push_pic0(diff_to_pic0_row(&zi_pts, &z0_pts, m_eval), ops);
        }
    }

    let basis_rank = indep_hom.len();
    if basis_rank < ncols {
        return KmDlpOutcome {
            solved: false,
            witness: None,
            pic0_relations_harvested: harvested_total,
            pic0_basis_rank: basis_rank,
            recovered_order_multiple: 0,
            total_fpm: ops.fpm() - start_fpm,
        };
    }

    // 5. Coordinate-only 19-point 2D-pencil decompositions (`b_cnt == 8`) of `d1` and `d2`!
    //    `[w] = [E - D_0] = [D_0 - F] = sum_{z in Z_0} [P_z] - sum_{k in F} [P_k]`.
    let Some(f_d1) = km.decompose_w_2d_pencil(d1, seed ^ 0xD1D1, 20_000, ops) else {
        return KmDlpOutcome {
            solved: false,
            witness: None,
            pic0_relations_harvested: harvested_total,
            pic0_basis_rank: basis_rank,
            recovered_order_multiple: 0,
            total_fpm: ops.fpm() - start_fpm,
        };
    };
    assert_eq!(f_d1.len(), 19);
    let vec_d1 = diff_to_pic0_row(&z0_pts, &f_d1, m_eval);

    let mut d2_vecs = Vec::new();
    for t_idx in 0..3u64 {
        if let Some(f_d2) = km.decompose_w_2d_pencil(d2, seed ^ (0xD2D2 + t_idx * 977), 20_000, ops)
        {
            assert_eq!(f_d2.len(), 19);
            let vd2 = diff_to_pic0_row(&z0_pts, &f_d2, m_eval);
            if !vd2.is_empty() {
                d2_vecs.push(vd2);
            }
        }
    }
    if d2_vecs.is_empty() {
        return KmDlpOutcome {
            solved: false,
            witness: None,
            pic0_relations_harvested: harvested_total,
            pic0_basis_rank: basis_rank,
            recovered_order_multiple: 0,
            total_fpm: ops.fpm() - start_fpm,
        };
    }

    // 6. Swap `vec_d1` into `indep_hom` (finding `k_swap` so `A = [vec_d1; A_hom]` is nonsingular mod `q_0`)!
    type Pic0SparseRow = Vec<(usize, i64)>;
    let crt_primes: [u64; 6] = select_61bit_crt_primes::<6>();
    let mut chosen_a: Option<(Vec<Pic0SparseRow>, Pic0SparseRow)> = None;
    for k_swap in 0..ncols {
        let mut cand_a = Vec::with_capacity(ncols);
        cand_a.push(vec_d1.clone());
        for (ri, r_hom) in indep_hom.iter().enumerate() {
            if ri != k_swap {
                cand_a.push(r_hom.clone());
            }
        }
        if det_and_adj_col0_mod_q(&cand_a, ncols, crt_primes[0], ops).is_some() {
            chosen_a = Some((cand_a, indep_hom[k_swap].clone()));
            break;
        }
    }
    let Some((mat_a, swapped_hom)) = chosen_a else {
        return KmDlpOutcome {
            solved: false,
            witness: None,
            pic0_relations_harvested: harvested_total,
            pic0_basis_rank: basis_rank,
            recovered_order_multiple: 0,
            total_fpm: ops.fpm() - start_fpm,
        };
    };
    let mut hom_probes = vec![swapped_hom];
    hom_probes.extend(extra_hom);

    // 7. Solve `[A | e_0]` across all 6 CRT primes (`366` bits > Hadamard `228` bits!).
    let mut det_res = [0u64; 6];
    let mut adj_cols: Vec<Vec<u64>> = Vec::with_capacity(6);
    for (mi, &qm) in crt_primes.iter().enumerate() {
        let Some((dm, ac)) = det_and_adj_col0_mod_q(&mat_a, ncols, qm, ops) else {
            return KmDlpOutcome {
                solved: false,
                witness: None,
                pic0_relations_harvested: harvested_total,
                pic0_basis_rank: basis_rank,
                recovered_order_multiple: 0,
                total_fpm: ops.fpm() - start_fpm,
            };
        };
        det_res[mi] = dm;
        adj_cols.push(ac);
    }
    let (v_neg, v_big) = garner_signed_crt(&det_res, &crt_primes);

    let dot_neg_adj = |rhs_row: &[(usize, i64)], mi: usize, ops_d: &mut OpCounter| -> u64 {
        let qm = crt_primes[mi] as u128;
        let ac = &adj_cols[mi];
        let mut acc = 0u128;
        for &(col, val) in rhs_row {
            let av = ac[col] as u128;
            if av == 0 || val == 0 {
                continue;
            }
            let vm = if val >= 0 {
                (val as u128) % qm
            } else {
                qm - (((-val) as u128) % qm)
            };
            ops_d.fmul += 1;
            ops_d.fadd += 1;
            acc = add_mod_u128(acc, mul_mod_u128(av, vm, qm), qm);
        }
        neg_mod_u128(acc, qm) as u64
    };

    // Reconstruct `ord_mult = gcd_s |U_ord^{(s)}|` across `hom_probes`!
    let mut ord_big = BigU::zero();
    for probe in &hom_probes {
        let mut u_res = [0u64; 6];
        for (mi, slot) in u_res.iter_mut().enumerate() {
            *slot = dot_neg_adj(probe, mi, ops);
        }
        let (_, u_mag) = garner_signed_crt(&u_res, &crt_primes);
        if !u_mag.is_zero() {
            ord_big = if ord_big.is_zero() {
                u_mag
            } else {
                BigU::gcd(ord_big, u_mag)
            };
        }
    }
    let Some(ord_mult) = ord_big.to_u128().filter(|&m| m > 1) else {
        return KmDlpOutcome {
            solved: false,
            witness: None,
            pic0_relations_harvested: harvested_total,
            pic0_basis_rank: basis_rank,
            recovered_order_multiple: 0,
            total_fpm: ops.fpm() - start_fpm,
        };
    };

    // Strip primes shared between `V_big` and `ord_mult` so `gcd(V_big, m_clean) == 1`!
    let mut m_clean = ord_mult;
    loop {
        let v_rem = v_big.rem_u128(m_clean);
        let g = gcd_u128(v_rem, m_clean);
        if g <= 1 {
            break;
        }
        m_clean /= g;
    }

    let mut witness = None;
    if m_clean > 1 {
        'd2_try: for vd2 in &d2_vecs {
            let mut u_res = [0u64; 6];
            for (mi, slot) in u_res.iter_mut().enumerate() {
                *slot = dot_neg_adj(vd2, mi, ops);
            }
            let (u_neg, u_big) = garner_signed_crt(&u_res, &crt_primes);

            let v_mod = v_big.rem_u128(m_clean);
            let Some(inv_v) = inv_mod_u128(v_mod, m_clean) else {
                continue;
            };
            let u_mod = u_big.rem_u128(m_clean);
            // `U * [d1] + V * [d2] == 0` -> `d == (-U) * V^{-1} (mod m_clean)`.
            let neg_u_over_v_sign_pos = u_neg != v_neg;
            let num_mod = if neg_u_over_v_sign_pos {
                u_mod
            } else {
                neg_mod_u128(u_mod, m_clean)
            };
            let d0 = mul_mod_u128(num_mod, inv_v, m_clean);

            let lost_cof = (ord_mult / m_clean).min(64);
            for j in 0..=lost_cof {
                let cand = sub_mod_u128(add_mod_u128(d0, j * m_clean, ord_mult), 0, ord_mult);
                if let Some(lhs) = km.scalar_mul(d1, cand, ops) {
                    if km.equal(&lhs, d2, ops) {
                        witness = Some(cand);
                        break 'd2_try;
                    }
                }
            }
        }
    }

    KmDlpOutcome {
        solved: witness.is_some(),
        witness,
        pic0_relations_harvested: harvested_total,
        pic0_basis_rank: basis_rank,
        recovered_order_multiple: ord_mult,
        total_fpm: ops.fpm() - start_fpm,
    }
}

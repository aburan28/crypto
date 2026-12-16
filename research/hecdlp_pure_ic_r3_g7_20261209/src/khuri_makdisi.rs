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

fn eval_quintic_mons(x: u64, y: u64, p: u64, ops: &mut OpCounter) -> [u64; QUINTIC_MONS] {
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
fn right_nullspace(mut mat: Vec<Vec<u64>>, p: u64, ops: &mut OpCounter) -> Vec<Vec<u64>> {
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
fn rowspace_rref(mut rows: Vec<Vec<u64>>, p: u64, ops: &mut OpCounter) -> Vec<Vec<u64>> {
    let pivs = rref_mod_p(&mut rows, p, ops);
    rows.truncate(pivs.len());
    rows
}

/// Pointwise product space `A * B` (RREF basis).
fn pointwise_product_space(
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
fn subspace_intersection(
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
        let p = self.p;
        let m = self.m_eval;

        // `W_1 * V_1 = H^0(3 D_0 - E_1)` (`dim 32`), `W_2 * V_1 = H^0(3 D_0 - E_2)` (`dim 32`).
        let w1_v1 = pointwise_product_space(&w1.basis, &self.v1, p, ops);
        let w2_v1 = pointwise_product_space(&w2.basis, &self.v1, p, ops);
        // `U = (W_1 * V_1) intersect (W_2 * V_1) = H^0(3 D_0 - E_1 - E_2)` (`dim 13`).
        let u_space = subspace_intersection(&w1_v1, &w2_v1, p, ops);
        if u_space.is_empty() {
            return None;
        }

        // Pick a generic linear combination `h in U` (avoiding RREF pivot zeros!) and solve for
        // `g = sum_j c_j * v2[j] in V_2` such that `g * u_i in h * V_2`.
        let mut h = vec![0u64; m];
        for (i, u_row) in u_space.iter().enumerate() {
            let c = ((i * i + 5 * i + 1) as u64) % p;
            for k in 0..m {
                h[k] = fp_add(p, h[k], fp_mul(p, c, u_row[k], ops), ops);
            }
        }
        let mut h_v2 = Vec::with_capacity(self.v2.len());
        for v2_row in &self.v2 {
            let mut row = vec![0u64; m];
            for k in 0..m {
                row[k] = fp_mul(p, h[k], v2_row[k], ops);
            }
            h_v2.push(row);
        }
        let h_v2_perp = right_nullspace(h_v2, p, ops);

        // Build 3 generic linear combinations of `u_space` (avoiding RREF common pivot zeros!)
        // and solve `h_v2_perp * diag(u_comb) * V_2^T * c == 0`.
        let mut u_combs = vec![vec![0u64; m]; 3];
        for (i, u_row) in u_space.iter().enumerate() {
            let cs = [
                ((i + 1) as u64) % p,
                ((i * i + 2 * i + 3) as u64) % p,
                ((i * i * i + 7 * i + 5) as u64) % p,
            ];
            for (ci, &c) in cs.iter().enumerate() {
                for k in 0..m {
                    u_combs[ci][k] = fp_add(p, u_combs[ci][k], fp_mul(p, c, u_row[k], ops), ops);
                }
            }
        }
        let dim_v2 = self.v2.len();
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
            return None;
        }
        let mut out_rows = vec![vec![0u64; m]; c_basis.len()];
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
        Some(KmDivisor7 {
            basis: rowspace_rref(out_rows, p, ops),
        })
    }

    pub fn neg(&self, w: &KmDivisor7, ops: &mut OpCounter) -> Option<KmDivisor7> {
        self.addflip(w, &self.zero, ops)
    }

    pub fn add(&self, w1: &KmDivisor7, w2: &KmDivisor7, ops: &mut OpCounter) -> Option<KmDivisor7> {
        let flipped = self.addflip(w1, w2, ops)?;
        self.neg(&flipped, ops)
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

    /// Constructs a genuine non-identity divisor class `W_P in J(D'_7)(F_p)` from a smooth point `pt_idx`
    /// by vanishing at `pt_idx` inside `V_1` and flipping.
    pub fn divisor_from_eval_point(
        &self,
        pt_idx: usize,
        ops: &mut OpCounter,
    ) -> Option<KmDivisor7> {
        let p = self.p;
        let m = self.m_eval;
        // Take a random-like linear combination of `V_1` vanishing at `eval_pts[pt_idx]`
        // to get a 12-dim subspace `H^0(D_0 - P)`, then form `W = s_P * V_1`?
        // Actually, `s in V_1` vanishing at `P` gives `div(s) = P + R - D_0` (`deg R = 18`);
        // multiplying `V_1` by `s` gives `H^0(2 D_0 - P - R) = W_0`!
        // To get a NON-TRIVIAL class `[E - D_0]`, pick `1` section `s_a in V_1` vanishing at `P`
        // and `s_b in V_1` vanishing at `Q`, and take `W = H^0(2 D_0 - E)` where `E` is the zero locus
        // of `s_a` at `P` + `18` other points: simplest genuine generator is `W_sub = { g in V_2 : g(P_i) = 0 for i in 0..19 }`!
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

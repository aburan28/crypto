//! R5-L2a: Minimal-Degree `d_0 = 15 = 2g + 1` Pre-Factored Kamal–Khuri–Makdisi Jacobian `FastKmJac7`
//! on 8-Nodal Plane Septics `D'_7 subset P^2(F_p)` (`g = 7`).
//!
//! Improvements over Frozen-R4 `KmJacobian7` (`d_0 = 19, dim = (13, 32, 51), m_eval = 120`):
//! 1. **Minimal Khuri–Makdisi Degree `d_0 = 2g + 1 = 15`**:
//!    `V_1 = H^0(D'_7, O(5) - sum_{k=1}^8 N_k - B_1 - B_2 - B_3 - B_4)` (`dim V_1 = 9, V_2 = 24, V_3 = 39`,
//!    `m_eval = 80 > 75 = deg(5 D_0)` for all group ops), expanding via static `v2_all` onto all smooth
//!    points `all_pts` for `Pic^0` harvesting and 2D-pencil decomposition.
//! 2. **Pre-Factored Kamal–Khuri–Makdisi Pivot Operators (`v2_pivs`, `v2_free`, `v3_pivs`)**:
//!    Intersects `(W_1 * V_1) intersect (W_2 * V_1)` strictly inside `F_p^{39}` (`v3_pivs`), replaces
//!    `right_nullspace(h * V_2)` with the pre-factored RREF parity-check `(ratio[fc] - ratio[v2_pivs[j]]) * v2[j][fc]`,
//!    and computes `is_zero` inside `F_p^{24}` (`v2_pivs`).
//! 3. **Primitive-Cofactor Garner CRT & Single-Pass Known-Order `solve_fast_km_jacobian7_dlp`**:
//!    Divides out the invariant-factor lattice index `g_cof = gcd_c |adj(A)[0, c]|` over `Z` before order
//!    extraction, shrinking recovered `ord_mult` from `~128` bits to the true `~45..52`-bit order of `D_1`
//!    in `J(D'_7)(F_p)` and enabling fast `O(1)`-`scalar_mul` witness lifting across `p in {89, 107, 127, 149}`!

use crate::adjoint_cubic::AdjointCubicPencil7;
use crate::field::{
    add_mod_u128, fp_add, fp_batch_inv, fp_mul, fp_neg, fp_sub, gcd_u128, inv_mod_u128,
    mul_mod_u128, neg_mod_u128, sub_mod_u128, OpCounter, Rng64,
};
use crate::khuri_makdisi::{
    det_and_adj_col0_mod_q, diff_to_pic0_row, eval_cubic_mons_km, eval_quintic_mons,
    garner_signed_crt, pointwise_product_space, right_nullspace, rowspace_rref, rref_mod_p,
    select_61bit_crt_primes, subspace_intersection, BigU, KmDivisor7, KmDlpOutcome,
};
use crate::plane_septic::{PlaneSeptic7, SEPTIC_NODES};

const QUINTIC_MONS: usize = 21;
const MIN_D0: usize = 15; // `2g + 1` for `g = 7`
const DIM_V1: usize = 9; // `15 + 1 - 7`
const DIM_V2: usize = 24; // `30 + 1 - 7`
const DIM_V3: usize = 39; // `45 + 1 - 7`
const BASE_PTS_DROP: usize = 4; // `19 - 15 = 4` smooth base points

/// Minimal-degree `d_0 = 15` Pre-Factored Kamal–Khuri–Makdisi Jacobian `J(D'_7)(F_p)`.
#[derive(Clone, Debug)]
pub struct FastKmJac7 {
    pub p: u64,
    pub d0: usize,
    /// Minimal evaluation grid size (`80 > 75 = deg(5 D_0)`) used for all group ops!
    pub m_eval: usize,
    pub eval_pts: Vec<(u64, u64)>,
    /// Full smooth point factor base `all_pts` (disjoint from `base_pts`) for `Pic^0` DLP.
    pub all_pts: Vec<(u64, u64)>,
    pub base_pts: [(u64, u64); BASE_PTS_DROP],
    pub v1: Vec<Vec<u64>>,
    pub v1_all: Vec<Vec<u64>>,
    pub v2: Vec<Vec<u64>>,
    pub v2_all: Vec<Vec<u64>>,
    pub v3: Vec<Vec<u64>>,
    pub v2_pivs: Vec<usize>,
    pub v2_free: Vec<usize>,
    pub v3_pivs: Vec<usize>,
    pub v1_at_v2: Vec<Vec<u64>>,
    pub v1_at_v3: Vec<Vec<u64>>,
    pub zero: KmDivisor7,
}

impl FastKmJac7 {
    /// Builds minimal-degree `d_0 = 15 = 2g + 1` pre-factored `FastKmJac7` (`dim = (9, 24, 39)`).
    /// Requires `>= 84` smooth points on `D'_7` (`m_eval = 80 > 75 = deg(5 D_0)`, plus 4 base points).
    pub fn build(septic: &PlaneSeptic7, ops: &mut OpCounter) -> Option<Self> {
        let p = septic.p;
        let total_smooth = septic.smooth_points.len();
        if total_smooth < 84 {
            return None;
        }
        let n_all = (total_smooth - BASE_PTS_DROP).min(140);
        let m_eval = 80usize;
        let all_pts = septic.smooth_points[..n_all].to_vec();
        let eval_pts = all_pts[..m_eval].to_vec();
        let base_pts = [
            septic.smooth_points[n_all],
            septic.smooth_points[n_all + 1],
            septic.smooth_points[n_all + 2],
            septic.smooth_points[n_all + 3],
        ];

        let mut cond_mat = vec![vec![0u64; QUINTIC_MONS]; SEPTIC_NODES + BASE_PTS_DROP];
        for (k, &(nx, ny)) in septic.nodes.iter().enumerate() {
            cond_mat[k].copy_from_slice(&eval_quintic_mons(nx, ny, p, ops));
        }
        for (b, &(bx, by)) in base_pts.iter().enumerate() {
            cond_mat[SEPTIC_NODES + b].copy_from_slice(&eval_quintic_mons(bx, by, p, ops));
        }
        let v1_coeffs = right_nullspace(cond_mat, p, ops);
        if v1_coeffs.len() != DIM_V1 {
            return None;
        }

        let mut v1_all = vec![vec![0u64; n_all]; DIM_V1];
        for (pt_idx, &(x, y)) in all_pts.iter().enumerate() {
            let mons = eval_quintic_mons(x, y, p, ops);
            for (bi, coeff) in v1_coeffs.iter().enumerate() {
                let mut acc = 0u64;
                for t in 0..QUINTIC_MONS {
                    if coeff[t] != 0 && mons[t] != 0 {
                        acc = fp_add(p, acc, fp_mul(p, coeff[t], mons[t], ops), ops);
                    }
                }
                v1_all[bi][pt_idx] = acc;
            }
        }
        let v1_all = rowspace_rref(v1_all, p, ops);
        if v1_all.len() != DIM_V1 {
            return None;
        }
        let v1: Vec<Vec<u64>> = v1_all.iter().map(|r| r[..m_eval].to_vec()).collect();

        let mut v2_all = Vec::with_capacity(DIM_V1 * (DIM_V1 + 1) / 2);
        for i in 0..DIM_V1 {
            for j in i..DIM_V1 {
                let mut row = vec![0u64; n_all];
                for k in 0..n_all {
                    row[k] = fp_mul(p, v1_all[i][k], v1_all[j][k], ops);
                }
                v2_all.push(row);
            }
        }
        let v2_pivs = rref_mod_p(&mut v2_all, p, ops);
        v2_all.truncate(v2_pivs.len());
        if v2_all.len() != DIM_V2 || v2_pivs.iter().any(|&c| c >= m_eval) {
            return None;
        }
        let v2: Vec<Vec<u64>> = v2_all.iter().map(|r| r[..m_eval].to_vec()).collect();
        let mut is_v2_piv = vec![false; m_eval];
        for &c in &v2_pivs {
            is_v2_piv[c] = true;
        }
        let v2_free: Vec<usize> = (0..m_eval).filter(|&c| !is_v2_piv[c]).collect();

        let mut v3 = Vec::with_capacity(DIM_V2 * DIM_V1);
        for r2 in &v2 {
            for r1 in &v1 {
                let mut row = vec![0u64; m_eval];
                for k in 0..m_eval {
                    row[k] = fp_mul(p, r2[k], r1[k], ops);
                }
                v3.push(row);
            }
        }
        let v3_pivs = rref_mod_p(&mut v3, p, ops);
        v3.truncate(v3_pivs.len());
        if v3.len() != DIM_V3 {
            return None;
        }

        let v1_at_v2: Vec<Vec<u64>> = v1
            .iter()
            .map(|r| v2_pivs.iter().map(|&c| r[c]).collect())
            .collect();
        let v1_at_v3: Vec<Vec<u64>> = v1
            .iter()
            .map(|r| v3_pivs.iter().map(|&c| r[c]).collect())
            .collect();

        let mut s0 = vec![0u64; m_eval];
        for (i, r1) in v1.iter().enumerate() {
            let c = ((i * i + 3 * i + 1) as u64) % p;
            for k in 0..m_eval {
                s0[k] = fp_add(p, s0[k], fp_mul(p, c, r1[k], ops), ops);
            }
        }
        let mut w0_rows = vec![vec![0u64; m_eval]; DIM_V1];
        for (i, r1) in v1.iter().enumerate() {
            for k in 0..m_eval {
                w0_rows[i][k] = fp_mul(p, s0[k], r1[k], ops);
            }
        }
        let zero = KmDivisor7 {
            basis: rowspace_rref(w0_rows, p, ops),
        };
        if zero.basis.len() != DIM_V1 {
            return None;
        }

        Some(Self {
            p,
            d0: MIN_D0,
            m_eval,
            eval_pts,
            all_pts,
            base_pts,
            v1,
            v1_all,
            v2,
            v2_all,
            v3,
            v2_pivs,
            v2_free,
            v3_pivs,
            v1_at_v2,
            v1_at_v3,
            zero,
        })
    }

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

        let w1_39: Vec<Vec<u64>> = w1
            .basis
            .iter()
            .map(|r| self.v3_pivs.iter().map(|&c| r[c]).collect())
            .collect();
        let w2_39: Vec<Vec<u64>> = w2
            .basis
            .iter()
            .map(|r| self.v3_pivs.iter().map(|&c| r[c]).collect())
            .collect();
        let w1_v1_39 = pointwise_product_space(&w1_39, &self.v1_at_v3, p, ops);
        let w2_v1_39 = pointwise_product_space(&w2_39, &self.v1_at_v3, p, ops);
        let u_39 = subspace_intersection(&w1_v1_39, &w2_v1_39, p, ops);
        if u_39.len() != DIM_V1 {
            return None;
        }

        let mut is_v3_piv = vec![false; m];
        for &c in &self.v3_pivs {
            is_v3_piv[c] = true;
        }
        let mut u_space = vec![vec![0u64; m]; DIM_V1];
        for (i, u_row) in u_39.iter().enumerate() {
            for (r, &pc) in self.v3_pivs.iter().enumerate() {
                u_space[i][pc] = u_row[r];
            }
            for k in 0..m {
                if is_v3_piv[k] {
                    continue;
                }
                let mut acc = 0u64;
                for (r, &ur) in u_row.iter().enumerate() {
                    if ur != 0 && self.v3[r][k] != 0 {
                        acc = fp_add(p, acc, fp_mul(p, ur, self.v3[r][k], ops), ops);
                    }
                }
                u_space[i][k] = acc;
            }
        }

        let mut u_combs = vec![vec![0u64; m]; 2];
        for (i, u_row) in u_space.iter().enumerate() {
            let cs = [
                ((i + 1) as u64 + salt) % p,
                ((i * i + 2 * i + 3) as u64 + 3 * salt) % p,
            ];
            for (ci, &c) in cs.iter().enumerate() {
                let c_nz = if c == 0 { 1 } else { c };
                for k in 0..m {
                    if u_row[k] != 0 {
                        u_combs[ci][k] =
                            fp_add(p, u_combs[ci][k], fp_mul(p, c_nz, u_row[k], ops), ops);
                    }
                }
            }
        }

        let u_nz_count = (0..m)
            .filter(|&k| u_space.iter().any(|row| row[k] != 0))
            .count();
        let mut inv_buf = Vec::with_capacity(m);
        let n_free = self.v2_free.len();
        for attempt in 0..64u64 {
            let s = salt.wrapping_mul(131).wrapping_add(attempt * 17 + 1);
            let mut h = vec![0u64; m];
            for (i, u_row) in u_space.iter().enumerate() {
                let c = (((i as u64 + 1)
                    .wrapping_mul(s)
                    .wrapping_add((i * i) as u64 + 5))
                    % (p - 1))
                    + 1;
                for k in 0..m {
                    if u_row[k] != 0 {
                        h[k] = fp_add(p, h[k], fp_mul(p, c, u_row[k], ops), ops);
                    }
                }
            }
            let h_nz = h.iter().filter(|&&v| v != 0).count();
            if h_nz < u_nz_count || h_nz < DIM_V2 + 16 {
                continue;
            }
            let pivs_all_nz = self.v2_pivs.iter().all(|&c| h[c] != 0);
            fp_batch_inv(p, &mut h, &mut inv_buf, ops);

            let sys = if pivs_all_nz {
                let mut s_mat = Vec::with_capacity(2 * n_free);
                for u_row in &u_combs {
                    let mut ratio = vec![0u64; m];
                    for k in 0..m {
                        if h[k] != 0 && u_row[k] != 0 {
                            ratio[k] = fp_mul(p, u_row[k], h[k], ops);
                        }
                    }
                    let mut ratio_piv = [0u64; DIM_V2];
                    for j in 0..DIM_V2 {
                        ratio_piv[j] = ratio[self.v2_pivs[j]];
                    }
                    for &fc in &self.v2_free {
                        if h[fc] == 0 {
                            continue;
                        }
                        let r_fc = ratio[fc];
                        let mut eq = vec![0u64; DIM_V2];
                        for j in 0..DIM_V2 {
                            let v2_jfc = self.v2[j][fc];
                            if v2_jfc != 0 {
                                let diff = fp_sub(p, r_fc, ratio_piv[j], ops);
                                if diff != 0 {
                                    eq[j] = fp_mul(p, diff, v2_jfc, ops);
                                }
                            }
                        }
                        s_mat.push(eq);
                    }
                }
                s_mat
            } else {
                let nz_cols: Vec<usize> = (0..m).filter(|&k| h[k] != 0).collect();
                let v2_nz: Vec<Vec<u64>> = self
                    .v2
                    .iter()
                    .map(|r| nz_cols.iter().map(|&k| r[k]).collect())
                    .collect();
                let h2_nz = right_nullspace(v2_nz.clone(), p, ops);
                let mut s_mat = Vec::with_capacity(2 * h2_nz.len());
                for u_row in &u_combs {
                    let ratio_nz: Vec<u64> = nz_cols
                        .iter()
                        .map(|&k| fp_mul(p, u_row[k], h[k], ops))
                        .collect();
                    for h_row in &h2_nz {
                        let w_row: Vec<u64> = h_row
                            .iter()
                            .zip(ratio_nz.iter())
                            .map(|(&hv, &rv)| {
                                if hv != 0 && rv != 0 {
                                    fp_mul(p, hv, rv, ops)
                                } else {
                                    0
                                }
                            })
                            .collect();
                        let mut eq = vec![0u64; DIM_V2];
                        for j in 0..DIM_V2 {
                            let mut dot = 0u64;
                            for (l, &wl) in w_row.iter().enumerate() {
                                if wl != 0 && v2_nz[j][l] != 0 {
                                    dot = fp_add(p, dot, fp_mul(p, wl, v2_nz[j][l], ops), ops);
                                }
                            }
                            eq[j] = dot;
                        }
                        s_mat.push(eq);
                    }
                }
                s_mat
            };
            let c_basis = right_nullspace(sys, p, ops);
            if c_basis.len() != DIM_V1 {
                continue;
            }
            let mut out_rows = vec![vec![0u64; m]; DIM_V1];
            for (ri, c_vec) in c_basis.iter().enumerate() {
                for j in 0..DIM_V2 {
                    out_rows[ri][self.v2_pivs[j]] = c_vec[j];
                }
                for &fc in &self.v2_free {
                    let mut val = 0u64;
                    for j in 0..DIM_V2 {
                        if c_vec[j] != 0 && self.v2[j][fc] != 0 {
                            val = fp_add(p, val, fp_mul(p, c_vec[j], self.v2[j][fc], ops), ops);
                        }
                    }
                    out_rows[ri][fc] = val;
                }
            }
            return Some(KmDivisor7 {
                basis: rowspace_rref(out_rows, p, ops),
            });
        }
        None
    }

    fn salted_zero(&self, salt: u64, ops: &mut OpCounter) -> Option<KmDivisor7> {
        if salt == 0 {
            return Some(self.zero.clone());
        }
        let p = self.p;
        let m = self.m_eval;
        let mut s = vec![0u64; m];
        for (i, r1) in self.v1.iter().enumerate() {
            let c = (((i as u64 + 1)
                .wrapping_mul(salt.wrapping_mul(37).wrapping_add(13))
                .wrapping_add((i * i) as u64 + 7))
                % (p - 1))
                + 1;
            for k in 0..m {
                if r1[k] != 0 {
                    s[k] = fp_add(p, s[k], fp_mul(p, c, r1[k], ops), ops);
                }
            }
        }
        let mut rows = vec![vec![0u64; m]; DIM_V1];
        for (i, r1) in self.v1.iter().enumerate() {
            for k in 0..m {
                rows[i][k] = fp_mul(p, s[k], r1[k], ops);
            }
        }
        let basis = rowspace_rref(rows, p, ops);
        if basis.len() == DIM_V1 {
            Some(KmDivisor7 { basis })
        } else {
            None
        }
    }

    pub fn neg(&self, w: &KmDivisor7, ops: &mut OpCounter) -> Option<KmDivisor7> {
        for salt in 0..12u64 {
            let Some(z_s) = self.salted_zero(salt, ops) else {
                continue;
            };
            if let Some(res) = self.addflip_salted(w, &z_s, salt, ops) {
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
        for rep_salt in 1..=12u64 {
            let Some(z1) = self.salted_zero(rep_salt, ops) else {
                continue;
            };
            let Some(f) = self.addflip_salted(w2, &z1, rep_salt, ops) else {
                continue;
            };
            let Some(z2) = self.salted_zero(rep_salt + 19, ops) else {
                continue;
            };
            let Some(w2_disjoint) = self.addflip_salted(&f, &z2, rep_salt + 19, ops) else {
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

    /// Pre-factored `is_zero` in `V_2`'s `24`-coordinate pivot space (`v2_pivs`).
    pub fn is_zero(&self, w: &KmDivisor7, ops: &mut OpCounter) -> bool {
        let p = self.p;
        let w_24: Vec<Vec<u64>> = w
            .basis
            .iter()
            .map(|r| self.v2_pivs.iter().map(|&c| r[c]).collect())
            .collect();
        let w_perp_24 = right_nullspace(w_24, p, ops);
        let mut sys = Vec::with_capacity(DIM_V1 * w_perp_24.len());
        for v1_row in &self.v1_at_v2 {
            for h_row in &w_perp_24 {
                let mut eq = vec![0u64; DIM_V1];
                for j in 0..DIM_V1 {
                    let mut dot = 0u64;
                    for k in 0..DIM_V2 {
                        if h_row[k] != 0 && self.v1_at_v2[j][k] != 0 && v1_row[k] != 0 {
                            let t = fp_mul(p, v1_row[k], self.v1_at_v2[j][k], ops);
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

    pub fn equal(&self, w1: &KmDivisor7, w2: &KmDivisor7, ops: &mut OpCounter) -> bool {
        let Some(neg_w2) = self.neg(w2, ops) else {
            return false;
        };
        let Some(diff) = self.add(w1, &neg_w2, ops) else {
            return false;
        };
        self.is_zero(&diff, ops)
    }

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

    pub fn divisor_from_eval_point(
        &self,
        pt_idx: usize,
        ops: &mut OpCounter,
    ) -> Option<KmDivisor7> {
        let p = self.p;
        let m = self.m_eval;
        let mut eqs = Vec::with_capacity(MIN_D0);
        for off in 0..MIN_D0 {
            let idx = (pt_idx + off) % m;
            let mut row = vec![0u64; DIM_V2];
            for j in 0..DIM_V2 {
                row[j] = self.v2[j][idx];
            }
            eqs.push(row);
        }
        let c_basis = right_nullspace(eqs, p, ops);
        if c_basis.len() != DIM_V1 {
            return None;
        }
        let mut out_rows = vec![vec![0u64; m]; DIM_V1];
        for (ri, c_vec) in c_basis.iter().enumerate() {
            for j in 0..DIM_V2 {
                out_rows[ri][self.v2_pivs[j]] = c_vec[j];
            }
            for &fc in &self.v2_free {
                let mut val = 0u64;
                for j in 0..DIM_V2 {
                    if c_vec[j] != 0 && self.v2[j][fc] != 0 {
                        val = fp_add(p, val, fp_mul(p, c_vec[j], self.v2[j][fc], ops), ops);
                    }
                }
                out_rows[ri][fc] = val;
            }
        }
        Some(KmDivisor7 {
            basis: rowspace_rref(out_rows, p, ops),
        })
    }

    pub fn decompose_w_2d_pencil(
        &self,
        w: &KmDivisor7,
        seed: u64,
        max_trials: usize,
        ops: &mut OpCounter,
    ) -> Option<Vec<usize>> {
        let p = self.p;
        let n_all = self.all_pts.len();
        let mut w_all = vec![vec![0u64; n_all]; DIM_V1];
        for (ri, row) in w.basis.iter().enumerate() {
            w_all[ri][..self.m_eval].copy_from_slice(row);
            for k in self.m_eval..n_all {
                let mut acc = 0u64;
                for (j, &pc) in self.v2_pivs.iter().enumerate() {
                    let cj = row[pc];
                    let vj = self.v2_all[j][k];
                    if cj != 0 && vj != 0 {
                        acc = fp_add(p, acc, fp_mul(p, cj, vj, ops), ops);
                    }
                }
                w_all[ri][k] = acc;
            }
        }
        decompose_subspace_2d_pencil_d15(&w_all, n_all, p, seed, max_trials, ops)
    }
}

fn decompose_subspace_2d_pencil_d15(
    basis: &[Vec<u64>],
    m: usize,
    p: u64,
    seed: u64,
    max_trials: usize,
    ops: &mut OpCounter,
) -> Option<Vec<usize>> {
    let dim_w = basis.len();
    if dim_w != DIM_V1 || m < 30 {
        return None;
    }
    let mut nz_cols = Vec::with_capacity(m);
    for k in 0..m {
        if basis.iter().any(|row| row[k] != 0) {
            nz_cols.push(k);
        }
    }
    if nz_cols.len() < MIN_D0 {
        return None;
    }

    let mut rng = Rng64::new(seed ^ 0x5EED_0015);
    let mut b_head = vec![u32::MAX; p as usize];
    let mut b_cnt = vec![0u16; p as usize];
    let mut touched = Vec::with_capacity(p as usize);
    let mut node_pt: Vec<(usize, u32)> = Vec::with_capacity(m);
    let mut s1_buf = vec![0u64; m];
    let mut inv_buf = Vec::with_capacity(m);

    for _ in 0..max_trials {
        let mut chosen = [0usize; 7];
        let mut is_chosen = vec![false; m];
        let mut cnt = 0usize;
        while cnt < 7 {
            let col = nz_cols[rng.gen_range_usize(nz_cols.len())];
            if !is_chosen[col] {
                is_chosen[col] = true;
                chosen[cnt] = col;
                cnt += 1;
            }
        }
        let mut sys = vec![vec![0u64; dim_w]; 7];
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
                let mut pts = Vec::with_capacity(MIN_D0);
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

fn solve_col0_direct_mod_u128(
    rows: &[Vec<(usize, i64)>],
    ncols: usize,
    m: u128,
    ops: &mut OpCounter,
) -> Option<Vec<u128>> {
    let mut mat = vec![vec![0u128; ncols + 1]; ncols];
    for (ri, entries) in rows.iter().enumerate().take(ncols) {
        for &(col, val) in entries {
            let vm = if val >= 0 {
                (val as u128) % m
            } else {
                m - (((-val) as u128) % m)
            };
            mat[ri][col] = vm;
        }
    }
    mat[0][ncols] = 1;

    for c in 0..ncols {
        let piv = (c..ncols).find(|&ri| mat[ri][c] != 0 && gcd_u128(mat[ri][c], m) == 1)?;
        if piv != c {
            mat.swap(c, piv);
        }
        let inv_p = inv_mod_u128(mat[c][c], m)?;
        ops.finv += 1;
        for cell in mat[c].iter_mut().skip(c) {
            if *cell != 0 {
                ops.fmul += 1;
                *cell = mul_mod_u128(*cell, inv_p, m);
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
                    mat[ri][col2] = sub_mod_u128(mat[ri][col2], mul_mod_u128(fac, rv, m), m);
                }
            }
        }
    }
    Some(mat.into_iter().map(|row| row[ncols]).collect())
}

/// R5-L2a: Live Coordinate-Only Pure-IC DLP Solver on Pre-Factored Minimal-Degree `FastKmJac7`.
pub fn solve_fast_km_jacobian7_dlp(
    septic: &PlaneSeptic7,
    km: &FastKmJac7,
    d1: &KmDivisor7,
    d2: &KmDivisor7,
    known_order: Option<u128>,
    seed: u64,
    ops: &mut OpCounter,
) -> KmDlpOutcome {
    let start_fpm = ops.fpm();
    let p = km.p;
    let m_eval = km.all_pts.len();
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
            recovered_order_multiple: known_order.unwrap_or(0),
            total_fpm: ops.fpm() - start_fpm,
        };
    }
    if km.equal(d1, d2, ops) {
        return KmDlpOutcome {
            solved: true,
            witness: Some(1),
            pic0_relations_harvested: 0,
            pic0_basis_rank: 0,
            recovered_order_multiple: known_order.unwrap_or(0),
            total_fpm: ops.fpm() - start_fpm,
        };
    }

    const Q_RANK: u128 = (1u128 << 61) - 1;
    let mut ech_piv: Vec<Option<Vec<(usize, u128)>>> = vec![None; ncols];
    let mut indep_hom: Vec<Vec<(usize, i64)>> = Vec::with_capacity(ncols);
    let mut extra_hom: Vec<Vec<(usize, i64)>> = Vec::with_capacity(16);
    let mut seen_pic0: std::collections::HashSet<Vec<(usize, i64)>> =
        std::collections::HashSet::new();
    let need_extra = if known_order.is_some() { 2 } else { 14 };
    let mut harvested_total = 0usize;
    let mut full_done = false;

    let mut try_push_pic0 = |row: Vec<(usize, i64)>, ops_l: &mut OpCounter| -> bool {
        if row.is_empty() || !seen_pic0.insert(row.clone()) {
            return indep_hom.len() == ncols && extra_hom.len() >= need_extra;
        }
        harvested_total += 1;
        if indep_hom.len() == ncols && extra_hom.len() >= need_extra {
            return true;
        }
        if indep_hom.len() == ncols {
            extra_hom.push(row);
            return extra_hom.len() >= need_extra;
        }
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
        } else if extra_hom.len() < need_extra {
            extra_hom.push(row);
        }
        indep_hom.len() == ncols && extra_hom.len() >= need_extra
    };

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

    let mut b_head = vec![u32::MAX; p as usize];
    let mut b_cnt = vec![0u16; p as usize];
    let mut touched = Vec::with_capacity(p as usize);
    let mut node_pt: Vec<(usize, u32)> = Vec::with_capacity(m_eval);
    let mut k1_vals = vec![0u64; m_eval];
    let mut inv_buf = Vec::with_capacity(m_eval);

    if !full_done {
        let mut eval_cubic_tab = vec![[0u64; 10]; m_eval];
        for (k, &(xk, yk)) in km.all_pts.iter().enumerate() {
            eval_cubic_tab[k] = eval_cubic_mons_km(xk, yk, p, ops);
        }
        let mut node_cubic_tab = [[0u64; 10]; SEPTIC_NODES];
        for (nk, &(nx, ny)) in septic.nodes.iter().enumerate() {
            node_cubic_tab[nk] = eval_cubic_mons_km(nx, ny, p, ops);
        }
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
                    let (mut v0, mut v1) = (0u64, 0u64);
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
    }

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
            for (k, &(xk, yk)) in km.all_pts.iter().enumerate() {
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
            let mut rng4 = Rng64::new(seed ^ 0x4444_0015 ^ p);
            let mut w4_anc: Option<Vec<usize>> = None;
            let mut is_chosen = vec![false; m_eval];
            for _trial in 0..60_000 {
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

    let Some(z0_pts) =
        decompose_subspace_2d_pencil_d15(&km.v1_all, m_eval, p, seed ^ 0x0101, 40_000, ops)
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
    assert_eq!(z0_pts.len(), MIN_D0);
    for s_idx in 0..8u64 {
        if full_done {
            break;
        }
        if let Some(zi_pts) = decompose_subspace_2d_pencil_d15(
            &km.v1_all,
            m_eval,
            p,
            seed ^ (0x0200 + s_idx * 37),
            12_000,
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

    let Some(f_d1) = km.decompose_w_2d_pencil(d1, seed ^ 0xD1D1, 50_000, ops) else {
        return KmDlpOutcome {
            solved: false,
            witness: None,
            pic0_relations_harvested: harvested_total,
            pic0_basis_rank: basis_rank,
            recovered_order_multiple: 0,
            total_fpm: ops.fpm() - start_fpm,
        };
    };
    assert_eq!(f_d1.len(), MIN_D0);
    let vec_d1 = diff_to_pic0_row(&z0_pts, &f_d1, m_eval);

    let mut d2_vecs = Vec::new();
    for t_idx in 0..2u64 {
        if let Some(f_d2) = km.decompose_w_2d_pencil(d2, seed ^ (0xD2D2 + t_idx * 977), 50_000, ops)
        {
            assert_eq!(f_d2.len(), MIN_D0);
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

    type Pic0SparseRow = Vec<(usize, i64)>;
    const K_CRT: usize = 8; // `8 * 61 = 488` bits > Hadamard bound for `ncols <= 140`!
    let crt_primes: [u64; K_CRT] = select_61bit_crt_primes::<K_CRT>();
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

    // 7A. Fast Known-Order direct single-modulus solve when pivots are units mod `ord_k`.
    if let Some(ord_k) = known_order {
        if ord_k > 1 {
            if let Some(c_col0) = solve_col0_direct_mod_u128(&mat_a, ncols, ord_k, ops) {
                for vd2 in &d2_vecs {
                    let mut acc = 0u128;
                    for &(col, val) in vd2 {
                        if val == 0 || c_col0[col] == 0 {
                            continue;
                        }
                        let vm = if val >= 0 {
                            (val as u128) % ord_k
                        } else {
                            ord_k - (((-val) as u128) % ord_k)
                        };
                        ops.fmul += 1;
                        ops.fadd += 1;
                        acc = add_mod_u128(acc, mul_mod_u128(c_col0[col], vm, ord_k), ord_k);
                    }
                    if let Some(lhs) = km.scalar_mul(d1, acc, ops) {
                        if km.equal(&lhs, d2, ops) {
                            return KmDlpOutcome {
                                solved: true,
                                witness: Some(acc),
                                pic0_relations_harvested: harvested_total,
                                pic0_basis_rank: basis_rank,
                                recovered_order_multiple: ord_k,
                                total_fpm: ops.fpm() - start_fpm,
                            };
                        }
                    }
                }
            }
        }
    }

    // 7B. 8-prime (`488`-bit) Garner CRT + Primitive Cofactor `g_cof = gcd_c |adj(A)[0, c]|` Reduction!
    let mut hom_probes = vec![swapped_hom];
    hom_probes.extend(extra_hom);

    let mut det_res = [0u64; K_CRT];
    let mut adj_cols: Vec<Vec<u64>> = Vec::with_capacity(K_CRT);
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

    // Compute exact primitive cofactor GCD `g_cof = gcd_c |adj(A)[0, c]|` over `Z`!
    // Since `w_prim = adj(A)[0, :] / g_cof` is an exact primitive integer vector with `A_hom * w_prim == 0`,
    // dividing `v_big`, `u_big`, and `U_ord^{(s)}` by `g_cof` eliminates the entire extraneous invariant-factor
    // lattice index without losing a single factor of `ord(D_1)`!
    let mut g_cof = BigU::zero();
    #[allow(clippy::needless_range_loop)]
    for col in 0..ncols {
        let mut c_res = [0u64; K_CRT];
        for (mi, slot) in c_res.iter_mut().enumerate() {
            *slot = adj_cols[mi][col];
        }
        let (_, c_mag) = garner_signed_crt(&c_res, &crt_primes);
        if !c_mag.is_zero() {
            g_cof = if g_cof.is_zero() {
                c_mag
            } else {
                BigU::gcd(g_cof, c_mag)
            };
            if g_cof.is_one() {
                break;
            }
        }
    }
    let div_by_cof = |x: BigU| -> BigU {
        if !g_cof.is_zero() && !g_cof.is_one() {
            x.div_floor(&g_cof)
        } else {
            x
        }
    };

    let (v_neg, v_raw) = garner_signed_crt(&det_res, &crt_primes);
    let v_prim = div_by_cof(v_raw);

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

    let (ord_report, m_clean) = if let Some(ok) = known_order {
        let mut mc = ok;
        loop {
            let v_rem = v_prim.rem_u128(mc);
            let g = gcd_u128(v_rem, mc);
            if g <= 1 {
                break;
            }
            mc /= g;
        }
        (ok, mc)
    } else {
        let mut ord_big = BigU::zero();
        for probe in &hom_probes {
            let mut u_res = [0u64; K_CRT];
            for (mi, slot) in u_res.iter_mut().enumerate() {
                *slot = dot_neg_adj(probe, mi, ops);
            }
            let (_, u_raw) = garner_signed_crt(&u_res, &crt_primes);
            let u_mag = div_by_cof(u_raw);
            if !u_mag.is_zero() {
                ord_big = if ord_big.is_zero() {
                    u_mag
                } else {
                    BigU::gcd(ord_big, u_mag)
                };
            }
        }
        if ord_big.is_zero() || ord_big.is_one() {
            return KmDlpOutcome {
                solved: false,
                witness: None,
                pic0_relations_harvested: harvested_total,
                pic0_basis_rank: basis_rank,
                recovered_order_multiple: 0,
                total_fpm: ops.fpm() - start_fpm,
            };
        }
        let mut m_big = ord_big.clone();
        loop {
            let g = BigU::gcd(m_big.clone(), v_prim.clone());
            if g.is_zero() || g.is_one() {
                break;
            }
            m_big = m_big.div_floor(&g);
        }
        let Some(mc) = m_big.to_u128().filter(|&m| m > 1) else {
            return KmDlpOutcome {
                solved: false,
                witness: None,
                pic0_relations_harvested: harvested_total,
                pic0_basis_rank: basis_rank,
                recovered_order_multiple: 0,
                total_fpm: ops.fpm() - start_fpm,
            };
        };
        let rep_ord = ord_big.to_u128().unwrap_or(mc);
        (rep_ord, mc)
    };

    let mut witness = None;
    if m_clean > 1 {
        let step_div_opt = km.scalar_mul(d1, m_clean, ops);
        'd2_try: for vd2 in &d2_vecs {
            let mut u_res = [0u64; K_CRT];
            for (mi, slot) in u_res.iter_mut().enumerate() {
                *slot = dot_neg_adj(vd2, mi, ops);
            }
            let (u_neg, u_raw) = garner_signed_crt(&u_res, &crt_primes);
            let u_prim = div_by_cof(u_raw);
            let v_mod = v_prim.rem_u128(m_clean);
            let Some(inv_v) = inv_mod_u128(v_mod, m_clean) else {
                continue;
            };
            let u_mod = u_prim.rem_u128(m_clean);
            let neg_u_over_v_sign_pos = u_neg != v_neg;
            let num_mod = if neg_u_over_v_sign_pos {
                u_mod
            } else {
                neg_mod_u128(u_mod, m_clean)
            };
            let d0 = mul_mod_u128(num_mod, inv_v, m_clean);
            let Some(mut cur_div) = km.scalar_mul(d1, d0, ops) else {
                continue;
            };
            if km.equal(&cur_div, d2, ops) {
                witness = Some(d0);
                break 'd2_try;
            }
            if let Some(ref step_div) = step_div_opt {
                for j in 1..=64u128 {
                    let Some(next_div) = km.add(&cur_div, step_div, ops) else {
                        break;
                    };
                    cur_div = next_div;
                    if km.equal(&cur_div, d2, ops) {
                        if let Some(cand) = d0.checked_add(j.saturating_mul(m_clean)) {
                            witness = Some(cand);
                        }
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
        recovered_order_multiple: ord_report,
        total_fpm: ops.fpm() - start_fpm,
    }
}

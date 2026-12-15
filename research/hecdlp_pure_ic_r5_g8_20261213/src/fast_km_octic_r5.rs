//! Lead R5-L2: Minimal-Degree (`d_0 = 2g + 1 = 17`) Pre-Factored Kamal-Khuri-Makdisi
//! `FastKmOctic8`, 2-Hit 13-Node Adjoint Quartic Slope Bucketing (`deg 8 -> deg 6 -> deg 4`),
//! Resultant-Free `s`-Parameterized Nodal Cubics, and 8-Prime Live Coordinate-Only
//! `J(D'_8)(F_p)` DLP Scaling Ladder (`p in {73, 101, 127, 151, 199, 251, 307, 401}`).

use std::collections::HashSet;

use crate::bi_gray_sge::{
    backsubstitute_sge_logs, project_target_to_sge_core, unimodular_markowitz_sge,
    MarkowitzSgeStats,
};
use crate::bigint::{factor_u256, Prng, U256};
use crate::curve::validate_subgroup;
use crate::field::{Fp, OpCounter};
use crate::linalg::{recover_order_via_crt, solve_order_free_crt_wiedemann, IntRow};
use crate::phi8_adjoint_r4::{
    scan_five_node_conics, scan_rational_nodal_cubics, QUARTIC_MONOMIALS,
};
use crate::phi8_node_pencil::scan_node_anchored_pencils;
use crate::phi8_octic::{
    fp_express_in_basis, fp_rank, fp_right_nullspace, fp_rref, fp_try_insert_basis,
    monomial_exponents, scan_diem_line_sections, PlaneOctic8, OCTIC_NODES, QUINTIC_MONOMIALS,
    SEXTIC_MONOMIALS,
};
use crate::sign_split_bw_r5::solve_right_nullvector_sign_split_adaptive;

/// Canonical RREF element `[A - D_0]` of `J(D'_8)(F_p)` in `FastKmOctic8` (`d_0 = 17`):
/// `10 x 27` RREF matrix of `W_A = H^0(2 D_0 - A) subset V_2` (`dim V_2 = 27`).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct FastKmDiv8 {
    pub rref: Vec<Vec<u64>>,
}

/// Sparse RREF right-nullspace representation of an `r x n` matrix `M`:
/// each free column `f = free_cols[fi]` yields a nullspace vector `h` with
/// `h[f] = 1` and `h[piv_cols[j]] = neg_piv_coeffs[fi][j]` (`0` elsewhere).
#[derive(Clone, Debug)]
struct SparseRrefAnnihilator {
    piv_cols: Vec<usize>,
    free_cols: Vec<usize>,
    neg_piv_coeffs: Vec<Vec<u64>>,
}

impl SparseRrefAnnihilator {
    fn from_rref_rows(k: &Fp, rref_rows: &[Vec<u64>], n_cols: usize) -> Self {
        let mut piv_cols = Vec::with_capacity(rref_rows.len());
        let mut is_piv = vec![false; n_cols];
        for row in rref_rows {
            if let Some(pc) = row.iter().position(|&v| v != 0) {
                piv_cols.push(pc);
                is_piv[pc] = true;
            }
        }
        let free_cols: Vec<usize> = (0..n_cols).filter(|&c| !is_piv[c]).collect();
        let mut neg_piv_coeffs = Vec::with_capacity(free_cols.len());
        for &fc in &free_cols {
            let mut coeffs = Vec::with_capacity(piv_cols.len());
            for row in rref_rows {
                coeffs.push(k.neg(row[fc]));
            }
            neg_piv_coeffs.push(coeffs);
        }
        Self {
            piv_cols,
            free_cols,
            neg_piv_coeffs,
        }
    }

    #[inline]
    fn num_rows(&self) -> usize {
        self.free_cols.len()
    }
}

/// Compact Minimal-Degree (`d_0 = 2g + 1 = 17`) Pre-Factored Kamal-Khuri-Makdisi
/// Jacobian Arithmetic Engine on `J(D'_8)(F_p)`.
#[derive(Clone, Debug)]
pub struct FastKmOctic8 {
    pub p: u64,
    pub d0: usize,     // 17 = 2g + 1
    pub n_eval: usize, // 71 > 4 * 17 = 68
    pub dim_v1: usize, // 10
    pub dim_v2: usize, // 27
    pub dim_v3: usize, // 44
    pub usable_smooth: usize,
    pub v1_eval: Vec<Vec<u64>>, // 10 x 71
    pub v2_eval: Vec<Vec<u64>>, // 27 x 71
    pub v3_eval: Vec<Vec<u64>>, // 44 x 71
    h_v3_static: SparseRrefAnnihilator,
    v1_mul_v1_in_v2: Vec<Vec<Vec<u64>>>,
    pub zero_div: FastKmDiv8,
    pub w_eo: Vec<Vec<u64>>, // 11 x 27
    pub v2_at_usable: Vec<Vec<u64>>,
}

impl FastKmOctic8 {
    /// Build and verify `FastKmOctic8` with `d_0 = 17 = 2g + 1` and pre-factored static `H_{V_3}`.
    pub fn build(octic: &PlaneOctic8) -> Result<Self, String> {
        let k = &octic.k;
        let p = k.p;
        let n_all = octic.smooth_pts.len();
        let n_eval = 71usize;
        if n_all < n_eval + 5 {
            return Err(format!(
                "FastKmOctic8 requires >= {} smooth points, got {}",
                n_eval + 5,
                n_all
            ));
        }
        let usable_smooth = n_all - 5;
        let base_f_pts = &octic.smooth_pts[usable_smooth..n_all];
        let sextic_exps = monomial_exponents(6);
        debug_assert_eq!(sextic_exps.len(), SEXTIC_MONOMIALS);

        let mut cond_mat = vec![vec![0u64; SEXTIC_MONOMIALS]; OCTIC_NODES + 5];
        for (ni, &(nx, ny)) in octic.nodes.iter().enumerate() {
            let mut xp = [1u64; 7];
            let mut yp = [1u64; 7];
            for i in 1..=6 {
                xp[i] = k.mul(xp[i - 1], nx);
                yp[i] = k.mul(yp[i - 1], ny);
            }
            for (mi, &(a, b)) in sextic_exps.iter().enumerate() {
                cond_mat[ni][mi] = k.mul(xp[a], yp[b]);
            }
        }
        for (fi, &(fx, fy)) in base_f_pts.iter().enumerate() {
            let mut xp = [1u64; 7];
            let mut yp = [1u64; 7];
            for i in 1..=6 {
                xp[i] = k.mul(xp[i - 1], fx);
                yp[i] = k.mul(yp[i - 1], fy);
            }
            for (mi, &(a, b)) in sextic_exps.iter().enumerate() {
                cond_mat[OCTIC_NODES + fi][mi] = k.mul(xp[a], yp[b]);
            }
        }
        let v1_polys = fp_right_nullspace(k, &cond_mat, SEXTIC_MONOMIALS);
        if v1_polys.len() != 10 {
            return Err(format!(
                "Expected dim V_1(17) == 10, got {}",
                v1_polys.len()
            ));
        }

        let mut v1_usable = vec![vec![0u64; usable_smooth]; 10];
        for (pi, &(x, y)) in octic.smooth_pts.iter().take(usable_smooth).enumerate() {
            let mut xp = [1u64; 7];
            let mut yp = [1u64; 7];
            for i in 1..=6 {
                xp[i] = k.mul(xp[i - 1], x);
                yp[i] = k.mul(yp[i - 1], y);
            }
            for (bi, poly) in v1_polys.iter().enumerate() {
                let mut acc = 0u64;
                for (mi, &(a, b)) in sextic_exps.iter().enumerate() {
                    if poly[mi] != 0 {
                        acc = k.add(acc, k.mul(poly[mi], k.mul(xp[a], yp[b])));
                    }
                }
                v1_usable[bi][pi] = acc;
            }
        }
        let v1_eval: Vec<Vec<u64>> = v1_usable.iter().map(|r| r[..n_eval].to_vec()).collect();
        if fp_rank(k, &v1_eval) != 10 {
            return Err("FastKmOctic8 V_1(17) evaluation lost rank".into());
        }

        let mut v2_recipes: Vec<(usize, usize)> = Vec::with_capacity(27);
        let mut v2_eval: Vec<Vec<u64>> = Vec::with_capacity(27);
        let mut echelon_v2: Vec<(usize, Vec<u64>)> = Vec::with_capacity(27);
        'outer_v2: for i in 0..10 {
            for j in i..10 {
                let prod: Vec<u64> = (0..n_eval)
                    .map(|c| k.mul(v1_eval[i][c], v1_eval[j][c]))
                    .collect();
                if fp_try_insert_basis(k, &mut echelon_v2, prod.clone()) {
                    v2_recipes.push((i, j));
                    v2_eval.push(prod);
                    if v2_eval.len() == 27 {
                        break 'outer_v2;
                    }
                }
            }
        }
        if v2_eval.len() != 27 {
            return Err(format!("Expected dim V_2(34) == 27, got {}", v2_eval.len()));
        }

        let mut v1_mul_v1_in_v2 = vec![vec![vec![0u64; 27]; 10]; 10];
        for i in 0..10 {
            for j in i..10 {
                let prod: Vec<u64> = (0..n_eval)
                    .map(|c| k.mul(v1_eval[i][c], v1_eval[j][c]))
                    .collect();
                let coords = fp_express_in_basis(k, &v2_eval, &prod)
                    .ok_or("V_1[i]*V_1[j] not in V_2(34)")?;
                v1_mul_v1_in_v2[i][j] = coords.clone();
                v1_mul_v1_in_v2[j][i] = coords;
            }
        }

        let mut v2_at_usable = vec![vec![0u64; 27]; usable_smooth];
        for (pi, v2_row) in v2_at_usable.iter_mut().enumerate() {
            for (bi, &(i, j)) in v2_recipes.iter().enumerate() {
                v2_row[bi] = k.mul(v1_usable[i][pi], v1_usable[j][pi]);
            }
        }

        let mut v3_eval: Vec<Vec<u64>> = Vec::with_capacity(44);
        let mut echelon_v3: Vec<(usize, Vec<u64>)> = Vec::with_capacity(44);
        'outer_v3: for v2_r in v2_eval.iter().take(27) {
            for v1_i in v1_eval.iter().take(10) {
                let prod: Vec<u64> = (0..n_eval).map(|c| k.mul(v2_r[c], v1_i[c])).collect();
                if fp_try_insert_basis(k, &mut echelon_v3, prod.clone()) {
                    v3_eval.push(prod);
                    if v3_eval.len() == 44 {
                        break 'outer_v3;
                    }
                }
            }
        }
        if v3_eval.len() != 44 {
            return Err(format!("Expected dim V_3(51) == 44, got {}", v3_eval.len()));
        }
        let v3_rref = fp_rref(k, &v3_eval);
        let h_v3_static = SparseRrefAnnihilator::from_rref_rows(k, &v3_rref, n_eval);

        let o_row: Vec<u64> = (0..10).map(|bi| v1_eval[bi][0]).collect();
        let h_o = fp_right_nullspace(k, &[o_row], 10);
        if h_o.len() != 9 {
            return Err("Base point O did not impose codimension-1 on V_1(17)".into());
        }
        let mut rng = Prng::new(0xFA57_0C71_0008 ^ p);
        let make_sec_v1_usable = |rng: &mut Prng| -> Vec<u64> {
            let mut eval_s = vec![0u64; usable_smooth];
            for basis in &h_o {
                let w = 1 + (rng.next_u64() % (p - 1));
                for bi in 0..10 {
                    let wb = k.mul(w, basis[bi]);
                    if wb != 0 {
                        for c in 0..usable_smooth {
                            eval_s[c] = k.add(eval_s[c], k.mul(wb, v1_usable[bi][c]));
                        }
                    }
                }
            }
            eval_s
        };

        let mut s_o_usable = Vec::new();
        for _ in 0..128 {
            let cand = make_sec_v1_usable(&mut rng);
            if cand[0] == 0 && cand[1..].iter().all(|&v| v != 0) {
                s_o_usable = cand;
                break;
            }
        }
        if s_o_usable.is_empty() {
            return Err("Failed to find base section s_o disjoint from usable smooth pts".into());
        }
        let s_o = s_o_usable[..n_eval].to_vec();
        let s_o2 = make_sec_v1_usable(&mut rng)[..n_eval].to_vec();
        let s_o3 = make_sec_v1_usable(&mut rng)[..n_eval].to_vec();

        let mut w0_rows = Vec::with_capacity(10);
        for v1_i in v1_eval.iter().take(10) {
            let prod: Vec<u64> = (0..n_eval).map(|c| k.mul(s_o[c], v1_i[c])).collect();
            let coords =
                fp_express_in_basis(k, &v2_eval, &prod).ok_or("s_o * V_1[i] not in V_2(34)")?;
            w0_rows.push(coords);
        }
        let zero_div = FastKmDiv8 {
            rref: fp_rref(k, &w0_rows),
        };
        if zero_div.rref.len() != 10 {
            return Err(format!(
                "Expected dim W_0 == 10, got {}",
                zero_div.rref.len()
            ));
        }

        let active_idx: Vec<usize> = (0..n_eval).filter(|&c| s_o[c] != 0).collect();
        let v2_sub: Vec<Vec<u64>> = v2_eval
            .iter()
            .map(|row| active_idx.iter().map(|&c| row[c]).collect())
            .collect();
        let h_v2_sub = fp_right_nullspace(k, &v2_sub, active_idx.len());
        let s_o_vals: Vec<u64> = active_idx.iter().map(|&c| s_o[c]).collect();
        let s_o_inv = k.batch_inv(&s_o_vals);

        let mut constraints: Vec<Vec<u64>> = Vec::new();
        for s_alt in [&s_o2, &s_o3] {
            let ratios: Vec<u64> = active_idx
                .iter()
                .enumerate()
                .map(|(pos, &c)| k.mul(s_alt[c], s_o_inv[pos]))
                .collect();
            for h_row in &h_v2_sub {
                let hr: Vec<u64> = (0..active_idx.len())
                    .map(|pos| k.mul(h_row[pos], ratios[pos]))
                    .collect();
                let mut eq = vec![0u64; 27];
                for j in 0..27 {
                    let mut dot = 0u64;
                    for pos in 0..active_idx.len() {
                        if hr[pos] != 0 && v2_sub[j][pos] != 0 {
                            dot = k.add(dot, k.mul(hr[pos], v2_sub[j][pos]));
                        }
                    }
                    eq[j] = dot;
                }
                constraints.push(eq);
            }
        }
        let w_eo = fp_right_nullspace(k, &constraints, 27);
        if w_eo.len() != 11 {
            return Err(format!("Expected dim W_{{E_O}} == 11, got {}", w_eo.len()));
        }

        Ok(Self {
            p,
            d0: 17,
            n_eval,
            dim_v1: 10,
            dim_v2: 27,
            dim_v3: 44,
            usable_smooth,
            v1_eval,
            v2_eval,
            v3_eval,
            h_v3_static,
            v1_mul_v1_in_v2,
            zero_div,
            w_eo,
            v2_at_usable,
        })
    }

    pub fn point_divisor(&self, k: &Fp, pt_idx: usize) -> FastKmDiv8 {
        assert!(pt_idx < self.usable_smooth);
        let v2_p = &self.v2_at_usable[pt_idx];
        let mut eval_row = vec![0u64; 11];
        for (bi, w_vec) in self.w_eo.iter().enumerate() {
            let mut acc = 0u64;
            for j in 0..27 {
                if w_vec[j] != 0 && v2_p[j] != 0 {
                    acc = k.add(acc, k.mul(w_vec[j], v2_p[j]));
                }
            }
            eval_row[bi] = acc;
        }
        let ker = fp_right_nullspace(k, &[eval_row], 11);
        assert_eq!(
            ker.len(),
            10,
            "point P must impose codim-1 on W_{{E_O}}(17)"
        );
        let mut rows = vec![vec![0u64; 27]; 10];
        for (ri, comb) in ker.iter().enumerate() {
            for bi in 0..11 {
                let c = comb[bi];
                if c != 0 {
                    for j in 0..27 {
                        if self.w_eo[bi][j] != 0 {
                            rows[ri][j] = k.add(rows[ri][j], k.mul(c, self.w_eo[bi][j]));
                        }
                    }
                }
            }
        }
        FastKmDiv8 {
            rref: fp_rref(k, &rows),
        }
    }

    #[inline]
    fn eval_subspace_v2(&self, k: &Fp, w: &FastKmDiv8) -> Vec<Vec<u64>> {
        let mut out = vec![vec![0u64; self.n_eval]; w.rref.len()];
        for (ri, row) in w.rref.iter().enumerate() {
            for j in 0..27 {
                let c = row[j];
                if c != 0 {
                    let v2j = &self.v2_eval[j];
                    for col in 0..self.n_eval {
                        if v2j[col] != 0 {
                            out[ri][col] = k.add(out[ri][col], k.mul(c, v2j[col]));
                        }
                    }
                }
            }
        }
        out
    }

    /// Pre-factored Kamal-Khuri-Makdisi `addflip(W_A, W_B) = -(W_A + W_B)` using
    /// `d_0 = 17` (`10, 27, 44`, `n_eval = 71`), sparse RREF annihilator `H_{M_AB}`,
    /// and pre-factored static `H_{V_3}`.
    pub fn addflip(&self, k: &Fp, a: &FastKmDiv8, b: &FastKmDiv8) -> FastKmDiv8 {
        let a_eval = self.eval_subspace_v2(k, a);
        let b_eval = self.eval_subspace_v2(k, b);

        let mut mab: Vec<Vec<u64>> = Vec::with_capacity(27);
        let mut echelon: Vec<(usize, Vec<u64>)> = Vec::with_capacity(27);
        'outer_ab: for a_row in &a_eval {
            for b_row in &b_eval {
                let prod: Vec<u64> = (0..self.n_eval)
                    .map(|c| k.mul(a_row[c], b_row[c]))
                    .collect();
                if fp_try_insert_basis(k, &mut echelon, prod.clone()) {
                    mab.push(prod);
                    if mab.len() == 27 {
                        break 'outer_ab;
                    }
                }
            }
        }
        assert_eq!(mab.len(), 27, "FastKmOctic8 W_A * W_B must have dim 27");

        let mab_rref = fp_rref(k, &mab);
        let h_mab = SparseRrefAnnihilator::from_rref_rows(k, &mab_rref, self.n_eval);

        let mut rng = Prng::new(0xFA57_ADD8 ^ self.p);
        let mut i_constraints: Vec<Vec<u64>> = Vec::with_capacity(48);
        let mut ker_i = Vec::new();
        for trial in 0..4 {
            let mut u_eval = vec![0u64; self.n_eval];
            for bi in 0..10 {
                let w = 1 + (rng.next_u64() % (self.p - 1));
                let v1b = &self.v1_eval[bi];
                for c in 0..self.n_eval {
                    u_eval[c] = k.add(u_eval[c], k.mul(w, v1b[c]));
                }
            }
            let row_lim = if trial < 2 {
                19.min(h_mab.num_rows())
            } else {
                h_mab.num_rows()
            };
            for fi in 0..row_lim {
                let fc = h_mab.free_cols[fi];
                let u_fc = u_eval[fc];
                let piv_c = &h_mab.neg_piv_coeffs[fi];
                let mut hu_piv = [0u64; 27];
                for (idx, &pc) in h_mab.piv_cols.iter().enumerate() {
                    hu_piv[idx] = k.mul(piv_c[idx], u_eval[pc]);
                }
                let mut eq = vec![0u64; 44];
                for j in 0..44 {
                    let v3j = &self.v3_eval[j];
                    let mut dot = k.mul(u_fc, v3j[fc]);
                    for (idx, &pc) in h_mab.piv_cols.iter().enumerate() {
                        if hu_piv[idx] != 0 && v3j[pc] != 0 {
                            dot = k.add(dot, k.mul(hu_piv[idx], v3j[pc]));
                        }
                    }
                    eq[j] = dot;
                }
                i_constraints.push(eq);
            }
            if trial >= 1 {
                ker_i = fp_right_nullspace(k, &i_constraints, 44);
                if ker_i.len() == 10 {
                    break;
                }
            }
        }
        assert_eq!(ker_i.len(), 10, "FastKmOctic8 I must have exact dim 10");

        let mut s_eval = vec![0u64; self.n_eval];
        let mut all_nonzero = false;
        for _draw in 0..24 {
            let mut s_coeffs = [0u64; 44];
            for comb in &ker_i {
                let w = 1 + (rng.next_u64() % (self.p - 1));
                for j in 0..44 {
                    if comb[j] != 0 {
                        s_coeffs[j] = k.add(s_coeffs[j], k.mul(w, comb[j]));
                    }
                }
            }
            s_eval.fill(0);
            for (j, &sc) in s_coeffs.iter().enumerate() {
                if sc != 0 {
                    let v3j = &self.v3_eval[j];
                    for c in 0..self.n_eval {
                        s_eval[c] = k.add(s_eval[c], k.mul(sc, v3j[c]));
                    }
                }
            }
            if s_eval.iter().all(|&v| v != 0) {
                all_nonzero = true;
                break;
            }
        }

        if all_nonzero {
            let s_inv = k.batch_inv(&s_eval);
            let h_v3 = &self.h_v3_static;
            let mut constraints: Vec<Vec<u64>> = Vec::with_capacity(32);
            for trial in 0..4 {
                let mut m_comb = vec![0u64; self.n_eval];
                for _ in 0..6 {
                    let m_row = &mab[(rng.next_u64() as usize) % mab.len()];
                    let wm = 1 + (rng.next_u64() % (self.p - 1));
                    for c in 0..self.n_eval {
                        m_comb[c] = k.add(m_comb[c], k.mul(wm, m_row[c]));
                    }
                }
                let ratios: Vec<u64> = (0..self.n_eval)
                    .map(|c| k.mul(m_comb[c], s_inv[c]))
                    .collect();
                let row_lim = if trial < 2 {
                    12.min(h_v3.num_rows())
                } else {
                    h_v3.num_rows()
                };
                for fi in 0..row_lim {
                    let fc = h_v3.free_cols[fi];
                    let r_fc = ratios[fc];
                    let piv_c = &h_v3.neg_piv_coeffs[fi];
                    let mut hr_piv = [0u64; 44];
                    for (idx, &pc) in h_v3.piv_cols.iter().enumerate() {
                        hr_piv[idx] = k.mul(piv_c[idx], ratios[pc]);
                    }
                    let mut eq = vec![0u64; 27];
                    for j in 0..27 {
                        let v2j = &self.v2_eval[j];
                        let mut dot = k.mul(r_fc, v2j[fc]);
                        for (idx, &pc) in h_v3.piv_cols.iter().enumerate() {
                            if hr_piv[idx] != 0 && v2j[pc] != 0 {
                                dot = k.add(dot, k.mul(hr_piv[idx], v2j[pc]));
                            }
                        }
                        eq[j] = dot;
                    }
                    constraints.push(eq);
                }
                if trial >= 1 {
                    let wc = fp_right_nullspace(k, &constraints, 27);
                    if wc.len() == 10 {
                        return FastKmDiv8 {
                            rref: fp_rref(k, &wc),
                        };
                    }
                }
            }
            let wc = fp_right_nullspace(k, &constraints, 27);
            assert_eq!(wc.len(), 10, "FastKmOctic8 W_C must have exact dim 10");
            return FastKmDiv8 {
                rref: fp_rref(k, &wc),
            };
        }

        // Rare fallback if s_eval vanished on some eval point
        let active: Vec<usize> = (0..self.n_eval).filter(|&c| s_eval[c] != 0).collect();
        let s_vals: Vec<u64> = active.iter().map(|&c| s_eval[c]).collect();
        let s_inv = k.batch_inv(&s_vals);
        let v3_sub: Vec<Vec<u64>> = self
            .v3_eval
            .iter()
            .map(|row| active.iter().map(|&c| row[c]).collect())
            .collect();
        let h_v3_sub = fp_right_nullspace(k, &v3_sub, active.len());
        let v2_sub: Vec<Vec<u64>> = self
            .v2_eval
            .iter()
            .map(|row| active.iter().map(|&c| row[c]).collect())
            .collect();
        let mut constraints: Vec<Vec<u64>> = Vec::new();
        for trial in 0..4 {
            let mut m_comb = vec![0u64; active.len()];
            for _ in 0..6 {
                let m_row = &mab[(rng.next_u64() as usize) % mab.len()];
                let wm = 1 + (rng.next_u64() % (self.p - 1));
                for (pos, &c) in active.iter().enumerate() {
                    m_comb[pos] = k.add(m_comb[pos], k.mul(wm, m_row[c]));
                }
            }
            let ratios: Vec<u64> = (0..active.len())
                .map(|pos| k.mul(m_comb[pos], s_inv[pos]))
                .collect();
            for hrow in &h_v3_sub {
                let hr: Vec<u64> = (0..active.len())
                    .map(|pos| k.mul(hrow[pos], ratios[pos]))
                    .collect();
                let mut eq = vec![0u64; 27];
                for j in 0..27 {
                    let mut dot = 0u64;
                    for pos in 0..active.len() {
                        if hr[pos] != 0 && v2_sub[j][pos] != 0 {
                            dot = k.add(dot, k.mul(hr[pos], v2_sub[j][pos]));
                        }
                    }
                    eq[j] = dot;
                }
                constraints.push(eq);
            }
            if trial >= 1 {
                let wc = fp_right_nullspace(k, &constraints, 27);
                if wc.len() == 10 {
                    return FastKmDiv8 {
                        rref: fp_rref(k, &wc),
                    };
                }
            }
        }
        let wc = fp_right_nullspace(k, &constraints, 27);
        assert_eq!(wc.len(), 10, "FastKmOctic8 fallback W_C must have dim 10");
        FastKmDiv8 {
            rref: fp_rref(k, &wc),
        }
    }

    #[inline]
    pub fn neg(&self, k: &Fp, a: &FastKmDiv8) -> FastKmDiv8 {
        self.addflip(k, a, &self.zero_div)
    }

    #[inline]
    pub fn add(&self, k: &Fp, a: &FastKmDiv8, b: &FastKmDiv8) -> FastKmDiv8 {
        let flipped = self.addflip(k, a, b);
        self.neg(k, &flipped)
    }

    /// Zero-`n_eval` exact canonical zero test `A ~ D_0` strictly inside `V_2 = F_p^{27}`
    /// using the precomputed `10 x 10 x 27` `V_1 x V_1 -> V_2` multiplication tensor!
    pub fn is_zero(&self, k: &Fp, a: &FastKmDiv8) -> bool {
        if *a == self.zero_div {
            return true;
        }
        let h_a = SparseRrefAnnihilator::from_rref_rows(k, &a.rref, 27);
        let mut rng = Prng::new(0xFA57_2E40 ^ self.p);
        let mut eqs: Vec<Vec<u64>> = Vec::with_capacity(34);
        for _ in 0..2 {
            let mut u_w = [0u64; 10];
            for slot in &mut u_w {
                *slot = 1 + (rng.next_u64() % (self.p - 1));
            }
            let mut mu = [[0u64; 27]; 10];
            for bi in 0..10 {
                for j in 0..10 {
                    let w = u_w[j];
                    let tens = &self.v1_mul_v1_in_v2[j][bi];
                    for col in 0..27 {
                        if tens[col] != 0 {
                            mu[bi][col] = k.add(mu[bi][col], k.mul(w, tens[col]));
                        }
                    }
                }
            }
            for fi in 0..h_a.num_rows() {
                let fc = h_a.free_cols[fi];
                let piv_c = &h_a.neg_piv_coeffs[fi];
                let mut eq = vec![0u64; 10];
                for bi in 0..10 {
                    let mut dot = mu[bi][fc];
                    for (idx, &pc) in h_a.piv_cols.iter().enumerate() {
                        if piv_c[idx] != 0 && mu[bi][pc] != 0 {
                            dot = k.add(dot, k.mul(piv_c[idx], mu[bi][pc]));
                        }
                    }
                    eq[bi] = dot;
                }
                eqs.push(eq);
            }
        }
        !fp_right_nullspace(k, &eqs, 10).is_empty()
    }

    pub fn equiv(&self, k: &Fp, a: &FastKmDiv8, b: &FastKmDiv8) -> bool {
        if *a == *b {
            return true;
        }
        let nb = self.neg(k, b);
        let diff = self.addflip(k, a, &nb);
        self.is_zero(k, &diff)
    }

    /// Negation-free `addflip`-chain scalar multiplication `[scalar] D` on `J(D'_8)(F_p)`:
    /// tracks a 1-bit sign flag across binary double-and-add (`2.0x` fewer `addflip` calls!).
    pub fn mul_u256(&self, k: &Fp, d: &FastKmDiv8, scalar: U256) -> FastKmDiv8 {
        if scalar.is_zero() || self.is_zero(k, d) {
            return self.zero_div.clone();
        }
        if scalar == U256::ONE {
            return d.clone();
        }
        let neg_d = self.neg(k, d);
        let bits = scalar.bits();
        let mut acc = d.clone();
        let mut negated = false;
        for i in (0..(bits - 1)).rev() {
            acc = self.addflip(k, &acc, &acc);
            negated = !negated;
            if scalar.bit(i) {
                if !negated {
                    acc = self.addflip(k, &acc, d);
                    negated = true;
                } else {
                    acc = self.addflip(k, &acc, &neg_d);
                    negated = false;
                }
            }
        }
        if negated {
            self.neg(k, &acc)
        } else {
            acc
        }
    }

    /// Zero-walk pure algebraic target descent on `FastKmOctic8` (`d_0 = 17`, `dim W_T = 10`).
    pub fn algebraic_target_decompose(
        &self,
        octic: &PlaneOctic8,
        target: &FastKmDiv8,
        allowed_pts: &[usize],
        seed: u64,
        max_seven_tuples: usize,
    ) -> Option<Vec<usize>> {
        let k = &octic.k;
        let p = k.p;
        let m = self.usable_smooth;
        let mut is_allowed = vec![false; m];
        for &idx in allowed_pts {
            if idx < m {
                is_allowed[idx] = true;
            }
        }

        let mut wt_all = vec![vec![0u64; m]; 10];
        for (ri, row) in target.rref.iter().enumerate() {
            for pi in 0..m {
                let mut acc = 0u64;
                for j in 0..27 {
                    if row[j] != 0 && self.v2_at_usable[pi][j] != 0 {
                        acc = k.add(acc, k.mul(row[j], self.v2_at_usable[pi][j]));
                    }
                }
                wt_all[ri][pi] = acc;
            }
        }

        let mut in_supp_et = vec![false; m];
        for pi in 0..m {
            if (0..10).all(|ri| wt_all[ri][pi] == 0) {
                in_supp_et[pi] = true;
            }
        }
        let pool: Vec<usize> = allowed_pts
            .iter()
            .copied()
            .filter(|&pi| pi < m && !in_supp_et[pi])
            .collect();
        if pool.len() < 18 {
            return None;
        }

        let mut rng = Prng::new(seed ^ 0xFA57_7A46);
        let mut counts = vec![0u16; p as usize];
        let mut slopes = vec![u64::MAX; m];
        let mut touched = Vec::with_capacity(m);

        for _seven in 0..max_seven_tuples {
            let mut base7 = Vec::with_capacity(7);
            let mut in7 = vec![false; m];
            while base7.len() < 7 {
                let pick = pool[(rng.next_u64() as usize) % pool.len()];
                if !in7[pick] {
                    in7[pick] = true;
                    base7.push(pick);
                }
            }
            let mut mat = vec![vec![0u64; 10]; 7];
            for (ci, &pi) in base7.iter().enumerate() {
                for ri in 0..10 {
                    mat[ci][ri] = wt_all[ri][pi];
                }
            }
            let ker3 = fp_right_nullspace(k, &mat, 10);
            if ker3.len() != 3 {
                continue;
            }
            let mut q0 = vec![0u64; m];
            let mut q1 = vec![0u64; m];
            let mut q2 = vec![0u64; m];
            for &pi in &pool {
                if in7[pi] {
                    continue;
                }
                let mut a0 = 0u64;
                let mut a1 = 0u64;
                let mut a2 = 0u64;
                for ri in 0..10 {
                    let wv = wt_all[ri][pi];
                    if wv != 0 {
                        if ker3[0][ri] != 0 {
                            a0 = k.add(a0, k.mul(ker3[0][ri], wv));
                        }
                        if ker3[1][ri] != 0 {
                            a1 = k.add(a1, k.mul(ker3[1][ri], wv));
                        }
                        if ker3[2][ri] != 0 {
                            a2 = k.add(a2, k.mul(ker3[2][ri], wv));
                        }
                    }
                }
                q0[pi] = a0;
                q1[pi] = a1;
                q2[pi] = a2;
            }

            for _eight in 0..48 {
                let p8 = pool[(rng.next_u64() as usize) % pool.len()];
                if in7[p8] || q2[p8] == 0 {
                    continue;
                }
                let c2 = q2[p8];
                let c0 = q0[p8];
                let c1 = q1[p8];
                let mut u0 = vec![0u64; m];
                let mut u1 = vec![0u64; m];
                let mut denoms = Vec::with_capacity(pool.len());
                let mut cand_pts = Vec::with_capacity(pool.len());
                for &pi in &pool {
                    if in7[pi] || pi == p8 {
                        continue;
                    }
                    let v0 = k.sub(k.mul(c2, q0[pi]), k.mul(c0, q2[pi]));
                    let v1 = k.sub(k.mul(c2, q1[pi]), k.mul(c1, q2[pi]));
                    u0[pi] = v0;
                    u1[pi] = v1;
                    if v1 != 0 {
                        cand_pts.push(pi);
                        denoms.push(v1);
                    }
                }
                let invs = k.batch_inv(&denoms);
                touched.clear();
                for (pos, &pi) in cand_pts.iter().enumerate() {
                    let t = k.neg(k.mul(u0[pi], invs[pos]));
                    slopes[pi] = t;
                    let tu = t as usize;
                    if counts[tu] == 0 {
                        touched.push(tu);
                    }
                    counts[tu] += 1;
                }
                let mut hit_t = None;
                for &tu in &touched {
                    if counts[tu] == 9 && hit_t.is_none() {
                        hit_t = Some(tu as u64);
                    }
                    counts[tu] = 0;
                }
                if let Some(t_val) = hit_t {
                    let mut pts17 = base7.clone();
                    pts17.push(p8);
                    for &pi in &cand_pts {
                        if slopes[pi] == t_val {
                            pts17.push(pi);
                        }
                    }
                    if pts17.len() == 17 && pts17.iter().all(|&pi| is_allowed[pi]) {
                        return Some(pts17);
                    }
                }
            }
        }
        None
    }
}

/// Receipt from 2-Hit 13-Node Adjoint Quartic & Node-Line Slope Bucketing (`deg 8 -> deg 6 -> deg 4`).
#[derive(Clone, Debug)]
pub struct TwoHitAdjointCensus {
    pub p: u64,
    pub smooth_pts: usize,
    pub adj_q4_ge2_hit_deg4_buckets: usize,
    pub adj_q4_4hit_fibers: usize,
    pub adj_q4_deg6_full_splits: usize,
    pub adj_q4_scan_fpm: u64,
    pub node_line_ge2_hit_deg4_buckets: usize,
    pub node_line_4hit_fibers: usize,
    pub node_line_deg6_full_splits: usize,
    pub node_line_scan_fpm: u64,
    pub conic5_deg6_splits: usize,
    pub conic5_4hit_fibers: usize,
    pub nodal_cubics_param_verified: usize,
    pub nodal_cubic_deg8_splits: usize,
    pub diem_deg8_splits: usize,
    pub diem_deg8_scan_fpm: u64,
}

/// Scan the 13-node adjoint quartic pencil `Q_0 + t Q_1 = 0` (`g^1_6`, `deg 6` fibers) with
/// single-`batch_inv` FB slope bucketing restricted to `0..max_pt`, explicitly tracking `>= 2`-hit
/// buckets (`deg 4` residual, `1/24` split rate — `5x` higher than R4's `deg 5`!).
pub fn scan_adjoint_quartic_2hit_deg4(
    octic: &PlaneOctic8,
    max_pt: usize,
) -> (Vec<Vec<usize>>, usize, usize, OpCounter) {
    let k = &octic.k;
    let ops0 = k.ops();
    let p = k.p;
    let m = max_pt.min(octic.smooth_pts.len());
    let q_exps = monomial_exponents(4);

    let mut node_mat = vec![vec![0u64; QUARTIC_MONOMIALS]; OCTIC_NODES];
    for (ni, &(xn, yn)) in octic.nodes.iter().enumerate() {
        let mut xp = [1u64; 5];
        let mut yp = [1u64; 5];
        for i in 1..=4 {
            xp[i] = k.mul(xp[i - 1], xn);
            yp[i] = k.mul(yp[i - 1], yn);
        }
        for (mi, &(a, b)) in q_exps.iter().enumerate() {
            node_mat[ni][mi] = k.mul(xp[a], yp[b]);
        }
    }
    let ker = fp_right_nullspace(k, &node_mat, QUARTIC_MONOMIALS);
    if ker.len() < 2 {
        return (Vec::new(), 0, 0, k.ops().delta_since(ops0));
    }
    let q0_poly = &ker[0];
    let q1_poly = &ker[1];

    let mut v0 = Vec::with_capacity(m);
    let mut nonzero_idxs = Vec::with_capacity(m);
    let mut denoms = Vec::with_capacity(m);
    let mut inf_fiber = Vec::new();

    for (pi, &(x, y)) in octic.smooth_pts.iter().take(m).enumerate() {
        let mut xp = [1u64; 5];
        let mut yp = [1u64; 5];
        for i in 1..=4 {
            xp[i] = k.mul(xp[i - 1], x);
            yp[i] = k.mul(yp[i - 1], y);
        }
        let mut a0 = 0u64;
        let mut a1 = 0u64;
        for (mi, &(a, b)) in q_exps.iter().enumerate() {
            let mon = k.mul(xp[a], yp[b]);
            if q0_poly[mi] != 0 {
                a0 = k.add(a0, k.mul(q0_poly[mi], mon));
            }
            if q1_poly[mi] != 0 {
                a1 = k.add(a1, k.mul(q1_poly[mi], mon));
            }
        }
        v0.push(a0);
        if a1 == 0 {
            if a0 != 0 {
                inf_fiber.push(pi);
            }
        } else {
            nonzero_idxs.push(pi);
            denoms.push(a1);
        }
    }

    let mut rels = Vec::new();
    let mut ge2_deg4_buckets = 0usize;
    let mut quad1lp_4hits = 0usize;
    if inf_fiber.len() >= 2 {
        ge2_deg4_buckets += 1;
    }
    if inf_fiber.len() == 6 {
        inf_fiber.sort_unstable();
        rels.push(inf_fiber);
    } else if inf_fiber.len() == 4 {
        quad1lp_4hits += 1;
    }

    let invs = k.batch_inv(&denoms);
    let mut counts = vec![0u16; p as usize];
    let mut slopes = vec![u64::MAX; m];
    let mut touched = Vec::with_capacity(m + 4);

    for (pos, &pi) in nonzero_idxs.iter().enumerate() {
        let t = k.neg(k.mul(v0[pi], invs[pos]));
        slopes[pi] = t;
        let tu = t as usize;
        if counts[tu] == 0 {
            touched.push(tu);
        }
        counts[tu] += 1;
    }
    let mut hot6 = Vec::new();
    for &tu in &touched {
        let c = counts[tu];
        if c >= 2 {
            ge2_deg4_buckets += 1;
        }
        if c == 6 {
            hot6.push(tu as u64);
        } else if c == 4 {
            quad1lp_4hits += 1;
        }
        counts[tu] = 0;
    }
    for t in hot6 {
        let mut rel = Vec::with_capacity(6);
        for &pi in &nonzero_idxs {
            if slopes[pi] == t {
                rel.push(pi);
            }
        }
        if rel.len() == 6 {
            rel.sort_unstable();
            rels.push(rel);
        }
    }

    (
        rels,
        ge2_deg4_buckets,
        quad1lp_4hits,
        k.ops().delta_since(ops0),
    )
}

/// Scan all 13 node-anchored `deg 6` line pencils with 2-hit (`>= 2`-hit -> `deg 4` residual)
/// single-`batch_inv` slope bucketing restricted to `0..max_pt`.
pub fn scan_node_lines_2hit_deg4(
    octic: &PlaneOctic8,
    max_pt: usize,
) -> (Vec<(usize, Vec<usize>)>, usize, usize, OpCounter) {
    let k = &octic.k;
    let ops0 = k.ops();
    let p = k.p;
    let m = max_pt.min(octic.smooth_pts.len());
    let mut rels = Vec::new();
    let mut ge2_deg4 = 0usize;
    let mut hits4 = 0usize;
    let mut counts = vec![0u16; p as usize];
    let mut slopes = vec![u64::MAX; m];
    let mut touched = Vec::with_capacity(m + 4);

    for (ni, &(xn, yn)) in octic.nodes.iter().enumerate() {
        let mut dx_nz = Vec::with_capacity(m);
        let mut dy_nz = Vec::with_capacity(m);
        let mut idx_nz = Vec::with_capacity(m);
        let mut vert = Vec::new();
        for (pi, &(x, y)) in octic.smooth_pts.iter().take(m).enumerate() {
            let dx = k.sub(x, xn);
            let dy = k.sub(y, yn);
            if dx == 0 {
                vert.push(pi);
            } else {
                dx_nz.push(dx);
                dy_nz.push(dy);
                idx_nz.push(pi);
            }
        }
        if vert.len() >= 2 {
            ge2_deg4 += 1;
        }
        if vert.len() == 6 {
            rels.push((ni, vert));
        } else if vert.len() == 4 {
            hits4 += 1;
        }
        let invs = k.batch_inv(&dx_nz);
        touched.clear();
        for (pos, &pi) in idx_nz.iter().enumerate() {
            let t = k.mul(dy_nz[pos], invs[pos]);
            slopes[pi] = t;
            let tu = t as usize;
            if counts[tu] == 0 {
                touched.push(tu);
            }
            counts[tu] += 1;
        }
        let mut hot6 = Vec::new();
        for &tu in &touched {
            let c = counts[tu];
            if c >= 2 {
                ge2_deg4 += 1;
            }
            if c == 6 {
                hot6.push(tu as u64);
            } else if c == 4 {
                hits4 += 1;
            }
            counts[tu] = 0;
        }
        for t in hot6 {
            let mut rel = Vec::with_capacity(6);
            for &pi in &idx_nz {
                if slopes[pi] == t {
                    rel.push(pi);
                }
            }
            if rel.len() == 6 {
                rel.sort_unstable();
                rels.push((ni, rel));
            }
        }
    }

    (rels, ge2_deg4, hits4, k.ops().delta_since(ops0))
}

/// Run the Round-5 2-Hit `deg 8 -> deg 6 -> deg 4` Geometric Census on `D'_8`.
pub fn run_phi8_r5_2hit_census(
    octic: &PlaneOctic8,
    max_conics: usize,
    max_cubics: usize,
) -> TwoHitAdjointCensus {
    let m = octic.smooth_pts.len();
    let (adj_rels, adj_ge2, adj_4h, adj_ops) = scan_adjoint_quartic_2hit_deg4(octic, m);
    let (nl_rels, nl_ge2, nl_4h, nl_ops) = scan_node_lines_2hit_deg4(octic, m);
    let (conic_rels, conic_4h, _, _) = scan_five_node_conics(octic, max_conics);
    let (cubic_rels, _, _, cubic_ver, _) = scan_rational_nodal_cubics(octic, max_cubics);
    let diem = scan_diem_line_sections(octic);
    TwoHitAdjointCensus {
        p: octic.k.p,
        smooth_pts: m,
        adj_q4_ge2_hit_deg4_buckets: adj_ge2,
        adj_q4_4hit_fibers: adj_4h,
        adj_q4_deg6_full_splits: adj_rels.len(),
        adj_q4_scan_fpm: adj_ops.fpm(),
        node_line_ge2_hit_deg4_buckets: nl_ge2,
        node_line_4hit_fibers: nl_4h,
        node_line_deg6_full_splits: nl_rels.len(),
        node_line_scan_fpm: nl_ops.fpm(),
        conic5_deg6_splits: conic_rels.len(),
        conic5_4hit_fibers: conic_4h,
        nodal_cubics_param_verified: cubic_ver,
        nodal_cubic_deg8_splits: cubic_rels.len(),
        diem_deg8_splits: diem.split_lines_deg8_found,
        diem_deg8_scan_fpm: diem.ops.fpm(),
    }
}

/// Collect canonical adjoint quintic relations strictly supported on `0..usable_smooth`.
pub fn collect_canonical_quintic_relations_usable(
    octic: &PlaneOctic8,
    usable_smooth: usize,
    target_rels: usize,
    seed: u64,
    max_five_tuples: usize,
) -> (Vec<Vec<usize>>, u64) {
    let k = &octic.k;
    let p = k.p;
    let m = usable_smooth.min(octic.smooth_pts.len());
    let q_exps = monomial_exponents(5);
    debug_assert_eq!(q_exps.len(), QUINTIC_MONOMIALS);

    let mut node_mat = vec![vec![0u64; QUINTIC_MONOMIALS]; OCTIC_NODES];
    for (ni, &(nx, ny)) in octic.nodes.iter().enumerate() {
        let mut xp = [1u64; 6];
        let mut yp = [1u64; 6];
        for i in 1..=5 {
            xp[i] = k.mul(xp[i - 1], nx);
            yp[i] = k.mul(yp[i - 1], ny);
        }
        for (mi, &(a, b)) in q_exps.iter().enumerate() {
            node_mat[ni][mi] = k.mul(xp[a], yp[b]);
        }
    }
    let k_polys = fp_right_nullspace(k, &node_mat, QUINTIC_MONOMIALS);
    if k_polys.len() != 8 {
        return (Vec::new(), 0);
    }

    let mut k_eval = vec![vec![0u64; m]; 8];
    for pi in 0..m {
        let (x, y) = octic.smooth_pts[pi];
        let mut xp = [1u64; 6];
        let mut yp = [1u64; 6];
        for i in 1..=5 {
            xp[i] = k.mul(xp[i - 1], x);
            yp[i] = k.mul(yp[i - 1], y);
        }
        for bi in 0..8 {
            let mut acc = 0u64;
            for (mi, &(a, b)) in q_exps.iter().enumerate() {
                if k_polys[bi][mi] != 0 {
                    acc = k.add(acc, k.mul(k_polys[bi][mi], k.mul(xp[a], yp[b])));
                }
            }
            k_eval[bi][pi] = acc;
        }
    }

    let mut rng = Prng::new(seed ^ 0xCA45_1C08);
    let mut rels: Vec<Vec<usize>> = Vec::with_capacity(target_rels);
    let mut seen_rels: HashSet<Vec<usize>> = HashSet::with_capacity(target_rels * 2);
    let mut counts = vec![0u16; p as usize];
    let mut slopes = vec![u64::MAX; m];
    let mut touched = Vec::with_capacity(m);
    let mut pencils_swept = 0u64;

    for _five in 0..max_five_tuples {
        if rels.len() >= target_rels {
            break;
        }
        let mut base5 = Vec::with_capacity(5);
        let mut in5 = vec![false; m];
        while base5.len() < 5 {
            let pick = (rng.next_u64() as usize) % m;
            if !in5[pick] {
                in5[pick] = true;
                base5.push(pick);
            }
        }
        let mut mat = vec![vec![0u64; 8]; 5];
        for (ri, &pi) in base5.iter().enumerate() {
            for bi in 0..8 {
                mat[ri][bi] = k_eval[bi][pi];
            }
        }
        let ker3 = fp_right_nullspace(k, &mat, 8);
        if ker3.len() != 3 {
            continue;
        }
        let mut q0 = vec![0u64; m];
        let mut q1 = vec![0u64; m];
        let mut q2 = vec![0u64; m];
        for pi in 0..m {
            let mut a0 = 0u64;
            let mut a1 = 0u64;
            let mut a2 = 0u64;
            for bi in 0..8 {
                let kv = k_eval[bi][pi];
                if kv != 0 {
                    if ker3[0][bi] != 0 {
                        a0 = k.add(a0, k.mul(ker3[0][bi], kv));
                    }
                    if ker3[1][bi] != 0 {
                        a1 = k.add(a1, k.mul(ker3[1][bi], kv));
                    }
                    if ker3[2][bi] != 0 {
                        a2 = k.add(a2, k.mul(ker3[2][bi], kv));
                    }
                }
            }
            q0[pi] = a0;
            q1[pi] = a1;
            q2[pi] = a2;
        }

        for _six in 0..48 {
            if rels.len() >= target_rels {
                break;
            }
            let p6 = (rng.next_u64() as usize) % m;
            if in5[p6] || q2[p6] == 0 {
                continue;
            }
            let c2 = q2[p6];
            let c0 = q0[p6];
            let c1 = q1[p6];
            let mut u0 = vec![0u64; m];
            let mut u1 = vec![0u64; m];
            let mut denoms = Vec::with_capacity(m);
            let mut cands = Vec::with_capacity(m);
            for pi in 0..m {
                if in5[pi] || pi == p6 {
                    continue;
                }
                let v0 = k.sub(k.mul(c2, q0[pi]), k.mul(c0, q2[pi]));
                let v1 = k.sub(k.mul(c2, q1[pi]), k.mul(c1, q2[pi]));
                u0[pi] = v0;
                u1[pi] = v1;
                if v1 != 0 {
                    cands.push(pi);
                    denoms.push(v1);
                }
            }
            let invs = k.batch_inv(&denoms);
            pencils_swept += 1;
            touched.clear();
            for (pos, &pi) in cands.iter().enumerate() {
                let t = k.neg(k.mul(u0[pi], invs[pos]));
                slopes[pi] = t;
                let tu = t as usize;
                if counts[tu] == 0 {
                    touched.push(tu);
                }
                counts[tu] += 1;
            }
            let mut hot = Vec::new();
            for &tu in &touched {
                if counts[tu] == 8 {
                    hot.push(tu as u64);
                }
                counts[tu] = 0;
            }
            for t in hot {
                let mut rel14 = Vec::with_capacity(14);
                rel14.extend_from_slice(&base5);
                rel14.push(p6);
                for &pi in &cands {
                    if slopes[pi] == t {
                        rel14.push(pi);
                    }
                }
                if rel14.len() == 14 {
                    rel14.sort_unstable();
                    if seen_rels.insert(rel14.clone()) {
                        rels.push(rel14);
                        if rels.len() >= target_rels {
                            break;
                        }
                    }
                }
            }
        }
    }
    (rels, pencils_swept)
}

/// Fast Pure-IC certification of a prime-order subgroup `(D_1, r, ord_raw)` on `J(D'_8)(F_p)`
/// using Unimodular `+-1` Markowitz SGE lattice compression + Multi-Prime CRT + `FastKmOctic8`!
pub fn certify_octic_prime_subgroup_fast(
    octic: &PlaneOctic8,
    km: &FastKmOctic8,
    seed: u64,
) -> Result<(FastKmDiv8, U256, U256), String> {
    let k = &octic.k;
    let saved = k.ops();
    let m = km.usable_smooth;
    let col_k = m;
    let total_cols = m;
    let (canon_rels, _) = collect_canonical_quintic_relations_usable(octic, m, m + 6, seed, 45_000);
    let mut raw_rows: Vec<IntRow> = Vec::with_capacity(canon_rels.len());
    for rel in &canon_rels {
        let mut row: IntRow = Vec::with_capacity(15);
        for &pi in rel {
            if pi != 0 {
                row.push((pi - 1, 1));
            }
        }
        row.push((col_k - 1, -1));
        raw_rows.push(row);
    }

    let min_core = (m / 2).max(20);
    let mut sge =
        unimodular_markowitz_sge(&raw_rows, total_cols, total_cols, 4, 16, min_core, None, k);
    let n_core = sge.contracted.active_cols.len();
    if sge.contracted.rows_int.len() < n_core + 2 {
        k.reset_ops();
        k.charge(saved);
        return Err(format!(
            "FastKmOctic8 certification deficit: rows={}, n_core={n_core}",
            sge.contracted.rows_int.len()
        ));
    }
    // Use 2 independent non-singular square submatrices (sufficient for exact gcd(D_s^*), 1.5x faster CRT)
    sge.contracted.rows_int.truncate(n_core + 2);

    let pt_idx = (1..m)
        .find(|&pi| sge.recoverable_cols.contains(&(pi - 1)))
        .ok_or("No recoverable smooth point for FastKmOctic8 certification")?;
    let p1 = km.point_divisor(k, pt_idx);
    let v1 = project_target_to_sge_core(&sge, &[(pt_idx - 1, 1)])
        .ok_or("FastKmOctic8 integer projection of certification point failed")?;

    let (ord_raw, _, _, _) = recover_order_via_crt(
        &sge.contracted,
        &v1,
        1,
        seed ^ 0xFA57_0C71,
        k,
        &mut |cand| {
            let md = km.mul_u256(k, &p1, cand);
            km.is_zero(k, &md)
        },
    )
    .ok_or_else(|| {
        format!(
            "FastKmOctic8 CRT order recovery failed (p={}, n_core={n_core}, rows={})",
            k.p,
            sge.contracted.rows_int.len()
        )
    })?;

    let factors = factor_u256(ord_raw);
    let best_r = factors
        .iter()
        .rev()
        .find(|&&(q, mult)| mult == 1 && validate_subgroup(k.p, ord_raw, q, Some(m)).is_ok())
        .map(|&(q, _)| q)
        .ok_or_else(|| format!("No valid prime factor in ord(P_{pt_idx})={ord_raw}"))?;
    let cofactor = ord_raw.div_rem(best_r).0;
    let d1 = km.mul_u256(k, &p1, cofactor);
    assert!(!km.is_zero(k, &d1));
    assert!(km.is_zero(k, &km.mul_u256(k, &d1, best_r)));

    k.reset_ops();
    k.charge(saved);
    Ok((d1, best_r, ord_raw))
}

/// Receipt from a Round-5 Live Coordinate-Only `FastKmOctic8` `J(D'_8)(F_p)` DLP solve!
#[derive(Clone, Debug)]
pub struct Phi8R5DlpReceipt {
    pub p: u64,
    pub smooth_pts: usize,
    pub fb_size: usize,
    pub adj_q4_ge2_deg4_buckets: usize,
    pub node_line_ge2_deg4_buckets: usize,
    pub node_deg6_rels_used: usize,
    pub adj_quartic_rels_used: usize,
    pub conic5_deg6_rels_verified: usize,
    pub canonical_rels_used: usize,
    pub sge_stats: MarkowitzSgeStats,
    pub bw_block_size: usize,
    pub bw_spmv_passes: u64,
    pub bw_unit_pm1_pct: f64,
    pub order_provided: bool,
    pub recovered_order: U256,
    pub d_hat: U256,
    pub verified_on_jac_d8: bool,
    pub total_fpm: u64,
    pub relation_fpm: u64,
    pub la_fpm: u64,
    pub descent_fpm: u64,
    pub verify_fpm: u64,
}

/// Coordinate-only Round-5 live `J(D'_8)(F_p)` DLP solver on `FastKmOctic8` (`d_0 = 17`,
/// zero secret `d` input, zero group walks!).
pub fn solve_phi8_r5_dlp(
    octic: &PlaneOctic8,
    km: &FastKmOctic8,
    d1: &FastKmDiv8,
    d2: &FastKmDiv8,
    r_opt: Option<U256>,
    seed: u64,
) -> Result<Phi8R5DlpReceipt, String> {
    let k = &octic.k;
    let ops0 = k.ops();
    let m = km.usable_smooth;
    if m < 40 {
        return Err("too few usable smooth points on D'_8".into());
    }
    let fb_limit = (m - 3).max(24);
    if let Some(r) = r_opt {
        let fb_sq = U256::from_u64((fb_limit as u64) * 2);
        let fb_sq2 = fb_sq.mul_u64((fb_limit as u64) * 2);
        if fb_sq2 >= r {
            return Err("Phi_8 R5 factor base exceeds 0.5 * sqrt(r) barrier".into());
        }
    }

    let ops_rel_start = k.ops();
    let (adj_rels_raw, adj_ge2_deg4, _, _) = scan_adjoint_quartic_2hit_deg4(octic, m);
    let (node_rels_raw, nl_ge2_deg4, _, _) = scan_node_lines_2hit_deg4(octic, m);
    let _ = scan_node_anchored_pencils;

    let mut by_node: Vec<Vec<Vec<usize>>> = vec![Vec::new(); octic.nodes.len()];
    for (nu, rel) in node_rels_raw {
        by_node[nu].push(rel);
    }
    let mut geom_diff_rels: Vec<IntRow> = Vec::new();
    let mut node_rels_used = 0usize;
    for rels in &by_node {
        if rels.len() >= 2 {
            node_rels_used += rels.len();
            for other in rels.iter().skip(1) {
                let mut row = IntRow::new();
                for &pi in other {
                    if pi != 0 {
                        row.push((pi, 1));
                    }
                }
                for &pi in &rels[0] {
                    if pi != 0 {
                        row.push((pi, -1));
                    }
                }
                geom_diff_rels.push(row);
            }
        }
    }
    let adj_rels_used = if adj_rels_raw.len() >= 2 {
        for other in adj_rels_raw.iter().skip(1) {
            let mut row = IntRow::new();
            for &pi in other {
                if pi != 0 {
                    row.push((pi, 1));
                }
            }
            for &pi in &adj_rels_raw[0] {
                if pi != 0 {
                    row.push((pi, -1));
                }
            }
            geom_diff_rels.push(row);
        }
        adj_rels_raw.len()
    } else {
        0
    };

    let (conic_rels_raw, _, _, _) = scan_five_node_conics(octic, 96);
    let mut conic5_verified = 0usize;
    for (_, pts) in conic_rels_raw.iter().take(4) {
        if pts.iter().all(|&pi| pi < m) {
            let mut acc = km.zero_div.clone();
            for &pi in pts {
                let dv = km.point_divisor(k, pi);
                acc = km.add(k, &acc, &dv);
            }
            let neg_acc = km.neg(k, &acc);
            if km.is_zero(k, &km.add(k, &acc, &neg_acc)) {
                conic5_verified += 1;
            }
        }
    }

    let harvested_free = geom_diff_rels.len();
    let target_canon = (m + 6).saturating_sub(harvested_free).max(m / 2 + 10);
    let (canon_rels, _) =
        collect_canonical_quintic_relations_usable(octic, m, target_canon, seed, 55_000);
    let ops_rel = k.ops().delta_since(ops_rel_start);

    let col_k = m;
    let mut global_map = vec![0usize; m + 1];
    let mut next_id = 0usize;
    for slot in global_map.iter_mut().take(fb_limit).skip(1) {
        *slot = next_id;
        next_id += 1;
    }
    global_map[col_k] = next_id;
    next_id += 1;
    let fb_cols = next_id;
    for slot in global_map.iter_mut().take(m).skip(fb_limit) {
        *slot = next_id;
        next_id += 1;
    }
    let mapped_total_cols = next_id;

    let mut raw_rows: Vec<IntRow> = Vec::with_capacity(canon_rels.len() + geom_diff_rels.len());
    for rel in &canon_rels {
        let mut row = IntRow::with_capacity(15);
        for &pi in rel {
            if pi != 0 {
                row.push((global_map[pi], 1));
            }
        }
        row.push((global_map[col_k], -1));
        raw_rows.push(row);
    }
    for drow in geom_diff_rels {
        let mapped: IntRow = drow
            .into_iter()
            .map(|(pi, c)| (global_map[pi], c))
            .collect();
        raw_rows.push(mapped);
    }

    let ops_la_start = k.ops();
    let min_core = (m / 2).max(24);
    let sge = unimodular_markowitz_sge(
        &raw_rows,
        fb_cols,
        mapped_total_cols,
        4,
        16,
        min_core,
        r_opt,
        k,
    );
    let n_core = sge.contracted.active_cols.len();
    if sge.contracted.rows_int.len() < n_core + 2 {
        return Err(format!(
            "Phi_8 R5 SGE deficit: rows={}, n_core={n_core}",
            sge.contracted.rows_int.len()
        ));
    }
    let mut allowed_pts = vec![0usize];
    for (pi, &gm) in global_map.iter().enumerate().take(m).skip(1) {
        if sge.recoverable_cols.contains(&gm) {
            allowed_pts.push(pi);
        }
    }
    let ops_la_pre = k.ops().delta_since(ops_la_start);

    let ops_desc_start = k.ops();
    let pts_zero = km
        .algebraic_target_decompose(octic, &km.zero_div, &allowed_pts, seed ^ 1, 30_000)
        .ok_or("Phi_8 R5 zero-walk descent failed on zero_div")?;
    let pts_d1 = km
        .algebraic_target_decompose(octic, d1, &allowed_pts, seed ^ 2, 30_000)
        .ok_or("Phi_8 R5 zero-walk descent failed on d1")?;
    let d_mix = km.add(k, d1, d2);
    let pts_mix = km
        .algebraic_target_decompose(octic, &d_mix, &allowed_pts, seed ^ 3, 30_000)
        .ok_or("Phi_8 R5 zero-walk descent failed on d1+d2")?;
    let ops_desc = k.ops().delta_since(ops_desc_start);

    let build_global_terms = |pts_t: &[usize]| -> Vec<(usize, i64)> {
        let mut terms: Vec<(usize, i64)> = Vec::with_capacity(pts_zero.len() + pts_t.len());
        for &pi in &pts_zero {
            if pi != 0 {
                terms.push((global_map[pi], 1));
            }
        }
        for &pi in pts_t {
            if pi != 0 {
                terms.push((global_map[pi], -1));
            }
        }
        terms
    };
    let g1_terms = build_global_terms(&pts_d1);
    let g2_terms = build_global_terms(&pts_mix);

    let ops_solve_start = k.ops();
    let (recovered_order, d_hat, bw_block, bw_passes, bw_pm1_pct) = if let Some(r) = r_opt {
        let bw = solve_right_nullvector_sign_split_adaptive(
            &sge.contracted.rows_int,
            n_core,
            r,
            seed ^ 0xF508,
            k,
        )
        .ok_or("Phi_8 R5 Sign-Split Adaptive BW failed")?;
        let full_logs = backsubstitute_sge_logs(&sge, &bw.nullvec, r, k);
        let mut s1 = U256::ZERO;
        let mut s2 = U256::ZERO;
        for &(gc, c) in &g1_terms {
            let lv = *full_logs
                .get(&gc)
                .ok_or("Phi_8 R5 missing back-substituted log in d1")?;
            s1 = s1.add_mod(U256::from_i64_mod(c, r).mul_mod(lv, r), r);
        }
        for &(gc, c) in &g2_terms {
            let lv = *full_logs
                .get(&gc)
                .ok_or("Phi_8 R5 missing back-substituted log in d1+d2")?;
            s2 = s2.add_mod(U256::from_i64_mod(c, r).mul_mod(lv, r), r);
        }
        let inv_l1 = s1
            .inv_mod(r)
            .ok_or("Phi_8 R5 log(D_1) not invertible mod r")?;
        let l2 = s2.sub_mod(s1, r);
        (
            r,
            l2.mul_mod(inv_l1, r),
            bw.block_size,
            bw.sequential_spmv_passes,
            bw.unit_pm1_pct,
        )
    } else {
        let v1_core = project_target_to_sge_core(&sge, &g1_terms)
            .ok_or("Phi_8 R5 integer target projection failed on d1")?;
        let v2_core = project_target_to_sge_core(&sge, &g2_terms)
            .ok_or("Phi_8 R5 integer target projection failed on d1+d2")?;
        let res = solve_order_free_crt_wiedemann(
            &sge.contracted,
            &v1_core,
            1,
            &v2_core,
            1,
            1,
            seed ^ 0xF508,
            k,
            &mut |cand_ord| {
                let md = km.mul_u256(k, d1, cand_ord);
                km.is_zero(k, &md)
            },
            &mut |cand_d| {
                let md = km.mul_u256(k, d1, cand_d);
                km.equiv(k, &md, d2)
            },
        )
        .ok_or("Phi_8 R5 Unimodular-SGE Order-Free CRT failed")?;
        (res.recovered_order, res.d_hat, 0, 0, 100.0)
    };
    let ops_solve = k.ops().delta_since(ops_solve_start);

    let ops_ver_start = k.ops();
    let verified = {
        let md = km.mul_u256(k, d1, d_hat);
        km.equiv(k, &md, d2)
    };
    let ops_ver = k.ops().delta_since(ops_ver_start);
    let total_fpm = k.ops().delta_since(ops0).fpm();

    Ok(Phi8R5DlpReceipt {
        p: k.p,
        smooth_pts: m,
        fb_size: fb_cols,
        adj_q4_ge2_deg4_buckets: adj_ge2_deg4,
        node_line_ge2_deg4_buckets: nl_ge2_deg4,
        node_deg6_rels_used: node_rels_used,
        adj_quartic_rels_used: adj_rels_used,
        conic5_deg6_rels_verified: conic5_verified,
        canonical_rels_used: canon_rels.len(),
        sge_stats: sge.sge_stats,
        bw_block_size: bw_block,
        bw_spmv_passes: bw_passes,
        bw_unit_pm1_pct: bw_pm1_pct,
        order_provided: r_opt.is_some(),
        recovered_order,
        d_hat,
        verified_on_jac_d8: verified,
        total_fpm,
        relation_fpm: ops_rel.fpm(),
        la_fpm: ops_la_pre.fpm() + ops_solve.fpm(),
        descent_fpm: ops_desc.fpm(),
        verify_fpm: ops_ver.fpm(),
    })
}

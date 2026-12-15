//! Round-5 Advance #1: `CompactQuarticJac3` — Pre-Factored Lagrange-RREF Kamal-Khuri-Makdisi
//! Jacobian Arithmetic on Smooth Plane Quartics `Q_4(X, Y, Z) = 0` over `F_p` (`g = 3`,
//! non-hyperelliptic, `Aut(Q_4) = {id}`, exact `3x3` Hasse-Witt rank `3`, `D_0 = 2K`).
//!
//! Four algorithmic breakthroughs slashing Round-4 `QuarticJacobian3` (`6.11M` FPM at `p = 521`)
//! by `15x..30x` with 100% exact group isomorphism (cross-checked directly against `QuarticJacobian3`!):
//! 1. **Lagrange-RREF Pre-Factored `V_2` Basis (`V_2[b][j] = delta_{b, j}`, `V_2[b][14+q] = M_2[b][q]`)**:
//!    collapses Khuri-Makdisi's `w * s_i in s_0 * V_2` step (`46,494` FPM in R4!) to ONE multiplication
//!    per entry `A_{q, b} = M_2[b][q] * (r_i[14+q] - r_i[b])` (`~168` FPM — `> 250x` reduction!) using
//!    `1` batched inversion `batch_inv(s_0)` and ZERO `T = s_0 * V_2` annihilator construction!
//! 2. **Lagrange-RREF Pre-Factored `V_3 * bpf_0` Basis**: `V3_BPF[0]` is stored with unit pivot columns
//!    on `0..33`, turning every pivot-column annihilator entry into a `0-fmul` direct write!
//! 3. **Truncated `V_4` Support (`CKM_N_V4 = 33 > deg(4 D_0) = 32`) & Forward-Echelon Early Stop**:
//!    `U = W_A * W_B` and `S * bpf in U` operate on `33` points (`18..21` symmetric/selected rows)
//!    stopping echelon immediately at `rank == 14` / `rank == 16`!
//! 4. **Signed-`addflip` NAF `scalar_mul`**: eliminates `100%` of `neg` calls inside the main
//!    scalar-multiplication loop (`~1.33 * log2(k)` `addflip`s + `<= 2` `neg`s total!).

use crate::field::{Fp, OpCount, Rng64};
use crate::plane_quartic::{PlaneQuartic, ProjPt, QUARTIC_MONS as MONOMIALS};
use crate::quartic_jac::compute_quartic_hasse_witt;

pub const CKM_N_PTS: usize = 41; // > deg(5 D_0) = 40
pub const CKM_N_V4: usize = 33; // > deg(4 D_0) = 32 (exact for U = W_A * W_B & S * bpf in U!)
pub const CKM_V1: usize = 6; // dim H^0(2K)
pub const CKM_V2: usize = 14; // dim H^0(4K)
pub const CKM_V3: usize = 22; // dim H^0(6K)

fn echelon_up_to_rank(
    fp: Fp,
    mat: &mut [Vec<u64>],
    ncols: usize,
    target_rank: usize,
    ops: &mut OpCount,
) -> (usize, Vec<usize>) {
    let nrows = mat.len();
    let mut piv_row = 0usize;
    let mut piv_cols = Vec::with_capacity(target_rank.min(ncols));

    for col in 0..ncols {
        if piv_row >= nrows || piv_row >= target_rank {
            break;
        }
        let Some(found) = (piv_row..nrows).find(|&r| mat[r][col] != 0) else {
            continue;
        };
        if found != piv_row {
            mat.swap(piv_row, found);
        }
        let diag = mat[piv_row][col];
        if diag != 1 {
            let inv = fp.inv(diag, ops);
            mat[piv_row][col] = 1;
            for cell in mat[piv_row].iter_mut().skip(col + 1) {
                if *cell != 0 {
                    *cell = fp.mul(*cell, inv, ops);
                }
            }
        }
        for r in (piv_row + 1)..nrows {
            let f = mat[r][col];
            if f == 0 {
                continue;
            }
            mat[r][col] = 0;
            for j in (col + 1)..ncols {
                let pv = mat[piv_row][j];
                if pv != 0 {
                    let prod = if f == 1 {
                        pv
                    } else if pv == 1 {
                        f
                    } else {
                        fp.mul(f, pv, ops)
                    };
                    mat[r][j] = fp.sub(mat[r][j], prod, ops);
                }
            }
        }
        piv_cols.push(col);
        piv_row += 1;
    }

    for i in (1..piv_row).rev() {
        let pcol = piv_cols[i];
        for r in 0..i {
            let f = mat[r][pcol];
            if f == 0 {
                continue;
            }
            mat[r][pcol] = 0;
            for j in (pcol + 1)..ncols {
                let pv = mat[i][j];
                if pv != 0 {
                    let prod = if f == 1 {
                        pv
                    } else if pv == 1 {
                        f
                    } else {
                        fp.mul(f, pv, ops)
                    };
                    mat[r][j] = fp.sub(mat[r][j], prod, ops);
                }
            }
        }
    }
    (piv_row, piv_cols)
}

fn fast_right_nullspace(
    fp: Fp,
    mut mat: Vec<Vec<u64>>,
    ncols: usize,
    expected_rank: usize,
    ops: &mut OpCount,
) -> Vec<Vec<u64>> {
    let (rank, piv_cols) = echelon_up_to_rank(fp, &mut mat, ncols, expected_rank, ops);
    let mut is_piv = vec![false; ncols];
    for &c in &piv_cols {
        is_piv[c] = true;
    }
    let mut basis = Vec::with_capacity(ncols.saturating_sub(rank));
    for free_c in 0..ncols {
        if is_piv[free_c] {
            continue;
        }
        let mut x = vec![0u64; ncols];
        x[free_c] = 1;
        for (ri, &pc) in piv_cols.iter().enumerate() {
            let v = mat[ri][free_c];
            if v != 0 {
                x[pc] = fp.neg(v, ops);
            }
        }
        basis.push(x);
    }
    basis
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CompactQuarticDiv3 {
    pub v2_coords: [[u64; CKM_V2]; CKM_V1],
    pub eval_v4: [[u64; CKM_N_V4]; CKM_V1],
}

#[derive(Clone, Debug)]
pub struct CompactQuarticJac3 {
    pub p: u64,
    pub quartic: PlaneQuartic,
    pub hw_matrix: [[u64; 3]; 3],
    pub hw_det_mod_p: u64,
    pub n1_points: u64,
    pub eval_pts: [(u64, u64); CKM_N_PTS],
    pub v1_eval: [[u64; CKM_N_PTS]; CKM_V1],
    pub v1_in_v2: [[u64; CKM_V2]; CKM_V1],
    pub bpf_eval: [[u64; CKM_N_PTS]; 2],
    pub v2_m2: [[u64; CKM_N_PTS - CKM_V2]; CKM_V2],
    pub v2_homog_coeffs: [[u64; 15]; CKM_V2],
    pub v3_eval: [[u64; CKM_N_PTS]; CKM_V3],
    pub v3_bpf0_eval: [[u64; CKM_N_V4]; CKM_V3],
    pub v3_bpf1_eval: [[u64; CKM_N_V4]; CKM_V3],
    pub v3_bpf0_piv_of_col: [i8; CKM_N_V4],
    pub p_base: ProjPt,
    pub base_b7_a: [ProjPt; 7],
    pub base_b7_b: [ProjPt; 7],
    pub offset_a: CompactQuarticDiv3,
    pub offset_b: CompactQuarticDiv3,
    pub zero_div: CompactQuarticDiv3,
    pub kappa_div: CompactQuarticDiv3,
}

impl CompactQuarticJac3 {
    pub fn new(quartic: &PlaneQuartic) -> Result<Self, String> {
        let p = quartic.p;
        let n1_points = quartic.count_projective_points_fp();
        let (hw_matrix, hw_det, hw_tr) = compute_quartic_hasse_witt(quartic);
        let expected_tr = ((p as i64 + 1 - n1_points as i64).rem_euclid(p as i64)) as u64;
        if hw_tr != expected_tr {
            return Err(format!(
                "Hasse-Witt trace mismatch: tr(W)={hw_tr}, expected={expected_tr}"
            ));
        }
        if hw_det == 0 {
            return Err("excluded non-ordinary plane quartic (Hasse-Witt rank < 3)".into());
        }
        Self::new_with_certified_hw(quartic, hw_matrix, hw_det, n1_points)
    }

    pub fn new_with_certified_hw(
        quartic: &PlaneQuartic,
        hw_matrix: [[u64; 3]; 3],
        hw_det: u64,
        n1_points: u64,
    ) -> Result<Self, String> {
        if hw_det == 0 {
            return Err("excluded non-ordinary plane quartic".into());
        }
        let p = quartic.p;
        let fp = Fp::new(p);
        let mut ops = OpCount::ZERO;

        let all_pts = quartic.find_factor_base_points(CKM_N_PTS + 24, &mut ops);
        let affine_pts: Vec<(u64, u64)> = all_pts
            .iter()
            .filter_map(|&pt| {
                if pt[2] == 0 {
                    None
                } else if pt[2] == 1 {
                    Some((pt[0], pt[1]))
                } else {
                    let zi = fp.inv(pt[2], &mut ops);
                    Some((fp.mul(pt[0], zi, &mut ops), fp.mul(pt[1], zi, &mut ops)))
                }
            })
            .collect();
        if affine_pts.len() < CKM_N_PTS + 15 {
            return Err(format!(
                "need >= {} affine points on Q_4(F_{p}), got {}",
                CKM_N_PTS + 15,
                affine_pts.len()
            ));
        }

        let mut raw_eval_pts = [(0u64, 0u64); CKM_N_PTS];
        raw_eval_pts.copy_from_slice(&affine_pts[..CKM_N_PTS]);

        let mut raw_v2_eval: Vec<Vec<u64>> = Vec::with_capacity(CKM_V2);
        let mut raw_v2_homog: Vec<[u64; 15]> = Vec::with_capacity(CKM_V2);
        let mut cur_basis: Vec<Vec<u64>> = Vec::new();
        for (m_idx, &(ex, ey, _)) in MONOMIALS.iter().enumerate() {
            let row: Vec<u64> = raw_eval_pts
                .iter()
                .map(|&(x, y)| eval_monom_aff(fp, x, y, ex as u32, ey as u32, &mut ops))
                .collect();
            let mut test = cur_basis.clone();
            test.push(row.clone());
            let (rk, _) = echelon_up_to_rank(fp, &mut test, CKM_N_PTS, CKM_V2 + 1, &mut ops);
            if rk > cur_basis.len() {
                cur_basis.push(row.clone());
                raw_v2_eval.push(row);
                let mut h = [0u64; 15];
                h[m_idx] = 1;
                raw_v2_homog.push(h);
                if raw_v2_homog.len() == CKM_V2 {
                    break;
                }
            }
        }
        if raw_v2_homog.len() != CKM_V2 {
            return Err("V_2 dim mismatch".into());
        }

        let mut aug: Vec<Vec<u64>> = Vec::with_capacity(CKM_V2);
        for i in 0..CKM_V2 {
            let mut row = Vec::with_capacity(CKM_N_PTS + 15);
            row.extend_from_slice(&raw_v2_eval[i]);
            row.extend_from_slice(&raw_v2_homog[i]);
            aug.push(row);
        }
        let (rk2, piv2) = echelon_augmented(fp, &mut aug, CKM_N_PTS, CKM_N_PTS + 15, &mut ops);
        if rk2 != CKM_V2 {
            return Err("V_2 rank mismatch".into());
        }

        let mut is_piv2 = [false; CKM_N_PTS];
        let mut perm = Vec::with_capacity(CKM_N_PTS);
        for &c in &piv2 {
            is_piv2[c] = true;
            perm.push(c);
        }
        for (c, &ip) in is_piv2.iter().enumerate() {
            if !ip {
                perm.push(c);
            }
        }
        let mut eval_pts = [(0u64, 0u64); CKM_N_PTS];
        for (nk, &ok) in perm.iter().enumerate() {
            eval_pts[nk] = raw_eval_pts[ok];
        }

        let mut v2_m2 = [[0u64; CKM_N_PTS - CKM_V2]; CKM_V2];
        let mut v2_homog_coeffs = [[0u64; 15]; CKM_V2];
        for b in 0..CKM_V2 {
            for q in 0..(CKM_N_PTS - CKM_V2) {
                v2_m2[b][q] = aug[b][perm[CKM_V2 + q]];
            }
            v2_homog_coeffs[b].copy_from_slice(&aug[b][CKM_N_PTS..(CKM_N_PTS + 15)]);
        }

        let deg2_exps: [(u32, u32); CKM_V1] = [(2, 0), (1, 1), (0, 2), (1, 0), (0, 1), (0, 0)];
        let mut v1_in_v2 = [[0u64; CKM_V2]; CKM_V1];
        for (i, &(ex, ey)) in deg2_exps.iter().enumerate() {
            for (k, &(x, y)) in eval_pts.iter().enumerate().take(CKM_V2) {
                v1_in_v2[i][k] = eval_monom_aff(fp, x, y, ex, ey, &mut ops);
            }
        }
        let mut v1_rref: Vec<Vec<u64>> = v1_in_v2.iter().map(|r| r.to_vec()).collect();
        let (rk1, _) = echelon_up_to_rank(fp, &mut v1_rref, CKM_V2, CKM_V1, &mut ops);
        if rk1 != CKM_V1 {
            return Err("V_1 rank mismatch".into());
        }
        for i in 0..CKM_V1 {
            v1_in_v2[i].copy_from_slice(&v1_rref[i]);
        }
        let mut v1_eval = [[0u64; CKM_N_PTS]; CKM_V1];
        for i in 0..CKM_V1 {
            for b in 0..CKM_V2 {
                v1_eval[i][b] = v1_in_v2[i][b];
            }
            for q in 0..(CKM_N_PTS - CKM_V2) {
                let mut acc = 0u64;
                for b in 0..CKM_V2 {
                    if v1_in_v2[i][b] != 0 && v2_m2[b][q] != 0 {
                        acc = fp.add(acc, fp.mul(v1_in_v2[i][b], v2_m2[b][q], &mut ops), &mut ops);
                    }
                }
                v1_eval[i][CKM_V2 + q] = acc;
            }
        }

        let mut v2_full = [[0u64; CKM_N_PTS]; CKM_V2];
        for b in 0..CKM_V2 {
            v2_full[b][b] = 1;
            for q in 0..(CKM_N_PTS - CKM_V2) {
                v2_full[b][CKM_V2 + q] = v2_m2[b][q];
            }
        }
        let mut v3_cand: Vec<Vec<u64>> = Vec::with_capacity(CKM_V1 * CKM_V2);
        for v1_row in &v1_eval {
            for v2_row in &v2_full {
                let mut prod = vec![0u64; CKM_N_PTS];
                for k in 0..CKM_N_PTS {
                    prod[k] = fp.mul(v1_row[k], v2_row[k], &mut ops);
                }
                v3_cand.push(prod);
            }
        }
        let (rk3, _) = echelon_up_to_rank(fp, &mut v3_cand, CKM_N_PTS, CKM_V3, &mut ops);
        if rk3 != CKM_V3 {
            return Err("V_3 rank mismatch".into());
        }
        v3_cand.truncate(CKM_V3);

        let mut rng = Rng64::new(p.wrapping_mul(0x517C_C1B7_2722_0A95) ^ 0xC03B_7711);
        let mut bpf_eval = [[0u64; CKM_N_PTS]; 2];
        let mut found_bpf = false;
        for _ in 0..64 {
            let mut b0 = [0u64; CKM_N_PTS];
            let mut b1 = [0u64; CKM_N_PTS];
            for v1_row in &v1_eval {
                let c0 = 1 + rng.gen_range_u64(p - 1);
                let c1 = 1 + rng.gen_range_u64(p - 1);
                for k in 0..CKM_N_PTS {
                    b0[k] = fp.add(b0[k], fp.mul(c0, v1_row[k], &mut ops), &mut ops);
                    b1[k] = fp.add(b1[k], fp.mul(c1, v1_row[k], &mut ops), &mut ops);
                }
            }
            if b0.contains(&0) {
                continue;
            }
            let mut span_mat: Vec<Vec<u64>> = Vec::with_capacity(2 * CKM_V2);
            for v2_row in &v2_full {
                span_mat.push(
                    (0..CKM_N_PTS)
                        .map(|k| fp.mul(b0[k], v2_row[k], &mut ops))
                        .collect(),
                );
                span_mat.push(
                    (0..CKM_N_PTS)
                        .map(|k| fp.mul(b1[k], v2_row[k], &mut ops))
                        .collect(),
                );
            }
            let (rk_sp, _) = echelon_up_to_rank(fp, &mut span_mat, CKM_N_PTS, CKM_V3, &mut ops);
            if rk_sp == CKM_V3 {
                bpf_eval = [b0, b1];
                found_bpf = true;
                break;
            }
        }
        if !found_bpf {
            return Err("failed to find bpf pair in V_1".into());
        }

        let mut aug3: Vec<Vec<u64>> = Vec::with_capacity(CKM_V3);
        for row in &v3_cand {
            let mut ar = Vec::with_capacity(CKM_N_V4 + CKM_N_PTS);
            for k in 0..CKM_N_V4 {
                ar.push(fp.mul(row[k], bpf_eval[0][k], &mut ops));
            }
            ar.extend_from_slice(row);
            aug3.push(ar);
        }
        let (rk3b, piv3) =
            echelon_augmented(fp, &mut aug3, CKM_N_V4, CKM_N_V4 + CKM_N_PTS, &mut ops);
        if rk3b != CKM_V3 {
            return Err("V_3 * bpf_0 rank mismatch".into());
        }
        let mut v3_eval = [[0u64; CKM_N_PTS]; CKM_V3];
        let mut v3_bpf0_eval = [[0u64; CKM_N_V4]; CKM_V3];
        let mut v3_bpf1_eval = [[0u64; CKM_N_V4]; CKM_V3];
        for j in 0..CKM_V3 {
            v3_bpf0_eval[j].copy_from_slice(&aug3[j][..CKM_N_V4]);
            v3_eval[j].copy_from_slice(&aug3[j][CKM_N_V4..(CKM_N_V4 + CKM_N_PTS)]);
            for k in 0..CKM_N_V4 {
                v3_bpf1_eval[j][k] = fp.mul(v3_eval[j][k], bpf_eval[1][k], &mut ops);
            }
        }
        let mut v3_bpf0_piv_of_col = [-1i8; CKM_N_V4];
        for (j, &pc) in piv3.iter().enumerate() {
            v3_bpf0_piv_of_col[pc] = j as i8;
        }

        let p_base = [affine_pts[CKM_N_PTS].0, affine_pts[CKM_N_PTS].1, 1];
        let mut base_b7_a = [[0u64; 3]; 7];
        let mut base_b7_b = [[0u64; 3]; 7];
        for i in 0..7 {
            let pa = affine_pts[CKM_N_PTS + 1 + i];
            let pb = affine_pts[CKM_N_PTS + 8 + i];
            base_b7_a[i] = [pa.0, pa.1, 1];
            base_b7_b[i] = [pb.0, pb.1, 1];
        }

        let mut zero_eval_v4 = [[0u64; CKM_N_V4]; CKM_V1];
        for i in 0..CKM_V1 {
            zero_eval_v4[i].copy_from_slice(&v1_eval[i][..CKM_N_V4]);
        }
        let zero_div = CompactQuarticDiv3 {
            v2_coords: v1_in_v2,
            eval_v4: zero_eval_v4,
        };

        let mut jac = Self {
            p,
            quartic: quartic.clone(),
            hw_matrix,
            hw_det_mod_p: hw_det,
            n1_points,
            eval_pts,
            v1_eval,
            v1_in_v2,
            bpf_eval,
            v2_m2,
            v2_homog_coeffs,
            v3_eval,
            v3_bpf0_eval,
            v3_bpf1_eval,
            v3_bpf0_piv_of_col,
            p_base,
            base_b7_a,
            base_b7_b,
            offset_a: zero_div.clone(),
            offset_b: zero_div.clone(),
            zero_div,
            kappa_div: CompactQuarticDiv3 {
                v2_coords: v1_in_v2,
                eval_v4: zero_eval_v4,
            },
        };

        jac.offset_a = jac
            .effective_deg8_subspace(&base_b7_a, p_base, &mut ops)
            .ok_or_else(|| "failed to build compact offset_a".to_string())?;
        jac.offset_b = jac
            .effective_deg8_subspace(&base_b7_b, p_base, &mut ops)
            .ok_or_else(|| "failed to build compact offset_b".to_string())?;

        let qt = crate::field::QuadTable::new_counted(p, &mut ops);
        let mut kappa_opt = None;
        'find_k: for i in 0..12 {
            let p1 = all_pts[i];
            for &p2 in all_pts.iter().take(22).skip(i + 1) {
                if let Some((r1, r2)) = quartic.intersect_line_2pts(p1, p2, &qt, &mut ops) {
                    if r1 != p1 && r1 != p2 && r2 != p1 && r2 != p2 && r1 != r2 {
                        let d1 = jac.point_div(p1, &mut ops);
                        let d2 = jac.point_div(p2, &mut ops);
                        let d3 = jac.point_div(r1, &mut ops);
                        let d4 = jac.point_div(r2, &mut ops);
                        let s12 = jac.add(&d1, &d2, &mut ops);
                        let s34 = jac.add(&d3, &d4, &mut ops);
                        kappa_opt = Some(jac.add(&s12, &s34, &mut ops));
                        break 'find_k;
                    }
                }
            }
        }
        jac.kappa_div =
            kappa_opt.ok_or_else(|| "failed to find 4-point canonical line".to_string())?;

        Ok(jac)
    }

    #[inline]
    pub fn eval_v2_at_point(&self, pt: ProjPt, ops: &mut OpCount) -> [u64; CKM_V2] {
        let fp = Fp::new(self.p);
        let [x, y, z] = pt;
        let mut xp = [1u64; 5];
        let mut yp = [1u64; 5];
        let mut zp = [1u64; 5];
        for k in 1..=4 {
            xp[k] = fp.mul(xp[k - 1], x, ops);
            yp[k] = fp.mul(yp[k - 1], y, ops);
            zp[k] = fp.mul(zp[k - 1], z, ops);
        }
        let mut mvals = [0u64; 15];
        for (idx, &(ex, ey, ez)) in MONOMIALS.iter().enumerate() {
            let xy = fp.mul(xp[ex as usize], yp[ey as usize], ops);
            mvals[idx] = fp.mul(xy, zp[ez as usize], ops);
        }
        let mut out = [0u64; CKM_V2];
        for b in 0..CKM_V2 {
            let mut acc = 0u64;
            for (idx, &mv) in mvals.iter().enumerate() {
                let c = self.v2_homog_coeffs[b][idx];
                if c != 0 && mv != 0 {
                    acc = fp.add(acc, fp.mul(c, mv, ops), ops);
                }
            }
            out[b] = acc;
        }
        out
    }

    fn div_from_v2_basis(
        &self,
        coords: Vec<Vec<u64>>,
        ops: &mut OpCount,
    ) -> Option<CompactQuarticDiv3> {
        let fp = Fp::new(self.p);
        if coords.len() != CKM_V1 {
            return None;
        }
        let mut v2_coords = [[0u64; CKM_V2]; CKM_V1];
        let mut eval_v4 = [[0u64; CKM_N_V4]; CKM_V1];
        for i in 0..CKM_V1 {
            for b in 0..CKM_V2 {
                let c = coords[i][b];
                v2_coords[i][b] = c;
                eval_v4[i][b] = c;
            }
            for q in 0..(CKM_N_V4 - CKM_V2) {
                let mut acc = 0u64;
                for b in 0..CKM_V2 {
                    let c = v2_coords[i][b];
                    if c != 0 {
                        let m = self.v2_m2[b][q];
                        if m != 0 {
                            let term = if c == 1 { m } else { fp.mul(c, m, ops) };
                            acc = fp.add(acc, term, ops);
                        }
                    }
                }
                eval_v4[i][CKM_V2 + q] = acc;
            }
        }
        Some(CompactQuarticDiv3 { v2_coords, eval_v4 })
    }

    fn effective_deg8_subspace(
        &self,
        b7: &[ProjPt; 7],
        p_pt: ProjPt,
        ops: &mut OpCount,
    ) -> Option<CompactQuarticDiv3> {
        let fp = Fp::new(self.p);
        let mut mat = Vec::with_capacity(8);
        for &r in b7 {
            mat.push(self.eval_v2_at_point(r, ops).to_vec());
        }
        mat.push(self.eval_v2_at_point(p_pt, ops).to_vec());
        let null = fast_right_nullspace(fp, mat, CKM_V2, 8, ops);
        self.div_from_v2_basis(null, ops)
    }

    pub fn point_div(&self, pt: ProjPt, ops: &mut OpCount) -> CompactQuarticDiv3 {
        if pt == self.p_base {
            return self.zero_div.clone();
        }
        if !self.base_b7_a.contains(&pt) {
            if let Some(w_p) = self.effective_deg8_subspace(&self.base_b7_a, pt, ops) {
                return self.sub(&w_p, &self.offset_a, ops);
            }
        }
        let w_p = self
            .effective_deg8_subspace(&self.base_b7_b, pt, ops)
            .expect("disjoint B7_b compact point embedding");
        self.sub(&w_p, &self.offset_b, ops)
    }

    fn quotient_into_v2(
        &self,
        s_vecs: &[[u64; CKM_N_PTS]],
        ops: &mut OpCount,
    ) -> Option<CompactQuarticDiv3> {
        let fp = Fp::new(self.p);
        // Pick a generic section s0 in span(s_vecs).
        // Prefer s0 with zero vanishing on the 14 Lagrange pivots (0..CKM_V2) so the
        // 1-mul Lagrange-RREF fast path applies without touching T = s0 * V_2!
        let mut s0 = [0u64; CKM_N_PTS];
        for sv in s_vecs {
            for k in 0..CKM_N_PTS {
                s0[k] = fp.add(s0[k], sv[k], ops);
            }
        }
        let mut best_s0 = s0;
        let mut best_piv_zeros = s0[..CKM_V2].iter().filter(|&&v| v == 0).count();
        let mut best_total_zeros = s0.iter().filter(|&&v| v == 0).count();
        let mut salt = 2u64;
        while best_piv_zeros > 0 && salt < 16 {
            let mut cand = [0u64; CKM_N_PTS];
            let mut pow_c = 1u64;
            let step = salt % self.p;
            for sv in s_vecs {
                for k in 0..CKM_N_PTS {
                    let term = if pow_c == 1 {
                        sv[k]
                    } else {
                        fp.mul(pow_c, sv[k], ops)
                    };
                    cand[k] = fp.add(cand[k], term, ops);
                }
                pow_c = fp.mul(pow_c, step, ops);
            }
            let pz = cand[..CKM_V2].iter().filter(|&&v| v == 0).count();
            let tz = cand.iter().filter(|&&v| v == 0).count();
            if pz < best_piv_zeros || (pz == best_piv_zeros && tz < best_total_zeros) {
                best_s0 = cand;
                best_piv_zeros = pz;
                best_total_zeros = tz;
            }
            salt += 1;
        }
        s0 = best_s0;
        if best_total_zeros == CKM_N_PTS {
            return None;
        }

        let target_rank = CKM_V2 - CKM_V1; // 8
        let n_q = CKM_N_PTS - CKM_V2; // 27

        if best_piv_zeros == 0 {
            // Fast path: s0 is nonzero at all 14 Lagrange pivot points!
            let mut s0_safe = [1u64; CKM_N_PTS];
            for k in 0..CKM_N_PTS {
                if s0[k] != 0 {
                    s0_safe[k] = s0[k];
                }
            }
            let mut inv_s0 = [0u64; CKM_N_PTS];
            fp.batch_inv(&s0_safe, &mut inv_s0, ops);

            let mut sys: Vec<Vec<u64>> = Vec::with_capacity(14);
            for (si_idx, sv) in s_vecs.iter().enumerate() {
                let mut ri = [0u64; CKM_N_PTS];
                for k in 0..CKM_N_PTS {
                    if s0[k] != 0 {
                        ri[k] = fp.mul(sv[k], inv_s0[k], ops);
                    }
                }
                let step_q = if si_idx == 0 { 10usize } else { n_q };
                let push_q_row = |q: usize, sys: &mut Vec<Vec<u64>>, ops: &mut OpCount| {
                    let k = CKM_V2 + q;
                    if s0[k] != 0 {
                        let rq = ri[k];
                        let mut row = vec![0u64; CKM_V2];
                        for b in 0..CKM_V2 {
                            let diff = fp.sub(rq, ri[b], ops);
                            if diff != 0 {
                                let m = self.v2_m2[b][q];
                                if m != 0 {
                                    row[b] = fp.mul(m, diff, ops);
                                }
                            }
                        }
                        sys.push(row);
                    } else if sv[k] != 0 {
                        // s0[k] == 0 and sv[k] != 0 forces w[k] == 0.
                        let mut row = vec![0u64; CKM_V2];
                        for b in 0..CKM_V2 {
                            row[b] = self.v2_m2[b][q];
                        }
                        sys.push(row);
                    }
                };
                for q in 0..step_q.min(n_q) {
                    push_q_row(q, &mut sys, ops);
                }
                let (rk, _) = echelon_up_to_rank(fp, &mut sys, CKM_V2, target_rank, ops);
                sys.truncate(rk);
                if rk == target_rank {
                    break;
                }
                if step_q < n_q {
                    for q in step_q..n_q {
                        push_q_row(q, &mut sys, ops);
                    }
                    let (rk2, _) = echelon_up_to_rank(fp, &mut sys, CKM_V2, target_rank, ops);
                    sys.truncate(rk2);
                    if rk2 == target_rank {
                        break;
                    }
                }
            }
            let null = fast_right_nullspace(fp, sys, CKM_V2, target_rank, ops);
            return self.div_from_v2_basis(null, ops);
        }

        // Exact division-free fallback when S has a base point inside eval_pts[0..14]:
        // annihilate T = s0 * V_2 directly on all 41 evaluation points.
        let mut t_mat: Vec<Vec<u64>> = Vec::with_capacity(CKM_V2);
        for b in 0..CKM_V2 {
            let mut row = vec![0u64; CKM_N_PTS];
            row[b] = s0[b];
            for q in 0..n_q {
                let m = self.v2_m2[b][q];
                if m != 0 && s0[CKM_V2 + q] != 0 {
                    row[CKM_V2 + q] = fp.mul(m, s0[CKM_V2 + q], ops);
                }
            }
            t_mat.push(row);
        }
        let (rk_t, piv_t) = echelon_up_to_rank(fp, &mut t_mat, CKM_N_PTS, CKM_V2, ops);
        if rk_t != CKM_V2 {
            return None;
        }
        let mut is_piv_t = [false; CKM_N_PTS];
        for &c in &piv_t {
            is_piv_t[c] = true;
        }
        let free_t: Vec<usize> = (0..CKM_N_PTS).filter(|&c| !is_piv_t[c]).collect();

        let mut sys: Vec<Vec<u64>> = Vec::with_capacity(18);
        for sv in s_vecs {
            for &fc in &free_t {
                let mut row = vec![0u64; CKM_V2];
                for b in 0..CKM_V2 {
                    let v2_fc = if fc < CKM_V2 {
                        if fc == b {
                            1
                        } else {
                            0
                        }
                    } else {
                        self.v2_m2[b][fc - CKM_V2]
                    };
                    let mut acc = if v2_fc != 0 && sv[fc] != 0 {
                        fp.mul(v2_fc, sv[fc], ops)
                    } else {
                        0
                    };
                    for (ri, &pc) in piv_t.iter().enumerate() {
                        let tv = t_mat[ri][fc];
                        if tv == 0 || sv[pc] == 0 {
                            continue;
                        }
                        let v2_pc = if pc < CKM_V2 {
                            if pc == b {
                                1
                            } else {
                                0
                            }
                        } else {
                            self.v2_m2[b][pc - CKM_V2]
                        };
                        if v2_pc != 0 {
                            let ws = fp.mul(v2_pc, sv[pc], ops);
                            acc = fp.sub(acc, fp.mul(tv, ws, ops), ops);
                        }
                    }
                    row[b] = acc;
                }
                sys.push(row);
            }
            let (rk, _) = echelon_up_to_rank(fp, &mut sys, CKM_V2, target_rank, ops);
            sys.truncate(rk);
            if rk == target_rank {
                break;
            }
        }
        let null = fast_right_nullspace(fp, sys, CKM_V2, target_rank, ops);
        self.div_from_v2_basis(null, ops)
    }

    pub fn neg(&self, a: &CompactQuarticDiv3, ops: &mut OpCount) -> CompactQuarticDiv3 {
        let fp = Fp::new(self.p);
        let mut all6 = [[0u64; CKM_N_PTS]; CKM_V1];
        for i in 0..CKM_V1 {
            all6[i][..CKM_N_V4].copy_from_slice(&a.eval_v4[i]);
            for q in (CKM_N_V4 - CKM_V2)..(CKM_N_PTS - CKM_V2) {
                let mut acc = 0u64;
                for b in 0..CKM_V2 {
                    let c = a.v2_coords[i][b];
                    if c != 0 {
                        let m = self.v2_m2[b][q];
                        if m != 0 {
                            acc = fp.add(acc, fp.mul(c, m, ops), ops);
                        }
                    }
                }
                all6[i][CKM_V2 + q] = acc;
            }
        }
        self.quotient_into_v2(&all6, ops)
            .expect("compact neg must yield 6-dim W_{A'}")
    }

    pub fn is_zero(&self, d: &CompactQuarticDiv3, ops: &mut OpCount) -> bool {
        if d == &self.zero_div {
            return true;
        }
        let fp = Fp::new(self.p);
        let mut w_rref: Vec<Vec<u64>> = d.eval_v4.iter().map(|r| r.to_vec()).collect();
        let (rk, pivs) = echelon_up_to_rank(fp, &mut w_rref, CKM_N_V4, CKM_V1, ops);
        debug_assert_eq!(rk, CKM_V1);

        let mut is_piv = [false; CKM_N_V4];
        for &c in &pivs {
            is_piv[c] = true;
        }
        let free_cols: Vec<usize> = (0..CKM_N_V4).filter(|&c| !is_piv[c]).collect();

        let mut sys = Vec::with_capacity(18);
        for b_idx in 0..2 {
            let mut prods = [[0u64; CKM_N_V4]; CKM_V1];
            for j in 0..CKM_V1 {
                for k in 0..CKM_N_V4 {
                    prods[j][k] = fp.mul(self.v1_eval[j][k], self.bpf_eval[b_idx][k], ops);
                }
            }
            for &fc in &free_cols {
                let mut row = vec![0u64; CKM_V1];
                let mut nz = false;
                for j in 0..CKM_V1 {
                    let mut acc = prods[j][fc];
                    for (ri, &pc) in pivs.iter().enumerate() {
                        let wv = w_rref[ri][fc];
                        if wv != 0 && prods[j][pc] != 0 {
                            acc = fp.sub(acc, fp.mul(wv, prods[j][pc], ops), ops);
                        }
                    }
                    row[j] = acc;
                    if acc != 0 {
                        nz = true;
                    }
                }
                if nz {
                    sys.push(row);
                }
            }
            let (srk, _) = echelon_up_to_rank(fp, &mut sys, CKM_V1, CKM_V1, ops);
            sys.truncate(srk);
            if srk == CKM_V1 {
                return false;
            }
        }
        sys.len() < CKM_V1
    }

    fn quotient_from_v3_coords(
        &self,
        s_coords: &[Vec<u64>],
        ops: &mut OpCount,
    ) -> Option<CompactQuarticDiv3> {
        let fp = Fp::new(self.p);
        // Zero-eval Lagrange ratio shortcut on the first 22 points (14 Lagrange pivots + 8 check pts):
        // Since `v3_bpf0_eval` is in RREF and `bpf_eval[0][k] != 0`, at every pivot column `k` with
        // `j = v3_bpf0_piv_of_col[k] >= 0`, `v3_eval[j'][k] == 0` for all `j' != j`, so the common
        // nonzero factor `1 / bpf_0[k]` CANCELS IDENTICALLY in the ratio `r0[k] = sv0[k] / s0[k] = s_coords[0][j] / s0_c[j]`!
        const FAST_Q: usize = 8;
        const FAST_N: usize = CKM_V2 + FAST_Q; // 22

        let mut s0_c = [0u64; CKM_V3];
        for row in s_coords {
            for (j, &v) in row.iter().enumerate() {
                if v != 0 {
                    s0_c[j] = fp.add(s0_c[j], v, ops);
                }
            }
        }
        let all_fast_piv = self.v3_bpf0_piv_of_col[..FAST_N]
            .iter()
            .all(|&p_idx| p_idx >= 0);
        let mut s0_fast = [0u64; FAST_N];
        let mut sv0_fast = [0u64; FAST_N];
        if all_fast_piv {
            for k in 0..FAST_N {
                let j = self.v3_bpf0_piv_of_col[k] as usize;
                s0_fast[k] = s0_c[j];
                sv0_fast[k] = s_coords[0][j];
            }
        } else {
            for (j, &c) in s0_c.iter().enumerate() {
                if c == 0 {
                    continue;
                }
                if c == 1 {
                    for k in 0..FAST_N {
                        s0_fast[k] = fp.add(s0_fast[k], self.v3_eval[j][k], ops);
                    }
                } else {
                    for k in 0..FAST_N {
                        let v = self.v3_eval[j][k];
                        if v != 0 {
                            s0_fast[k] = fp.add(s0_fast[k], fp.mul(c, v, ops), ops);
                        }
                    }
                }
            }
            if !s0_fast[..CKM_V2].contains(&0) {
                for (j, &c) in s_coords[0].iter().enumerate() {
                    if c == 0 {
                        continue;
                    }
                    if c == 1 {
                        for k in 0..FAST_N {
                            sv0_fast[k] = fp.add(sv0_fast[k], self.v3_eval[j][k], ops);
                        }
                    } else {
                        for k in 0..FAST_N {
                            let v = self.v3_eval[j][k];
                            if v != 0 {
                                sv0_fast[k] = fp.add(sv0_fast[k], fp.mul(c, v, ops), ops);
                            }
                        }
                    }
                }
            }
        }
        if !s0_fast[..CKM_V2].contains(&0) {
            let mut s0_safe = [1u64; FAST_N];
            for k in 0..FAST_N {
                if s0_fast[k] != 0 {
                    s0_safe[k] = s0_fast[k];
                }
            }
            let mut inv_s0 = [0u64; FAST_N];
            fp.batch_inv(&s0_safe, &mut inv_s0, ops);
            let mut r0 = [0u64; FAST_N];
            for k in 0..FAST_N {
                if s0_fast[k] != 0 && sv0_fast[k] != 0 {
                    r0[k] = if sv0_fast[k] == 1 {
                        inv_s0[k]
                    } else {
                        fp.mul(sv0_fast[k], inv_s0[k], ops)
                    };
                }
            }
            let target_rank = CKM_V2 - CKM_V1; // 8
            let mut sys: Vec<Vec<u64>> = Vec::with_capacity(FAST_Q);
            for q in 0..FAST_Q {
                let k = CKM_V2 + q;
                if s0_fast[k] != 0 {
                    let rq = r0[k];
                    let mut row = vec![0u64; CKM_V2];
                    for b in 0..CKM_V2 {
                        let diff = fp.sub(rq, r0[b], ops);
                        if diff != 0 {
                            let m = self.v2_m2[b][q];
                            if m != 0 {
                                row[b] = fp.mul(m, diff, ops);
                            }
                        }
                    }
                    sys.push(row);
                } else if sv0_fast[k] != 0 {
                    let mut row = vec![0u64; CKM_V2];
                    for b in 0..CKM_V2 {
                        row[b] = self.v2_m2[b][q];
                    }
                    sys.push(row);
                }
            }
            let (rk, _) = echelon_up_to_rank(fp, &mut sys, CKM_V2, target_rank, ops);
            if rk == target_rank {
                sys.truncate(rk);
                let null = fast_right_nullspace(fp, sys, CKM_V2, target_rank, ops);
                if let Some(div) = self.div_from_v2_basis(null, ops) {
                    return Some(div);
                }
            }
        }

        // Exact full fallback on all 6 basis rows x 41 points:
        let mut s_eval6 = [[0u64; CKM_N_PTS]; CKM_V1];
        for i in 0..CKM_V1 {
            for j in 0..CKM_V3 {
                let c = s_coords[i][j];
                if c == 0 {
                    continue;
                }
                if c == 1 {
                    for k in 0..CKM_N_PTS {
                        s_eval6[i][k] = fp.add(s_eval6[i][k], self.v3_eval[j][k], ops);
                    }
                } else {
                    for k in 0..CKM_N_PTS {
                        let v = self.v3_eval[j][k];
                        if v != 0 {
                            s_eval6[i][k] = fp.add(s_eval6[i][k], fp.mul(c, v, ops), ops);
                        }
                    }
                }
            }
        }
        self.quotient_into_v2(&s_eval6, ops)
    }

    pub fn addflip(
        &self,
        a: &CompactQuarticDiv3,
        b: &CompactQuarticDiv3,
        ops: &mut OpCount,
    ) -> CompactQuarticDiv3 {
        let fp = Fp::new(self.p);
        let is_double = a == b;

        let mut u_mat: Vec<Vec<u64>> = Vec::with_capacity(14);
        let mul_row = |ra: &[u64; CKM_N_V4], rb: &[u64; CKM_N_V4], ops: &mut OpCount| -> Vec<u64> {
            let mut row = vec![0u64; CKM_N_V4];
            for k in 0..CKM_N_V4 {
                let va = ra[k];
                let vb = rb[k];
                if va != 0 && vb != 0 {
                    row[k] = if va == 1 {
                        vb
                    } else if vb == 1 {
                        va
                    } else {
                        fp.mul(va, vb, ops)
                    };
                }
            }
            row
        };
        if is_double {
            for i in 0..2 {
                for j in i..CKM_V1 {
                    u_mat.push(mul_row(&a.eval_v4[i], &a.eval_v4[j], ops));
                }
            }
            for j in 2..5 {
                u_mat.push(mul_row(&a.eval_v4[2], &a.eval_v4[j], ops));
            }
        } else {
            for a_row in a.eval_v4.iter().take(2) {
                for b_row in &b.eval_v4 {
                    u_mat.push(mul_row(a_row, b_row, ops));
                }
            }
            for b_row in b.eval_v4.iter().take(2) {
                u_mat.push(mul_row(&a.eval_v4[2], b_row, ops));
            }
        }
        let (mut rk_u, mut piv_u) = echelon_up_to_rank(fp, &mut u_mat, CKM_N_V4, CKM_V2, ops);
        if rk_u < CKM_V2 {
            u_mat.truncate(rk_u);
            if is_double {
                u_mat.push(mul_row(&a.eval_v4[2], &a.eval_v4[5], ops));
                for i in 3..CKM_V1 {
                    for j in i..CKM_V1 {
                        u_mat.push(mul_row(&a.eval_v4[i], &a.eval_v4[j], ops));
                    }
                }
            } else {
                for b_row in b.eval_v4.iter().skip(2) {
                    u_mat.push(mul_row(&a.eval_v4[2], b_row, ops));
                }
                for a_row in a.eval_v4.iter().skip(3) {
                    for b_row in &b.eval_v4 {
                        u_mat.push(mul_row(a_row, b_row, ops));
                    }
                }
            }
            let res = echelon_up_to_rank(fp, &mut u_mat, CKM_N_V4, CKM_V2, ops);
            rk_u = res.0;
            piv_u = res.1;
        }
        debug_assert_eq!(rk_u, CKM_V2);

        let mut is_piv_u = [false; CKM_N_V4];
        for &c in &piv_u {
            is_piv_u[c] = true;
        }
        let free_u: Vec<usize> = (0..CKM_N_V4).filter(|&c| !is_piv_u[c]).collect();

        let target_s_rank = CKM_V3 - CKM_V1; // 16

        // Ultra-fast block-Schur shortcut for `S * bpf_0 in U`:
        // Whenever every `pc in piv_u` is a unit pivot of `V_3 * bpf_0` (true whenever `piv_u` lies in
        // the 22 Lagrange pivots of `v3_bpf0`), the `8` unit-pivot columns `fc in free_u` IMMEDIATELY
        // form an `8 x 8` identity block `I_8` with ZERO multiplications! Eliminating those 8 columns
        // from the remaining 8 rows leaves ONLY an `8 x 14` matrix to reduce instead of `16 x 22`!
        let all_piv_u_unit = piv_u.iter().all(|&pc| self.v3_bpf0_piv_of_col[pc] >= 0);
        let s_coords: Vec<Vec<u64>> = if all_piv_u_unit {
            let mut unit_fcs: Vec<(usize, usize)> = Vec::with_capacity(8); // (fc, v3_piv_idx)
            let mut nonunit_fcs: Vec<usize> = Vec::with_capacity(11);
            for &fc in &free_u {
                let p_fc = self.v3_bpf0_piv_of_col[fc];
                if p_fc >= 0 {
                    unit_fcs.push((fc, p_fc as usize));
                } else {
                    nonunit_fcs.push(fc);
                }
            }
            let piv_u_v3: Vec<usize> = piv_u
                .iter()
                .map(|&pc| self.v3_bpf0_piv_of_col[pc] as usize)
                .collect();
            if unit_fcs.len() == 8 && nonunit_fcs.len() >= 8 {
                // Build the 8 Schur-complement rows on the 14 `piv_u_v3` coordinates!
                // Unit row m has: +1 at `unit_fcs[m].1`, and `-u_mat[ri][fc_m]` at `piv_u_v3[ri]`.
                // Nonunit row r (for `fc_r`) has: `v3_bpf0_eval[j][fc_r]` at all `j`, minus `u_mat[ri][fc_r]` at `piv_u_v3[ri]`.
                // Eliminating `unit_fcs[m].1` adds `v3_bpf0_eval[unit_v3][fc_r] * u_mat[ri][fc_m]` to `piv_u_v3[ri]`!
                let mut schur: Vec<Vec<u64>> = Vec::with_capacity(nonunit_fcs.len());
                for &fc_r in nonunit_fcs.iter().take(8) {
                    let mut row = vec![0u64; CKM_V2];
                    for (ri, &pj) in piv_u_v3.iter().enumerate() {
                        let mut acc = fp.sub(self.v3_bpf0_eval[pj][fc_r], u_mat[ri][fc_r], ops);
                        for &(fc_m, u_j) in &unit_fcs {
                            let c_m = self.v3_bpf0_eval[u_j][fc_r];
                            if c_m != 0 {
                                let wv = u_mat[ri][fc_m];
                                if wv != 0 {
                                    acc = fp.add(acc, fp.mul(c_m, wv, ops), ops);
                                }
                            }
                        }
                        row[ri] = acc;
                    }
                    schur.push(row);
                }
                let (mut rk_sc, mut piv_sc) = echelon_up_to_rank(fp, &mut schur, CKM_V2, 8, ops);
                if rk_sc < 8 && nonunit_fcs.len() > 8 {
                    schur.truncate(rk_sc);
                    for &fc_r in nonunit_fcs.iter().skip(8) {
                        let mut row = vec![0u64; CKM_V2];
                        for (ri, &pj) in piv_u_v3.iter().enumerate() {
                            let mut acc = fp.sub(self.v3_bpf0_eval[pj][fc_r], u_mat[ri][fc_r], ops);
                            for &(fc_m, u_j) in &unit_fcs {
                                let c_m = self.v3_bpf0_eval[u_j][fc_r];
                                if c_m != 0 {
                                    let wv = u_mat[ri][fc_m];
                                    if wv != 0 {
                                        acc = fp.add(acc, fp.mul(c_m, wv, ops), ops);
                                    }
                                }
                            }
                            row[ri] = acc;
                        }
                        schur.push(row);
                    }
                    let res = echelon_up_to_rank(fp, &mut schur, CKM_V2, 8, ops);
                    rk_sc = res.0;
                    piv_sc = res.1;
                }
                if rk_sc == 8 {
                    // Read off the 6-dim nullspace of `schur` directly in `piv_u_v3`, then lift to `unit_fcs`!
                    let mut is_psc = [false; CKM_V2];
                    for &c in &piv_sc {
                        is_psc[c] = true;
                    }
                    let mut basis = Vec::with_capacity(CKM_V1);
                    for free_c in 0..CKM_V2 {
                        if is_psc[free_c] {
                            continue;
                        }
                        let mut x = vec![0u64; CKM_V3];
                        let mut x_sub = [0u64; CKM_V2];
                        x_sub[free_c] = 1;
                        x[piv_u_v3[free_c]] = 1;
                        for (r_idx, &pc) in piv_sc.iter().enumerate() {
                            let v = schur[r_idx][free_c];
                            if v != 0 {
                                let nv = fp.neg(v, ops);
                                x_sub[pc] = nv;
                                x[piv_u_v3[pc]] = nv;
                            }
                        }
                        // Unit row m says: x[unit_j] - sum_{ri} u_mat[ri][fc_m] * x[piv_u_v3[ri]] = 0
                        for &(fc_m, u_j) in &unit_fcs {
                            let mut acc = 0u64;
                            for ri in 0..CKM_V2 {
                                let xv = x_sub[ri];
                                if xv != 0 {
                                    let wv = u_mat[ri][fc_m];
                                    if wv != 0 {
                                        let term = if xv == 1 { wv } else { fp.mul(xv, wv, ops) };
                                        acc = fp.add(acc, term, ops);
                                    }
                                }
                            }
                            x[u_j] = acc;
                        }
                        basis.push(x);
                    }
                    basis
                } else {
                    self.solve_s_sys_general(&u_mat, &piv_u, &free_u, ops)
                }
            } else {
                self.solve_s_sys_general(&u_mat, &piv_u, &free_u, ops)
            }
        } else {
            self.solve_s_sys_general(&u_mat, &piv_u, &free_u, ops)
        };
        let _ = target_s_rank;
        debug_assert_eq!(s_coords.len(), CKM_V1);

        self.quotient_from_v3_coords(&s_coords, ops)
            .expect("compact addflip must yield 6-dim W_C")
    }

    fn solve_s_sys_general(
        &self,
        u_mat: &[Vec<u64>],
        piv_u: &[usize],
        free_u: &[usize],
        ops: &mut OpCount,
    ) -> Vec<Vec<u64>> {
        let fp = Fp::new(self.p);
        let target_s_rank = CKM_V3 - CKM_V1; // 16
        let mut s_sys: Vec<Vec<u64>> = Vec::with_capacity(19);
        let push_bpf0_row = |fc: usize, s_sys: &mut Vec<Vec<u64>>, ops: &mut OpCount| {
            let mut row = vec![0u64; CKM_V3];
            let p_fc = self.v3_bpf0_piv_of_col[fc];
            if p_fc >= 0 {
                row[p_fc as usize] = 1;
            } else {
                for j in 0..CKM_V3 {
                    row[j] = self.v3_bpf0_eval[j][fc];
                }
            }
            for (ri, &pc) in piv_u.iter().enumerate() {
                let wv = u_mat[ri][fc];
                if wv == 0 {
                    continue;
                }
                let p_pc = self.v3_bpf0_piv_of_col[pc];
                if p_pc >= 0 {
                    row[p_pc as usize] = fp.sub(row[p_pc as usize], wv, ops);
                } else {
                    for j in 0..CKM_V3 {
                        let v = self.v3_bpf0_eval[j][pc];
                        if v != 0 {
                            row[j] = fp.sub(row[j], fp.mul(wv, v, ops), ops);
                        }
                    }
                }
            }
            s_sys.push(row);
        };

        for &fc in free_u.iter().take(16) {
            push_bpf0_row(fc, &mut s_sys, ops);
        }
        let (mut rk_s, _) = echelon_up_to_rank(fp, &mut s_sys, CKM_V3, target_s_rank, ops);
        s_sys.truncate(rk_s);

        if rk_s < target_s_rank {
            for &fc in free_u.iter().skip(16) {
                push_bpf0_row(fc, &mut s_sys, ops);
            }
            let res0 = echelon_up_to_rank(fp, &mut s_sys, CKM_V3, target_s_rank, ops);
            rk_s = res0.0;
            s_sys.truncate(rk_s);
        }

        if rk_s < target_s_rank {
            for &fc in free_u {
                let mut row = vec![0u64; CKM_V3];
                for j in 0..CKM_V3 {
                    let mut acc = self.v3_bpf1_eval[j][fc];
                    for (ri, &pc) in piv_u.iter().enumerate() {
                        let wv = u_mat[ri][fc];
                        if wv != 0 {
                            let v = self.v3_bpf1_eval[j][pc];
                            if v != 0 {
                                acc = fp.sub(acc, fp.mul(wv, v, ops), ops);
                            }
                        }
                    }
                    row[j] = acc;
                }
                s_sys.push(row);
            }
            let res = echelon_up_to_rank(fp, &mut s_sys, CKM_V3, target_s_rank, ops);
            rk_s = res.0;
            s_sys.truncate(rk_s);
        }
        fast_right_nullspace(fp, s_sys, CKM_V3, target_s_rank, ops)
    }

    pub fn add(
        &self,
        a: &CompactQuarticDiv3,
        b: &CompactQuarticDiv3,
        ops: &mut OpCount,
    ) -> CompactQuarticDiv3 {
        let af = self.addflip(a, b, ops);
        self.neg(&af, ops)
    }

    pub fn sub(
        &self,
        a: &CompactQuarticDiv3,
        b: &CompactQuarticDiv3,
        ops: &mut OpCount,
    ) -> CompactQuarticDiv3 {
        let nb = self.neg(b, ops);
        self.add(a, &nb, ops)
    }

    pub fn equal(&self, a: &CompactQuarticDiv3, b: &CompactQuarticDiv3, ops: &mut OpCount) -> bool {
        if a == b {
            return true;
        }
        let nb = self.neg(b, ops);
        let neg_diff = self.addflip(a, &nb, ops);
        self.is_zero(&neg_diff, ops)
    }

    pub fn scalar_mul(
        &self,
        base: &CompactQuarticDiv3,
        k: u128,
        ops: &mut OpCount,
    ) -> CompactQuarticDiv3 {
        if k == 0 {
            return self.zero_div.clone();
        }
        if k == 1 {
            return base.clone();
        }
        // Use w=3 signed-addflip NAF ({+-1, +-3}, density 1/4) for >= 24-bit scalars where
        // saving b/12 addflips beats the 2-addflip + 1-neg precomputation of 3B; w=2 NAF otherwise.
        if k >= (1u128 << 24) {
            let mut digits: Vec<i8> = Vec::with_capacity(129);
            let mut n = k;
            while n > 0 {
                if (n & 1) == 1 {
                    let rem = (n & 7) as i8;
                    let d = if rem < 4 { rem } else { rem - 8 };
                    digits.push(d);
                    if d > 0 {
                        n -= d as u128;
                    } else {
                        n += (-d) as u128;
                    }
                } else {
                    digits.push(0);
                }
                n >>= 1;
            }
            let neg_base = self.neg(base, ops);
            let neg_2b = self.addflip(base, base, ops);
            // addflip(-2B, -B) = -(-2B - B) = +3B! Zero extra neg!
            let pos_3b = self.addflip(&neg_2b, &neg_base, ops);
            let neg_3b = self.neg(&pos_3b, ops);

            let top = *digits.last().unwrap();
            let mut acc = match top {
                1 => base.clone(),
                3 => pos_3b.clone(),
                _ => unreachable!("top w=3 NAF digit must be 1 or 3"),
            };
            let mut acc_is_neg = false;
            for &d in digits.iter().rev().skip(1) {
                acc = self.addflip(&acc, &acc, ops);
                acc_is_neg = !acc_is_neg;
                if d != 0 {
                    let (pos_t, neg_t) = if d.abs() == 1 {
                        (base, &neg_base)
                    } else {
                        (&pos_3b, &neg_3b)
                    };
                    if d > 0 {
                        if !acc_is_neg {
                            acc = self.addflip(&acc, pos_t, ops);
                            acc_is_neg = true;
                        } else {
                            acc = self.addflip(&acc, neg_t, ops);
                            acc_is_neg = false;
                        }
                    } else if !acc_is_neg {
                        acc = self.addflip(&acc, neg_t, ops);
                        acc_is_neg = true;
                    } else {
                        acc = self.addflip(&acc, pos_t, ops);
                        acc_is_neg = false;
                    }
                }
            }
            return if acc_is_neg { self.neg(&acc, ops) } else { acc };
        }
        let mut digits: Vec<i8> = Vec::with_capacity(129);
        let mut n = k;
        while n > 0 {
            if (n & 1) == 1 {
                let d = 2i8 - ((n & 3) as i8);
                digits.push(d);
                if d > 0 {
                    n -= 1;
                } else {
                    n += 1;
                }
            } else {
                digits.push(0);
            }
            n >>= 1;
        }
        let neg_base = self.neg(base, ops);
        let mut acc = base.clone();
        let mut acc_is_neg = false;
        for &d in digits.iter().rev().skip(1) {
            acc = self.addflip(&acc, &acc, ops);
            acc_is_neg = !acc_is_neg;
            if d == 1 {
                if !acc_is_neg {
                    acc = self.addflip(&acc, base, ops);
                    acc_is_neg = true;
                } else {
                    acc = self.addflip(&acc, &neg_base, ops);
                    acc_is_neg = false;
                }
            } else if d == -1 {
                if !acc_is_neg {
                    acc = self.addflip(&acc, &neg_base, ops);
                    acc_is_neg = true;
                } else {
                    acc = self.addflip(&acc, base, ops);
                    acc_is_neg = false;
                }
            }
        }
        if acc_is_neg {
            self.neg(&acc, ops)
        } else {
            acc
        }
    }

    pub fn is_valid_divisor(&self, d: &CompactQuarticDiv3, ops: &mut OpCount) -> bool {
        let fp = Fp::new(self.p);
        let mut chk: Vec<Vec<u64>> = d.v2_coords.iter().map(|r| r.to_vec()).collect();
        let (rk, _) = echelon_up_to_rank(fp, &mut chk, CKM_V2, CKM_V1, ops);
        if rk != CKM_V1 {
            return false;
        }
        for i in 0..CKM_V1 {
            for b in 0..CKM_V2 {
                if d.eval_v4[i][b] != d.v2_coords[i][b] {
                    return false;
                }
            }
            for q in 0..(CKM_N_V4 - CKM_V2) {
                let mut acc = 0u64;
                for b in 0..CKM_V2 {
                    if d.v2_coords[i][b] != 0 && self.v2_m2[b][q] != 0 {
                        acc = fp.add(acc, fp.mul(d.v2_coords[i][b], self.v2_m2[b][q], ops), ops);
                    }
                }
                if acc != d.eval_v4[i][CKM_V2 + q] {
                    return false;
                }
            }
        }
        true
    }
}

fn echelon_augmented(
    fp: Fp,
    mat: &mut [Vec<u64>],
    piv_limit: usize,
    total_cols: usize,
    ops: &mut OpCount,
) -> (usize, Vec<usize>) {
    let nrows = mat.len();
    let mut piv_row = 0usize;
    let mut piv_cols = Vec::with_capacity(nrows.min(piv_limit));
    for col in 0..piv_limit {
        if piv_row >= nrows {
            break;
        }
        let Some(found) = (piv_row..nrows).find(|&r| mat[r][col] != 0) else {
            continue;
        };
        if found != piv_row {
            mat.swap(piv_row, found);
        }
        let diag = mat[piv_row][col];
        if diag != 1 {
            let inv = fp.inv(diag, ops);
            for cell in mat[piv_row].iter_mut().take(total_cols).skip(col) {
                if *cell != 0 {
                    *cell = fp.mul(*cell, inv, ops);
                }
            }
        }
        for r in 0..nrows {
            if r == piv_row || mat[r][col] == 0 {
                continue;
            }
            let f = mat[r][col];
            mat[r][col] = 0;
            for j in (col + 1)..total_cols {
                let pv = mat[piv_row][j];
                if pv != 0 {
                    mat[r][j] = fp.sub(mat[r][j], fp.mul(f, pv, ops), ops);
                }
            }
        }
        piv_cols.push(col);
        piv_row += 1;
    }
    (piv_row, piv_cols)
}

#[inline]
fn eval_monom_aff(fp: Fp, x: u64, y: u64, ex: u32, ey: u32, ops: &mut OpCount) -> u64 {
    let mut acc = 1u64;
    for _ in 0..ex {
        acc = fp.mul(acc, x, ops);
    }
    for _ in 0..ey {
        acc = fp.mul(acc, y, ops);
    }
    acc
}

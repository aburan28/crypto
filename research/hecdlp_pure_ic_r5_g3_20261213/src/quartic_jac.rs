//! Lead R4-L2 Core: Genuine Zero-Dependency Pure-Rust Jacobian Arithmetic (`QuarticJacobian3`)
//! and Exact 3x3 Hasse-Witt Ordinary (`p`-Rank 3) Certification for Smooth Plane Quartics
//! `Q_4(X, Y, Z) = 0` over `F_p` (genus `g = 3`, non-hyperelliptic).
//!
//! Representation (Khuri-Makdisi evaluation model, `D_0 = 2K = 2 * (Z = 0) cap Q_4`, `deg D_0 = 8`):
//! - `V_1 = H^0(Q_4, D_0) = H^0(P^2, O(2))`, `dim V_1 = 6`
//! - `V_2 = H^0(Q_4, 2 D_0) = H^0(P^2, O(4)) / <Q_4>`, `dim V_2 = 14`
//! - `V_3 = H^0(Q_4, 3 D_0) = H^0(P^2, O(6)) / <Q_4 * O(2)>`, `dim V_3 = 22`
//! - Evaluated at `N = 41 > deg(5 D_0) = 40` distinct affine points `P_1..P_41 in Q_4(F_p)`.
//! - Each element `[D - D_0] in Jac(Q_4)(F_p)` (`D >= 0, deg D = 8`) is stored as the `6`-dim
//!   subspace `W_D = H^0(2 D_0 - D) subset V_2` (`6 x 41` evaluation basis + `6 x 14` `V_2` coords).
//! - ZERO exceptions (since `deg(2 D_0 - D) = 8 >= 2g + 1 = 7`), ZERO division by `s(P_i)`
//!   (uses subspace inclusion `w * S subset s * V_2`), exact group axioms, exact point map
//!   `iota(P) = [P - P_base]`, and exact zero-walk algebraic target pencil decomposition!

use crate::field::{Fp, OpCount, Rng64};
use crate::ntt::poly_mul_ntt;
use crate::plane_quartic::{PlaneQuartic, ProjPt, QUARTIC_MONS as MONOMIALS};

pub const KM_N_PTS: usize = 41;
pub const DIM_V1: usize = 6;
pub const DIM_V2: usize = 14;
pub const DIM_V3: usize = 22;

// ── Exact 3x3 Hasse-Witt Matrix W of Smooth Plane Quartic Q_4(X, Y, Z) = 0 ───

/// Compute the exact 3x3 Hasse-Witt / Cartier-Manin matrix `W` of a smooth plane quartic
/// `Q_4(X, Y, Z) = 0` over `F_p` using 1D Kronecker-NTT half-powering `H = Q_4(x, y, 1)^{(p-1)/2}`
/// followed by 9 exact direct convolutions `[x^{p i' - i} y^{p j' - j}] (H * H) mod p`.
///
/// Basis of `H^0(Q_4, Omega^1)` corresponds to `(i, j, k) in {(2,1,1), (1,2,1), (1,1,2)}`.
/// Returns `(W, det(W) mod p, tr(W) mod p)`. Ordinary (`p`-rank 3) iff `det(W) != 0 mod p`.
pub fn compute_quartic_hasse_witt(quartic: &PlaneQuartic) -> ([[u64; 3]; 3], u64, u64) {
    let p = quartic.p;
    let fp = Fp::new(p);
    let cap = (2 * p) as usize; // only need degrees < 2p in x and y!

    // Represent bivariate polynomial `sum_{a < cap, b < cap} c[a * stride + b] x^a y^b`
    // dynamically sized to `(deg_x + 1, deg_y + 1)` at each step!
    let mut base_dx = 4usize;
    let mut base_dy = 4usize;
    let mut base = vec![0u64; (base_dx + 1) * (base_dy + 1)];
    for (idx, &(ex, ey, _ez)) in MONOMIALS.iter().enumerate() {
        base[(ex as usize) * (base_dy + 1) + (ey as usize)] = quartic.coeffs[idx];
    }
    trim_bivar(&mut base, &mut base_dx, &mut base_dy);

    // Binary exponentiation for `H = Q_4(x, y, 1)^{(p - 1) / 2} mod (x^{2p}, y^{2p})`:
    let mut exp = (p - 1) / 2;
    let mut res = vec![1u64];
    let mut res_dx = 0usize;
    let mut res_dy = 0usize;

    while exp > 0 {
        if (exp & 1) == 1 {
            let (prod, pdx, pdy) =
                bivar_mul_trunc(fp, &res, res_dx, res_dy, &base, base_dx, base_dy, cap);
            res = prod;
            res_dx = pdx;
            res_dy = pdy;
        }
        exp >>= 1;
        if exp > 0 {
            let (sq, sdx, sdy) =
                bivar_mul_trunc(fp, &base, base_dx, base_dy, &base, base_dx, base_dy, cap);
            base = sq;
            base_dx = sdx;
            base_dy = sdy;
        }
    }

    // Extract the 9 entries of W: W[row][col] = [x^{p*i' - i} y^{p*j' - j}] (H * H) mod p
    let triples: [(usize, usize); 3] = [(2, 1), (1, 2), (1, 1)];
    let mut w = [[0u64; 3]; 3];
    let p_u = p as usize;
    let stride = res_dy + 1;

    for (r_idx, &(ri, rj)) in triples.iter().enumerate() {
        for (c_idx, &(ci, cj)) in triples.iter().enumerate() {
            let ta = p_u * ci - ri;
            let tb = p_u * cj - rj;
            // Direct convolution sum_{a1 + a2 = ta, b1 + b2 = tb} H[a1, b1] * H[a2, b2] mod p:
            let a_lo = ta.saturating_sub(res_dx);
            let a_hi = ta.min(res_dx);
            let b_lo = tb.saturating_sub(res_dy);
            let b_hi = tb.min(res_dy);
            let mut acc = 0u128;
            let p128 = p as u128;
            if a_lo <= a_hi && b_lo <= b_hi {
                for a1 in a_lo..=a_hi {
                    let a2 = ta - a1;
                    let row1 = &res[a1 * stride..(a1 + 1) * stride];
                    let row2 = &res[a2 * stride..(a2 + 1) * stride];
                    for b1 in b_lo..=b_hi {
                        let v1 = row1[b1];
                        let v2 = row2[tb - b1];
                        if v1 != 0 && v2 != 0 {
                            acc += (v1 as u128) * (v2 as u128);
                        }
                    }
                    if acc > (1u128 << 110) {
                        acc %= p128;
                    }
                }
            }
            w[r_idx][c_idx] = (acc % p128) as u64;
        }
    }

    let tr = (w[0][0] + w[1][1] + w[2][2]) % p;
    let m0 = (w[1][1] * w[2][2] % p + p - w[1][2] * w[2][1] % p) % p;
    let m1 = (w[1][0] * w[2][2] % p + p - w[1][2] * w[2][0] % p) % p;
    let m2 = (w[1][0] * w[2][1] % p + p - w[1][1] * w[2][0] % p) % p;
    let det = (w[0][0] * m0 % p + p - w[0][1] * m1 % p + w[0][2] * m2 % p) % p;
    (w, det, tr)
}

fn trim_bivar(poly: &mut Vec<u64>, dx: &mut usize, dy: &mut usize) {
    let old_stride = *dy + 1;
    let mut ndx = 0usize;
    let mut ndy = 0usize;
    for a in 0..=*dx {
        for b in 0..=*dy {
            if poly[a * old_stride + b] != 0 {
                ndx = ndx.max(a);
                ndy = ndy.max(b);
            }
        }
    }
    if ndx == *dx && ndy == *dy {
        return;
    }
    let new_stride = ndy + 1;
    let mut out = vec![0u64; (ndx + 1) * new_stride];
    for a in 0..=ndx {
        for b in 0..=ndy {
            out[a * new_stride + b] = poly[a * old_stride + b];
        }
    }
    *poly = out;
    *dx = ndx;
    *dy = ndy;
}

/// Bivariate polynomial multiplication truncated to `deg_x < cap, deg_y < cap`
/// via 1D Kronecker substitution + 2-prime NTT!
#[allow(clippy::too_many_arguments)]
fn bivar_mul_trunc(
    fp: Fp,
    a: &[u64],
    adx: usize,
    ady: usize,
    b: &[u64],
    bdx: usize,
    bdy: usize,
    cap: usize,
) -> (Vec<u64>, usize, usize) {
    let out_dx = (adx + bdx).min(cap - 1);
    let out_dy = (ady + bdy).min(cap - 1);
    let out_stride = out_dy + 1;

    // Direct sparse bivariate convolution when one operand is small (avoids a full 2^24 NTT for Q_4^3 * Q_4^512!):
    let a_size = (adx + 1) * (ady + 1);
    let b_size = (bdx + 1) * (bdy + 1);
    if a_size.min(b_size) <= 400 {
        let (small, sdx, sdy, big, b_dx, b_dy) = if a_size <= b_size {
            (a, adx, ady, b, bdx, bdy)
        } else {
            (b, bdx, bdy, a, adx, ady)
        };
        let mut nz_terms: Vec<(usize, usize, u64)> = Vec::new();
        for sa in 0..=sdx {
            let row = &small[sa * (sdy + 1)..(sa + 1) * (sdy + 1)];
            for (sb, &sv) in row.iter().enumerate() {
                if sv != 0 {
                    nz_terms.push((sa, sb, sv));
                }
            }
        }
        let mut out = vec![0u64; (out_dx + 1) * out_stride];
        let p = fp.p;
        for ba in 0..=b_dx {
            let brow = &big[ba * (b_dy + 1)..(ba + 1) * (b_dy + 1)];
            for &(sa, sb, sv) in &nz_terms {
                let oa = ba + sa;
                if oa > out_dx {
                    continue;
                }
                let max_bb = b_dy.min(out_dy.saturating_sub(sb));
                let orow = &mut out[oa * out_stride..(oa + 1) * out_stride];
                for (bb, &bv) in brow.iter().enumerate().take(max_bb + 1) {
                    if bv != 0 {
                        let prod = ((sv as u128 * bv as u128) % (p as u128)) as u64;
                        let mut s = orow[bb + sb] + prod;
                        if s >= p {
                            s -= p;
                        }
                        orow[bb + sb] = s;
                    }
                }
            }
        }
        return (out, out_dx, out_dy);
    }

    let k_stride = ady + bdy + 1;
    let a_len = adx * k_stride + ady + 1;
    let is_sqr = std::ptr::eq(a.as_ptr(), b.as_ptr()) && adx == bdx && ady == bdy;

    let mut a_1d = vec![0u64; a_len];
    for i in 0..=adx {
        let src = &a[i * (ady + 1)..(i + 1) * (ady + 1)];
        let dst = &mut a_1d[i * k_stride..i * k_stride + ady + 1];
        dst.copy_from_slice(src);
    }
    let mut dummy = OpCount::ZERO;
    let prod_1d = if is_sqr {
        poly_mul_ntt(fp, &a_1d, &a_1d, &mut dummy)
    } else {
        let b_len = bdx * k_stride + bdy + 1;
        let mut b_1d = vec![0u64; b_len];
        for i in 0..=bdx {
            let src = &b[i * (bdy + 1)..(i + 1) * (bdy + 1)];
            let dst = &mut b_1d[i * k_stride..i * k_stride + bdy + 1];
            dst.copy_from_slice(src);
        }
        poly_mul_ntt(fp, &a_1d, &b_1d, &mut dummy)
    };

    let mut out = vec![0u64; (out_dx + 1) * out_stride];
    for i in 0..=out_dx {
        let base_off = i * k_stride;
        if base_off >= prod_1d.len() {
            break;
        }
        let max_j = out_dy.min(prod_1d.len() - 1 - base_off);
        for j in 0..=max_j {
            out[i * out_stride + j] = prod_1d[base_off + j];
        }
    }
    let mut rdx = out_dx;
    let mut rdy = out_dy;
    trim_bivar(&mut out, &mut rdx, &mut rdy);
    (out, rdx, rdy)
}

// ── Small Dense Linear Algebra Over F_p (Exact Op Counting) ──────────────────

/// In-place RREF on an `m x n` matrix over `F_p`. Returns `(rank, pivot_cols)`.
fn rref_in_place(
    fp: Fp,
    mat: &mut [Vec<u64>],
    ncols: usize,
    ops: &mut OpCount,
) -> (usize, Vec<usize>) {
    let nrows = mat.len();
    let mut piv_row = 0usize;
    let mut piv_cols = Vec::with_capacity(nrows.min(ncols));

    for col in 0..ncols {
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
            for cell in mat[piv_row].iter_mut().skip(col) {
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
            for j in (col + 1)..ncols {
                let pv = mat[piv_row][j];
                if pv != 0 {
                    let prod = fp.mul(f, pv, ops);
                    mat[r][j] = fp.sub(mat[r][j], prod, ops);
                }
            }
        }
        piv_cols.push(col);
        piv_row += 1;
    }
    (piv_row, piv_cols)
}

/// Compute a basis for the right nullspace `{ x in F_p^{ncols} : mat * x = 0 }`.
fn right_nullspace(
    fp: Fp,
    mut mat: Vec<Vec<u64>>,
    ncols: usize,
    ops: &mut OpCount,
) -> Vec<Vec<u64>> {
    let (rank, piv_cols) = rref_in_place(fp, &mut mat, ncols, ops);
    let mut is_piv = vec![false; ncols];
    for &c in &piv_cols {
        is_piv[c] = true;
    }
    let mut basis = Vec::with_capacity(ncols - rank);
    for free_c in 0..ncols {
        if is_piv[free_c] {
            continue;
        }
        let mut vec_x = vec![0u64; ncols];
        vec_x[free_c] = 1;
        for (row_idx, &pc) in piv_cols.iter().enumerate() {
            let val = mat[row_idx][free_c];
            if val != 0 {
                vec_x[pc] = fp.neg(val, ops);
            }
        }
        basis.push(vec_x);
    }
    basis
}

/// Compute a basis for the orthogonal complement (annihilator) `{ a in F_p^{n} : sub * a = 0 }`
/// where `sub` has `rank` RREF rows of length `n`.
fn subspace_annihilator(
    fp: Fp,
    rref_rows: &[Vec<u64>],
    piv_cols: &[usize],
    n: usize,
    ops: &mut OpCount,
) -> Vec<Vec<u64>> {
    let mut is_piv = vec![false; n];
    for &c in piv_cols {
        is_piv[c] = true;
    }
    let mut ann = Vec::with_capacity(n - piv_cols.len());
    for free_c in 0..n {
        if is_piv[free_c] {
            continue;
        }
        let mut a = vec![0u64; n];
        a[free_c] = 1;
        for (row_idx, &pc) in piv_cols.iter().enumerate() {
            let v = rref_rows[row_idx][free_c];
            if v != 0 {
                a[pc] = fp.neg(v, ops);
            }
        }
        ann.push(a);
    }
    ann
}

// ── QuarticDiv3 & QuarticJacobian3 (Khuri-Makdisi on Smooth Plane Quartic) ───

/// Element `[D - D_0] in Jac(Q_4)(F_p)` represented as the `6`-dim subspace
/// `W_D = H^0(2 D_0 - D) subset V_2` (`v2_coords`: `6 x 14` RREF in `V_2`,
/// `eval`: `6 x 41` evaluation vectors at the `KM_N_PTS` evaluation points).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct QuarticDiv3 {
    pub v2_coords: [[u64; DIM_V2]; DIM_V1],
    pub eval: [[u64; KM_N_PTS]; DIM_V1],
}

/// Genuine pure-Rust Jacobian arithmetic engine `Jac(Q_4)(F_p)` on an ordinary smooth plane
/// quartic `Q_4(X, Y, Z) = 0` over `F_p`.
#[derive(Clone, Debug)]
pub struct QuarticJacobian3 {
    pub p: u64,
    pub quartic: PlaneQuartic,
    pub hw_matrix: [[u64; 3]; 3],
    pub hw_det_mod_p: u64,
    pub n1_points: u64,
    /// `KM_N_PTS = 41` distinct affine evaluation points `(x_i, y_i)` with `Z_i = 1`.
    pub eval_pts: [(u64, u64); KM_N_PTS],
    /// `V_1 = H^0(D_0)` basis (`6 x 41`) and its coordinates inside `V_2` (`6 x 14`).
    pub v1_eval: [[u64; KM_N_PTS]; DIM_V1],
    pub v1_in_v2: [[u64; DIM_V2]; DIM_V1],
    /// 3 base-point-free sections `{X^2, Y^2, Z^2}` in `V_1` (`3 x 41`).
    pub v1_bpf3: [[u64; KM_N_PTS]; 3],
    /// `V_2 = H^0(2 D_0)` basis (`14 x 41`) and selected monomial indices among the 15 deg-4 monomials.
    pub v2_eval: [[u64; KM_N_PTS]; DIM_V2],
    pub v2_monom_idx: [usize; DIM_V2],
    /// `V_3 = H^0(3 D_0)` basis (`22 x 41`).
    pub v3_eval: [[u64; KM_N_PTS]; DIM_V3],
    /// Two disjoint 7-point effective base divisors `B_7^{(0)}`, `B_7^{(1)}` + base point `P_base`,
    /// so `point_div(P) = [P - P_base]` works for EVERY point `P in Q_4(F_p)` with zero exceptions!
    pub p_base: ProjPt,
    pub base_b7_a: [ProjPt; 7],
    pub base_b7_b: [ProjPt; 7],
    pub offset_a: QuarticDiv3,
    pub offset_b: QuarticDiv3,
    pub zero_div: QuarticDiv3,
    pub kappa_div: QuarticDiv3,
}

impl QuarticJacobian3 {
    /// Construct and rigorously certify `QuarticJacobian3` on a general ordinary smooth plane quartic:
    /// 1. Computes exact 3x3 Hasse-Witt matrix `W` via Kronecker-NTT half-powering;
    /// 2. Verifies `tr(W) == (p + 1) - N_1 mod p` self-checksum AND `det(W) != 0 mod p` (`p`-rank 3!);
    /// 3. Builds `V_1 (dim 6)`, `V_2 (dim 14)`, `V_3 (dim 22)` at `41` affine points;
    /// 4. Precomputes `zero`, disjoint point-map offsets `offset_a, offset_b`, and canonical `kappa = [K - 4 P_base]`.
    pub fn new(quartic: &PlaneQuartic) -> Result<Self, String> {
        let p = quartic.p;
        let fp = Fp::new(p);
        let mut ops = OpCount::ZERO;

        // 1. Exact 3x3 Hasse-Witt matrix + ordinary p-rank 3 guard:
        let n1_points = quartic.count_projective_points_fp();
        let (hw_matrix, hw_det, hw_tr) = compute_quartic_hasse_witt(quartic);
        let expected_tr = ((p as i64 + 1 - n1_points as i64).rem_euclid(p as i64)) as u64;
        if hw_tr != expected_tr {
            return Err(format!(
                "Hasse-Witt trace checksum mismatch: tr(W)={hw_tr}, (p+1)-N1={expected_tr}"
            ));
        }
        if hw_det == 0 {
            return Err("excluded non-ordinary plane quartic (Hasse-Witt rank < 3)".into());
        }

        // 2. Collect >= 56 distinct affine rational points `(x, y, 1)` on Q_4(F_p)
        // (remember `PlaneQuartic::normalize` sets the FIRST nonzero coord to 1, so affine points have `pt[2] != 0`!):
        let all_pts = quartic.find_factor_base_points(KM_N_PTS + 24, &mut ops);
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
        if affine_pts.len() < KM_N_PTS + 15 {
            return Err(format!(
                "need >= {} affine points on Q_4(F_{p}), found {}",
                KM_N_PTS + 15,
                affine_pts.len()
            ));
        }

        // Select 41 evaluation points:
        let mut eval_pts = [(0u64, 0u64); KM_N_PTS];
        eval_pts.copy_from_slice(&affine_pts[..KM_N_PTS]);

        // 3. Build V_1 (dim 6, deg-2 monomials {x^2, xy, x, y^2, y, 1}):
        let deg2_exps: [(u32, u32); DIM_V1] = [(2, 0), (1, 1), (1, 0), (0, 2), (0, 1), (0, 0)];
        let mut v1_eval = [[0u64; KM_N_PTS]; DIM_V1];
        for (mi, &(ex, ey)) in deg2_exps.iter().enumerate() {
            for (pi, &(x, y)) in eval_pts.iter().enumerate() {
                v1_eval[mi][pi] = eval_monom_aff(fp, x, y, ex, ey, &mut ops);
            }
        }
        // Verify rank(V_1) == 6:
        let mut v1_chk: Vec<Vec<u64>> = v1_eval.iter().map(|r| r.to_vec()).collect();
        let (r1, _) = rref_in_place(fp, &mut v1_chk, KM_N_PTS, &mut ops);
        if r1 != DIM_V1 {
            return Err(format!("V_1 rank mismatch: got {r1}, expected {DIM_V1}"));
        }

        // 3 base-point-free sections {x^2, y^2, 1}:
        let v1_bpf3 = [v1_eval[0], v1_eval[3], v1_eval[5]];

        // 4. Build V_2 (dim 14, subset of the 15 deg-4 monomials with rank 14 at eval_pts!):
        // Drop ONE monomial whose coefficient in Q_4 is nonzero (so the remaining 14 are ALWAYS
        // a basis of H^0(P^2, O(4)) / <Q_4>, and Z^2 * V_1 embeds cleanly!):
        // Prefer dropping a degree-4 monomial with ez < 2 so all 6 monomials of Z^2 * O(2) stay!
        let drop_idx = (0..15)
            .find(|&idx| quartic.coeffs[idx] != 0 && MONOMIALS[idx].2 < 2)
            .or_else(|| (0..15).find(|&idx| quartic.coeffs[idx] != 0))
            .ok_or_else(|| "zero quartic".to_string())?;

        let mut v2_monom_idx = [0usize; DIM_V2];
        let mut v2_eval = [[0u64; KM_N_PTS]; DIM_V2];
        let mut k_v2 = 0usize;
        for (idx, &(ex, ey, _ez)) in MONOMIALS.iter().enumerate() {
            if idx == drop_idx {
                continue;
            }
            v2_monom_idx[k_v2] = idx;
            for (pi, &(x, y)) in eval_pts.iter().enumerate() {
                v2_eval[k_v2][pi] = eval_monom_aff(fp, x, y, ex as u32, ey as u32, &mut ops);
            }
            k_v2 += 1;
        }
        let mut v2_chk: Vec<Vec<u64>> = v2_eval.iter().map(|r| r.to_vec()).collect();
        let (r2, _) = rref_in_place(fp, &mut v2_chk, KM_N_PTS, &mut ops);
        if r2 != DIM_V2 {
            return Err(format!("V_2 rank mismatch: got {r2}, expected {DIM_V2}"));
        }

        // Express V_1 = Z^2 * O(2) in V_2 coordinates (`v1_in_v2`, exact 1-hot when ez>=2 kept!):
        let mut v1_in_v2 = [[0u64; DIM_V2]; DIM_V1];
        for (mi, &(ex, ey)) in deg2_exps.iter().enumerate() {
            let ez = 4 - ex - ey; // multiplied by Z^2!
            let pos = v2_monom_idx
                .iter()
                .position(|&m_idx| MONOMIALS[m_idx] == (ex as u8, ey as u8, ez as u8));
            if let Some(j) = pos {
                v1_in_v2[mi][j] = 1;
            } else {
                // Fallback: solve linear combination in V_2 (impossible when drop_idx has ez < 2):
                return Err("V_1 embedding into V_2 failed".into());
            }
        }

        // 5. Build V_3 (dim 22, selected from the 28 deg-6 monomials with exact rank 22!):
        let mut deg6_rows: Vec<Vec<u64>> = Vec::with_capacity(28);
        for ex in 0..=6u32 {
            for ey in 0..=(6 - ex) {
                let mut row = vec![0u64; KM_N_PTS];
                for (pi, &(x, y)) in eval_pts.iter().enumerate() {
                    row[pi] = eval_monom_aff(fp, x, y, ex, ey, &mut ops);
                }
                deg6_rows.push(row);
            }
        }
        let (r3, _) = rref_in_place(fp, &mut deg6_rows, KM_N_PTS, &mut ops);
        if r3 != DIM_V3 {
            return Err(format!("V_3 rank mismatch: got {r3}, expected {DIM_V3}"));
        }
        let mut v3_eval = [[0u64; KM_N_PTS]; DIM_V3];
        for i in 0..DIM_V3 {
            v3_eval[i].copy_from_slice(&deg6_rows[i]);
        }

        // 6. Pick base point P_base and TWO disjoint 7-point sets B_7^{(a)}, B_7^{(b)}:
        let p_base = [affine_pts[KM_N_PTS].0, affine_pts[KM_N_PTS].1, 1];
        let mut base_b7_a = [[0u64; 3]; 7];
        let mut base_b7_b = [[0u64; 3]; 7];
        for i in 0..7 {
            let pa = affine_pts[KM_N_PTS + 1 + i];
            let pb = affine_pts[KM_N_PTS + 8 + i];
            base_b7_a[i] = [pa.0, pa.1, 1];
            base_b7_b[i] = [pb.0, pb.1, 1];
        }

        let zero_div = QuarticDiv3 {
            v2_coords: v1_in_v2,
            eval: v1_eval,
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
            v1_bpf3,
            v2_eval,
            v2_monom_idx,
            v3_eval,
            p_base,
            base_b7_a,
            base_b7_b,
            offset_a: zero_div.clone(),
            offset_b: zero_div.clone(),
            zero_div,
            kappa_div: QuarticDiv3 {
                v2_coords: v1_in_v2,
                eval: v1_eval,
            },
        };

        // Precompute W_{B7_a + P_base} and W_{B7_b + P_base}:
        jac.offset_a = jac
            .effective_deg8_subspace(&base_b7_a, p_base, &mut ops)
            .ok_or_else(|| "failed to build offset_a".to_string())?;
        jac.offset_b = jac
            .effective_deg8_subspace(&base_b7_b, p_base, &mut ops)
            .ok_or_else(|| "failed to build offset_b".to_string())?;

        // Find ONE generic 4-point rational line section P1 + P2 + P3 + P4 = K to compute kappa_div:
        let mut kappa_opt = None;
        let qt = crate::field::QuadTable::new_counted(p, &mut ops);
        'find_kappa: for i in 0..12 {
            let p1 = all_pts[i];
            for &p2 in all_pts.iter().take(20).skip(i + 1) {
                if let Some((r1, r2)) = quartic.intersect_line_2pts(p1, p2, &qt, &mut ops) {
                    if r1 != p1 && r1 != p2 && r2 != p1 && r2 != p2 && r1 != r2 {
                        let d1 = jac.point_div(p1, &mut ops);
                        let d2 = jac.point_div(p2, &mut ops);
                        let d3 = jac.point_div(r1, &mut ops);
                        let d4 = jac.point_div(r2, &mut ops);
                        let s12 = jac.add(&d1, &d2, &mut ops);
                        let s34 = jac.add(&d3, &d4, &mut ops);
                        kappa_opt = Some(jac.add(&s12, &s34, &mut ops));
                        break 'find_kappa;
                    }
                }
            }
        }
        jac.kappa_div =
            kappa_opt.ok_or_else(|| "failed to find 4-point canonical line".to_string())?;

        Ok(jac)
    }

    /// Evaluate the `14` basis quartics of `V_2` at any projective point `pt = [X:Y:Z] in Q_4(F_p)`.
    #[inline]
    pub fn eval_v2_at_point(&self, pt: ProjPt, ops: &mut OpCount) -> [u64; DIM_V2] {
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
        let mut out = [0u64; DIM_V2];
        for (j, &m_idx) in self.v2_monom_idx.iter().enumerate() {
            let (ex, ey, ez) = MONOMIALS[m_idx];
            let xy = fp.mul(xp[ex as usize], yp[ey as usize], ops);
            out[j] = fp.mul(xy, zp[ez as usize], ops);
        }
        out
    }

    /// Reconstruct `QuarticDiv3` from a `6`-row basis of `V_2` coordinate vectors.
    fn div_from_v2_basis(
        &self,
        mut coords: Vec<Vec<u64>>,
        ops: &mut OpCount,
    ) -> Option<QuarticDiv3> {
        let fp = Fp::new(self.p);
        let (rank, _) = rref_in_place(fp, &mut coords, DIM_V2, ops);
        if rank != DIM_V1 {
            return None;
        }
        let mut v2_coords = [[0u64; DIM_V2]; DIM_V1];
        let mut eval = [[0u64; KM_N_PTS]; DIM_V1];
        for i in 0..DIM_V1 {
            for j in 0..DIM_V2 {
                let c = coords[i][j];
                v2_coords[i][j] = c;
                if c != 0 {
                    for k in 0..KM_N_PTS {
                        let v = self.v2_eval[j][k];
                        if v != 0 {
                            let prod = fp.mul(c, v, ops);
                            eval[i][k] = fp.add(eval[i][k], prod, ops);
                        }
                    }
                }
            }
        }
        Some(QuarticDiv3 { v2_coords, eval })
    }

    /// Build `W_{B7 + P} = H^0(2 D_0 - (B7 + P))` where `B7` is 7 distinct points not equal to `P`.
    fn effective_deg8_subspace(
        &self,
        b7: &[ProjPt; 7],
        p_pt: ProjPt,
        ops: &mut OpCount,
    ) -> Option<QuarticDiv3> {
        let fp = Fp::new(self.p);
        let mut mat = Vec::with_capacity(8);
        for &r in b7 {
            mat.push(self.eval_v2_at_point(r, ops).to_vec());
        }
        mat.push(self.eval_v2_at_point(p_pt, ops).to_vec());
        let null = right_nullspace(fp, mat, DIM_V2, ops);
        self.div_from_v2_basis(null, ops)
    }

    /// Canonical point embedding `iota(P) = [P - P_base] in Jac(Q_4)(F_p)`!
    /// Works for EVERY rational point `P in Q_4(F_p)` (uses disjoint `B7_a` or `B7_b`).
    pub fn point_div(&self, pt: ProjPt, ops: &mut OpCount) -> QuarticDiv3 {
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
            .expect("disjoint B7_b point embedding");
        self.sub(&w_p, &self.offset_b, ops)
    }

    /// Exact identity check `D == 0 in Jac(Q_4)(F_p)` (`D_E ~ D_0`):
    /// Tests existence of nonzero `t in V_1` such that `t * V_1 subset W_E` (checked against
    /// the 3 base-point-free sections `{X^2, Y^2, Z^2}` -> `6`-column linear system!).
    pub fn is_zero(&self, d: &QuarticDiv3, ops: &mut OpCount) -> bool {
        let fp = Fp::new(self.p);
        let mut w_rref: Vec<Vec<u64>> = d.eval.iter().map(|r| r.to_vec()).collect();
        let (rk, pivs) = rref_in_place(fp, &mut w_rref, KM_N_PTS, ops);
        debug_assert_eq!(rk, DIM_V1);
        let ann = subspace_annihilator(fp, &w_rref, &pivs, KM_N_PTS, ops);

        // Build constraints: for each bpf section `v` and each annihilator row `a`,
        // `sum_j t_j * <a, V_1[j] * v> = 0` (`6` unknowns!).
        let mut sys = Vec::with_capacity(3 * ann.len());
        for bpf in &self.v1_bpf3 {
            let mut prods = [[0u64; KM_N_PTS]; DIM_V1];
            for j in 0..DIM_V1 {
                for k in 0..KM_N_PTS {
                    prods[j][k] = fp.mul(self.v1_eval[j][k], bpf[k], ops);
                }
            }
            for a in &ann {
                let mut row = vec![0u64; DIM_V1];
                let mut nz = false;
                for j in 0..DIM_V1 {
                    let mut acc = 0u64;
                    for k in 0..KM_N_PTS {
                        if a[k] != 0 && prods[j][k] != 0 {
                            acc = fp.add(acc, fp.mul(a[k], prods[j][k], ops), ops);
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
        }
        let (rank, _) = rref_in_place(fp, &mut sys, DIM_V1, ops);
        rank < DIM_V1
    }

    /// Exact negation `-[D - D_0]`: pick `s = W_A[0]`, return `W_{A'} = { w in V_2 : w * W_A subset s * V_2 }`.
    pub fn neg(&self, a: &QuarticDiv3, ops: &mut OpCount) -> QuarticDiv3 {
        let fp = Fp::new(self.p);
        let s = &a.eval[0];

        // Form `T = s * V_2` (`14 x 41`) and its annihilator:
        let mut t_mat = Vec::with_capacity(DIM_V2);
        for v2_row in self.v2_eval.iter().take(DIM_V2) {
            let mut row = vec![0u64; KM_N_PTS];
            for k in 0..KM_N_PTS {
                row[k] = fp.mul(s[k], v2_row[k], ops);
            }
            t_mat.push(row);
        }
        let (rk_t, piv_t) = rref_in_place(fp, &mut t_mat, KM_N_PTS, ops);
        debug_assert_eq!(rk_t, DIM_V2);
        let ann_t = subspace_annihilator(fp, &t_mat, &piv_t, KM_N_PTS, ops);

        // Solve `w in V_2` (`14` unknowns) such that `w * a.eval[i] in T` for `i = 0..6`
        // (start with `i = 1..6`, since `a.eval[0] = s` already gives `w * s in s * V_2` trivially!):
        let mut sys = Vec::with_capacity(5 * ann_t.len());
        for (i, ai) in a.eval.iter().enumerate().take(DIM_V1).skip(1) {
            let mut prods = [[0u64; KM_N_PTS]; DIM_V2];
            for j in 0..DIM_V2 {
                for k in 0..KM_N_PTS {
                    prods[j][k] = fp.mul(self.v2_eval[j][k], ai[k], ops);
                }
            }
            for ann in &ann_t {
                let mut row = vec![0u64; DIM_V2];
                let mut nz = false;
                for j in 0..DIM_V2 {
                    let mut acc = 0u64;
                    for k in 0..KM_N_PTS {
                        if ann[k] != 0 && prods[j][k] != 0 {
                            acc = fp.add(acc, fp.mul(ann[k], prods[j][k], ops), ops);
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
            // Early exit once rank reaches DIM_V2 - DIM_V1 = 8 (exact 6-dim kernel found!):
            if i >= 2 {
                let (rk, _) = rref_in_place(fp, &mut sys, DIM_V2, ops);
                sys.truncate(rk);
                if rk == DIM_V2 - DIM_V1 {
                    break;
                }
            }
        }
        let null = right_nullspace(fp, sys, DIM_V2, ops);
        self.div_from_v2_basis(null, ops)
            .expect("neg must yield 6-dim W_{A'}")
    }

    /// Exact Khuri-Makdisi `AddFlip(A, B) = -(A + B)`:
    /// 1. `U = W_A * W_B` (`14`-dim subspace of `V_4 subset F_p^{41}`);
    /// 2. `S = { s in V_3 : s * V_1 subset U }` (`6`-dim subspace of `V_3`);
    /// 3. Pick `s_0 = S[0]`, `T = s_0 * V_2` (`14`-dim);
    /// 4. `W_C = { w in V_2 : w * S subset T }` (`6`-dim subspace of `V_2`)!
    pub fn addflip(&self, a: &QuarticDiv3, b: &QuarticDiv3, ops: &mut OpCount) -> QuarticDiv3 {
        let fp = Fp::new(self.p);

        // Step 1: U = span { a[i] * b[j] } (rank 14):
        let mut u_mat = Vec::with_capacity(DIM_V1 * DIM_V1);
        for ai in a.eval.iter().take(DIM_V1) {
            for bj in b.eval.iter().take(DIM_V1) {
                let mut row = vec![0u64; KM_N_PTS];
                for k in 0..KM_N_PTS {
                    row[k] = fp.mul(ai[k], bj[k], ops);
                }
                u_mat.push(row);
            }
        }
        let (rk_u, piv_u) = rref_in_place(fp, &mut u_mat, KM_N_PTS, ops);
        debug_assert_eq!(rk_u, DIM_V2); // 14!
        let ann_u = subspace_annihilator(fp, &u_mat, &piv_u, KM_N_PTS, ops);

        // Step 2: S = { s in V_3 : s * bpf in U } (`22` unknowns -> exact `6`-dim kernel!):
        let mut s_sys = Vec::with_capacity(3 * ann_u.len());
        for (bi, bpf) in self.v1_bpf3.iter().enumerate() {
            let mut prods = [[0u64; KM_N_PTS]; DIM_V3];
            for j in 0..DIM_V3 {
                for k in 0..KM_N_PTS {
                    prods[j][k] = fp.mul(self.v3_eval[j][k], bpf[k], ops);
                }
            }
            for ann in &ann_u {
                let mut row = vec![0u64; DIM_V3];
                let mut nz = false;
                for j in 0..DIM_V3 {
                    let mut acc = 0u64;
                    for k in 0..KM_N_PTS {
                        if ann[k] != 0 && prods[j][k] != 0 {
                            acc = fp.add(acc, fp.mul(ann[k], prods[j][k], ops), ops);
                        }
                    }
                    row[j] = acc;
                    if acc != 0 {
                        nz = true;
                    }
                }
                if nz {
                    s_sys.push(row);
                }
            }
            if bi >= 1 {
                let (rk, _) = rref_in_place(fp, &mut s_sys, DIM_V3, ops);
                s_sys.truncate(rk);
                if rk == DIM_V3 - DIM_V1 {
                    break;
                }
            }
        }
        let s_coords = right_nullspace(fp, s_sys, DIM_V3, ops);
        debug_assert_eq!(s_coords.len(), DIM_V1);

        // Evaluate the 6 basis vectors of S at KM_N_PTS:
        let mut s_eval = [[0u64; KM_N_PTS]; DIM_V1];
        for i in 0..DIM_V1 {
            for j in 0..DIM_V3 {
                let c = s_coords[i][j];
                if c != 0 {
                    for k in 0..KM_N_PTS {
                        if self.v3_eval[j][k] != 0 {
                            s_eval[i][k] =
                                fp.add(s_eval[i][k], fp.mul(c, self.v3_eval[j][k], ops), ops);
                        }
                    }
                }
            }
        }

        // Step 3: T = s_0 * V_2 (`14 x 41`) and its annihilator:
        let s0 = &s_eval[0];
        let mut t_mat = Vec::with_capacity(DIM_V2);
        for v2_row in self.v2_eval.iter().take(DIM_V2) {
            let mut row = vec![0u64; KM_N_PTS];
            for k in 0..KM_N_PTS {
                row[k] = fp.mul(s0[k], v2_row[k], ops);
            }
            t_mat.push(row);
        }
        let (rk_t, piv_t) = rref_in_place(fp, &mut t_mat, KM_N_PTS, ops);
        debug_assert_eq!(rk_t, DIM_V2);
        let ann_t = subspace_annihilator(fp, &t_mat, &piv_t, KM_N_PTS, ops);

        // Step 4: W_C = { w in V_2 : w * S[i] in T for i = 1..6 } (`14` unknowns -> `6`-dim kernel!):
        let mut c_sys = Vec::with_capacity(5 * ann_t.len());
        for (i, si) in s_eval.iter().enumerate().take(DIM_V1).skip(1) {
            let mut prods = [[0u64; KM_N_PTS]; DIM_V2];
            for j in 0..DIM_V2 {
                for k in 0..KM_N_PTS {
                    prods[j][k] = fp.mul(self.v2_eval[j][k], si[k], ops);
                }
            }
            for ann in &ann_t {
                let mut row = vec![0u64; DIM_V2];
                let mut nz = false;
                for j in 0..DIM_V2 {
                    let mut acc = 0u64;
                    for k in 0..KM_N_PTS {
                        if ann[k] != 0 && prods[j][k] != 0 {
                            acc = fp.add(acc, fp.mul(ann[k], prods[j][k], ops), ops);
                        }
                    }
                    row[j] = acc;
                    if acc != 0 {
                        nz = true;
                    }
                }
                if nz {
                    c_sys.push(row);
                }
            }
            if i >= 2 {
                let (rk, _) = rref_in_place(fp, &mut c_sys, DIM_V2, ops);
                c_sys.truncate(rk);
                if rk == DIM_V2 - DIM_V1 {
                    break;
                }
            }
        }
        let w_c_null = right_nullspace(fp, c_sys, DIM_V2, ops);
        self.div_from_v2_basis(w_c_null, ops)
            .expect("addflip must yield 6-dim W_C")
    }

    pub fn add(&self, a: &QuarticDiv3, b: &QuarticDiv3, ops: &mut OpCount) -> QuarticDiv3 {
        let af = self.addflip(a, b, ops);
        self.neg(&af, ops)
    }

    pub fn sub(&self, a: &QuarticDiv3, b: &QuarticDiv3, ops: &mut OpCount) -> QuarticDiv3 {
        let nb = self.neg(b, ops);
        self.add(a, &nb, ops)
    }

    pub fn equal(&self, a: &QuarticDiv3, b: &QuarticDiv3, ops: &mut OpCount) -> bool {
        let diff = self.sub(a, b, ops);
        self.is_zero(&diff, ops)
    }

    pub fn scalar_mul(&self, base: &QuarticDiv3, mut k: u128, ops: &mut OpCount) -> QuarticDiv3 {
        let mut acc = self.zero_div.clone();
        let mut cur = base.clone();
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(&acc, &cur, ops);
            }
            k >>= 1;
            if k > 0 {
                cur = self.add(&cur, &cur, ops);
            }
        }
        acc
    }

    /// Generate a random divisor on `Jac(Q_4)(F_p)` by summing 3 random point divisors `[P_i - P_base]`.
    pub fn random_divisor(
        &self,
        pts: &[ProjPt],
        rng: &mut Rng64,
        ops: &mut OpCount,
    ) -> QuarticDiv3 {
        let mut acc = self.zero_div.clone();
        for _ in 0..3 {
            let p_pt = pts[rng.gen_range_u64(pts.len() as u64) as usize];
            let dp = self.point_div(p_pt, ops);
            acc = self.add(&acc, &dp, ops);
        }
        acc
    }

    /// Validate that a `QuarticDiv3` has exact rank 6 in `V_2` and matches its evaluation vectors.
    pub fn is_valid_divisor(&self, d: &QuarticDiv3, ops: &mut OpCount) -> bool {
        let fp = Fp::new(self.p);
        let mut chk: Vec<Vec<u64>> = d.v2_coords.iter().map(|r| r.to_vec()).collect();
        let (rk, _) = rref_in_place(fp, &mut chk, DIM_V2, ops);
        if rk != DIM_V1 {
            return false;
        }
        for i in 0..DIM_V1 {
            for k in 0..KM_N_PTS {
                let mut acc = 0u64;
                for j in 0..DIM_V2 {
                    if d.v2_coords[i][j] != 0 && self.v2_eval[j][k] != 0 {
                        acc = fp.add(acc, fp.mul(d.v2_coords[i][j], self.v2_eval[j][k], ops), ops);
                    }
                }
                if acc != d.eval[i][k] {
                    return false;
                }
            }
        }
        true
    }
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

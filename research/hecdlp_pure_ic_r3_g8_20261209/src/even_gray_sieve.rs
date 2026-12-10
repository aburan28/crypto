//! Lead R3-L2: Fused Split-Even (`Y^2 = F_{18}(X)`) Degree-`<= 8` Gray-Code Padé Norm Sieve.
//!
//! Fuses Round-2 `R2-L1` (degree-`<= 8 = g` split-even Padé infinity cancellation on
//! `Y^2 = F_{18}(X)` with regulator column `D_inf = [P_0] - [infty_odd]`) with Round-2
//! `R2-L3` (binary reflected Gray-code rank-1 stepping):
//!
//! - Fix 8 distinct affine even-model factor-base points `X_{i_0}, ..., X_{i_7}` (`deg U_8 = 8`).
//! - Unlike the odd model (where `V_{-sigma} = -V_sigma` gives the same norm, limiting
//!   Gray steps to `2^7 = 128`), the infinity series `Y_inf(X) = X^9 + c_8 X^8 + ... + c_0`
//!   breaks global negation symmetry: `A_sigma(X) = Y_inf(X) + (V_sigma(X) - (Y_inf mod U_8))`
//!   yields **all `2^8 = 256` distinct degree-`<= 8` residual norms**
//!   `R_sigma(X) = (Delta_inf(X) + 2 Y_inf(X) r_sigma(X) + r_sigma(X)^2) / U_8(X)`!
//! - Flipping 1 Gray bit `r in 0..8` updates ALL non-base FB evaluations `A_sigma(X_k)` in
//!   **`0 fmul`, `0 finv`, `1 fadd`** via precomputed `delta[r][k] = 2 Y_{i_r} L_r(X_k)`
//!   (amortizing setup over `256` steps to `< 0.25..0.5 fmul` per FB update!).
//! - Smoothness screening counts exact linear FB hits (`A_sigma(X_k) == +/- Y_k`) directly
//!   in `0 fmul` with zero bucket array; polynomial norms are computed lazily ONLY when
//!   `hits >= min_hits`, followed by the Exact Zero-Root Parity & Degree Cutoff on `deg <= 8`!

use crate::bigint::Prng;
use crate::curve::{Curve8, GENUS};
use crate::field::Poly;
use crate::pade_even::EvenModel8;
use crate::splitting::{extract_irreducible_quads, FactorBase1, SplitDecomposition, SplitMode};

/// Amortized performance receipt for the Fused Split-Even Degree-`<= 8` Gray-Code Sieve.
#[derive(Clone, Copy, Debug, Default)]
pub struct EvenGraySieveStats {
    pub tuples_processed: u64,
    pub gray_steps: u64,
    pub fb_updates: u64,
    pub hot_steps_tested: u64,
    pub relations_emitted: u64,
    pub max_residual_deg_seen: usize,
    pub setup_fmul: u64,
    pub step_fmul: u64,
    pub step_fadd: u64,
}

/// Workspace for the Fused Split-Even (`Y^2 = F_{18}(X)`) Degree-`<= 8` Gray-Code Norm Sieve.
pub struct EvenGrayCodeSieve {
    pub p: u64,
    pub a_vals: Vec<u64>,
    pub stats: EvenGraySieveStats,
}

impl EvenGrayCodeSieve {
    pub fn new(p: u64, fb_len: usize) -> Self {
        Self {
            p,
            a_vals: vec![0u64; fb_len],
            stats: EvenGraySieveStats::default(),
        }
    }

    /// Sweep all `2^8 = 256` sign patterns of an 8-point affine even-model tuple `base_idxs`
    /// in binary reflected Gray code order, emitting exact `0LP`/`Quad-1LP`/`Quad-2LP`
    /// (or `FullB2` at tiny `|FB| <= 14`) relations on `Jac(C_8)` with regulator column `D_inf`!
    #[allow(clippy::too_many_arguments)]
    pub fn sweep_even_tuple(
        &mut self,
        curve: &Curve8,
        fb: &FactorBase1,
        even: &EvenModel8,
        base_idxs: &[usize; GENUS],
        min_hits: u16,
        max_out: usize,
        rng: &mut Prng,
        out: &mut Vec<SplitDecomposition>,
    ) {
        let k = &curve.k;
        let m = fb.len();
        if m <= GENUS + 1 || out.len() >= max_out {
            return;
        }
        let ops_setup_start = k.ops();
        self.stats.tuples_processed += 1;

        let mut is_base = vec![false; m];
        is_base[even.p0_fb_idx] = true;
        let mut bx = [0u64; GENUS];
        let mut by = [0u64; GENUS];
        for r in 0..GENUS {
            let idx = base_idxs[r];
            let Some((xe, ye)) = even.fb_even_xy[idx] else {
                return;
            };
            is_base[idx] = true;
            bx[r] = xe;
            by[r] = ye;
        }

        // Build U_8(X) = prod_{r=0}^7 (X - bx[r]) and Lagrange basis L_r(X)
        let mut u = Poly::ONE;
        for &x in &bx {
            let lin = Poly::from_slice(&[k.neg(x), 1]);
            u = k.poly_mul(&u, &lin);
        }
        let du = k.poly_deriv(&u);
        let mut du_vals = [0u64; GENUS];
        for r in 0..GENUS {
            du_vals[r] = k.poly_eval(&du, bx[r]);
            if du_vals[r] == 0 {
                return;
            }
        }
        let w = k.batch_inv(&du_vals);

        let mut two_y_lag = [Poly::ZERO; GENUS];
        let mut v0 = Poly::ZERO;
        for r in 0..GENUS {
            let lin = Poly::from_slice(&[k.neg(bx[r]), 1]);
            let (basis, _) = k.poly_div_rem(&u, &lin);
            let y_w = k.mul(by[r], w[r]);
            let lr_y = k.poly_scale(&basis, y_w);
            v0 = k.poly_add(&v0, &lr_y);
            two_y_lag[r] = k.poly_add(&lr_y, &lr_y);
        }

        // r_cur(X) = V_sigma(X) - (Y_inf(X) mod U_8(X)) (`deg <= 7`)
        let y_inf_mod = k.poly_rem(&even.y_inf, &u);
        let mut r_cur = k.poly_sub(&v0, &y_inf_mod);

        // Non-base affine even-model FB points and Weierstrass points (including X = 0)
        let mut non_base: Vec<(usize, u64, u64, u64)> = Vec::with_capacity(m);
        for fb_i in 0..m {
            if !is_base[fb_i] {
                if let Some((xe, ye)) = even.fb_even_xy[fb_i] {
                    non_base.push((fb_i, xe, ye, k.neg(ye)));
                }
            }
        }
        let nb_len = non_base.len();
        if nb_len == 0 {
            return;
        }
        let even_weier_xs: Vec<u64> = (0..self.p)
            .filter(|&x| even.is_even_weierstrass[x as usize])
            .collect();
        let max_quad_deg = if m <= 14 { 8usize } else { 4usize };

        // Precompute U_8(X_k), initial A_0(X_k) = Y_inf(X_k) + r_0(X_k), and rank-1 step
        // vectors delta[r][pos] = 2 * by[r] * w[r] * U_8(X_k) / (X_k - bx[r]) via 1 batch inv!
        let mut u_at_nb = Vec::with_capacity(nb_len);
        let mut denom_all = Vec::with_capacity(GENUS * nb_len);
        for (pos, &(_, xk, _, _)) in non_base.iter().enumerate() {
            let ux = k.poly_eval(&u, xk);
            u_at_nb.push(ux);
            let y_inf_x = k.poly_eval(&even.y_inf, xk);
            let r0_x = k.poly_eval(&r_cur, xk);
            self.a_vals[pos] = k.add(y_inf_x, r0_x);
        }
        for &bx_r in &bx {
            for &(_, xk, _, _) in &non_base {
                denom_all.push(k.sub(xk, bx_r));
            }
        }
        let inv_diffs = k.batch_inv(&denom_all);

        let mut delta = vec![vec![0u64; nb_len]; GENUS];
        for r in 0..GENUS {
            let two_yw = k.add(k.mul(by[r], w[r]), k.mul(by[r], w[r]));
            let offset = r * nb_len;
            for pos in 0..nb_len {
                let prod = k.mul(two_yw, u_at_nb[pos]);
                delta[r][pos] = k.mul(prod, inv_diffs[offset + pos]);
            }
        }

        let ops_setup_end = k.ops();
        self.stats.setup_fmul += ops_setup_end.delta_since(ops_setup_start).fmul;

        // Walk ALL 2^8 = 256 sign patterns in binary reflected Gray code order!
        let mut signs = [1i8; GENUS];
        let mut prev_gray = 0u32;

        for step in 0u32..(1u32 << GENUS) {
            if out.len() >= max_out {
                break;
            }
            let gray = step ^ (step >> 1);
            if step > 0 {
                let ops_step_start = k.ops();
                let r = (prev_gray ^ gray).trailing_zeros() as usize; // 0..8
                let flipping_pos_to_neg = signs[r] > 0;
                signs[r] = -signs[r];

                // Rank-1 update of r_cur (O(g) fadd) and ALL nb_len evaluations A_sigma(X_k)
                // in ZERO fmul, ZERO finv, and ONLY 1 fadd per FB point!
                let d_row = &delta[r];
                if flipping_pos_to_neg {
                    r_cur = k.poly_sub(&r_cur, &two_y_lag[r]);
                    for (pos, &d) in d_row.iter().enumerate() {
                        self.a_vals[pos] = k.sub(self.a_vals[pos], d);
                    }
                } else {
                    r_cur = k.poly_add(&r_cur, &two_y_lag[r]);
                    for (pos, &d) in d_row.iter().enumerate() {
                        self.a_vals[pos] = k.add(self.a_vals[pos], d);
                    }
                }
                let step_delta = k.ops().delta_since(ops_step_start);
                self.stats.step_fmul += step_delta.fmul;
                self.stats.step_fadd += step_delta.fadd;
                self.stats.fb_updates += nb_len as u64;
                prev_gray = gray;
            }
            self.stats.gray_steps += 1;

            if r_cur.is_zero() {
                continue;
            }

            // Zero-fmul linear FB root count directly on A_sigma(X_k) == +/- Y_k!
            let mut hits = 0u16;
            for (pos, &(_, _, yk, neg_yk)) in non_base.iter().enumerate() {
                let av = self.a_vals[pos];
                if av == yk || av == neg_yk {
                    hits += 1;
                }
            }
            if hits < min_hits {
                continue;
            }

            self.stats.hot_steps_tested += 1;

            // Lazily form exact degree-<= 8 Padé k=0 norm:
            // N(X) = Delta_inf(X) + 2 Y_inf(X) r_cur(X) + r_cur(X)^2 (deg <= 16)
            let y_r = k.poly_mul(&even.y_inf, &r_cur);
            let two_y_r = k.poly_add(&y_r, &y_r);
            let r2 = k.poly_sqr(&r_cur);
            let norm = k.poly_add(&k.poly_add(&even.delta_inf, &two_y_r), &r2);
            let (resid_raw, rem_zero) = k.poly_div_rem(&norm, &u);
            debug_assert!(
                rem_zero.is_zero(),
                "U_8 must divide split-even Padé norm exactly"
            );
            if resid_raw.is_zero() {
                continue;
            }
            let resid_u = k.poly_make_monic(&resid_raw);
            let deg_res = resid_u.deg();
            if deg_res > GENUS {
                continue;
            }
            if deg_res > self.stats.max_residual_deg_seen {
                self.stats.max_residual_deg_seen = deg_res;
            }

            // Fast zero-root cofactor extraction: EVERY F_p-root of resid_u(X) must be a
            // non-base FB point with A_sigma(X_k) == +/- Y_k, a base point bx[r], or an
            // even-model Weierstrass point (including X = 0)!
            let mut rem_poly = resid_u;
            let mut hit_xs: Vec<u64> = Vec::with_capacity(GENUS);
            for (pos, &(_, xk, yk, neg_yk)) in non_base.iter().enumerate() {
                let av = self.a_vals[pos];
                if av == yk || av == neg_yk {
                    let lin = Poly::from_slice(&[k.neg(xk), 1]);
                    while k.poly_eval(&rem_poly, xk) == 0 {
                        let (q, r_chk) = k.poly_div_rem(&rem_poly, &lin);
                        if !r_chk.is_zero() {
                            break;
                        }
                        hit_xs.push(xk);
                        rem_poly = q;
                    }
                }
            }
            for &x in &bx {
                if rem_poly.n <= 1 {
                    break;
                }
                if k.poly_eval(&rem_poly, x) == 0 {
                    let lin = Poly::from_slice(&[k.neg(x), 1]);
                    while k.poly_eval(&rem_poly, x) == 0 {
                        let (q, r_chk) = k.poly_div_rem(&rem_poly, &lin);
                        if !r_chk.is_zero() {
                            break;
                        }
                        hit_xs.push(x);
                        rem_poly = q;
                    }
                }
            }
            for &x in &even_weier_xs {
                if rem_poly.n <= 1 {
                    break;
                }
                if k.poly_eval(&rem_poly, x) == 0 {
                    let lin = Poly::from_slice(&[k.neg(x), 1]);
                    while k.poly_eval(&rem_poly, x) == 0 {
                        let (q, r_chk) = k.poly_div_rem(&rem_poly, &lin);
                        if !r_chk.is_zero() {
                            break;
                        }
                        rem_poly = q;
                    }
                }
            }

            // Exact Zero-Root Parity & Degree Cutoff (zero poly_pow_mod on rejected steps!)
            let deg_rem = rem_poly.deg();
            if !deg_rem.is_multiple_of(2) || deg_rem > max_quad_deg {
                continue;
            }

            let a_poly = k.poly_add(&even.y_inf, &r_cur);
            let mut decomp = SplitDecomposition::default();
            let mut valid = true;
            for &x in &hit_xs {
                let y_e = k.poly_eval(&a_poly, x);
                match even.resolve_even_point(x, y_e) {
                    Ok(Some((idx, sgn))) => decomp.accumulate_deg1(idx, i32::from(sgn)),
                    Ok(None) => {}
                    Err(_) => {
                        valid = false;
                        break;
                    }
                }
            }
            if !valid {
                continue;
            }

            if deg_rem == 2 {
                // Automatically irreducible quadratic (zero F_p-roots!) — 0 poly_pow_mod!
                let vq = k.poly_rem(&a_poly, &rem_poly);
                match even.pullback_quad(curve, &rem_poly, &vq) {
                    Ok(Some((qp, sgn))) => decomp.accumulate_quad(qp, i32::from(sgn)),
                    Ok(None) => {}
                    Err(_) => continue,
                }
            } else if deg_rem >= 4 {
                let d_rem = k.poly_deriv(&rem_poly);
                let sqf = k.poly_gcd(&rem_poly, &d_rem);
                if sqf.n > 1 {
                    // Rare repeated irreducible quadratic factor
                    let mode = if m <= 14 {
                        SplitMode::FullB2
                    } else {
                        SplitMode::Quad2Lp
                    };
                    let res_tmp = crate::pade_even::PadeResidual {
                        deg_b: 0,
                        b_poly: Poly::ONE,
                        r_poly: r_cur,
                        resid_u: rem_poly,
                        resid_v: k.poly_rem(&a_poly, &rem_poly),
                        reg_coeff: 0,
                    };
                    let Some(tail) = even.split_even_residual(curve, &res_tmp, mode, rng) else {
                        continue;
                    };
                    decomp.add_scaled(&tail, 1);
                } else {
                    let h1 = k.poly_pow_mod(Poly::X, k.p, &rem_poly);
                    let h2 = k.poly_compose_mod(&h1, &h1, &rem_poly);
                    if h2 != Poly::X {
                        continue;
                    }
                    let mut quads = Vec::new();
                    extract_irreducible_quads(k, &rem_poly, rng, &mut quads);
                    if quads.len() * 2 != deg_rem {
                        continue;
                    }
                    for q in quads {
                        let vq = k.poly_rem(&a_poly, &q);
                        match even.pullback_quad(curve, &q, &vq) {
                            Ok(Some((qp, sgn))) => decomp.accumulate_quad(qp, i32::from(sgn)),
                            Ok(None) => {}
                            Err(_) => {
                                valid = false;
                                break;
                            }
                        }
                    }
                    if !valid {
                        continue;
                    }
                }
            }

            // Exact principal-divisor identity on Jac(C_8):
            // sum_{r=0}^7 signs[r] * P_{base_idxs[r]} + psi^{-1}(R_sigma, A_sigma)
            //   + (18 - 8 - deg_res) * D_inf == 0!
            for r in 0..GENUS {
                decomp.accumulate_deg1(base_idxs[r], i32::from(signs[r]));
            }
            let reg_coeff = 18i32 - (GENUS + deg_res) as i32;
            decomp.accumulate_deg1(even.p0_fb_idx, reg_coeff * i32::from(even.p0_sign));
            decomp.canonicalize();
            if !decomp.deg1_terms.is_empty() || !decomp.quad_terms.is_empty() {
                out.push(decomp);
                self.stats.relations_emitted += 1;
            }
        }
    }
}

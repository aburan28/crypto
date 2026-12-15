//! Lead R2-L3 (Part A): Rank-1 Gray-Code Sliding-Window Sieve Amortization
//! (`< 1 fmul` amortized per FB element per pencil sweep!) + Pure Algebraic
//! Pole-Cancellation, Padé-Degree-8, and Collision-Pencil Target Descent.
//!
//! For any 8 distinct factor-base points `x_{i_0}, ..., x_{i_7}`, the monic
//! Mumford polynomial `U_8(x) = prod_{r=0}^7 (x - x_{i_r})` is invariant across
//! all `2^7 = 128` sign combinations `sigma = (+1, sigma_1, ..., sigma_7)`.
//! Walking `sigma` in binary reflected Gray code flips 1 bit `r` per step,
//! updating `v(x)` by a rank-1 Lagrange shift `+/- 2 y_{i_r} L_r(x)` and
//! updating ALL `2|FB|` pencil slopes `t_k^{+/-}` in `0 fmul`, `0 finv`,
//! `2 fadd` via precomputed `delta_{r,k} = 2 y_{i_r} w_r / (x_k - x_{i_r})`.

use crate::bigint::Prng;
use crate::curve::{Curve8, Div8, GENUS};
use crate::field::Poly;
use crate::pade_even::EvenModel8;
use crate::splitting::{
    canonicalize_quad_place, collision_pencil_split_target, extract_irreducible_quads,
    split_poly_with_v, FactorBase1, OddPencilSieve, QuadPlace, SplitDecomposition, SplitMode,
};

/// Amortized performance receipt for the Gray-code rank-1 sieve.
#[derive(Clone, Copy, Debug, Default)]
pub struct GraySieveStats {
    pub tuples_processed: u64,
    pub gray_sweeps: u64,
    pub fb_updates: u64,
    pub hot_buckets_tested: u64,
    pub relations_emitted: u64,
    pub setup_fmul: u64,
    pub step_fmul: u64,
    pub step_fadd: u64,
}

/// Workspace for the Rank-1 Gray-Code Sliding-Window Sieve on `C_8`.
pub struct GrayCodeSieve {
    pub p: u64,
    pub counts: Vec<u16>,
    pub slope_pos: Vec<u64>,
    pub slope_neg: Vec<u64>,
    pub touched: Vec<usize>,
    pub stats: GraySieveStats,
}

impl GrayCodeSieve {
    pub fn new(p: u64, fb_len: usize) -> Self {
        Self {
            p,
            counts: vec![0u16; p as usize],
            slope_pos: vec![0u64; fb_len],
            slope_neg: vec![0u64; fb_len],
            touched: Vec::with_capacity(2 * fb_len + 8),
            stats: GraySieveStats::default(),
        }
    }

    /// Sweep all `2^7 = 128` sign combinations (up to global negation) of an 8-point
    /// factor-base tuple `base_idxs` in binary reflected Gray code order, emitting
    /// exact `0LP`/`Quad-1LP`/`Quad-2LP` relations `sum sigma_r P_{i_r} + D_{R_t} == 0`.
    #[allow(clippy::too_many_arguments)]
    pub fn sweep_odd_tuple(
        &mut self,
        curve: &Curve8,
        fb: &FactorBase1,
        base_idxs: &[usize; GENUS],
        min_hits: u16,
        max_out: usize,
        rng: &mut Prng,
        out: &mut Vec<SplitDecomposition>,
    ) {
        let k = &curve.k;
        let m = fb.len();
        if m <= GENUS || out.len() >= max_out {
            return;
        }
        let ops_setup_start = k.ops();
        self.stats.tuples_processed += 1;

        let mut is_base = vec![false; m];
        let mut bx = [0u64; GENUS];
        let mut by = [0u64; GENUS];
        for r in 0..GENUS {
            let idx = base_idxs[r];
            is_base[idx] = true;
            bx[r] = fb.places[idx].x;
            by[r] = fb.places[idx].y_canon;
        }

        // Build U_8(x) = prod_{r=0}^7 (x - bx[r]) and Lagrange basis L_r(x)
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
        let mut v_cur = Poly::ZERO;
        for r in 0..GENUS {
            let lin = Poly::from_slice(&[k.neg(bx[r]), 1]);
            let (basis, _) = k.poly_div_rem(&u, &lin);
            let y_w = k.mul(by[r], w[r]);
            let lr_y = k.poly_scale(&basis, y_w);
            v_cur = k.poly_add(&v_cur, &lr_y);
            two_y_lag[r] = k.poly_add(&lr_y, &lr_y);
        }

        // Non-base FB indices and rational Weierstrass x-coordinates
        let non_base: Vec<usize> = (0..m).filter(|&i| !is_base[i]).collect();
        let nb_len = non_base.len();
        if nb_len == 0 {
            return;
        }
        let weier_xs: Vec<u64> = (0..self.p)
            .filter(|&x| fb.is_weierstrass_x[x as usize])
            .collect();
        let max_quad_deg = if m <= 14 { 8usize } else { 4usize };

        // One fused Montgomery batch inversion for:
        // - U_8(x_k) for all k in non_base (`nb_len` entries)
        // - (x_k - bx[r]) for r in 1..GENUS and k in non_base (`7 * nb_len` entries)
        let total_invs = nb_len + (GENUS - 1) * nb_len;
        let mut denom_all = Vec::with_capacity(total_invs);
        let mut v0_vals = Vec::with_capacity(nb_len);
        for &fb_i in &non_base {
            let xk = fb.places[fb_i].x;
            denom_all.push(k.poly_eval(&u, xk));
            v0_vals.push(k.poly_eval(&v_cur, xk));
        }
        for &bx_r in bx.iter().skip(1) {
            for &fb_i in &non_base {
                denom_all.push(k.sub(fb.places[fb_i].x, bx_r));
            }
        }
        let inv_all = k.batch_inv(&denom_all);

        // Initial slopes t_k^{+/-} for sigma = (+1, ..., +1)
        for (pos, &fb_i) in non_base.iter().enumerate() {
            let inv_u = inv_all[pos];
            let yc = fb.places[fb_i].y_canon;
            let v0 = v0_vals[pos];
            self.slope_pos[fb_i] = k.mul(k.sub(yc, v0), inv_u);
            self.slope_neg[fb_i] = k.mul(k.sub(k.neg(yc), v0), inv_u);
        }

        // Precompute rank-1 step vectors delta[r-1][pos] = (2 * by[r] * w[r]) / (x_k - bx[r])
        let mut delta = vec![vec![0u64; nb_len]; GENUS - 1];
        for r in 1..GENUS {
            let two_yw = k.add(k.mul(by[r], w[r]), k.mul(by[r], w[r]));
            let offset = nb_len + (r - 1) * nb_len;
            for pos in 0..nb_len {
                delta[r - 1][pos] = k.mul(two_yw, inv_all[offset + pos]);
            }
        }

        let ops_setup_end = k.ops();
        self.stats.setup_fmul += ops_setup_end.delta_since(ops_setup_start).fmul;

        // Walk 2^7 = 128 sign patterns in binary reflected Gray code order
        let mut signs = [1i8; GENUS];
        let mut prev_gray = 0u32;

        for step in 0u32..(1u32 << (GENUS - 1)) {
            if out.len() >= max_out {
                break;
            }
            let gray = step ^ (step >> 1);
            if step > 0 {
                let ops_step_start = k.ops();
                let bit = (prev_gray ^ gray).trailing_zeros() as usize; // 0..7
                let r = bit + 1;
                let flipping_pos_to_neg = signs[r] > 0;
                signs[r] = -signs[r];

                // Rank-1 update of v_cur (O(g) additions) and ALL 2*nb_len slopes (0 fmul, 2 fadd)!
                if flipping_pos_to_neg {
                    v_cur = k.poly_sub(&v_cur, &two_y_lag[r]);
                    let d_row = &delta[bit];
                    for (pos, &fb_i) in non_base.iter().enumerate() {
                        let d = d_row[pos];
                        self.slope_pos[fb_i] = k.add(self.slope_pos[fb_i], d);
                        self.slope_neg[fb_i] = k.add(self.slope_neg[fb_i], d);
                    }
                } else {
                    v_cur = k.poly_add(&v_cur, &two_y_lag[r]);
                    let d_row = &delta[bit];
                    for (pos, &fb_i) in non_base.iter().enumerate() {
                        let d = d_row[pos];
                        self.slope_pos[fb_i] = k.sub(self.slope_pos[fb_i], d);
                        self.slope_neg[fb_i] = k.sub(self.slope_neg[fb_i], d);
                    }
                }
                let step_delta = k.ops().delta_since(ops_step_start);
                self.stats.step_fmul += step_delta.fmul;
                self.stats.step_fadd += step_delta.fadd;
                self.stats.fb_updates += nb_len as u64;
                prev_gray = gray;
            }
            self.stats.gray_sweeps += 1;

            // Bucket count across non-base FB slopes
            self.touched.clear();
            for &fb_i in &non_base {
                let tp = self.slope_pos[fb_i] as usize;
                if self.counts[tp] == 0 {
                    self.touched.push(tp);
                }
                self.counts[tp] += 1;
                let tn = self.slope_neg[fb_i] as usize;
                if self.counts[tn] == 0 {
                    self.touched.push(tn);
                }
                self.counts[tn] += 1;
            }

            let mut hot: Vec<u64> = Vec::new();
            for &b in &self.touched {
                if self.counts[b] >= min_hits {
                    hot.push(b as u64);
                }
                self.counts[b] = 0;
            }
            if nb_len <= 2 {
                // Only at extreme |FB| == 10 (nb_len == 2, C(10,8)=45 tuples) probe 3 deterministic slopes
                for extra in 0..3u64 {
                    let t_cand = (u64::from(step) * 3 + extra) % self.p;
                    if !hot.contains(&t_cand) {
                        hot.push(t_cand);
                    }
                }
            }
            if hot.is_empty() {
                continue;
            }

            // Lazily compute R_0(x) = (f_{17}(x) - v_cur(x)^2) / U_8(x) ONLY when hot buckets exist!
            let v2 = k.poly_sqr(&v_cur);
            let diff = k.poly_sub(&curve.f, &v2);
            let (r0, rem) = k.poly_div_rem(&diff, &u);
            debug_assert!(rem.is_zero(), "U_8 must divide f - v_cur^2 in Gray sieve");

            for t in hot {
                if out.len() >= max_out {
                    break;
                }
                self.stats.hot_buckets_tested += 1;
                let two_t = k.add(t, t);
                let t2 = k.sqr(t);
                let rt = k.poly_sub(
                    &k.poly_sub(&r0, &k.poly_scale(&v_cur, two_t)),
                    &k.poly_scale(&u, t2),
                );
                // Fast zero-root cofactor extraction: EVERY F_p-root of R_t(x) must be a
                // non-base FB point in bucket `t`, a base point `bx[r]`, or a Weierstrass x.
                let mut rem_poly = k.poly_make_monic(&rt);
                let mut hit_xs: Vec<u64> = Vec::with_capacity(9);
                for &fb_i in &non_base {
                    if self.slope_pos[fb_i] == t || self.slope_neg[fb_i] == t {
                        let x = fb.places[fb_i].x;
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
                for &x in &weier_xs {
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

                // Exact Zero-Root Parity & Degree Cutoff: `rem_poly` is proven to have ZERO
                // F_p-rational roots, so odd degree or degree > max_quad_deg rejects in 0 FPM!
                let deg_rem = rem_poly.deg();
                if !deg_rem.is_multiple_of(2) || deg_rem > max_quad_deg {
                    continue;
                }

                let vt = k.poly_add(&v_cur, &k.poly_scale(&u, t));
                let mut decomp = SplitDecomposition::default();
                let mut valid = true;
                for &x in &hit_xs {
                    let y = k.poly_eval(&vt, x);
                    match fb.resolve_point(x, y) {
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
                    let vq = k.poly_rem(&vt, &rem_poly);
                    match canonicalize_quad_place(
                        k,
                        rem_poly.coeff(0),
                        rem_poly.coeff(1),
                        vq.coeff(0),
                        vq.coeff(1),
                    ) {
                        Ok(Some((qp, sgn))) => decomp.accumulate_quad(qp, i32::from(sgn)),
                        Ok(None) => {}
                        Err(_) => continue,
                    }
                } else if deg_rem >= 4 {
                    // Check squarefree first; if squarefree, test x^{p^2} == x mod rem_poly directly
                    // (no gcd(x^p - x, rem_poly) needed since rem_poly has zero linear roots!).
                    let d_rem = k.poly_deriv(&rem_poly);
                    let sqf = k.poly_gcd(&rem_poly, &d_rem);
                    if sqf.n > 1 {
                        let mode = if m <= 14 {
                            SplitMode::FullB2
                        } else {
                            SplitMode::Quad2Lp
                        };
                        let Some(tail) = split_poly_with_v(k, fb, &rem_poly, &vt, mode, rng) else {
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
                            let vq = k.poly_rem(&vt, &q);
                            match canonicalize_quad_place(
                                k,
                                q.coeff(0),
                                q.coeff(1),
                                vq.coeff(0),
                                vq.coeff(1),
                            ) {
                                Ok(Some((qp, sgn))) => {
                                    decomp.accumulate_quad(qp, i32::from(sgn));
                                }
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

                // Exact relation: sum_{r=0}^7 signs[r] * P_{base_idxs[r]} + D_{R_t} == 0
                for r in 0..GENUS {
                    decomp.accumulate_deg1(base_idxs[r], i32::from(signs[r]));
                }
                decomp.canonicalize();
                if !decomp.deg1_terms.is_empty() || !decomp.quad_terms.is_empty() {
                    out.push(decomp);
                    self.stats.relations_emitted += 1;
                }
            }
        }
    }
}

/// Upgraded Pure Algebraic Target Descent combining:
/// 1. Split Even-Model Padé Degree-<=8 Multi-Convergent Splitting (5 independent
///    degree-<=8 trials per walk step via `EvenModel8::pade_convergents`),
/// 2. Pure Algebraic Pole-Cancellation & Collision-Pencil (`t_j == t_k`, degree <= 7)
///    target splitting on `C_8`.
pub fn pade_and_collision_split_target(
    curve: &Curve8,
    fb: &FactorBase1,
    even: &EvenModel8,
    sieve: &mut OddPencilSieve,
    d: &Div8,
    accept_quad: &impl Fn(&QuadPlace) -> bool,
    rng: &mut Prng,
) -> Option<SplitDecomposition> {
    // 1. Try collision-pencil degree-<=7 buckets first (very cheap, 1 batch inv!)
    if let Some(dec) = collision_pencil_split_target(curve, fb, sieve, d, accept_quad, rng) {
        return Some(dec);
    }
    // 2. Fallback on the same walk divisor: push to split even model and check all
    //    5 balanced Padé convergents (deg <= 8)!
    if let Some((u_e, v_e)) = even.pushforward_divisor(curve, d) {
        let convs = even.pade_convergents(curve, &u_e, &v_e);
        for res in convs {
            if let Some(mut dec) = even.split_even_residual(curve, &res, SplitMode::Quad2Lp, rng) {
                if dec.quad_terms.iter().all(|(qp, _)| accept_quad(qp)) {
                    // Remember: D_U + dec == 0 on Jac(C_8), so D_U = -dec!
                    dec.negate();
                    return Some(dec);
                }
            }
        }
    }
    None
}

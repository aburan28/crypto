//! Round-2 Lead R2-L1 & R2-L3 (Part 1):
//! - **R2-L1 (Balanced Split Even-Model Padé / Half-GCD Degree-9 Residual Norm Splitting & Sieve)**:
//!   Transforms general ordinary `C_9 : y^2 = f_{19}(x)` via a rational non-Weierstrass point
//!   `P_0 = (x_0, y_0)` (`y_0 != 0`) into monic split even-degree `Y^2 = F_{20}(X)` (`inf_+, inf_- in C(F_p)`),
//!   computes truncated square-root series `Y_inf(X)` (`deg(F_{20} - Y_inf^2) <= 9`), and uses Half-GCD
//!   Padé reconstruction `r(X) == B(X)(v(X) - Y_inf(X)) mod u(X)` (`deg B = k <= 4`, `deg r <= 8 - k`)
//!   to produce residual norms `R_Pade(X) = (B^2 F_{20} - (B Y_inf + r)^2)/u(X)` of **degree `<= 9`**
//!   (one full degree below odd-model degree-10 pencils!), tracking the regulator divisor
//!   `D_inf = [inf_+] - [inf_-] = [2][P_0 - inf_odd]` as 1 dedicated column.
//! - **R2-L3 Part 1 (Rank-1 Gray-Code Sliding-Window Sieve Amortization)**:
//!   Steps a 2-parameter linear Padé pencil `phi_{t1, t2} = phi_0 + t1 * phi_1 + t2 * phi_2` along
//!   a reflected Gray code with 1 `fadd` per FB element + Montgomery batch inversion (`<= 3 fmul`/FB element).

use std::collections::BTreeMap;

use crate::field::OpCounter;
use crate::jacobian::{Div9, HypCurve9, DEG_F, GENUS};
use crate::poly::Poly;
use crate::splitting::{split_polynomial_divisor, PrimePlace, SplitMode};
use crate::u256::Rng64;

/// Split even-degree birational model `Y^2 = F_{20}(X)` of `C_9 : y^2 = f_{19}(x)`:
/// `x = x_0 + 1 / X`, `y = y_0 * Y / X^{10}`, with `inf_+ <-> P_0 = (x_0, +y_0)` and `inf_- <-> -P_0`.
#[derive(Clone, Debug)]
pub struct SplitEvenModel9 {
    pub x0: u64,
    pub y0: u64,
    pub inv_y0: u64,
    pub inv_y0_sq: u64,
    pub f20: Poly,
    pub y_inf: Poly,
    pub f20_minus_yinf_sq: Poly,
    /// Factor-base points mapped to the even model: `(orig_fb_idx, X_i, Y_i_canon, sign_match)`.
    pub fb_even: Vec<(usize, u64, u64)>,
}

/// One harvested exact principal-divisor relation from the split even-model Padé norm or sieve:
/// `D_odd + sum_{(place, c)} c * place + reg_p0_coeff * [P_0 - inf_odd] == 0` in `Jac(C_9^{odd})(F_p)`!
/// (Here `[P_0 - inf_odd] = (1/2) D_inf` is tracked as the single regulator column.)
#[derive(Clone, Debug)]
pub struct EvenPadeRelation {
    pub pade_deg_b: usize,
    pub residual_degree: usize,
    pub odd_terms: Vec<(PrimePlace, i64)>,
    pub reg_p0_coeff: i64,
}

impl SplitEvenModel9 {
    /// Construct the split even-degree model `Y^2 = F_{20}(X)` from the first non-Weierstrass
    /// rational point `P_0 = (x_0, y_0)` of `curve` (charging all setup ops to `ops`).
    pub fn from_odd_curve(
        curve: &HypCurve9,
        fb: &[(u64, u64)],
        ops: &mut OpCounter,
    ) -> Option<Self> {
        let fp = &curve.fp;
        let p = fp.p;
        let &(x0, y0) = fb.first()?;
        if y0 == 0 {
            return None;
        }
        let inv_y0 = fp.inv(y0, ops);
        let inv_y0_sq = fp.sqr(inv_y0, ops);

        // f_shift(T) = f_{19}(x0 + T) = sum_{m=0}^{19} c_m T^m, with c_0 = y0^2, c_{19} = 1.
        let f_shift = curve.f.compose(&Poly::from_vec(vec![x0, 1], p), fp, ops);
        debug_assert_eq!(f_shift.coeff(0), fp.sqr(y0, ops));
        let mut f20_c = vec![0u64; DEG_F + 2]; // degree 20 (len 21)
        f20_c[20] = 1;
        for m in 1..=DEG_F {
            let cm = f_shift.coeff(m);
            f20_c[20 - m] = if cm == 0 {
                0
            } else {
                fp.mul(cm, inv_y0_sq, ops)
            };
        }
        let f20 = Poly::from_vec(f20_c, p);
        debug_assert_eq!(f20.deg(), 20);

        // Compute unique monic degree-10 series Y_inf(X) such that deg(F_{20} - Y_inf^2) <= 9 = g!
        let inv2 = p.div_ceil(2);
        let mut c = vec![0u64; GENUS + 2]; // c[0..=10]
        c[10] = 1;
        for m in (0..=9).rev() {
            let mut sum = 0u64;
            for j in (m + 1)..=9 {
                let k = 10 + m - j;
                if c[j] != 0 && c[k] != 0 {
                    sum = fp.add(sum, fp.mul(c[j], c[k], ops), ops);
                }
            }
            let diff = fp.sub(f20.coeff(10 + m), sum, ops);
            c[m] = fp.mul(diff, inv2, ops);
        }
        let y_inf = Poly::from_vec(c, p);
        let f20_minus_yinf_sq = f20.sub(&y_inf.sqr(fp, ops), fp, ops);
        assert!(
            f20_minus_yinf_sq.deg() <= GENUS as isize,
            "Split even-model Y_inf must satisfy deg(F_20 - Y_inf^2) <= 9, got {}",
            f20_minus_yinf_sq.deg()
        );

        // Map all remaining FB points `(x_i, y_i)` (`x_i != x0`) onto `Y^2 = F_{20}(X)` via 1 batch inversion!
        let mut diffs = Vec::with_capacity(fb.len());
        for &(x_i, _) in fb {
            diffs.push(fp.sub(x_i, x0, ops));
        }
        let inv_diffs = fp.batch_inv(&diffs, ops);
        let mut fb_even = Vec::with_capacity(fb.len().saturating_sub(1));
        for (idx, &(x_i, y_i)) in fb.iter().enumerate() {
            if x_i == x0 {
                continue;
            }
            let big_x = inv_diffs[idx];
            let x10 = fp.pow(big_x, 10, ops);
            let big_y = fp.mul(fp.mul(y_i, inv_y0, ops), x10, ops);
            debug_assert_eq!(fp.sqr(big_y, ops), f20.eval(big_x, fp, ops));
            fb_even.push((idx, big_x, big_y));
        }

        Some(Self {
            x0,
            y0,
            inv_y0,
            inv_y0_sq,
            f20,
            y_inf,
            f20_minus_yinf_sq,
            fb_even,
        })
    }

    /// Map a degree-9 reduced divisor `d_odd = [u_odd, v_odd]` (`u_odd(x0) != 0`) to `(u_ev, v_ev)` on `Y^2 = F_{20}(X)`.
    pub fn odd_to_even_div(
        &self,
        curve: &HypCurve9,
        d_odd: &Div9,
        ops: &mut OpCounter,
    ) -> Option<(Poly, Poly)> {
        let fp = &curve.fp;
        let p = fp.p;
        let deg_u = d_odd.u.deg();
        if deg_u <= 0 {
            return None;
        }
        let du = deg_u as usize;
        let u_shift = d_odd
            .u
            .compose(&Poly::from_vec(vec![self.x0, 1], p), fp, ops);
        let e0 = u_shift.coeff(0);
        if e0 == 0 {
            return None;
        }
        let inv_e0 = fp.inv(e0, ops);
        let mut u_ev_c = vec![0u64; du + 1];
        for (j, slot) in u_ev_c.iter_mut().enumerate().take(du + 1) {
            let ej = u_shift.coeff(du - j);
            *slot = if ej == 0 { 0 } else { fp.mul(ej, inv_e0, ops) };
        }
        let u_ev = Poly::from_vec(u_ev_c, p);
        debug_assert_eq!(u_ev.lead(), 1);

        // X^{-1} mod u_ev(X): since u_ev(0) = e_du / e_0 = 1 / e_0 != 0, X is invertible mod u_ev!
        let (gx, x_inv_poly, _) = Poly::x(p).xgcd(&u_ev, fp, ops);
        if gx.deg() != 0 {
            return None;
        }
        let x_of_big_x = Poly::constant(self.x0, p)
            .add(&x_inv_poly, fp, ops)
            .rem(&u_ev, fp, ops);
        let v_odd_at_x = d_odd.v.compose_mod(&x_of_big_x, &u_ev, fp, ops);
        let x10_mod = Poly::pow_x_mod(10, &u_ev, fp, ops);
        let v_ev = v_odd_at_x
            .mul(&x10_mod, fp, ops)
            .scale(self.inv_y0, fp, ops)
            .rem(&u_ev, fp, ops);
        debug_assert_eq!(
            v_ev.sqr(fp, ops).rem(&u_ev, fp, ops),
            self.f20.rem(&u_ev, fp, ops)
        );
        Some((u_ev, v_ev))
    }

    /// Map an arbitrary even-model divisor `[r_ev(X), v_ev(X)]` (satisfying `r_ev | (F_{20} - v_ev^2)`)
    /// back to an odd-model `(u_odd_raw, v_odd_raw)` pair (stripping any factor of `X`, which corresponds
    /// to `inf_odd` and contributes `0` in `Jac(C_9^{odd})`).
    pub fn even_to_odd_poly_divisor(
        &self,
        curve: &HypCurve9,
        r_ev: &Poly,
        v_ev: &Poly,
        ops: &mut OpCounter,
    ) -> (Poly, Poly) {
        let fp = &curve.fp;
        let p = fp.p;
        // Strip any powers of X (roots X = 0 map to inf_odd, which is 0 in Jac(C_9^{odd})!).
        let mut r_clean = r_ev.monic(fp, ops);
        while r_clean.deg() > 0 && r_clean.coeff(0) == 0 {
            r_clean = Poly::from_vec(r_clean.c[1..].to_vec(), p);
        }
        let dr = r_clean.deg();
        if dr <= 0 {
            return (Poly::one(p), Poly::zero(p));
        }
        let dru = dr as usize;
        // For each root X_j != 0 of r_clean(X), x_j = x0 + 1/X_j => t_j = x_j - x0 = 1/X_j is a root of
        // rev(r_clean)(t) = monic(t^{dru} * r_clean(1/t)), so u_odd(x) = rev(r_clean)(x - x0)!
        let r0 = r_clean.coeff(0);
        let inv_r0 = fp.inv(r0, ops);
        let mut rev_c = vec![0u64; dru + 1];
        for (j, slot) in rev_c.iter_mut().enumerate().take(dru + 1) {
            let co = r_clean.coeff(dru - j);
            *slot = if co == 0 { 0 } else { fp.mul(co, inv_r0, ops) };
        }
        let rev_poly = Poly::from_vec(rev_c, p);
        let u_odd = rev_poly.compose(&Poly::from_vec(vec![fp.neg(self.x0, ops), 1], p), fp, ops);

        // Compute X = (x - x0)^{-1} mod u_odd(x), and y = y0 * v_ev(X) * X^{-10} = y0 * v_ev(X) * (x - x0)^{10} mod u_odd(x)!
        let x_minus_x0 = Poly::from_vec(vec![fp.neg(self.x0, ops), 1], p).rem(&u_odd, fp, ops);
        let (gx, big_x_mod, _) = x_minus_x0.xgcd(&u_odd, fp, ops);
        debug_assert_eq!(gx.deg(), 0);
        let v_ev_red = v_ev.rem(&r_clean, fp, ops);
        let big_y_mod = v_ev_red.compose_mod(&big_x_mod, &u_odd, fp, ops);
        let x_minus_x0_10 = x_minus_x0.pow_mod(10, &u_odd, fp, ops);
        let v_odd = big_y_mod
            .mul(&x_minus_x0_10, fp, ops)
            .scale(self.y0, fp, ops)
            .rem(&u_odd, fp, ops);
        debug_assert_eq!(
            v_odd.sqr(fp, ops).rem(&u_odd, fp, ops),
            curve.f.rem(&u_odd, fp, ops),
            "even_to_odd_poly_divisor: v_odd^2 != f_19 mod u_odd"
        );
        (u_odd, v_odd)
    }

    /// **R2-L1 Core: Half-GCD / Padé Reconstruction** on `(u_ev, v_ev)` (`deg u_ev = 9`).
    /// Runs the partial Euclidean chain on `(u_ev, (v_ev - Y_inf) mod u_ev)` collecting every convergent
    /// `(B_s, r_s)` with `deg(B_s) = k <= 4` and `deg(r_s) <= 8 - k`.
    /// Each convergent produces a residual norm `R_Pade(X) = (B^2 F_{20} - (B Y_inf + r)^2)/u_ev` of
    /// **exact degree `<= 9 = g`** (one full degree below odd-model degree-10 pencils!), with zero group ops!
    pub fn pade_convergents_deg_le_g(
        &self,
        curve: &HypCurve9,
        u_ev: &Poly,
        v_ev: &Poly,
        ops: &mut OpCounter,
    ) -> Vec<(Poly, Poly)> {
        let fp = &curve.fp;
        let p = fp.p;
        let w = v_ev.sub(&self.y_inf, fp, ops).rem(u_ev, fp, ops);
        let mut r_prev = u_ev.clone();
        let mut r_curr = w;
        let mut t_prev = Poly::zero(p);
        let mut t_curr = Poly::one(p);

        let mut pairs = Vec::with_capacity(6);
        while !r_curr.is_zero() {
            let deg_b = t_curr.deg().max(0) as usize;
            let deg_r = r_curr.deg().max(0) as usize;
            if deg_b <= GENUS / 2 && deg_b + deg_r < GENUS {
                // Normalize B monic so (B, r) is canonical!
                let lc = t_curr.lead();
                let inv_lc = if lc == 1 { 1 } else { fp.inv(lc, ops) };
                pairs.push((t_curr.scale(inv_lc, fp, ops), r_curr.scale(inv_lc, fp, ops)));
            }
            if deg_b > GENUS / 2 {
                break;
            }
            let (q, r_next) = r_prev.div_rem(&r_curr, fp, ops);
            let t_next = t_prev.sub(&q.mul(&t_curr, fp, ops), fp, ops);
            r_prev = r_curr;
            r_curr = r_next;
            t_prev = t_curr;
            t_curr = t_next;
        }
        pairs
    }

    /// Fast zero-false-negative `B=2` smoothness pre-filter directly in even coordinates `X`
    /// (since `x = x0 + 1/X` is an `F_p`-automorphism of `P^1`, `r_clean(X)` has the exact same
    /// irreducible-factor degree partition as `u_odd(x)`!). Skips `xgcd` + `even_to_odd_poly_divisor`
    /// on the `~99%` unsmooth candidates!
    fn is_b2_smooth_even_fast(
        &self,
        r_monic: &Poly,
        curve: &HypCurve9,
        ops: &mut OpCounter,
    ) -> bool {
        let fp = &curve.fp;
        let p = fp.p;
        let mut r_clean = r_monic.clone();
        while r_clean.deg() > 0 && r_clean.coeff(0) == 0 {
            r_clean = Poly::from_vec(r_clean.c[1..].to_vec(), p);
        }
        if r_clean.deg() <= 2 {
            return true;
        }
        let x_poly = Poly::x(p);
        let h1 = Poly::pow_x_mod(p, &r_clean, fp, ops);
        let g1 = h1.sub(&x_poly, fp, ops).gcd(&r_clean, fp, ops);
        let rem = if g1.deg() == 0 {
            r_clean
        } else if g1.deg() == r_clean.deg() {
            return true;
        } else {
            r_clean.div_rem(&g1, fp, ops).0
        };
        if rem.deg() <= 2 {
            return true;
        }
        let g_sq = rem.gcd(&rem.deriv(fp, ops), fp, ops);
        if g_sq.deg() > 0 {
            return true; // rare non-squarefree case: let full Yun path decide
        }
        if (rem.deg() & 1) != 0 {
            return false;
        }
        let h1_m = h1.rem(&rem, fp, ops);
        let h2 = h1_m.compose_mod(&h1_m, &rem, fp, ops);
        let g2 = h2.sub(&x_poly, fp, ops).gcd(&rem, fp, ops);
        g2.deg() == rem.deg()
    }

    /// Evaluate the exact degree-`<= 9` Padé residual norm `R_Pade(X)` and its corresponding odd-model
    /// divisor polynomial `(u_odd, v_odd, reg_p0_coeff)` for one Padé convergent `(B, r)`.
    pub fn eval_pade_residual(
        &self,
        curve: &HypCurve9,
        u_ev: &Poly,
        b_poly: &Poly,
        r_poly: &Poly,
        ops: &mut OpCounter,
    ) -> Option<(Poly, Poly, usize, i64)> {
        self.eval_pade_residual_filtered(curve, u_ev, b_poly, r_poly, false, ops)
    }

    fn eval_pade_residual_filtered(
        &self,
        curve: &HypCurve9,
        u_ev: &Poly,
        b_poly: &Poly,
        r_poly: &Poly,
        prefilter_b2: bool,
        ops: &mut OpCounter,
    ) -> Option<(Poly, Poly, usize, i64)> {
        let fp = &curve.fp;
        let k = b_poly.deg().max(0) as usize;
        // N(X) = B^2 * (F_{20} - Y_inf^2) - 2*B*Y_inf*r - r^2  (exact deg <= 18!).
        let b_sq = b_poly.sqr(fp, ops);
        let term1 = b_sq.mul(&self.f20_minus_yinf_sq, fp, ops);
        let by = b_poly.mul(&self.y_inf, fp, ops);
        let byr = by.mul(r_poly, fp, ops);
        let term2 = byr.add(&byr, fp, ops);
        let term3 = r_poly.sqr(fp, ops);
        let numer = term1.sub(&term2, fp, ops).sub(&term3, fp, ops);
        if numer.is_zero() {
            return None;
        }
        let (r_pade, rem) = numer.div_rem(u_ev, fp, ops);
        debug_assert!(rem.is_zero(), "Padé norm must be divisible by u_ev");
        let d_r = r_pade.deg().max(0) as usize;
        debug_assert!(
            d_r <= GENUS,
            "Balanced split even-model Padé residual must have deg <= 9, got {}",
            d_r
        );
        if d_r == 0 {
            return None;
        }
        let r_monic = r_pade.monic(fp, ops);
        if prefilter_b2 && !self.is_b2_smooth_even_fast(&r_monic, curve, ops) {
            return None;
        }

        // Compute v_R(X) = Y_inf(X) + r(X) * B(X)^{-1} mod r_monic(X) (requires gcd(B, r_monic) == 1).
        let (gb, inv_b, _) = b_poly.xgcd(&r_monic, fp, ops);
        if gb.deg() != 0 {
            return None;
        }
        let v_ev_r = self
            .y_inf
            .add(&r_poly.mul(&inv_b, fp, ops), fp, ops)
            .rem(&r_monic, fp, ops);

        // Exact principal-divisor regulator coefficient: m_inf = 2*k + 11 - d_R on [P_0 - inf_odd]!
        let reg_p0_coeff = (2 * k + 11) as i64 - (d_r as i64);
        let (u_odd_r, v_odd_r) = self.even_to_odd_poly_divisor(curve, &r_monic, &v_ev_r, ops);
        Some((u_odd_r, v_odd_r, d_r, reg_p0_coeff))
    }

    /// Harvest all degree-`<= 9` Padé convergent relations from a single odd-model divisor `d_odd`
    /// (`0` group ops!) using the requested splitting mode.
    pub fn harvest_pade_relations_for_divisor(
        &self,
        curve: &HypCurve9,
        d_odd: &Div9,
        mode: SplitMode,
        rng: &mut Rng64,
        trials: &mut u64,
        ops: &mut OpCounter,
    ) -> Vec<EvenPadeRelation> {
        let Some((u_ev, v_ev)) = self.odd_to_even_div(curve, d_odd, ops) else {
            return Vec::new();
        };
        let convs = self.pade_convergents_deg_le_g(curve, &u_ev, &v_ev, ops);
        let mut out = Vec::new();
        let prefilter_b2 = matches!(
            mode,
            SplitMode::EngeGaudryB2
                | SplitMode::Quad2Lp
                | SplitMode::Quad1Lp
                | SplitMode::BaselineB1PelletCz
        );
        for (b_poly, r_poly) in convs {
            *trials += 1;
            let k = b_poly.deg().max(0) as usize;
            let Some((u_odd_r, v_odd_r, d_r, reg_p0_coeff)) =
                self.eval_pade_residual_filtered(curve, &u_ev, &b_poly, &r_poly, prefilter_b2, ops)
            else {
                continue;
            };
            if let Some(decomp) =
                split_polynomial_divisor(curve, &u_odd_r, &v_odd_r, mode, rng, ops)
            {
                out.push(EvenPadeRelation {
                    pade_deg_b: k,
                    residual_degree: d_r,
                    odd_terms: decomp.terms,
                    reg_p0_coeff,
                });
            }
        }
        out
    }

    /// **R2-L3 Part 1: Rank-1 Gray-Code Sliding-Window Padé-Pencil Sieve!**
    /// Given a divisor `d_odd` -> `(u_ev, v_ev)` and 3 Padé basis functions `phi_0, phi_1, phi_2`
    /// (built from two consecutive Half-GCD convergents `(B_a, r_a), (B_b, r_b)` plus `(X*B_a, X*r_a)`):
    /// steps `t_2` along a Gray-code / unit-increment sequence where each step updates the sieve values
    /// at all `|FB|` points by **1 single `fadd` (`0` polynomial evaluations!)** + **1 Montgomery `batch_inv`**
    /// (`<= 3 fmul`/FB element!), then tests highest-collision `t_1` buckets (`m >= 2 => residual deg <= 8`)!
    #[allow(clippy::too_many_arguments)]
    pub fn gray_code_pade_sieve(
        &self,
        curve: &HypCurve9,
        d_odd: &Div9,
        fb: &[(u64, u64)],
        t2_steps: usize,
        max_candidates_per_t2: usize,
        max_rels: usize,
        mode: SplitMode,
        rng: &mut Rng64,
        trials: &mut u64,
        ops: &mut OpCounter,
    ) -> (Vec<EvenPadeRelation>, GrayCodeSieveMetrics) {
        let fp = &curve.fp;
        let p = fp.p;
        let mut metrics = GrayCodeSieveMetrics::default();
        let Some((u_ev, v_ev)) = self.odd_to_even_div(curve, d_odd, ops) else {
            return (Vec::new(), metrics);
        };
        let convs = self.pade_convergents_deg_le_g(curve, &u_ev, &v_ev, ops);
        if convs.len() < 2 {
            return (Vec::new(), metrics);
        }
        // Pick two consecutive Half-GCD convergents (B0, r0) and (B1, r1) with deg(B0) <= deg(B1) <= 4.
        let (b0, r0) = convs[convs.len() - 2].clone();
        let (b1, r1) = convs[convs.len() - 1].clone();
        let (b2, r2) = if convs.len() >= 3 {
            convs[convs.len() - 3].clone()
        } else {
            // Shift (B0, r0) by X: (X*B0, X*r0) still satisfies r == B*(v - Y_inf) mod u_ev!
            let xp = Poly::x(p);
            (b0.mul(&xp, fp, ops), r0.mul(&xp, fp, ops))
        };

        // Pre-evaluate phi_m(X_i, +-Y_i) = B_m(X_i)*(+-Y_i - Y_inf(X_i)) - r_m(X_i) ONCE per hub across FB!
        let m_fb = self.fb_even.len();
        let mut phi0_pos = Vec::with_capacity(m_fb);
        let mut phi0_neg = Vec::with_capacity(m_fb);
        let mut phi1_pos = Vec::with_capacity(m_fb);
        let mut phi1_neg = Vec::with_capacity(m_fb);
        let mut phi2_pos = Vec::with_capacity(m_fb);
        let mut phi2_neg = Vec::with_capacity(m_fb);

        for &(_idx, big_x, big_y) in &self.fb_even {
            let yinf_x = self.y_inf.eval(big_x, fp, ops);
            let dy_pos = fp.sub(big_y, yinf_x, ops);
            let dy_neg = fp.sub(fp.neg(big_y, ops), yinf_x, ops);

            let b0x = b0.eval(big_x, fp, ops);
            let r0x = r0.eval(big_x, fp, ops);
            phi0_pos.push(fp.sub(fp.mul(b0x, dy_pos, ops), r0x, ops));
            phi0_neg.push(fp.sub(fp.mul(b0x, dy_neg, ops), r0x, ops));

            let b1x = b1.eval(big_x, fp, ops);
            let r1x = r1.eval(big_x, fp, ops);
            phi1_pos.push(fp.sub(fp.mul(b1x, dy_pos, ops), r1x, ops));
            phi1_neg.push(fp.sub(fp.mul(b1x, dy_neg, ops), r1x, ops));

            let b2x = b2.eval(big_x, fp, ops);
            let r2x = r2.eval(big_x, fp, ops);
            phi2_pos.push(fp.sub(fp.mul(b2x, dy_pos, ops), r2x, ops));
            phi2_neg.push(fp.sub(fp.mul(b2x, dy_neg, ops), r2x, ops));
        }

        // Batch-invert phi1_pos and phi1_neg ONCE (shared across ALL t2 Gray-code steps -> ZERO inversions inside loop!!).
        let inv_phi1_pos = fp.batch_inv(&phi1_pos, ops);
        let inv_phi1_neg = fp.batch_inv(&phi1_neg, ops);

        // Precompute rank-1 Gray-code delta arrays:
        // t1(t2) = -(phi0 + t2 * phi2) / phi1 = t1(0) + t2 * delta_t1,
        // where delta_t1 = -phi2 * inv_phi1!
        let mut t1_pos = Vec::with_capacity(m_fb);
        let mut t1_neg = Vec::with_capacity(m_fb);
        let mut dt1_pos = Vec::with_capacity(m_fb);
        let mut dt1_neg = Vec::with_capacity(m_fb);
        for i in 0..m_fb {
            if inv_phi1_pos[i] != 0 {
                t1_pos.push(fp.neg(fp.mul(phi0_pos[i], inv_phi1_pos[i], ops), ops));
                dt1_pos.push(fp.neg(fp.mul(phi2_pos[i], inv_phi1_pos[i], ops), ops));
            } else {
                t1_pos.push(p); // sentinel for non-invertible
                dt1_pos.push(0);
            }
            if inv_phi1_neg[i] != 0 {
                t1_neg.push(fp.neg(fp.mul(phi0_neg[i], inv_phi1_neg[i], ops), ops));
                dt1_neg.push(fp.neg(fp.mul(phi2_neg[i], inv_phi1_neg[i], ops), ops));
            } else {
                t1_neg.push(p);
                dt1_neg.push(0);
            }
        }

        let mut out = Vec::new();
        let mut buckets: Vec<Vec<(usize, i64)>> = vec![Vec::new(); p as usize];

        let steps = t2_steps.min(p as usize);
        for t2 in 0..steps {
            if out.len() >= max_rels {
                break;
            }
            // Rank-1 Gray-code sliding-window update: ONLY 1 `fadd` per FB element (0 `fmul`, 0 `finv` inside step!!)!
            let before_step = *ops;
            for b in &mut buckets {
                b.clear();
            }
            for i in 0..m_fb {
                if t1_pos[i] < p {
                    buckets[t1_pos[i] as usize].push((i, 1));
                    if t2 + 1 < steps {
                        t1_pos[i] = fp.add(t1_pos[i], dt1_pos[i], ops);
                    }
                }
                if t1_neg[i] < p {
                    buckets[t1_neg[i] as usize].push((i, -1));
                    if t2 + 1 < steps {
                        t1_neg[i] = fp.add(t1_neg[i], dt1_neg[i], ops);
                    }
                }
            }
            let step_delta = ops.delta_since(&before_step);
            metrics.sieve_steps += 1;
            metrics.sieve_fb_updates += (2 * m_fb) as u64;
            metrics.sieve_update_fmuls += step_delta.fmul;
            metrics.sieve_update_fadds += step_delta.fadd;

            // Select top-collision `t1` buckets (`m >= 2` first, then `m == 1`).
            let mut cands: Vec<(usize, u64)> = buckets
                .iter()
                .enumerate()
                .filter_map(|(t1, h)| {
                    if !h.is_empty() {
                        Some((h.len(), t1 as u64))
                    } else {
                        None
                    }
                })
                .collect();
            cands.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

            let b_base = if t2 == 0 {
                b0.clone()
            } else {
                b0.add(&b2.scale(t2 as u64, fp, ops), fp, ops)
            };
            let r_base = if t2 == 0 {
                r0.clone()
            } else {
                r0.add(&r2.scale(t2 as u64, fp, ops), fp, ops)
            };

            for (tested, (_m_hits, t1)) in cands.into_iter().enumerate() {
                if tested >= max_candidates_per_t2 || out.len() >= max_rels {
                    break;
                }
                *trials += 1;
                let b_comb = b_base.add(&b1.scale(t1, fp, ops), fp, ops);
                let r_comb = r_base.add(&r1.scale(t1, fp, ops), fp, ops);
                if b_comb.is_zero() || r_comb.is_zero() {
                    continue;
                }
                let k_comb = b_comb.deg() as usize;
                let b_sq = b_comb.sqr(fp, ops);
                let term1 = b_sq.mul(&self.f20_minus_yinf_sq, fp, ops);
                let by = b_comb.mul(&self.y_inf, fp, ops);
                let byr = by.mul(&r_comb, fp, ops);
                let numer =
                    term1
                        .sub(&byr.add(&byr, fp, ops), fp, ops)
                        .sub(&r_comb.sqr(fp, ops), fp, ops);
                if numer.is_zero() {
                    continue;
                }
                let (r_ev_raw, rem) = numer.div_rem(&u_ev, fp, ops);
                if !rem.is_zero() || r_ev_raw.deg() <= 0 {
                    continue;
                }
                let d_r_total = r_ev_raw.deg() as usize;
                let r_monic = r_ev_raw.monic(fp, ops);

                // Synthetically divide out ALL known FB hits `(X - X_i)` in buckets[t1]!
                let hits = &buckets[t1 as usize];
                let mut q_ev_rem = r_monic.clone();
                let mut div_ok = true;
                for &(ev_idx, _sign) in hits {
                    let big_x = self.fb_even[ev_idx].1;
                    let (qn, rv) = q_ev_rem.div_rem_linear(big_x, fp, ops);
                    if rv != 0 {
                        div_ok = false;
                        break;
                    }
                    q_ev_rem = qn;
                }
                if !div_ok {
                    continue;
                }

                let mut merged: BTreeMap<PrimePlace, i64> = BTreeMap::new();
                for &(ev_idx, sign) in hits {
                    let orig_idx = self.fb_even[ev_idx].0;
                    let (x_orig, y_canon) = fb[orig_idx];
                    *merged
                        .entry(PrimePlace::Deg1 { x: x_orig, y_canon })
                        .or_insert(0) += sign;
                }

                if q_ev_rem.deg() > 0 {
                    if !self.is_b2_smooth_even_fast(&q_ev_rem, curve, ops) {
                        continue;
                    }
                    let (gb, inv_b, _) = b_comb.xgcd(&q_ev_rem, fp, ops);
                    if gb.deg() != 0 {
                        continue;
                    }
                    let v_ev_q = self
                        .y_inf
                        .add(&r_comb.mul(&inv_b, fp, ops), fp, ops)
                        .rem(&q_ev_rem, fp, ops);
                    let (u_odd_q, v_odd_q) =
                        self.even_to_odd_poly_divisor(curve, &q_ev_rem, &v_ev_q, ops);
                    let Some(decomp) =
                        split_polynomial_divisor(curve, &u_odd_q, &v_odd_q, mode, rng, ops)
                    else {
                        continue;
                    };
                    for (pl, c) in decomp.terms {
                        *merged.entry(pl).or_insert(0) += c;
                    }
                }

                let odd_terms: Vec<(PrimePlace, i64)> =
                    merged.into_iter().filter(|&(_, c)| c != 0).collect();
                let reg_p0_coeff = (2 * k_comb + 11) as i64 - (d_r_total as i64);
                out.push(EvenPadeRelation {
                    pade_deg_b: k_comb,
                    residual_degree: q_ev_rem.deg().max(0) as usize,
                    odd_terms,
                    reg_p0_coeff,
                });
            }
        }
        (out, metrics)
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct GrayCodeSieveMetrics {
    pub sieve_steps: u64,
    pub sieve_fb_updates: u64,
    pub sieve_update_fmuls: u64,
    pub sieve_update_fadds: u64,
}

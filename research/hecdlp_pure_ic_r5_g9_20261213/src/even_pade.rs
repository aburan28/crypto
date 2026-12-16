//! Round-3 Lead R3-L2 (plus Frozen Round-2 Split-Even & Gray-Code Baselines):
//! - **Frozen Round-2 (`SplitEvenModel9::harvest_pade_relations_for_divisor`)**:
//!   Unbucketed split even-model `Y^2 = F_{20}(X)` Half-GCD Padé degree-`<= 9` norms.
//! - **R3-L2 (`fused_gray_pade_deg9_sieve`)**:
//!   Fused Split-Even (`Y^2 = F_{20}(X)`) Degree-`<= 9` Binary-Reflected Gray-Code Padé Norm Sieve!
//!   Uses fast `O(g)` Taylor shift + zero-`xgcd` `X^{-1} mod u_ev` + single-shift `X^{10} mod u_ev`,
//!   then buckets the tightest Half-GCD Padé pencil `phi_a + t_1 * phi_b` (`deg B <= 4, deg r <= 5`,
//!   `m >= 1 => deg(R_rem) <= 9`, `m >= 2 => deg(R_rem) <= 8`) and advances `t_2` along a
//!   binary-reflected Gray code (`g(s) = s ^ (s >> 1)`) using strictly `0 fmul` and `<= 1 fadd/fsub`
//!   per FB point per step, testing ONLY buckets whose residual polynomial has exact degree `<= 9`!

use std::collections::BTreeMap;

use crate::field::OpCounter;
use crate::jacobian::{Div9, HypCurve9, DEG_F, GENUS};
use crate::poly::Poly;
use crate::splitting::{split_polynomial_divisor, PrimePlace, SplitMode};
use crate::u256::Rng64;

#[derive(Clone, Debug)]
pub struct SplitEvenModel9 {
    pub x0: u64,
    pub y0: u64,
    pub inv_y0: u64,
    pub inv_y0_sq: u64,
    pub f20: Poly,
    pub y_inf: Poly,
    pub f20_minus_yinf_sq: Poly,
    /// Factor-base points mapped to the even model: `(orig_fb_idx, X_i, Y_i_canon)`.
    pub fb_even: Vec<(usize, u64, u64)>,
    /// Precomputed `(Y_i - Y_inf(X_i), -Y_i - Y_inf(X_i))` for each `fb_even` point (computed ONCE!).
    pub fb_dy_pos: Vec<u64>,
    pub fb_dy_neg: Vec<u64>,
}

/// Exact principal-divisor relation from split even-model Padé norm / fused Gray-code sieve:
/// `D_odd + sum_{(place, c)} c * place + reg_p0_coeff * [P_0 - inf_odd] == 0` in `Jac(C_9^{odd})(F_p)`.
#[derive(Clone, Debug)]
pub struct EvenPadeRelation {
    pub pade_deg_b: usize,
    pub residual_degree: usize,
    pub odd_terms: Vec<(PrimePlace, i64)>,
    pub reg_p0_coeff: i64,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct GrayCodeSieveMetrics {
    pub sieve_steps: u64,
    pub sieve_fb_updates: u64,
    pub sieve_update_fmuls: u64,
    pub sieve_update_fadds: u64,
    pub max_tested_residual_deg: usize,
}

/// Fast Horner Taylor shift `p(t + a)` using `O(d^2 / 2)` ops (instead of full `Poly::compose`).
fn poly_taylor_shift(poly: &Poly, a: u64, fp: &crate::field::Fp, ops: &mut OpCounter) -> Poly {
    if poly.is_zero() || a == 0 {
        return poly.clone();
    }
    let n = poly.c.len();
    let mut c = poly.c.clone();
    for i in 0..(n - 1) {
        for j in (i..(n - 1)).rev() {
            c[j] = fp.add(c[j], fp.mul(a, c[j + 1], ops), ops);
        }
    }
    Poly::from_vec(c, fp.p)
}

impl SplitEvenModel9 {
    /// Construct split even-degree model `Y^2 = F_{20}(X)` from first non-Weierstrass FB point `P_0`.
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

        let f_shift = poly_taylor_shift(&curve.f, x0, fp, ops);
        debug_assert_eq!(f_shift.coeff(0), fp.sqr(y0, ops));
        let mut f20_c = vec![0u64; DEG_F + 2];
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

        let inv2 = p.div_ceil(2);
        let mut c = vec![0u64; GENUS + 2];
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
            "Split even-model Y_inf must satisfy deg(F_20 - Y_inf^2) <= 9"
        );

        let mut diffs = Vec::with_capacity(fb.len());
        for &(x_i, _) in fb {
            diffs.push(fp.sub(x_i, x0, ops));
        }
        let inv_diffs = fp.batch_inv(&diffs, ops);
        let mut fb_even = Vec::with_capacity(fb.len().saturating_sub(1));
        let mut fb_dy_pos = Vec::with_capacity(fb.len().saturating_sub(1));
        let mut fb_dy_neg = Vec::with_capacity(fb.len().saturating_sub(1));
        for (idx, &(x_i, y_i)) in fb.iter().enumerate() {
            if x_i == x0 {
                continue;
            }
            let big_x = inv_diffs[idx];
            let x10 = fp.pow(big_x, 10, ops);
            let big_y = fp.mul(fp.mul(y_i, inv_y0, ops), x10, ops);
            debug_assert_eq!(fp.sqr(big_y, ops), f20.eval(big_x, fp, ops));
            let yinf_x = y_inf.eval(big_x, fp, ops);
            fb_dy_pos.push(fp.sub(big_y, yinf_x, ops));
            fb_dy_neg.push(fp.sub(fp.neg(big_y, ops), yinf_x, ops));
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
            fb_dy_pos,
            fb_dy_neg,
        })
    }

    /// Fast `odd_to_even_div` using Taylor shift + zero-`xgcd` `X^{-1} mod u_ev` + single-shift `X^{10} mod u_ev`!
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
        let u_shift = poly_taylor_shift(&d_odd.u, self.x0, fp, ops);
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

        // Zero-xgcd `X^{-1} mod u_ev(X)`: since `u_ev(X) = u0 + X * q(X)` (`u0 = 1/e0 != 0`),
        // `X^{-1} == -e0 * q(X) mod u_ev(X)`!
        let neg_e0 = fp.neg(e0, ops);
        let mut x_inv_c = vec![0u64; du];
        for (j, slot) in x_inv_c.iter_mut().enumerate() {
            let uj1 = u_ev.coeff(j + 1);
            *slot = if uj1 == 0 {
                0
            } else {
                fp.mul(uj1, neg_e0, ops)
            };
        }
        let x_inv_poly = Poly::from_vec(x_inv_c, p);

        // Also compute `v_shift(t) = v_odd(x0 + t)` so `v_odd(x0 + X^{-1}) = v_shift(X^{-1}) mod u_ev`!
        let v_shift = poly_taylor_shift(&d_odd.v, self.x0, fp, ops);
        let v_odd_at_x = v_shift.compose_mod(&x_inv_poly, &u_ev, fp, ops);

        // Fast `X^{10} mod u_ev`: for `du == 9`, `X^9 = -u_ev[0..9]`, then 1 shift gives `X^{10}`!
        let x10_mod = if du == 9 {
            let mut x9_c = [0u64; 9];
            for (j, slot) in x9_c.iter_mut().enumerate() {
                *slot = fp.neg(u_ev.coeff(j), ops);
            }
            let lead9 = x9_c[8];
            let mut x10_c = vec![0u64; 9];
            for j in 0..9 {
                let shifted = if j == 0 { 0 } else { x9_c[j - 1] };
                let sub = if lead9 == 0 {
                    0
                } else {
                    fp.mul(lead9, u_ev.coeff(j), ops)
                };
                x10_c[j] = fp.sub(shifted, sub, ops);
            }
            Poly::from_vec(x10_c, p)
        } else {
            Poly::pow_x_mod(10, &u_ev, fp, ops)
        };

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

    pub fn even_to_odd_poly_divisor(
        &self,
        curve: &HypCurve9,
        r_ev: &Poly,
        v_ev: &Poly,
        ops: &mut OpCounter,
    ) -> (Poly, Poly) {
        let fp = &curve.fp;
        let p = fp.p;
        let mut r_clean = r_ev.monic(fp, ops);
        while r_clean.deg() > 0 && r_clean.coeff(0) == 0 {
            r_clean = Poly::from_vec(r_clean.c[1..].to_vec(), p);
        }
        let dr = r_clean.deg();
        if dr <= 0 {
            return (Poly::one(p), Poly::zero(p));
        }
        let dru = dr as usize;
        let r0 = r_clean.coeff(0);
        let inv_r0 = fp.inv(r0, ops);
        let mut rev_c = vec![0u64; dru + 1];
        for (j, slot) in rev_c.iter_mut().enumerate().take(dru + 1) {
            let co = r_clean.coeff(dru - j);
            *slot = if co == 0 { 0 } else { fp.mul(co, inv_r0, ops) };
        }
        let rev_poly = Poly::from_vec(rev_c, p);
        let u_odd = poly_taylor_shift(&rev_poly, fp.neg(self.x0, ops), fp, ops);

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
            curve.f.rem(&u_odd, fp, ops)
        );
        (u_odd, v_odd)
    }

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
            return true;
        }
        if (rem.deg() & 1) != 0 {
            return false;
        }
        let h1_m = h1.rem(&rem, fp, ops);
        let h2 = h1_m.compose_mod(&h1_m, &rem, fp, ops);
        let g2 = h2.sub(&x_poly, fp, ops).gcd(&rem, fp, ops);
        g2.deg() == rem.deg()
    }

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
        debug_assert!(rem.is_zero());
        let d_r = r_pade.deg().max(0) as usize;
        debug_assert!(d_r <= GENUS);
        if d_r == 0 {
            return None;
        }
        let r_monic = r_pade.monic(fp, ops);
        if prefilter_b2 && !self.is_b2_smooth_even_fast(&r_monic, curve, ops) {
            return None;
        }
        let (gb, inv_b, _) = b_poly.xgcd(&r_monic, fp, ops);
        if gb.deg() != 0 {
            return None;
        }
        let v_ev_r = self
            .y_inf
            .add(&r_poly.mul(&inv_b, fp, ops), fp, ops)
            .rem(&r_monic, fp, ops);
        let reg_p0_coeff = (2 * k + 11) as i64 - (d_r as i64);
        let (u_odd_r, v_odd_r) = self.even_to_odd_poly_divisor(curve, &r_monic, &v_ev_r, ops);
        Some((u_odd_r, v_odd_r, d_r, reg_p0_coeff))
    }

    /// **Frozen Round-2 Baseline (`Frozen-R2-SplitEvenPade-IC`)**: unbucketed Half-GCD Padé norms.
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

    /// **R3-L2: Fused Split-Even (`Y^2 = F_{20}(X)`) Degree-`<= 9` Binary-Reflected Gray-Code Padé Norm Sieve!**
    /// - Exploits precomputed `fb_dy_pos`/`fb_dy_neg` (zero `Y_inf` evals per hub!).
    /// - Uses the tightest Half-GCD Padé basis `phi_a = (B_3, r_3)`, `phi_b = (B_4, r_4)`, `phi_c = (B_2, r_2)`
    ///   with a single Montgomery `batch_inv` per hub!
    /// - Advances `t_2` along a **binary-reflected Gray code `g(s) = s ^ (s >> 1)`** (`0 fmul`,
    ///   `<= 1 fadd/fsub` per FB point per step!), testing ONLY collision buckets whose residual
    ///   polynomial after synthetic linear division has **strict degree `<= 9`** (`m >= 1` at `t_2 = 0`,
    ///   `m >= 2` at `t_2 > 0`, yielding `deg <= 8` and `deg <= 7` residuals!), pre-filtered in even coords!
    #[allow(clippy::too_many_arguments)]
    pub fn fused_gray_pade_deg9_sieve(
        &self,
        curve: &HypCurve9,
        d_odd: &Div9,
        fb: &[(u64, u64)],
        gray_bits: usize,
        max_candidates_per_step: usize,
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

        let (b_a, r_a) = convs[convs.len() - 2].clone(); // deg B <= 3, deg r <= 5
        let (b_b, r_b) = convs[convs.len() - 1].clone(); // deg B <= 4, deg r <= 4
        let (b_c, r_c) = if convs.len() >= 3 {
            convs[convs.len() - 3].clone() // deg B <= 2, deg r <= 6
        } else {
            let xp = Poly::x(p);
            (b_a.mul(&xp, fp, ops), r_a.mul(&xp, fp, ops))
        };

        // Precompute the 3 quadratic-form polynomials of `(B_a, r_a)` and `(B_b, r_b)` ONCE per hub
        // so evaluating the residual norm `R(t_1)` at `t_2 = 0` is a 3-term linear combination of
        // degree-<= 10 polynomials instead of recomputing `B^2 (F20 - Y_inf^2) - 2 B Y_inf r - r^2`!
        let norm_pair = |bp: &Poly, rp: &Poly, ops: &mut OpCounter| -> Poly {
            let t1 = bp.sqr(fp, ops).mul(&self.f20_minus_yinf_sq, fp, ops);
            let byr = bp.mul(&self.y_inf, fp, ops).mul(rp, fp, ops);
            let t2 = byr.add(&byr, fp, ops);
            let t3 = rp.sqr(fp, ops);
            t1.sub(&t2, fp, ops).sub(&t3, fp, ops)
        };
        let cross_pair =
            |b1: &Poly, r1: &Poly, b2: &Poly, r2: &Poly, ops: &mut OpCounter| -> Poly {
                // 2*b1*b2*(F20 - Y_inf^2) - 2*(b1*r2 + b2*r1)*Y_inf - 2*r1*r2
                let b12 = b1.mul(b2, fp, ops);
                let t1 = b12.add(&b12, fp, ops).mul(&self.f20_minus_yinf_sq, fp, ops);
                let br = b1.mul(r2, fp, ops).add(&b2.mul(r1, fp, ops), fp, ops);
                let br_y = br.mul(&self.y_inf, fp, ops);
                let t2 = br_y.add(&br_y, fp, ops);
                let r12 = r1.mul(r2, fp, ops);
                let t3 = r12.add(&r12, fp, ops);
                t1.sub(&t2, fp, ops).sub(&t3, fp, ops)
            };

        let r_aa = norm_pair(&b_a, &r_a, ops).div_rem(&u_ev, fp, ops).0;
        let r_bb = norm_pair(&b_b, &r_b, ops).div_rem(&u_ev, fp, ops).0;
        let r_ab = cross_pair(&b_a, &r_a, &b_b, &r_b, ops)
            .div_rem(&u_ev, fp, ops)
            .0;

        // Only compute `r_cc, r_ac, r_bc` if `gray_bits >= 1`.
        let n_steps = (1usize << gray_bits).min(p as usize);
        let (r_cc, r_ac, r_bc) = if n_steps > 1 {
            (
                norm_pair(&b_c, &r_c, ops).div_rem(&u_ev, fp, ops).0,
                cross_pair(&b_a, &r_a, &b_c, &r_c, ops)
                    .div_rem(&u_ev, fp, ops)
                    .0,
                cross_pair(&b_b, &r_b, &b_c, &r_c, ops)
                    .div_rem(&u_ev, fp, ops)
                    .0,
            )
        } else {
            (Poly::zero(p), Poly::zero(p), Poly::zero(p))
        };

        let mut out = Vec::new();

        // First test the 2 pure `deg <= 9` Padé basis endpoints (`r_aa` and `r_bb`) for FREE (0 extra norm ops)!
        for (bp, rp, r_ev_raw) in [(&b_a, &r_a, &r_aa), (&b_b, &r_b, &r_bb)] {
            if out.len() >= max_rels || r_ev_raw.deg() <= 0 {
                continue;
            }
            *trials += 1;
            let d_r = r_ev_raw.deg() as usize;
            metrics.max_tested_residual_deg = metrics.max_tested_residual_deg.max(d_r);
            let r_monic = r_ev_raw.monic(fp, ops);
            if !self.is_b2_smooth_even_fast(&r_monic, curve, ops) {
                continue;
            }
            let (gb, inv_b, _) = bp.xgcd(&r_monic, fp, ops);
            if gb.deg() != 0 {
                continue;
            }
            let v_ev_r = self
                .y_inf
                .add(&rp.mul(&inv_b, fp, ops), fp, ops)
                .rem(&r_monic, fp, ops);
            let (u_odd_r, v_odd_r) = self.even_to_odd_poly_divisor(curve, &r_monic, &v_ev_r, ops);
            if let Some(decomp) =
                split_polynomial_divisor(curve, &u_odd_r, &v_odd_r, mode, rng, ops)
            {
                let k = bp.deg().max(0) as usize;
                out.push(EvenPadeRelation {
                    pade_deg_b: k,
                    residual_degree: d_r,
                    odd_terms: decomp.terms,
                    reg_p0_coeff: (2 * k + 11) as i64 - (d_r as i64),
                });
            }
        }
        if out.len() >= max_rels {
            return (out, metrics);
        }

        // Pre-evaluate `phi_a, phi_b, (phi_c)` across `fb_even` using precomputed `fb_dy_pos/neg` (deg <= 4..5 Horner!).
        let m_fb = self.fb_even.len();
        let mut phi_a_pos = Vec::with_capacity(m_fb);
        let mut phi_a_neg = Vec::with_capacity(m_fb);
        let mut phi_b_pos = Vec::with_capacity(m_fb);
        let mut phi_b_neg = Vec::with_capacity(m_fb);
        let mut phi_c_pos = Vec::with_capacity(if n_steps > 1 { m_fb } else { 0 });
        let mut phi_c_neg = Vec::with_capacity(if n_steps > 1 { m_fb } else { 0 });

        for i in 0..m_fb {
            let big_x = self.fb_even[i].1;
            let dy_p = self.fb_dy_pos[i];
            let dy_n = self.fb_dy_neg[i];

            let bax = b_a.eval(big_x, fp, ops);
            let rax = r_a.eval(big_x, fp, ops);
            phi_a_pos.push(fp.sub(fp.mul(bax, dy_p, ops), rax, ops));
            phi_a_neg.push(fp.sub(fp.mul(bax, dy_n, ops), rax, ops));

            let bbx = b_b.eval(big_x, fp, ops);
            let rbx = r_b.eval(big_x, fp, ops);
            phi_b_pos.push(fp.sub(fp.mul(bbx, dy_p, ops), rbx, ops));
            phi_b_neg.push(fp.sub(fp.mul(bbx, dy_n, ops), rbx, ops));

            if n_steps > 1 {
                let bcx = b_c.eval(big_x, fp, ops);
                let rcx = r_c.eval(big_x, fp, ops);
                phi_c_pos.push(fp.sub(fp.mul(bcx, dy_p, ops), rcx, ops));
                phi_c_neg.push(fp.sub(fp.mul(bcx, dy_n, ops), rcx, ops));
            }
        }

        // Single Montgomery batch inversion shared across ALL Gray-code steps!
        let mut to_inv = Vec::with_capacity(2 * m_fb);
        to_inv.extend_from_slice(&phi_b_pos);
        to_inv.extend_from_slice(&phi_b_neg);
        let inv_all = fp.batch_inv(&to_inv, ops);
        let inv_b_pos = &inv_all[..m_fb];
        let inv_b_neg = &inv_all[m_fb..];

        let mut t1_pos = Vec::with_capacity(m_fb);
        let mut t1_neg = Vec::with_capacity(m_fb);
        let mut dt_bit_pos: Vec<Vec<u64>> = vec![Vec::with_capacity(m_fb); gray_bits];
        let mut dt_bit_neg: Vec<Vec<u64>> = vec![Vec::with_capacity(m_fb); gray_bits];

        for i in 0..m_fb {
            if inv_b_pos[i] != 0 {
                t1_pos.push(fp.neg(fp.mul(phi_a_pos[i], inv_b_pos[i], ops), ops));
                if n_steps > 1 {
                    let mut d_cur = fp.neg(fp.mul(phi_c_pos[i], inv_b_pos[i], ops), ops);
                    for bit_vec in &mut dt_bit_pos {
                        bit_vec.push(d_cur);
                        d_cur = fp.add(d_cur, d_cur, ops);
                    }
                }
            } else {
                t1_pos.push(p);
                for bit_vec in &mut dt_bit_pos {
                    bit_vec.push(0);
                }
            }
            if inv_b_neg[i] != 0 {
                t1_neg.push(fp.neg(fp.mul(phi_a_neg[i], inv_b_neg[i], ops), ops));
                if n_steps > 1 {
                    let mut d_cur = fp.neg(fp.mul(phi_c_neg[i], inv_b_neg[i], ops), ops);
                    for bit_vec in &mut dt_bit_neg {
                        bit_vec.push(d_cur);
                        d_cur = fp.add(d_cur, d_cur, ops);
                    }
                }
            } else {
                t1_neg.push(p);
                for bit_vec in &mut dt_bit_neg {
                    bit_vec.push(0);
                }
            }
        }

        let mut buckets: Vec<Vec<(usize, i64)>> = vec![Vec::new(); p as usize];
        let mut prev_gray = 0usize;

        for step in 0..n_steps {
            if out.len() >= max_rels {
                break;
            }
            let cur_gray = step ^ (step >> 1);
            // Binary-reflected Gray-code update: strictly 0 `fmul`, <= 1 `fadd/fsub` per FB point!
            let before_step = *ops;
            if step > 0 {
                let diff = cur_gray ^ prev_gray;
                let bit = diff.trailing_zeros() as usize;
                let adding = (cur_gray & diff) != 0;
                for i in 0..m_fb {
                    if t1_pos[i] < p {
                        t1_pos[i] = if adding {
                            fp.add(t1_pos[i], dt_bit_pos[bit][i], ops)
                        } else {
                            fp.sub(t1_pos[i], dt_bit_pos[bit][i], ops)
                        };
                    }
                    if t1_neg[i] < p {
                        t1_neg[i] = if adding {
                            fp.add(t1_neg[i], dt_bit_neg[bit][i], ops)
                        } else {
                            fp.sub(t1_neg[i], dt_bit_neg[bit][i], ops)
                        };
                    }
                }
                prev_gray = cur_gray;
            }
            for b in &mut buckets {
                b.clear();
            }
            for i in 0..m_fb {
                if t1_pos[i] < p {
                    buckets[t1_pos[i] as usize].push((i, 1));
                }
                if t1_neg[i] < p {
                    buckets[t1_neg[i] as usize].push((i, -1));
                }
            }
            let step_delta = ops.delta_since(&before_step);
            metrics.sieve_steps += 1;
            metrics.sieve_fb_updates += (2 * m_fb) as u64;
            metrics.sieve_update_fmuls += step_delta.fmul;
            metrics.sieve_update_fadds += step_delta.fadd;

            let t2 = cur_gray as u64;
            // Enforce strict residual degree <= 9: at t2 == 0, deg(R) <= 10 so m >= 1 => deg <= 9;
            // at t2 > 0, deg(R) <= 11 so m >= 2 => deg <= 9!
            let min_hits = if t2 == 0 { 1usize } else { 2usize };

            let mut cands: Vec<(usize, u64)> = buckets
                .iter()
                .enumerate()
                .filter_map(|(t1, h)| {
                    if h.len() >= min_hits {
                        Some((h.len(), t1 as u64))
                    } else {
                        None
                    }
                })
                .collect();
            cands.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

            // Precompute t2-dependent polynomial combinations ONCE per Gray step (not per t1 bucket!):
            let r_base_0 = if t2 == 0 {
                r_aa.clone()
            } else {
                let t2_sq = fp.sqr(t2, ops);
                r_aa.add(&r_ac.scale(t2, fp, ops), fp, ops).add(
                    &r_cc.scale(t2_sq, fp, ops),
                    fp,
                    ops,
                )
            };
            let r_base_1 = if t2 == 0 {
                r_ab.clone()
            } else {
                r_ab.add(&r_bc.scale(t2, fp, ops), fp, ops)
            };
            let b_base = if t2 == 0 {
                b_a.clone()
            } else {
                b_a.add(&b_c.scale(t2, fp, ops), fp, ops)
            };
            let r_poly_base = if t2 == 0 {
                r_a.clone()
            } else {
                r_a.add(&r_c.scale(t2, fp, ops), fp, ops)
            };

            for (tested, (_m_hits, t1)) in cands.into_iter().enumerate() {
                if tested >= max_candidates_per_step || out.len() >= max_rels {
                    break;
                }
                if t1 == 0 && t2 == 0 {
                    continue; // already tested r_aa above
                }
                *trials += 1;
                // O(10) ops to form `R(t1, t2) = r_base_0 + t1 * r_base_1 + t1^2 * r_bb` (ZERO poly mul/div!)
                let t1_sq = fp.sqr(t1, ops);
                let r_ev_raw = r_base_0.add(&r_base_1.scale(t1, fp, ops), fp, ops).add(
                    &r_bb.scale(t1_sq, fp, ops),
                    fp,
                    ops,
                );
                if r_ev_raw.deg() <= 0 {
                    continue;
                }
                let d_r_total = r_ev_raw.deg() as usize;
                let hits = &buckets[t1 as usize];
                if d_r_total.saturating_sub(hits.len()) > GENUS {
                    continue; // strict deg <= g = 9 gate!
                }
                let r_monic = r_ev_raw.monic(fp, ops);

                let mut q_ev_rem = r_monic;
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
                let rem_deg = q_ev_rem.deg().max(0) as usize;
                if rem_deg > GENUS {
                    continue;
                }
                metrics.max_tested_residual_deg = metrics.max_tested_residual_deg.max(rem_deg);

                // Fast even-coordinate B=2 prefilter BEFORE forming b_comb/r_comb or inverse birational map!
                if rem_deg > 0 && !self.is_b2_smooth_even_fast(&q_ev_rem, curve, ops) {
                    continue;
                }

                let b_comb = b_base.add(&b_b.scale(t1, fp, ops), fp, ops);
                let r_comb = r_poly_base.add(&r_b.scale(t1, fp, ops), fp, ops);
                if b_comb.is_zero() {
                    continue;
                }
                let k_comb = b_comb.deg() as usize;

                let mut merged: BTreeMap<PrimePlace, i64> = BTreeMap::new();
                for &(ev_idx, sign) in hits {
                    let orig_idx = self.fb_even[ev_idx].0;
                    let (x_orig, y_canon) = fb[orig_idx];
                    *merged
                        .entry(PrimePlace::Deg1 { x: x_orig, y_canon })
                        .or_insert(0) += sign;
                }

                if rem_deg > 0 {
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
                    residual_degree: rem_deg,
                    odd_terms,
                    reg_p0_coeff,
                });
            }
        }
        (out, metrics)
    }
}

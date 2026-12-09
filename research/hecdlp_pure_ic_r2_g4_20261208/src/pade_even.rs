//! **Lead R2-L1**: Balanced Split Even-Model `C_even : Y^2 = F_{10}(X)` (`inf_+, inf_- in C_even(F_p)`)
//! + Half-GCD / Pade Degree-`<= 4` Residual Norm Splitting + Dedicated Regulator Column `D_inf`.
//!
//! ### Exact Algebraic Identities
//! Given general ordinary `C_4 : y^2 = f_9(x)` and rational non-Weierstrass anchor `P_0 = (x_0, y_0)`
//! (`y_0 != 0`), the birational isomorphism
//! `X = (x - x_0)^{-1}`, `Y = y / (y_0 (x - x_0)^5)` maps `C_4` onto the monic split even model
//! `Y^2 = F_{10}(X) = X^{10} + A_9 X^9 + ... + A_1 X`, sending `inf_odd -> W_0 = (0, 0)`,
//! `P_0 -> inf_+`, and `-P_0 -> inf_-`, with regulator `D_inf = [inf_+] - [inf_-] = 2 [P_0 - inf_odd]`.
//!
//! Precomputing the degree-5 principal part `Y_inf(X) = X^5 + eta_4 X^4 + ... + eta_0` with
//! `deg(E_4) <= 4` (`E_4(X) = F_{10}(X) - Y_inf(X)^2`), any degree-4 affine divisor `(u_ev(X), v_ev(X))`
//! admits Half-GCD Pade approximants `(B_k(X), r_k(X))` (`deg B_k = k in {0, 1, 2}`, `deg r_k <= 3 - k`)
//! satisfying `r_k(X) == B_k(X)(v_ev(X) - Y_inf(X)) (mod u_ev(X))`.
//! Then `V_Pade(X) = B_k(X) Y_inf(X) + r_k(X)` has residual norm
//! `R_Pade(X) = (B_k(X)^2 F_{10}(X) - V_Pade(X)^2) / u_ev(X)` of degree **`d_R <= 4 = g`**, yielding
//! the exact principal-divisor relation in `Jac(C_4)(F_p)`:
//! `D_base + psi^*(R_Pade_monic, V_mod) + ((2*k + 6 - d_R) / 2) * D_inf == 0`!

use std::collections::{HashMap, HashSet};

use crate::curve::{Curve4, Div4, GENUS};
use crate::field::{FieldTables, Fp, ModR, OpCounter, Rng64};
use crate::gray_sieve::{intern_lp, FactorBase};
use crate::linalg::{
    build_bounded_2core, wiedemann_target_ratio, Bounded2CoreSystem, LpGraphDsu, LpKey, Relation,
};
use crate::poly::{
    disc_character, interpolate_lagrange, split_ferrari_and_quad1lp, Poly, SplitOutcome,
};

#[derive(Clone, Debug)]
pub struct SplitEvenModel {
    pub fp: Fp,
    pub x0: u64,
    pub y0: u64,
    pub inv_y0: u64,
    pub p0_div: Div4,
    /// Dedicated regulator divisor `D_inf = [inf_+] - [inf_-] = 2 [P_0 - inf_odd]` on `Jac(C_4)`.
    pub d_inf: Div4,
    pub f10: Poly,
    pub y_inf: Poly,
    /// `E_4(X) = F_{10}(X) - Y_inf(X)^2` (`deg E_4 <= 4`).
    pub e4: Poly,
}

#[derive(Clone, Debug)]
pub struct PadeResidualCandidate {
    pub k: usize,
    pub d_r: usize,
    pub b_poly: Poly,
    pub r_poly: Poly,
    pub v_pade: Poly,
    pub r_pade_monic: Poly,
    /// `V_mod(X) = V_Pade(X) * B_k(X)^{-1} mod R_Pade_monic(X)` (`V_mod^2 == F_{10} mod R_Pade_monic`).
    pub v_mod: Poly,
    /// Numerator `m_p0 = 2*k + 6 - d_R` of `[P_0 - inf_odd]`, so regulator `D_inf` weight is `m_p0 / 2 mod r`.
    pub m_p0: u64,
}

#[derive(Clone, Debug)]
pub struct EvenFactorBase {
    pub xs_ev: Vec<u64>,
    pub ys_ev: Vec<u64>,
    pub odd_divs: Vec<Div4>,
    pub x_ev_to_col: Vec<u16>,
    /// Dedicated column index `n_affine` for `D_inf = [inf_+] - [inf_-]`.
    pub reg_col: usize,
}

impl SplitEvenModel {
    /// Construct the balanced split even model `Y^2 = F_{10}(X)` from general `C_4 : y^2 = f_9(x)`
    /// at the smallest rational non-Weierstrass point `P_0 = (x_0, y_0)` (`y_0 != 0`).
    pub fn from_odd_curve(
        curve: &Curve4,
        tables: &FieldTables,
        ops: &mut OpCounter,
    ) -> Option<Self> {
        let p = curve.p();
        let fp = &curve.fp;
        let mut anchor: Option<(u64, u64)> = None;
        for x in 0..p {
            let y2 = curve.f.eval(x, fp, ops);
            if y2 != 0 && tables.chi[y2 as usize] == 1 {
                anchor = Some((x, u64::from(tables.sqrt[y2 as usize])));
                break;
            }
        }
        let (x0, y0) = anchor?;
        let p0_div = curve.point_divisor(x0, y0, ops)?;
        let d_inf = curve.double(&p0_div, ops);
        let inv_y0 = fp.inv(y0, ops);
        let inv_y0_sq = fp.sqr(inv_y0, ops);

        // f_tilde(t) = f_9(x0 + t) = t^9 + c8*t^8 + ... + c1*t + y0^2
        let shift = Poly::from_slice(&[x0, 1]);
        let f_tilde = curve.f.compose(&shift, fp, ops);
        debug_assert_eq!(f_tilde.c[0], fp.sqr(y0, ops));

        // F_{10}(X) = X^{10} + (c1/y0^2) X^9 + ... + (c8/y0^2) X^2 + (1/y0^2) X
        let mut f10_c = [0u64; 11];
        f10_c[0] = 0;
        f10_c[1] = inv_y0_sq;
        for j in 1..=8 {
            f10_c[10 - j] = fp.mul(f_tilde.c[j], inv_y0_sq, ops);
        }
        f10_c[10] = 1;
        let f10 = Poly::from_slice(&f10_c);

        // Truncated series Y_inf(X) = X^5 + eta_4 X^4 + eta_3 X^3 + eta_2 X^2 + eta_1 X + eta_0:
        let eta4 = fp.mul(f10.c[9], fp.inv2, ops);
        let eta3 = fp.mul(fp.sub(f10.c[8], fp.sqr(eta4, ops), ops), fp.inv2, ops);
        let eta2 = fp.mul(
            fp.sub(f10.c[7], fp.dbl(fp.mul(eta4, eta3, ops), ops), ops),
            fp.inv2,
            ops,
        );
        let eta1 = fp.mul(
            fp.sub(
                fp.sub(f10.c[6], fp.dbl(fp.mul(eta4, eta2, ops), ops), ops),
                fp.sqr(eta3, ops),
                ops,
            ),
            fp.inv2,
            ops,
        );
        let eta0 = fp.mul(
            fp.sub(
                fp.sub(f10.c[5], fp.dbl(fp.mul(eta4, eta1, ops), ops), ops),
                fp.dbl(fp.mul(eta3, eta2, ops), ops),
                ops,
            ),
            fp.inv2,
            ops,
        );
        let y_inf = Poly::from_slice(&[eta0, eta1, eta2, eta3, eta4, 1]);
        let y_inf_sq = y_inf.sqr(fp, ops);
        let e4 = f10.sub(&y_inf_sq, fp, ops);
        assert!(e4.is_zero() || e4.deg() <= GENUS);

        Some(Self {
            fp: *fp,
            x0,
            y0,
            inv_y0,
            p0_div,
            d_inf,
            f10,
            y_inf,
            e4,
        })
    }

    /// Build the even-model affine factor base (`x != x_0`) plus 1 dedicated regulator column `reg_col`
    /// representing `D_inf = [inf_+] - [inf_-]` (`total base columns = nb`).
    pub fn build_even_fb(
        &self,
        curve: &Curve4,
        tables: &FieldTables,
        total_nb: usize,
        ops: &mut OpCounter,
    ) -> EvenFactorBase {
        let p = self.fp.p;
        let fp = &self.fp;
        let n_aff = total_nb.saturating_sub(1).max(7);
        let mut xs_ev = Vec::with_capacity(n_aff);
        let mut ys_ev = Vec::with_capacity(n_aff);
        let mut odd_divs = Vec::with_capacity(n_aff);
        let mut x_ev_to_col = vec![u16::MAX; p as usize];

        for x_odd in 0..p {
            if xs_ev.len() >= n_aff {
                break;
            }
            if x_odd == self.x0 {
                continue;
            }
            let y2_odd = curve.f.eval(x_odd, fp, ops);
            if tables.chi[y2_odd as usize] == -1 {
                continue;
            }
            let dx = fp.sub(x_odd, self.x0, ops);
            let x_ev = fp.inv(dx, ops);
            let y2_ev = self.f10.eval(x_ev, fp, ops);
            let sq_ev = tables.sqrt[y2_ev as usize];
            if sq_ev == u32::MAX {
                continue;
            }
            let y_ev_can = u64::from(sq_ev);
            let odd_pt = self
                .even_point_to_odd_divisor(curve, x_ev, y_ev_can, ops)
                .expect("valid pullback divisor");
            let col = xs_ev.len();
            x_ev_to_col[x_ev as usize] = col as u16;
            xs_ev.push(x_ev);
            ys_ev.push(y_ev_can);
            odd_divs.push(odd_pt);
        }

        let reg_col = xs_ev.len();
        EvenFactorBase {
            xs_ev,
            ys_ev,
            odd_divs,
            x_ev_to_col,
            reg_col,
        }
    }

    /// Map an affine point `(X, Y)` on `C_even` (`Y^2 = F_{10}(X)`) back to `[psi^{-1}(X, Y) - inf_odd]`
    /// on `Jac(C_4)(F_p)` (`(0, 0) = W_0 -> Div4::IDENTITY`).
    pub fn even_point_to_odd_divisor(
        &self,
        curve: &Curve4,
        x_ev: u64,
        y_ev: u64,
        ops: &mut OpCounter,
    ) -> Option<Div4> {
        let fp = &self.fp;
        if x_ev == 0 {
            return if y_ev == 0 {
                Some(Div4::IDENTITY)
            } else {
                None
            };
        }
        let inv_x = fp.inv(x_ev, ops);
        let x_odd = fp.add(self.x0, inv_x, ops);
        let inv_x2 = fp.sqr(inv_x, ops);
        let inv_x4 = fp.sqr(inv_x2, ops);
        let inv_x5 = fp.mul(inv_x4, inv_x, ops);
        let y_odd = fp.mul(fp.mul(self.y0, y_ev, ops), inv_x5, ops);
        curve.point_divisor(x_odd, y_odd, ops)
    }

    /// Map a degree-4 Mumford divisor `d_odd` on `C_4` (with `u_odd(x_0) != 0`) directly to an affine
    /// degree-4 Mumford pair `(u_ev(X), v_ev(X))` on `C_even` without root-finding!
    pub fn odd_divisor_to_even_uv(
        &self,
        curve: &Curve4,
        d_odd: &Div4,
        ops: &mut OpCounter,
    ) -> Option<(Poly, Poly)> {
        if d_odd.deg as usize != GENUS {
            return None;
        }
        let fp = &self.fp;
        let (u_odd, v_odd) = curve.unpack(d_odd);
        let shift = Poly::from_slice(&[self.x0, 1]);
        let u_tilde = u_odd.compose(&shift, fp, ops);
        if u_tilde.c[0] == 0 {
            return None;
        }
        let inv_u0 = fp.inv(u_tilde.c[0], ops);
        let u_ev = Poly::from_slice(&[
            inv_u0,
            fp.mul(u_tilde.c[3], inv_u0, ops),
            fp.mul(u_tilde.c[2], inv_u0, ops),
            fp.mul(u_tilde.c[1], inv_u0, ops),
            1,
        ]);

        let v_tilde = v_odd.compose(&shift, fp, ops);
        // V_5(X) = (1/y0) * (v_tilde[0]*X^5 + v_tilde[1]*X^4 + v_tilde[2]*X^3 + v_tilde[3]*X^2)
        let v5 = Poly::from_slice(&[
            0,
            0,
            fp.mul(v_tilde.c[3], self.inv_y0, ops),
            fp.mul(v_tilde.c[2], self.inv_y0, ops),
            fp.mul(v_tilde.c[1], self.inv_y0, ops),
            fp.mul(v_tilde.c[0], self.inv_y0, ops),
        ]);
        let v_ev = v5.rem(&u_ev, fp, ops);
        Some((u_ev, v_ev))
    }

    /// Pull back ANY affine Mumford pair `(u_ev(X), v_ev(X))` (`deg u_ev <= 4`, `u_ev` monic,
    /// `u_ev | (F_{10} - v_ev^2)`) from `C_even` to `[psi^*(u_ev, v_ev) - deg*inf_odd]` in `Jac(C_4)(F_p)`
    /// via exact polynomial reversal (works even when `u_ev` is irreducible over `F_p`!).
    pub fn pullback_even_mumford_to_jac(
        &self,
        curve: &Curve4,
        u_ev: &Poly,
        v_ev: &Poly,
        ops: &mut OpCounter,
    ) -> Option<Div4> {
        let fp = &self.fp;
        if u_ev.deg() == 0 {
            return Some(Div4::IDENTITY);
        }
        // Strip any factor X (since W_0 = (0, 0) maps to inf_odd, contributing 0 in Jac(C_4)):
        let mut u_cur = *u_ev;
        let x_poly = Poly::from_slice(&[0, 1]);
        while u_cur.deg() >= 1 && u_cur.c[0] == 0 {
            if v_ev.c[0] != 0 {
                return None;
            }
            u_cur = u_cur.div_exact(&x_poly, fp, ops);
        }
        let d = u_cur.deg();
        if d == 0 {
            return Some(Div4::IDENTITY);
        }
        let v_cur = v_ev.rem(&u_cur, fp, ops);

        // Reverse u_cur(X) = X^d + c_{d-1} X^{d-1} + ... + c_0 (c_0 != 0) under X = 1 / t:
        // t^d * u_cur(1/t) / c_0 = t^d + (c_1/c_0) t^{d-1} + ... + (c_{d-1}/c_0) t + (1/c_0)
        let inv_c0 = fp.inv(u_cur.c[0], ops);
        let mut ut_c = [0u64; 6];
        ut_c[0] = inv_c0;
        for j in 1..d {
            ut_c[j] = fp.mul(u_cur.c[d - j], inv_c0, ops);
        }
        ut_c[d] = 1;
        let u_tilde = Poly::from_slice(&ut_c[..=d]);

        // At t = 1/X: y = y_0 * Y * t^5 = y_0 * v_cur(1/t) * t^5.
        // Since deg v_cur <= d - 1 <= 3, t^5 * v_cur(1/t) = sum_{j=0}^{d-1} v_cur[j] * t^{5 - j} is a polynomial!
        let mut vt_c = [0u64; 8];
        for j in 0..d {
            if v_cur.c[j] != 0 {
                vt_c[5 - j] = fp.mul(self.y0, v_cur.c[j], ops);
            }
        }
        let v_tilde = Poly::from_slice(&vt_c).rem(&u_tilde, fp, ops);

        // Unshift t = x - x0:
        let unshift = Poly::from_slice(&[fp.neg(self.x0, ops), 1]);
        let u_odd = u_tilde.compose(&unshift, fp, ops);
        let v_odd = v_tilde.compose(&unshift, fp, ops).rem(&u_odd, fp, ops);
        Some(curve.reduce(u_odd, v_odd, ops))
    }

    /// Compute Half-GCD / Pade degree-`<= 4` residual norm candidates `(B_k, r_k, R_Pade)` for
    /// `k in {2, 1, 0}` on a degree-4 even-model divisor `(u_ev, v_ev)`.
    pub fn pade_residuals_deg4(
        &self,
        u_ev: &Poly,
        v_ev: &Poly,
        ops: &mut OpCounter,
    ) -> Vec<PadeResidualCandidate> {
        let mut out = Vec::with_capacity(3);
        if u_ev.deg() != GENUS {
            return out;
        }
        let fp = &self.fp;
        // Delta(X) = (v_ev(X) - Y_inf(X)) mod u_ev(X), deg Delta <= 3:
        let delta = v_ev.sub(&self.y_inf, fp, ops).rem(u_ev, fp, ops);

        let mut pairs: Vec<(usize, Poly, Poly)> = Vec::with_capacity(3);
        // k = 0: B_0 = 1, r_0 = delta (deg <= 3)
        pairs.push((0, Poly::constant(1), delta));

        if !delta.is_zero() && delta.deg() == 3 {
            // Step 1: u_ev = q1 * delta + rem1 (deg q1 = 1, deg rem1 <= 2)
            let (q1, rem1) = u_ev.divrem(&delta, fp, ops);
            let neg_q1 = q1.neg(fp, ops);
            let inv_l1 = fp.inv(neg_q1.lead(), ops);
            let b1 = neg_q1.scale(inv_l1, fp, ops);
            let r1 = rem1.scale(inv_l1, fp, ops);
            pairs.push((1, b1, r1));

            // Step 2 (Half-GCD balanced Pade k = 2): if deg rem1 == 2:
            if !rem1.is_zero() && rem1.deg() == 2 {
                let (q2, rem2) = delta.divrem(&rem1, fp, ops);
                // rem2 = delta - q2*rem1 == (1 + q1*q2) * delta (mod u_ev), deg(1 + q1*q2) = 2, deg rem2 <= 1!
                let mut t2 = q1.mul(&q2, fp, ops);
                t2.c[0] = fp.add(t2.c[0], 1, ops);
                if t2.n == 0 && t2.c[0] != 0 {
                    t2.n = 1;
                }
                t2.trim();
                if t2.deg() == 2 {
                    let inv_l2 = fp.inv(t2.lead(), ops);
                    let b2 = t2.scale(inv_l2, fp, ops);
                    let r2 = rem2.scale(inv_l2, fp, ops);
                    pairs.push((2, b2, r2));
                }
            }
        } else if !delta.is_zero() && delta.deg() == 2 {
            // Direct k = 2 step: u_ev = q1 * delta + rem1 (deg q1 = 2, deg rem1 <= 1)
            let (q1, rem1) = u_ev.divrem(&delta, fp, ops);
            let neg_q1 = q1.neg(fp, ops);
            if neg_q1.deg() == 2 {
                let inv_l2 = fp.inv(neg_q1.lead(), ops);
                let b2 = neg_q1.scale(inv_l2, fp, ops);
                let r2 = rem1.scale(inv_l2, fp, ops);
                pairs.push((2, b2, r2));
            }
        }

        // Order balanced Half-GCD k=2 first, then k=1, then k=0:
        pairs.sort_by_key(|a| std::cmp::Reverse(a.0));

        for (k, b_poly, r_poly) in pairs {
            debug_assert_eq!(b_poly.deg(), k);
            debug_assert!(r_poly.is_zero() || r_poly.deg() <= 3 - k);

            let by_inf = b_poly.mul(&self.y_inf, fp, ops);
            let v_pade = by_inf.add(&r_poly, fp, ops);
            // N_Pade(X) = B^2 * E_4 - 2 * (B * Y_inf) * r - r^2 (deg <= 8!)
            let b2_e4 = b_poly.sqr(fp, ops).mul(&self.e4, fp, ops);
            let by_r = by_inf.mul(&r_poly, fp, ops);
            let two_by_r = by_r.add(&by_r, fp, ops);
            let r_sq = r_poly.sqr(fp, ops);
            let n_pade = b2_e4.sub(&two_by_r, fp, ops).sub(&r_sq, fp, ops);

            let (r_raw, rem_chk) = n_pade.divrem(u_ev, fp, ops);
            if !rem_chk.is_zero() || r_raw.is_zero() {
                continue;
            }
            let d_r = r_raw.deg();
            if d_r > GENUS {
                continue;
            }
            let r_pade_monic = r_raw.make_monic(fp, ops);
            let (g_br, b_inv_mod_r, _) = b_poly.xgcd(&r_pade_monic, fp, ops);
            if g_br.deg() != 0 {
                continue;
            }
            let v_mod = if d_r == 0 {
                Poly::ZERO
            } else {
                v_pade
                    .mul(&b_inv_mod_r, fp, ops)
                    .rem(&r_pade_monic, fp, ops)
            };
            let m_p0 = (2 * k + 6 - d_r) as u64;
            out.push(PadeResidualCandidate {
                k,
                d_r,
                b_poly,
                r_poly,
                v_pade,
                r_pade_monic,
                v_mod,
                m_p0,
            });
        }
        out
    }

    /// Certify on `Jac(C_4)(F_p)` that:
    /// - Polynomial norm identity `B_k^2 F_{10} - V_Pade^2 == u_ev * R_Pade_raw` holds, AND
    /// - Group-law principal-divisor identity
    ///   `2 * D_base + 2 * psi^*(R_Pade_monic, V_mod) + (2*k + 6 - d_R) * D_inf == 0`
    ///   (and `D_base + psi^*(R_Pade_monic, V_mod) + (2*k + 6 - d_R) * [P_0 - inf_odd] == 0`)
    ///   holds identically on `Jac(C_4)(F_p)`!
    pub fn verify_principal_divisor_identity(
        &self,
        curve: &Curve4,
        d_base_odd: &Div4,
        cand: &PadeResidualCandidate,
        ops: &mut OpCounter,
    ) -> bool {
        let Some(r_div_odd) =
            self.pullback_even_mumford_to_jac(curve, &cand.r_pade_monic, &cand.v_mod, ops)
        else {
            return false;
        };
        let reg_part = curve.scalar_mul(&self.p0_div, u128::from(cand.m_p0), ops);
        let sum1 = curve.add(d_base_odd, &r_div_odd, ops);
        let total = curve.add(&sum1, &reg_part, ops);
        if !total.is_identity() {
            return false;
        }
        // Also check the D_inf = 2*[P_0 - inf_odd] form directly:
        let two_sum1 = curve.double(&sum1, ops);
        let d_inf_part = curve.scalar_mul(&self.d_inf, u128::from(cand.m_p0), ops);
        curve.add(&two_sum1, &d_inf_part, ops).is_identity()
    }
}

#[derive(Clone, Debug, Default)]
pub struct PadeSolveTelemetry {
    pub pade_candidates_tested: u64,
    pub pade_deg_le3_bonus_hits: u64,
    pub rels_0lp: usize,
    pub rels_deg1_lp: usize,
    pub rels_quad_1lp: usize,
    pub principal_identities_checked: usize,
}

#[derive(Clone, Debug)]
pub struct PadeSolveResult {
    pub d_hat: u128,
    pub verified: bool,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
    pub lp_discovered: usize,
    pub relations_collected: usize,
    pub telem: PadeSolveTelemetry,
    pub core_stats: Bounded2CoreSystem,
    pub setup_ops: OpCounter,
    pub relation_ops: OpCounter,
    pub la_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
}

#[allow(clippy::too_many_arguments)]
fn try_harvest_pade_candidate(
    even: &SplitEvenModel,
    tables: &FieldTables,
    efb: &EvenFactorBase,
    cand: &PadeResidualCandidate,
    base_fb_mod: &[(usize, u128)],
    alpha_mod: u128,
    beta_mod: u128,
    inv2_mod_r: u128,
    mr: &ModR,
    seen_pade: &mut HashSet<[u64; 7]>,
    lp_map: &mut HashMap<LpKey, usize>,
    telem: &mut PadeSolveTelemetry,
    ops: &mut OpCounter,
) -> Option<Relation> {
    telem.pade_candidates_tested += 1;
    if cand.d_r <= 3 {
        telem.pade_deg_le3_bonus_hits += 1;
    }

    let key = [
        cand.b_poly.c[0],
        cand.b_poly.c[1],
        cand.b_poly.c[2],
        cand.r_poly.c[0],
        cand.r_poly.c[1],
        cand.r_poly.c[2],
        cand.r_poly.c[3],
    ];
    if seen_pade.contains(&key) {
        return None;
    }

    // Require squarefree R_Pade_monic (so multiplicities at roots are strictly 1):
    let d_r = cand.d_r;
    if d_r >= 2 && disc_character(&even.fp, &cand.r_pade_monic, &tables.chi, ops) == 0 {
        return None;
    }

    let p = even.fp.p;
    let half = (p - 1) / 2;
    let mut fb_map: HashMap<usize, u128> = HashMap::new();
    for &(c, w) in base_fb_mod {
        if w != 0 {
            let entry = fb_map.entry(c).or_insert(0);
            *entry = mr.add(*entry, w, ops);
        }
    }
    // Add dedicated regulator column D_inf = [inf_+] - [inf_-] with weight `(2*k + 6 - d_R) * 2^{-1} mod r`:
    let reg_w = mr.mul(u128::from(cand.m_p0) % mr.r, inv2_mod_r, ops);
    if reg_w != 0 {
        let entry = fb_map.entry(efb.reg_col).or_insert(0);
        *entry = mr.add(*entry, reg_w, ops);
    }

    let mut lps: Vec<(usize, i8)> = Vec::with_capacity(2);
    let outcome = split_ferrari_and_quad1lp(tables, &cand.r_pade_monic, &cand.v_mod, ops);
    match outcome {
        SplitOutcome::Rejected { .. } => return None,
        SplitOutcome::LinearRoots(roots) => {
            if roots.len() != d_r {
                return None;
            }
            // Reject duplicate roots (for d_r >= 2 already rejected by disc != 0):
            for w in roots.windows(2) {
                if w[0] == w[1] {
                    return None;
                }
            }
            for &xr in &roots {
                if xr == 0 {
                    // W_0 = (0, 0) maps to inf_odd -> 0 in Jac(C_4)!
                    continue;
                }
                let yr = cand.v_mod.eval(xr, &even.fp, ops);
                let sgn: i8 = if yr <= half { 1 } else { -1 };
                let col = efb.x_ev_to_col[xr as usize];
                if col != u16::MAX {
                    let delta_w = if sgn > 0 { 1 } else { mr.r - 1 };
                    let entry = fb_map.entry(col as usize).or_insert(0);
                    *entry = mr.add(*entry, delta_w, ops);
                } else {
                    if lps.len() >= 2 {
                        return None;
                    }
                    let lp_id = intern_lp(lp_map, LpKey::Deg1(xr as u32));
                    lps.push((lp_id, sgn));
                }
            }
        }
        SplitOutcome::Quad1Lp {
            linear_roots,
            quad_u,
            quad_v_can,
            quad_sign,
        } => {
            if linear_roots[0] == linear_roots[1] {
                return None;
            }
            // Require both linear roots in B_even union {W_0} so relation is strictly 1-LP (Quad-1LP)
            // or 2-LP (1 Deg1 + 1 Quad2):
            for &xr in &linear_roots {
                if xr == 0 {
                    continue;
                }
                let yr = cand.v_mod.eval(xr, &even.fp, ops);
                let sgn: i8 = if yr <= half { 1 } else { -1 };
                let col = efb.x_ev_to_col[xr as usize];
                if col != u16::MAX {
                    let delta_w = if sgn > 0 { 1 } else { mr.r - 1 };
                    let entry = fb_map.entry(col as usize).or_insert(0);
                    *entry = mr.add(*entry, delta_w, ops);
                } else {
                    // Keep Quad-1LP pure 1-LP (both linear roots in FB) so Quad2 vertices don't dangle:
                    return None;
                }
            }
            if quad_sign != 0 {
                let qkey = LpKey::Quad2 {
                    q0: quad_u[0] as u32,
                    q1: quad_u[1] as u32,
                    vc0: quad_v_can[0] as u32,
                    vc1: quad_v_can[1] as u32,
                };
                let lp_id = intern_lp(lp_map, qkey);
                lps.push((lp_id, quad_sign));
            }
        }
    }

    // Merge duplicate LP entries if any:
    lps.sort_unstable_by_key(|&(id, _)| id);
    let mut merged_lps: Vec<(usize, i8)> = Vec::with_capacity(lps.len());
    for (id, s) in lps {
        if s == 0 {
            continue;
        }
        if let Some(last) = merged_lps.last_mut() {
            if last.0 == id {
                last.1 += s;
                if last.1 == 0 {
                    merged_lps.pop();
                }
                continue;
            }
        }
        merged_lps.push((id, s));
    }
    if merged_lps.len() > 2 {
        return None;
    }

    let mut fb_vec: Vec<(usize, u128)> = fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
    fb_vec.sort_unstable_by_key(|&(c, _)| c);
    if fb_vec.is_empty() && merged_lps.is_empty() && alpha_mod == 0 && beta_mod == 0 {
        return None;
    }

    seen_pade.insert(key);
    if merged_lps.is_empty() {
        telem.rels_0lp += 1;
    } else if merged_lps.iter().any(|&(id, _)| {
        lp_map
            .iter()
            .any(|(k, &v)| v == id && matches!(k, LpKey::Quad2 { .. }))
    }) {
        telem.rels_quad_1lp += 1;
    } else {
        telem.rels_deg1_lp += 1;
    }

    Some(Relation {
        fb: fb_vec,
        lps: merged_lps,
        alpha: alpha_mod,
        beta: beta_mod,
    })
}

/// **Lead R2-L1** end-to-end coordinate-only Pure-IC HECDLP solver:
/// Harvests 100% of homogeneous and target-descent relations from Half-GCD Pade degree-`<= 4`
/// residual norms `R_Pade(X)` on the balanced split even model `Y^2 = F_{10}(X)`, tracking the
/// regulator `D_inf = [inf_+] - [inf_-]` as dedicated sparse column `reg_col`.
pub fn solve_r2_l1_split_even_pade_ic(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
    d_cap: usize,
) -> Option<PadeSolveResult> {
    let mut setup_ops = OpCounter::default();
    let mut relation_ops = OpCounter::default();
    let mut la_ops = OpCounter::default();
    let mut verify_ops = OpCounter::default();

    let tables = FieldTables::build(curve.p(), &mut setup_ops);
    if !curve.is_valid_divisor(d1, &mut setup_ops) || !curve.is_valid_divisor(d2, &mut setup_ops) {
        return None;
    }
    if d1.is_identity() {
        return None;
    }
    if !curve.scalar_mul(d1, r, &mut setup_ops).is_identity()
        || !curve.scalar_mul(d2, r, &mut setup_ops).is_identity()
    {
        return None;
    }

    let even = SplitEvenModel::from_odd_curve(curve, &tables, &mut setup_ops)?;
    let nb_total = FactorBase::gttd_nb_g4(curve.p());
    let efb = even.build_even_fb(curve, &tables, nb_total, &mut setup_ops);
    let n_aff = efb.xs_ev.len();
    let n_fb_total = n_aff + 1; // +1 dedicated regulator column `D_inf`!
    let fb_ratio = (n_fb_total as f64) / (r as f64).sqrt();

    if d2.is_identity() || d1 == d2 {
        let dh = u128::from(d1 == d2);
        let empty_core = Bounded2CoreSystem {
            rows: Vec::new(),
            total_cols: n_fb_total,
            base_cols: n_fb_total,
            d_cap,
            initial_2core_rows: 0,
            initial_2core_lps: 0,
            final_rows: 0,
            final_active_lps: 0,
            contracted_lps: 0,
            total_nnz: 0,
            max_row_weight: 0,
        };
        return Some(PadeSolveResult {
            d_hat: dh,
            verified: true,
            fb_size: n_fb_total,
            fb_over_sqrt_r: fb_ratio,
            lp_discovered: 0,
            relations_collected: 0,
            telem: PadeSolveTelemetry::default(),
            core_stats: empty_core,
            setup_ops,
            relation_ops,
            la_ops,
            verify_ops,
            total_ops: setup_ops,
        });
    }

    let mr = ModR::new(r);
    let inv2_mod_r = mr.inv(2, &mut setup_ops);
    let mut rng = Rng64::new(seed ^ 0x5041_4445_4556_4E34);
    let mut seen_pade: HashSet<[u64; 7]> = HashSet::new();
    let mut lp_map: HashMap<LpKey, usize> = HashMap::new();
    let mut dsu = LpGraphDsu::new();
    let mut telem = PadeSolveTelemetry::default();
    let mut rels: Vec<Relation> = Vec::new();

    let target_cycles = n_fb_total + 18;
    let fp = &even.fp;

    // Stage 1: Homogeneous Half-GCD Pade degree-<=4 residual collection over 3-point + stepped-4th-point
    // even-FB blocks (ZERO Cantor Jacobian group additions required during homogeneous collection!):
    let mut block_idx = 0usize;
    while dsu.cycles < target_cycles && block_idx < 30_000 {
        let i1 = block_idx % n_aff;
        let mut i2 = (rng.next_u64() as usize) % n_aff;
        while i2 == i1 {
            i2 = (i2 + 1) % n_aff;
        }
        let mut i3 = (rng.next_u64() as usize) % n_aff;
        while i3 == i1 || i3 == i2 {
            i3 = (i3 + 1) % n_aff;
        }
        block_idx += 1;

        let s1: i8 = if efb.ys_ev[i1] == 0 || (rng.next_u64() & 1 == 0) {
            1
        } else {
            -1
        };
        let s2: i8 = if efb.ys_ev[i2] == 0 || (rng.next_u64() & 1 == 0) {
            1
        } else {
            -1
        };
        let s3: i8 = if efb.ys_ev[i3] == 0 || (rng.next_u64() & 1 == 0) {
            1
        } else {
            -1
        };
        let y1 = if s1 > 0 {
            efb.ys_ev[i1]
        } else {
            fp.neg(efb.ys_ev[i1], &mut relation_ops)
        };
        let y2 = if s2 > 0 {
            efb.ys_ev[i2]
        } else {
            fp.neg(efb.ys_ev[i2], &mut relation_ops)
        };
        let y3 = if s3 > 0 {
            efb.ys_ev[i3]
        } else {
            fp.neg(efb.ys_ev[i3], &mut relation_ops)
        };
        let (u3, v3) = interpolate_lagrange(
            &[efb.xs_ev[i1], efb.xs_ev[i2], efb.xs_ev[i3]],
            &[y1, y2, y3],
            fp,
            &mut relation_ops,
        );

        let w1 = if s1 > 0 { 1 } else { r - 1 };
        let w2 = if s2 > 0 { 1 } else { r - 1 };
        let w3 = if s3 > 0 { 1 } else { r - 1 };

        // Step 8 fourth points on `(u3, v3)` with 1 batch inversion of `u3(X_d)`:
        let mut d_cols = Vec::with_capacity(8);
        let mut u3_d = Vec::with_capacity(8);
        let mut v3_d = Vec::with_capacity(8);
        let start_d = (rng.next_u64() as usize) % n_aff;
        for off in 0..n_aff {
            if d_cols.len() >= 8 {
                break;
            }
            let d = (start_d + off) % n_aff;
            if d == i1 || d == i2 || d == i3 {
                continue;
            }
            let xd = efb.xs_ev[d];
            let ud = u3.eval(xd, fp, &mut relation_ops);
            if ud == 0 {
                continue;
            }
            d_cols.push(d);
            u3_d.push(ud);
            v3_d.push(v3.eval(xd, fp, &mut relation_ops));
        }
        if d_cols.is_empty() {
            continue;
        }
        let mut inv_u3_d = vec![0u64; d_cols.len()];
        fp.batch_inv(&u3_d, &mut inv_u3_d, &mut relation_ops);

        for (idx_d, &d) in d_cols.iter().enumerate() {
            let s4: i8 = if efb.ys_ev[d] == 0 || (rng.next_u64() & 1 == 0) {
                1
            } else {
                -1
            };
            let yd = if s4 > 0 {
                efb.ys_ev[d]
            } else {
                fp.neg(efb.ys_ev[d], &mut relation_ops)
            };
            let sm = fp.mul(
                fp.sub(yd, v3_d[idx_d], &mut relation_ops),
                inv_u3_d[idx_d],
                &mut relation_ops,
            );
            let lin_d = Poly::x_minus(efb.xs_ev[d], fp, &mut relation_ops);
            let u4 = u3.mul(&lin_d, fp, &mut relation_ops);
            let v4 = v3.add(&u3.scale(sm, fp, &mut relation_ops), fp, &mut relation_ops);
            let w4 = if s4 > 0 { 1 } else { r - 1 };
            let base_fb = [(i1, w1), (i2, w2), (i3, w3), (d, w4)];

            let pade_cands = even.pade_residuals_deg4(&u4, &v4, &mut relation_ops);
            for cand in &pade_cands {
                if telem.principal_identities_checked < 4 {
                    if let Some(d_base_odd) =
                        even.pullback_even_mumford_to_jac(curve, &u4, &v4, &mut verify_ops)
                    {
                        assert!(even.verify_principal_divisor_identity(
                            curve,
                            &d_base_odd,
                            cand,
                            &mut verify_ops
                        ));
                        telem.principal_identities_checked += 1;
                    }
                }
                if let Some(rel) = try_harvest_pade_candidate(
                    &even,
                    &tables,
                    &efb,
                    cand,
                    &base_fb,
                    0,
                    0,
                    inv2_mod_r,
                    &mr,
                    &mut seen_pade,
                    &mut lp_map,
                    &mut telem,
                    &mut relation_ops,
                ) {
                    dsu.add_relation_lps(&rel.lps);
                    rels.push(rel);
                }
            }
            if dsu.cycles >= target_cycles {
                break;
            }
        }
    }

    // Stage 2: W=32 batched-Cantor target & anchor descent testing all 3 Half-GCD Pade residuals (k=2,1,0)
    // per walk divisor:
    const W_LANES: usize = 32;
    let harvest_walk_pade = |is_target: bool,
                             need_count: usize,
                             rels: &mut Vec<Relation>,
                             dsu: &mut LpGraphDsu,
                             rng: &mut Rng64,
                             seen_pade: &mut HashSet<[u64; 7]>,
                             lp_map: &mut HashMap<LpKey, usize>,
                             telem: &mut PadeSolveTelemetry,
                             ops: &mut OpCounter| {
        let mut alphas = [0u128; W_LANES];
        let mut lanes = [Div4::IDENTITY; W_LANES];
        let mut next_lanes = [Div4::IDENTITY; W_LANES];

        // Disjoint-stride W=32 lane initialization using ONLY 2 scalar_muls + 5 doublings + 31 additions!
        let a0 = 1 + rng.gen_range_u128(r - 1);
        let stride_a = 1 + rng.gen_range_u128(r - 1);
        let mut cur_div = curve.scalar_mul(d1, a0, ops);
        if is_target {
            cur_div = curve.add(&cur_div, d2, ops);
        }
        let unit_step = curve.scalar_mul(d1, stride_a, ops);
        lanes[0] = cur_div;
        alphas[0] = a0;
        for lane in 1..W_LANES {
            lanes[lane] = curve.add(&lanes[lane - 1], &unit_step, ops);
            alphas[lane] = mr.add(alphas[lane - 1], stride_a, ops);
        }
        let mut big_step_div = unit_step;
        let mut big_step_a = stride_a;
        for _ in 0..5 {
            big_step_div = curve.double(&big_step_div, ops);
            big_step_a = mr.add(big_step_a, big_step_a, ops);
        }
        let steps = [big_step_div; W_LANES];
        let beta_mod = u128::from(is_target);
        let mut got = 0usize;

        for _round in 0..1024 {
            for lane in 0..W_LANES {
                if let Some((u_ev, v_ev)) = even.odd_divisor_to_even_uv(curve, &lanes[lane], ops) {
                    let pade_cands = even.pade_residuals_deg4(&u_ev, &v_ev, ops);
                    for cand in &pade_cands {
                        if let Some(rel) = try_harvest_pade_candidate(
                            &even,
                            &tables,
                            &efb,
                            cand,
                            &[],
                            alphas[lane],
                            beta_mod,
                            inv2_mod_r,
                            &mr,
                            seen_pade,
                            lp_map,
                            telem,
                            ops,
                        ) {
                            if !dsu.would_form_cycle(&rel.lps) {
                                continue;
                            }
                            dsu.add_relation_lps(&rel.lps);
                            rels.push(rel);
                            got += 1;
                            if got >= need_count {
                                return;
                            }
                        }
                    }
                }
            }
            curve.add_batch_lanes(&lanes, &steps, &mut next_lanes, ops);
            lanes = next_lanes;
            for a in &mut alphas {
                *a = mr.add(*a, big_step_a, ops);
            }
        }
    };

    harvest_walk_pade(
        false,
        2,
        &mut rels,
        &mut dsu,
        &mut rng,
        &mut seen_pade,
        &mut lp_map,
        &mut telem,
        &mut relation_ops,
    );
    harvest_walk_pade(
        true,
        2,
        &mut rels,
        &mut dsu,
        &mut rng,
        &mut seen_pade,
        &mut lp_map,
        &mut telem,
        &mut relation_ops,
    );

    // Stage 3: Bounded-D_cap 2-core contraction + Sparse Wiedemann over Z/rZ
    let n_lp = lp_map.len();
    let core = build_bounded_2core(&rels, n_fb_total, n_lp, true, true, d_cap, &mr, &mut la_ops);
    let d_hat = wiedemann_target_ratio(
        &core.rows,
        core.total_cols,
        n_fb_total,
        n_fb_total + 1,
        &mr,
        &mut rng,
        &mut la_ops,
    )?;

    let check = curve.scalar_mul(d1, d_hat, &mut verify_ops);
    if check != *d2 {
        return None;
    }

    let total_ops = setup_ops + relation_ops + la_ops + verify_ops;
    Some(PadeSolveResult {
        d_hat,
        verified: true,
        fb_size: n_fb_total,
        fb_over_sqrt_r: fb_ratio,
        lp_discovered: n_lp,
        relations_collected: rels.len(),
        telem,
        core_stats: core,
        setup_ops,
        relation_ops,
        la_ops,
        verify_ops,
        total_ops,
    })
}

//! **Lead R3-L2**: Fused Balanced Split-Even (`C_even : Y^2 = F_{10}(X)`) Degree-`<= 4`
//! Binary-Reflected Gray-Code Pade Norm Sieve + Dedicated Regulator Column `D_inf`,
//! benchmarked head-to-head against `Frozen-R2-SplitEvenPade-IC` and `Frozen-R2-OddGrayCodeSieve-IC`.
//!
//! ### Exact Algebraic Design
//! 1. Transform general ordinary `C_4 : y^2 = f_9(x)` at rational non-Weierstrass anchor `P_0 = (x_0, y_0)`
//!    (`y_0 != 0`) to `C_even : Y^2 = F_{10}(X)` (`X = (x - x_0)^{-1}`, `Y = y / (y_0 (x - x_0)^5)`),
//!    precomputing `Y_inf(X) = X^5 + eta_4 X^4 + ... + eta_0` with `deg(E_4) <= 4`
//!    (`E_4 = F_{10} - Y_inf^2`), regulator `D_inf = [inf_+] - [inf_-] = 2 [P_0 - inf_odd]`,
//!    `delta_c^{+-} = +- Y_c - Y_inf(X_c)`, and Montgomery batch-inverted `inv_dx`.
//! 2. Fix 2-point FB pairs `(P_{i_1}, P_{i_2})` (`4 fmul`/pt setup using `inv_dx`, **zero** polynomial
//!    interpolation, **zero** Horner evaluations, and **zero** batch inversions!) and step the third base
//!    point `P_d = (X_d, s_3 Y_d)` in **binary-reflected Gray-code order** (`g = step ^ (step >> 1)`).
//!    Every stepped triple updates `s_{+-}(c) = (tau_c^{+-} - m_d) * (X_c - X_d)^{-1}` in `0..2 fmul`/FB
//!    point (plus free Weierstrass root `W_0 = (0, 0) -> inf_odd = 0` at zero column cost!).
//! 3. For `s = 0`, `r_3(X)` (`deg <= 2`) cancels the top 3 degrees of `F_{10} - (Y_inf + r_3)^2`
//!    (`deg N_0 <= 7`), giving a direct **degree-`<= 4 = g` Pade residual** `N_0(X) / u_3(X)`; and for
//!    every `s != 0`, `r_s(X) = r_3(X) + s u_3(X)` (`deg <= 3`) gives `deg N_s <= 8` (`1` degree below
//!    odd-model degree `9`), so the first hit `c_1` yields a **degree-`<= 4 = g` Pade residual**
//!    `N_s(X) / (u_3(X)(X - X_{c_1}))` (`5x` higher `(1^4)` smoothness than degree-5 residuals!),
//!    accepting both `Deg1-2LP` (`chi = +1`) and irreducible-quadratic `Quad-1LP` (`chi = -1`) cofactors
//!    with exact regulator weight `(10 - d_N)/2 * D_inf`.
//! 4. Target & anchor descent fuses Half-GCD `(k = 2, k = 1)` Pade pairs into a 1-divisor linear Pade
//!    pencil `(B_A + t B_B, r_A + t r_B)` mod `u_ev(X)` solved via Lead R3-L4 Block Wiedemann (`b = 4`).

use std::collections::{HashMap, HashSet};

use crate::block_wiedemann::block_wiedemann_target_ratio_b4;
use crate::curve::{Curve4, Div4, GENUS};
use crate::field::{FieldTables, Fp, ModR, OpCounter, Rng64};
use crate::gray_sieve::{intern_lp, FactorBase, SlopeSieveScratch};
use crate::linalg::{
    build_bounded_2core, wiedemann_target_ratio, Bounded2CoreSystem, LpGraphDsu, LpKey, Relation,
};
use crate::poly::{
    canonicalize_irreducible_quad_divisor, disc_character, interpolate_lagrange,
    split_ferrari_and_quad1lp, split_monic_quadratic, Poly, SplitOutcome,
};

const W0_SENTINEL_COL: u16 = u16::MAX - 1;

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
    pub v_mod: Poly,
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
    /// Precomputed `Y_c - Y_inf(X_c) mod p` for `c in 0..n_aff`.
    pub delta_plus: Vec<u64>,
    /// Precomputed `(-Y_c) - Y_inf(X_c) mod p` for `c in 0..n_aff`.
    pub delta_minus: Vec<u64>,
    /// Precomputed `0 - Y_inf(0) = -eta_0 mod p` for smooth Weierstrass origin `W_0 = (0, 0)`.
    pub delta_w0: u64,
    /// Precomputed `(-X_c)^{-1} mod p` (`(0 - X_c)^{-1}`) for `W_0 = (0, 0)` slope lookup.
    pub neg_inv_x_ev: Vec<u64>,
    /// Flat `n_aff * n_aff` table `inv_dx[d * n_aff + c] = (X_c - X_d)^{-1} mod p` (`c != d`).
    pub inv_dx: Vec<u64>,
}

impl SplitEvenModel {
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

        let shift = Poly::from_slice(&[x0, 1]);
        let f_tilde = curve.f.compose(&shift, fp, ops);
        debug_assert_eq!(f_tilde.c[0], fp.sqr(y0, ops));

        let mut f10_c = [0u64; 11];
        f10_c[0] = 0;
        f10_c[1] = inv_y0_sq;
        for j in 1..=8 {
            f10_c[10 - j] = fp.mul(f_tilde.c[j], inv_y0_sq, ops);
        }
        f10_c[10] = 1;
        let f10 = Poly::from_slice(&f10_c);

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

    /// Build the even-model affine factor base (`x != x_0`), dedicated regulator column `reg_col`,
    /// and (when `include_gray_tables = true`) precomputed `delta_c^{+-}` and `inv_dx` tables.
    pub fn build_even_fb(
        &self,
        curve: &Curve4,
        tables: &FieldTables,
        total_nb: usize,
        include_gray_tables: bool,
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

        let n = xs_ev.len();
        let reg_col = n;
        let mut delta_plus = Vec::new();
        let mut delta_minus = Vec::new();
        let mut neg_inv_x_ev = Vec::new();
        let mut inv_dx = Vec::new();
        let delta_w0 = fp.neg(self.y_inf.c[0], ops);

        if include_gray_tables && n > 1 {
            delta_plus = Vec::with_capacity(n);
            delta_minus = Vec::with_capacity(n);
            for c in 0..n {
                let y_inf_c = self.y_inf.eval(xs_ev[c], fp, ops);
                let yc = ys_ev[c];
                delta_plus.push(fp.sub(yc, y_inf_c, ops));
                if yc == 0 {
                    delta_minus.push(fp.sub(0, y_inf_c, ops));
                } else {
                    let nyc = fp.neg(yc, ops);
                    delta_minus.push(fp.sub(nyc, y_inf_c, ops));
                }
            }
            let mut inv_xs = vec![0u64; n];
            fp.batch_inv(&xs_ev, &mut inv_xs, ops);
            neg_inv_x_ev = inv_xs.into_iter().map(|ix| fp.neg(ix, ops)).collect();

            inv_dx = vec![0u64; n * n];
            let pairs = n * (n - 1) / 2;
            let mut diffs = Vec::with_capacity(pairs);
            for d in 0..n {
                for c in (d + 1)..n {
                    diffs.push(fp.sub(xs_ev[c], xs_ev[d], ops));
                }
            }
            let mut invs = vec![0u64; pairs];
            fp.batch_inv(&diffs, &mut invs, ops);
            let mut idx = 0usize;
            for d in 0..n {
                for c in (d + 1)..n {
                    let inv_cd = invs[idx];
                    idx += 1;
                    inv_dx[d * n + c] = inv_cd;
                    inv_dx[c * n + d] = fp.neg(inv_cd, ops);
                }
            }
        }

        EvenFactorBase {
            xs_ev,
            ys_ev,
            odd_divs,
            x_ev_to_col,
            reg_col,
            delta_plus,
            delta_minus,
            delta_w0,
            neg_inv_x_ev,
            inv_dx,
        }
    }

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

        let inv_c0 = fp.inv(u_cur.c[0], ops);
        let mut ut_c = [0u64; 8];
        ut_c[0] = inv_c0;
        for j in 1..d {
            ut_c[j] = fp.mul(u_cur.c[d - j], inv_c0, ops);
        }
        ut_c[d] = 1;
        let u_tilde = Poly::from_slice(&ut_c[..=d]);

        let mut vt_c = [0u64; 10];
        for j in 0..d {
            if v_cur.c[j] != 0 && j <= 5 {
                vt_c[5 - j] = fp.mul(self.y0, v_cur.c[j], ops);
            }
        }
        let v_tilde = Poly::from_slice(&vt_c).rem(&u_tilde, fp, ops);

        let unshift = Poly::from_slice(&[fp.neg(self.x0, ops), 1]);
        let u_odd = u_tilde.compose(&unshift, fp, ops);
        let v_odd = v_tilde.compose(&unshift, fp, ops).rem(&u_odd, fp, ops);
        Some(curve.reduce(u_odd, v_odd, ops))
    }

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
        let delta = v_ev.sub(&self.y_inf, fp, ops).rem(u_ev, fp, ops);

        let mut pairs: Vec<(usize, Poly, Poly)> = Vec::with_capacity(3);
        pairs.push((0, Poly::constant(1), delta));

        if !delta.is_zero() && delta.deg() == 3 {
            let (q1, rem1) = u_ev.divrem(&delta, fp, ops);
            let neg_q1 = q1.neg(fp, ops);
            let inv_l1 = fp.inv(neg_q1.lead(), ops);
            let b1 = neg_q1.scale(inv_l1, fp, ops);
            let r1 = rem1.scale(inv_l1, fp, ops);
            pairs.push((1, b1, r1));

            if !rem1.is_zero() && rem1.deg() == 2 {
                let (q2, rem2) = delta.divrem(&rem1, fp, ops);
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
            let (q1, rem1) = u_ev.divrem(&delta, fp, ops);
            let neg_q1 = q1.neg(fp, ops);
            if neg_q1.deg() == 2 {
                let inv_l2 = fp.inv(neg_q1.lead(), ops);
                let b2 = neg_q1.scale(inv_l2, fp, ops);
                let r2 = rem1.scale(inv_l2, fp, ops);
                pairs.push((2, b2, r2));
            }
        }

        pairs.sort_by_key(|a| std::cmp::Reverse(a.0));

        for (k, b_poly, r_poly) in pairs {
            let by_inf = b_poly.mul(&self.y_inf, fp, ops);
            let v_pade = by_inf.add(&r_poly, fp, ops);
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
        let two_sum1 = curve.double(&sum1, ops);
        let d_inf_part = curve.scalar_mul(&self.d_inf, u128::from(cand.m_p0), ops);
        curve.add(&two_sum1, &d_inf_part, ops).is_identity()
    }
}

#[derive(Clone, Debug, Default)]
pub struct PadeSolveTelemetry {
    pub gray_lines_sieved: u64,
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
            for w in roots.windows(2) {
                if w[0] == w[1] {
                    return None;
                }
            }
            for &xr in &roots {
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

/// `Frozen-R2-SplitEvenPade-IC` baseline (exact Round-2 `R2-L1` Half-GCD Pade point-by-point solver
/// with `D_cap = 3` Scalar Wiedemann).
pub fn solve_frozen_r2_split_even_pade_ic(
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
    let efb = even.build_even_fb(curve, &tables, nb_total, false, &mut setup_ops);
    let n_aff = efb.xs_ev.len();
    let n_fb_total = n_aff + 1;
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
            active_lp_ids: Vec::new(),
            eliminated_rules: Vec::new(),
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

/// Extract a verified degree-`<= 4` split-even Gray-code Pade norm relation from bin `s` on
/// 3-point base `((i_1, s_1), (i_2, s_2), (d, s_3))` (`deg u_3 = 3`, `r_s = r_3 + s u_3`,
/// `deg N_s <= 8` for `s != 0` and `deg N_0 <= 7` for `s = 0`), accepting `0LP`, `1LP`,
/// `Deg1-2LP`, AND irreducible-quadratic `Quad-1LP`!
#[allow(clippy::too_many_arguments)]
fn extract_even_gray_bin_relation(
    curve: &Curve4,
    even: &SplitEvenModel,
    tables: &FieldTables,
    efb: &EvenFactorBase,
    i1: usize,
    s1: i8,
    i2: usize,
    s2: i8,
    d: usize,
    s3: i8,
    r3_base: &Poly,
    u3: &Poly,
    s_param: u64,
    hit_cols: &[u16],
    inv2_mod_r: u128,
    mr: &ModR,
    seen_rs: &mut HashSet<[u64; 4]>,
    lp_map: &mut HashMap<LpKey, usize>,
    telem: &mut PadeSolveTelemetry,
    verify_ops: &mut OpCounter,
    ops: &mut OpCounter,
) -> Option<Relation> {
    telem.pade_candidates_tested += 1;
    let fp = &even.fp;
    let rs = if s_param == 0 {
        *r3_base
    } else {
        let su3 = u3.scale(s_param, fp, ops);
        r3_base.add(&su3, fp, ops)
    };
    let key_rs = [rs.c[0], rs.c[1], rs.c[2], rs.c[3]];
    if seen_rs.contains(&key_rs) {
        return None;
    }

    // V_s(X) = Y_inf(X) + r_s(X), N_s(X) = E_4(X) - 2 Y_inf(X) r_s(X) - r_s(X)^2 (deg <= 8, or <= 7 at s=0):
    let v_s = even.y_inf.add(&rs, fp, ops);
    let yinf_rs = even.y_inf.mul(&rs, fp, ops);
    let two_yinf_rs = yinf_rs.add(&yinf_rs, fp, ops);
    let rs_sq = rs.sqr(fp, ops);
    let n_poly = even.e4.sub(&two_yinf_rs, fp, ops).sub(&rs_sq, fp, ops);
    if n_poly.is_zero() {
        return None;
    }
    let d_n = n_poly.deg();
    if !(3..=8).contains(&d_n) {
        return None;
    }
    if d_n <= 6 {
        telem.pade_deg_le3_bonus_hits += 1;
    }

    let (q_raw, rem_chk) = n_poly.divrem(u3, fp, ops);
    if !rem_chk.is_zero() || q_raw.is_zero() {
        return None;
    }
    let mut rem_poly = q_raw.make_monic(fp, ops);

    let mut roots_x: Vec<u64> = Vec::with_capacity(6);
    for &col_u16 in hit_cols {
        let x_hit = if col_u16 == W0_SENTINEL_COL {
            0
        } else {
            efb.xs_ev[col_u16 as usize]
        };
        let lin = Poly::x_minus(x_hit, fp, ops);
        while rem_poly.deg() >= 1 && rem_poly.eval(x_hit, fp, ops) == 0 {
            rem_poly = rem_poly.div_exact(&lin, fp, ops);
            roots_x.push(x_hit);
        }
    }

    if rem_poly.deg() > 2 {
        for &xb in &[0u64, efb.xs_ev[i1], efb.xs_ev[i2], efb.xs_ev[d]] {
            if rem_poly.deg() >= 1 && rem_poly.eval(xb, fp, ops) == 0 {
                let lin = Poly::x_minus(xb, fp, ops);
                while rem_poly.deg() >= 1 && rem_poly.eval(xb, fp, ops) == 0 {
                    rem_poly = rem_poly.div_exact(&lin, fp, ops);
                    roots_x.push(xb);
                }
            }
        }
    }

    let mut quad_lp_opt: Option<(Poly, LpKey, i8)> = None;
    match rem_poly.deg() {
        0 => {}
        1 => {
            roots_x.push(fp.neg(rem_poly.c[0], ops));
        }
        2 => {
            let b1 = rem_poly.c[1];
            let b0 = rem_poly.c[0];
            let four_b0 = fp.dbl(fp.dbl(b0, ops), ops);
            let disc_c = fp.sub(fp.sqr(b1, ops), four_b0, ops);
            match tables.chi[disc_c as usize] {
                1 => {
                    let s = u64::from(tables.sqrt[disc_c as usize]);
                    let nb1 = fp.neg(b1, ops);
                    roots_x.push(fp.mul(fp.add(nb1, s, ops), fp.inv2, ops));
                    roots_x.push(fp.mul(fp.sub(nb1, s, ops), fp.inv2, ops));
                }
                -1 => {
                    let (quad_v_can, quad_sign) =
                        canonicalize_irreducible_quad_divisor(tables, b0, b1, &v_s, ops)?;
                    let qkey = LpKey::Quad2 {
                        q0: b0 as u32,
                        q1: b1 as u32,
                        vc0: quad_v_can[0] as u32,
                        vc1: quad_v_can[1] as u32,
                    };
                    quad_lp_opt = Some((rem_poly, qkey, quad_sign));
                }
                _ => {
                    let r_dbl = fp.mul(fp.neg(b1, ops), fp.inv2, ops);
                    roots_x.push(r_dbl);
                    roots_x.push(r_dbl);
                }
            }
        }
        _ => return None,
    }

    let p = fp.p;
    let half = (p - 1) / 2;
    let mut fb_map: HashMap<usize, u128> = HashMap::new();
    let w1 = if s1 > 0 { 1 } else { mr.r - 1 };
    let w2 = if s2 > 0 { 1 } else { mr.r - 1 };
    let w3 = if s3 > 0 { 1 } else { mr.r - 1 };
    fb_map.insert(i1, w1);
    let e_2 = fb_map.entry(i2).or_insert(0);
    *e_2 = mr.add(*e_2, w2, ops);
    let e_d = fb_map.entry(d).or_insert(0);
    *e_d = mr.add(*e_d, w3, ops);

    // Exact regulator column weight `(10 - d_N) / 2 mod r`:
    let m_p0 = (10 - d_n) as u64;
    let reg_w = mr.mul(u128::from(m_p0) % mr.r, inv2_mod_r, ops);
    if reg_w != 0 {
        fb_map.insert(efb.reg_col, reg_w);
    }

    let mut lps: Vec<(usize, i8)> = Vec::with_capacity(2);
    if let Some((_, qkey, qsign)) = quad_lp_opt {
        // Keep Quad-1LP pure 1-LP (require all linear roots to lie in B_even union {W_0}):
        for &xr in &roots_x {
            if xr == 0 {
                continue;
            }
            if efb.x_ev_to_col[xr as usize] == u16::MAX {
                return None;
            }
        }
        if qsign != 0 {
            let lp_id = intern_lp(lp_map, qkey);
            lps.push((lp_id, qsign));
        }
    }

    for &xr in &roots_x {
        if xr == 0 {
            continue;
        }
        let yr = v_s.eval(xr, fp, ops);
        let sgn: i8 = if yr <= half { 1 } else { -1 };
        let col = efb.x_ev_to_col[xr as usize];
        if col != u16::MAX {
            let dw = if sgn > 0 { 1 } else { mr.r - 1 };
            let entry = fb_map.entry(col as usize).or_insert(0);
            *entry = mr.add(*entry, dw, ops);
        } else {
            if lps.len() >= 2 {
                return None;
            }
            let lp_id = intern_lp(lp_map, LpKey::Deg1(xr as u32));
            lps.push((lp_id, sgn));
        }
    }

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

    // Programmatically verify the exact group-law principal-divisor identity directly on Jac(C_4)
    // for the first 4 harvested relations (including any Quad-1LP irreducible quadratic factor!):
    if telem.principal_identities_checked < 4 {
        let mut sum_jac = if s1 > 0 {
            efb.odd_divs[i1]
        } else {
            curve.neg(&efb.odd_divs[i1], verify_ops)
        };
        let div_2 = if s2 > 0 {
            efb.odd_divs[i2]
        } else {
            curve.neg(&efb.odd_divs[i2], verify_ops)
        };
        sum_jac = curve.add(&sum_jac, &div_2, verify_ops);
        let d_div = if s3 > 0 {
            efb.odd_divs[d]
        } else {
            curve.neg(&efb.odd_divs[d], verify_ops)
        };
        sum_jac = curve.add(&sum_jac, &d_div, verify_ops);
        for &xr in &roots_x {
            if xr == 0 {
                continue;
            }
            let yr = v_s.eval(xr, fp, verify_ops);
            let pt_div = even
                .even_point_to_odd_divisor(curve, xr, yr, verify_ops)
                .expect("valid affine point pullback");
            sum_jac = curve.add(&sum_jac, &pt_div, verify_ops);
        }
        if let Some((ref q_poly, _, _)) = quad_lp_opt {
            let v_q = v_s.rem(q_poly, fp, verify_ops);
            let q_div = even
                .pullback_even_mumford_to_jac(curve, q_poly, &v_q, verify_ops)
                .expect("valid Quad-1LP pullback");
            sum_jac = curve.add(&sum_jac, &q_div, verify_ops);
        }
        let reg_part = curve.scalar_mul(&even.p0_div, u128::from(m_p0), verify_ops);
        assert!(
            curve.add(&sum_jac, &reg_part, verify_ops).is_identity(),
            "split-even Gray-code Pade principal-divisor identity failed on Jac(C_4)"
        );
        telem.principal_identities_checked += 1;
    }

    let mut fb_vec: Vec<(usize, u128)> = fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
    fb_vec.sort_unstable_by_key(|&(c, _)| c);
    if fb_vec.is_empty() && merged_lps.is_empty() {
        return None;
    }

    seen_rs.insert(key_rs);
    if merged_lps.is_empty() {
        telem.rels_0lp += 1;
    } else if quad_lp_opt.is_some() {
        telem.rels_quad_1lp += 1;
    } else {
        telem.rels_deg1_lp += 1;
    }

    Some(Relation {
        fb: fb_vec,
        lps: merged_lps,
        alpha: 0,
        beta: 0,
    })
}

/// Sieve the linear Half-GCD Pade pencil `(B_t, r_t) = (B_A + t B_B, r_A + t r_B)` across all
/// `t in F_p` on a single walk divisor `(u_ev, v_ev)` (`D_cur = [alpha] D_1 + [beta] D_2`) in
/// ONE Montgomery batch inversion!
#[allow(clippy::too_many_arguments)]
fn sieve_even_pade_pencil_on_divisor(
    even: &SplitEvenModel,
    tables: &FieldTables,
    efb: &EvenFactorBase,
    u_ev: &Poly,
    cand_a: &PadeResidualCandidate,
    cand_b: &PadeResidualCandidate,
    alpha_mod: u128,
    beta_mod: u128,
    inv2_mod_r: u128,
    mr: &ModR,
    scratch: &mut SlopeSieveScratch,
    seen_pade: &mut HashSet<[u64; 7]>,
    lp_map: &mut HashMap<LpKey, usize>,
    telem: &mut PadeSolveTelemetry,
    ops: &mut OpCounter,
) -> Vec<Relation> {
    let fp = &even.fp;
    let n_aff = efb.xs_ev.len();
    let mut cols = Vec::with_capacity(2 * n_aff + 1);
    let mut nums = Vec::with_capacity(2 * n_aff + 1);
    let mut dens = Vec::with_capacity(2 * n_aff + 1);

    // Free Weierstrass root W_0 = (0, 0):
    let ba_0 = cand_a.b_poly.c[0];
    let bb_0 = cand_b.b_poly.c[0];
    let phi_b_w0 = fp.sub(fp.mul(bb_0, efb.delta_w0, ops), cand_b.r_poly.c[0], ops);
    if phi_b_w0 != 0 {
        let phi_a_w0 = fp.sub(fp.mul(ba_0, efb.delta_w0, ops), cand_a.r_poly.c[0], ops);
        cols.push(W0_SENTINEL_COL);
        nums.push(fp.neg(phi_a_w0, ops));
        dens.push(phi_b_w0);
    }

    for c in 0..n_aff {
        let xc = efb.xs_ev[c];
        if u_ev.eval(xc, fp, ops) == 0 {
            continue;
        }
        let ba = cand_a.b_poly.eval(xc, fp, ops);
        let ra = cand_a.r_poly.eval(xc, fp, ops);
        let bb = cand_b.b_poly.eval(xc, fp, ops);
        let rb = cand_b.r_poly.eval(xc, fp, ops);

        let den_p = fp.sub(fp.mul(bb, efb.delta_plus[c], ops), rb, ops);
        if den_p != 0 {
            let num_p = fp.sub(ra, fp.mul(ba, efb.delta_plus[c], ops), ops);
            cols.push(c as u16);
            nums.push(num_p);
            dens.push(den_p);
        }
        if efb.ys_ev[c] != 0 {
            let den_m = fp.sub(fp.mul(bb, efb.delta_minus[c], ops), rb, ops);
            if den_m != 0 {
                let num_m = fp.sub(ra, fp.mul(ba, efb.delta_minus[c], ops), ops);
                cols.push(c as u16);
                nums.push(num_m);
                dens.push(den_m);
            }
        }
    }

    if dens.len() < 3 {
        return Vec::new();
    }
    let mut inv_dens = vec![0u64; dens.len()];
    fp.batch_inv(&dens, &mut inv_dens, ops);

    scratch.next_line();
    telem.gray_lines_sieved += 1;
    for k in 0..cols.len() {
        let t = fp.mul(nums[k], inv_dens[k], ops);
        scratch.record_hit(t, cols[k] as usize);
    }

    let mut out = Vec::new();
    let hot = scratch.hot_bins.clone();
    let p = fp.p;
    let half = (p - 1) / 2;

    for t in hot {
        let ti = t as usize;
        let cnt = (scratch.counts[ti] as usize).min(6);
        let hit_slice = scratch.hits[ti];

        let b_t = cand_a.b_poly.add(&cand_b.b_poly.scale(t, fp, ops), fp, ops);
        let r_t = cand_a.r_poly.add(&cand_b.r_poly.scale(t, fp, ops), fp, ops);
        if b_t.is_zero() {
            continue;
        }
        let key = [
            b_t.c[0], b_t.c[1], b_t.c[2], r_t.c[0], r_t.c[1], r_t.c[2], r_t.c[3],
        ];
        if seen_pade.contains(&key) {
            continue;
        }

        let by_inf = b_t.mul(&even.y_inf, fp, ops);
        let v_pade = by_inf.add(&r_t, fp, ops);
        let b2_e4 = b_t.sqr(fp, ops).mul(&even.e4, fp, ops);
        let by_r = by_inf.mul(&r_t, fp, ops);
        let two_by_r = by_r.add(&by_r, fp, ops);
        let n_t = b2_e4
            .sub(&two_by_r, fp, ops)
            .sub(&r_t.sqr(fp, ops), fp, ops);
        let (r_raw, rem_chk) = n_t.divrem(u_ev, fp, ops);
        if !rem_chk.is_zero() || r_raw.is_zero() {
            continue;
        }
        let d_r = r_raw.deg();
        if d_r > 5 {
            continue;
        }
        let r_monic = r_raw.make_monic(fp, ops);
        let (g_br, b_inv_mod_r, _) = b_t.xgcd(&r_monic, fp, ops);
        if g_br.deg() != 0 {
            continue;
        }
        let v_mod = if d_r == 0 {
            Poly::ZERO
        } else {
            v_pade.mul(&b_inv_mod_r, fp, ops).rem(&r_monic, fp, ops)
        };

        let mut rem_poly = r_monic;
        let mut roots_x = Vec::with_capacity(5);
        for &col_u16 in &hit_slice[..cnt] {
            let xh = if col_u16 == W0_SENTINEL_COL {
                0
            } else {
                efb.xs_ev[col_u16 as usize]
            };
            let lin = Poly::x_minus(xh, fp, ops);
            while rem_poly.deg() >= 1 && rem_poly.eval(xh, fp, ops) == 0 {
                rem_poly = rem_poly.div_exact(&lin, fp, ops);
                roots_x.push(xh);
            }
        }

        let mut quad_lp_opt: Option<(LpKey, i8)> = None;
        match rem_poly.deg() {
            0 => {}
            1 => roots_x.push(fp.neg(rem_poly.c[0], ops)),
            2 => {
                let b1 = rem_poly.c[1];
                let b0 = rem_poly.c[0];
                if let Some([r1, r2]) = split_monic_quadratic(tables, b1, b0, ops) {
                    roots_x.push(r1);
                    roots_x.push(r2);
                } else if let Some((qv, qs)) =
                    canonicalize_irreducible_quad_divisor(tables, b0, b1, &v_mod, ops)
                {
                    quad_lp_opt = Some((
                        LpKey::Quad2 {
                            q0: b0 as u32,
                            q1: b1 as u32,
                            vc0: qv[0] as u32,
                            vc1: qv[1] as u32,
                        },
                        qs,
                    ));
                } else {
                    continue;
                }
            }
            _ => continue,
        }

        let mut fb_map: HashMap<usize, u128> = HashMap::new();
        let k_t = b_t.deg();
        let m_p0 = (2 * k_t + 6 - d_r) as u64;
        let reg_w = mr.mul(u128::from(m_p0) % mr.r, inv2_mod_r, ops);
        if reg_w != 0 {
            fb_map.insert(efb.reg_col, reg_w);
        }

        let mut lps: Vec<(usize, i8)> = Vec::with_capacity(2);
        if let Some((qkey, qsign)) = quad_lp_opt {
            if roots_x
                .iter()
                .any(|&xr| xr != 0 && efb.x_ev_to_col[xr as usize] == u16::MAX)
            {
                continue;
            }
            if qsign != 0 {
                let lp_id = intern_lp(lp_map, qkey);
                lps.push((lp_id, qsign));
            }
        }
        let mut lp_ok = true;
        for &xr in &roots_x {
            if xr == 0 {
                continue;
            }
            let yr = v_mod.eval(xr, fp, ops);
            let sgn: i8 = if yr <= half { 1 } else { -1 };
            let col = efb.x_ev_to_col[xr as usize];
            if col != u16::MAX {
                let dw = if sgn > 0 { 1 } else { mr.r - 1 };
                let e = fb_map.entry(col as usize).or_insert(0);
                *e = mr.add(*e, dw, ops);
            } else {
                if lps.len() >= 2 {
                    lp_ok = false;
                    break;
                }
                let lp_id = intern_lp(lp_map, LpKey::Deg1(xr as u32));
                lps.push((lp_id, sgn));
            }
        }
        if !lp_ok {
            continue;
        }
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
            continue;
        }
        let mut fb_vec: Vec<(usize, u128)> = fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
        fb_vec.sort_unstable_by_key(|&(c, _)| c);
        seen_pade.insert(key);
        out.push(Relation {
            fb: fb_vec,
            lps: merged_lps,
            alpha: alpha_mod,
            beta: beta_mod,
        });
    }
    out
}

/// **Lead R3-L2**: End-to-end coordinate-only Pure-IC HECDLP solver fusing Split-Even (`Y^2 = F_{10}(X)`)
/// degree-`<= 4` Pade cancellation (`D_inf = [inf_+] - [inf_-]`) with binary-reflected Gray-code
/// `0..2 fmul`/FB-point stepping, `Quad-1LP` + `Deg1-2LP` harvesting, 1-divisor Half-GCD Pade pencil
/// descent, and Lead R3-L4 Block Wiedemann (`b = 4`).
pub fn solve_r3_l2_fused_split_even_gray_ic(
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
    let efb = even.build_even_fb(curve, &tables, nb_total, true, &mut setup_ops);
    let n_aff = efb.xs_ev.len();
    let n_fb_total = n_aff + 1;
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
            active_lp_ids: Vec::new(),
            eliminated_rules: Vec::new(),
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
    let fp = &even.fp;
    let mut rng = Rng64::new(seed ^ 0x5233_4C32_4556_4752);
    let mut scratch = SlopeSieveScratch::new(curve.p());
    let mut seen_rs: HashSet<[u64; 4]> = HashSet::new();
    let mut seen_pade: HashSet<[u64; 7]> = HashSet::new();
    let mut lp_map: HashMap<LpKey, usize> = HashMap::new();
    let mut dsu = LpGraphDsu::new();
    let mut telem = PadeSolveTelemetry::default();
    let mut rels: Vec<Relation> = Vec::new();

    let target_cycles = n_fb_total + 18;
    let mut tau_plus = vec![0u64; n_aff];
    let mut tau_minus = vec![0u64; n_aff];

    // Stage 1: Fused Split-Even Degree-<=4 Binary-Reflected Gray-Code Pade Norm Sieve!
    // Zero per-block Lagrange interpolation, zero Horner evaluations, and zero batch inversions!
    let mut block_idx = 0usize;
    while dsu.cycles < target_cycles && block_idx < 8192 {
        let i1 = block_idx % n_aff;
        let mut i2 = (rng.next_u64() as usize) % n_aff;
        while i2 == i1 {
            i2 = (i2 + 1) % n_aff;
        }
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
        block_idx += 1;

        let x1 = efb.xs_ev[i1];
        let x2 = efb.xs_ev[i2];
        let delta1 = if s1 > 0 {
            efb.delta_plus[i1]
        } else {
            efb.delta_minus[i1]
        };
        let delta2 = if s2 > 0 {
            efb.delta_plus[i2]
        } else {
            efb.delta_minus[i2]
        };

        let row_i1 = i1 * n_aff;
        let row_i2 = i2 * n_aff;
        // k_12 = (delta_2 - delta_1) * (x_2 - x_1)^{-1}, r_2(X) = r2_c0 + k_12 * X:
        let k12 = fp.mul(
            fp.sub(delta2, delta1, &mut relation_ops),
            efb.inv_dx[row_i1 + i2],
            &mut relation_ops,
        );
        let r2_c0 = fp.sub(
            delta1,
            fp.mul(k12, x1, &mut relation_ops),
            &mut relation_ops,
        );

        for c in 0..n_aff {
            if c == i1 || c == i2 {
                continue;
            }
            let r2_xc = fp.add(
                r2_c0,
                fp.mul(k12, efb.xs_ev[c], &mut relation_ops),
                &mut relation_ops,
            );
            let inv_u2_c = fp.mul(
                efb.inv_dx[row_i1 + c],
                efb.inv_dx[row_i2 + c],
                &mut relation_ops,
            );
            tau_plus[c] = fp.mul(
                fp.sub(efb.delta_plus[c], r2_xc, &mut relation_ops),
                inv_u2_c,
                &mut relation_ops,
            );
            tau_minus[c] = if efb.ys_ev[c] == 0 {
                tau_plus[c]
            } else {
                fp.mul(
                    fp.sub(efb.delta_minus[c], r2_xc, &mut relation_ops),
                    inv_u2_c,
                    &mut relation_ops,
                )
            };
        }
        let inv_u2_w0 = fp.mul(
            efb.neg_inv_x_ev[i1],
            efb.neg_inv_x_ev[i2],
            &mut relation_ops,
        );
        let tau_w0 = fp.mul(
            fp.sub(efb.delta_w0, r2_c0, &mut relation_ops),
            inv_u2_w0,
            &mut relation_ops,
        );

        // Build candidate signed list of third base points `(d, s3)` (`d not in {i1, i2}`) and step
        // in true binary-reflected Gray-code order `gray = g_step ^ (g_step >> 1)`!
        let mut signed_cands: Vec<(usize, i8)> = Vec::with_capacity(2 * (n_aff - 2));
        let start_d = (rng.next_u64() as usize) % n_aff;
        for off in 0..n_aff {
            let d = (start_d + off) % n_aff;
            if d == i1 || d == i2 {
                continue;
            }
            signed_cands.push((d, 1));
            if efb.ys_ev[d] != 0 {
                signed_cands.push((d, -1));
            }
        }
        let gray_window = signed_cands.len().min(16);
        if gray_window == 0 {
            continue;
        }
        let gray_cap = gray_window.next_power_of_two();
        let mut hit_pos_mask = 0u128;
        let mut hit_neg_mask = 0u128;
        let mut u2_opt: Option<Poly> = None;

        for g_step in 0..gray_cap {
            let gray_idx = g_step ^ (g_step >> 1);
            if gray_idx >= gray_window {
                continue;
            }
            let (d, s3) = signed_cands[gray_idx];
            if d < 128 {
                let bit = 1u128 << d;
                if s3 > 0 && (hit_pos_mask & bit) != 0 {
                    continue;
                }
                if s3 < 0 && (hit_neg_mask & bit) != 0 {
                    continue;
                }
            }

            let m_d = if s3 > 0 { tau_plus[d] } else { tau_minus[d] };
            scratch.next_line();
            telem.gray_lines_sieved += 1;

            // Free Weierstrass root W_0 = (0, 0) -> inf_odd = 0 at zero column cost:
            let s_w0 = fp.mul(
                fp.sub(tau_w0, m_d, &mut relation_ops),
                efb.neg_inv_x_ev[d],
                &mut relation_ops,
            );
            scratch.record_hit(s_w0, W0_SENTINEL_COL as usize);

            let row_d = d * n_aff;
            for c in 0..n_aff {
                if c == i1 || c == i2 || c == d {
                    continue;
                }
                let inv_diff = efb.inv_dx[row_d + c];
                let sp = fp.mul(
                    fp.sub(tau_plus[c], m_d, &mut relation_ops),
                    inv_diff,
                    &mut relation_ops,
                );
                scratch.record_hit(sp, c);
                if efb.ys_ev[c] != 0 {
                    let sm = fp.mul(
                        fp.sub(tau_minus[c], m_d, &mut relation_ops),
                        inv_diff,
                        &mut relation_ops,
                    );
                    scratch.record_hit(sm, c);
                }
            }

            // At `s = 0`, `deg(N_0 / u_3) <= 7 - 3 = 4 = g` directly, so `>= 2` FB hits already
            // leave a degree-`<= 2` cofactor (`0LP`, `1LP`, `Deg1-2LP`, or `Quad-1LP`)!
            let s0_bonus = scratch.stamp[0] == scratch.cur_gen && scratch.counts[0] == 2;
            if !s0_bonus && scratch.hot_bins.is_empty() {
                continue;
            }

            let u2 = *u2_opt.get_or_insert_with(|| {
                let lin1 = Poly::x_minus(x1, fp, &mut relation_ops);
                let lin2 = Poly::x_minus(x2, fp, &mut relation_ops);
                lin1.mul(&lin2, fp, &mut relation_ops)
            });
            let lin_d = Poly::x_minus(efb.xs_ev[d], fp, &mut relation_ops);
            let u3 = u2.mul(&lin_d, fp, &mut relation_ops);
            let r2_poly = Poly::from_slice(&[r2_c0, k12]);
            let r3_base = r2_poly.add(&u2.scale(m_d, fp, &mut relation_ops), fp, &mut relation_ops);

            let mut cand_bins = scratch.hot_bins.clone();
            if s0_bonus {
                cand_bins.push(0);
            }
            for s_param in cand_bins {
                let si = s_param as usize;
                let cnt = (scratch.counts[si] as usize).min(6);
                let hit_slice = scratch.hits[si];
                if let Some(rel) = extract_even_gray_bin_relation(
                    curve,
                    &even,
                    &tables,
                    &efb,
                    i1,
                    s1,
                    i2,
                    s2,
                    d,
                    s3,
                    &r3_base,
                    &u3,
                    s_param,
                    &hit_slice[..cnt],
                    inv2_mod_r,
                    &mr,
                    &mut seen_rs,
                    &mut lp_map,
                    &mut telem,
                    &mut verify_ops,
                    &mut relation_ops,
                ) {
                    for &(rc, rw) in &rel.fb {
                        if rc < n_aff && rc < 128 {
                            if rw == 1 {
                                hit_pos_mask |= 1u128 << rc;
                            } else if rw == r - 1 {
                                hit_neg_mask |= 1u128 << rc;
                            }
                        }
                    }
                    dsu.add_relation_lps(&rel.lps);
                    rels.push(rel);
                }
            }
            if dsu.cycles >= target_cycles {
                break;
            }
        }
    }

    // Stage 2: 1-Divisor Half-GCD Pade Linear-Pencil Anchor & Target Descent!
    let mut descent_rng = Rng64::new(seed ^ 0x4556_4E44_4553_4333);
    for is_target in [false, true] {
        let mut alpha = 1 + descent_rng.gen_range_u128(r - 1);
        let mut cur = curve.scalar_mul(d1, alpha, &mut relation_ops);
        if is_target {
            cur = curve.add(&cur, d2, &mut relation_ops);
        }
        let beta_mod = u128::from(is_target);
        let mut got = 0usize;

        for _step in 0..2048 {
            if let Some((u_ev, v_ev)) = even.odd_divisor_to_even_uv(curve, &cur, &mut relation_ops)
            {
                let pade_cands = even.pade_residuals_deg4(&u_ev, &v_ev, &mut relation_ops);
                for cand in &pade_cands {
                    if let Some(rel) = try_harvest_pade_candidate(
                        &even,
                        &tables,
                        &efb,
                        cand,
                        &[],
                        alpha,
                        beta_mod,
                        inv2_mod_r,
                        &mr,
                        &mut seen_pade,
                        &mut lp_map,
                        &mut telem,
                        &mut relation_ops,
                    ) {
                        if dsu.would_form_cycle(&rel.lps) {
                            dsu.add_relation_lps(&rel.lps);
                            rels.push(rel);
                            got += 1;
                            if got >= 2 {
                                break;
                            }
                        }
                    }
                }
                if got >= 2 {
                    break;
                }
                // Sieve the 1-parameter Half-GCD Pade pencil across all `t in F_p` on `(u_ev, v_ev)`!
                if pade_cands.len() >= 2 {
                    let pencil_rels = sieve_even_pade_pencil_on_divisor(
                        &even,
                        &tables,
                        &efb,
                        &u_ev,
                        &pade_cands[0],
                        &pade_cands[1],
                        alpha,
                        beta_mod,
                        inv2_mod_r,
                        &mr,
                        &mut scratch,
                        &mut seen_pade,
                        &mut lp_map,
                        &mut telem,
                        &mut relation_ops,
                    );
                    for rel in pencil_rels {
                        if dsu.would_form_cycle(&rel.lps) {
                            dsu.add_relation_lps(&rel.lps);
                            rels.push(rel);
                            got += 1;
                            if got >= 2 {
                                break;
                            }
                        }
                    }
                    if got >= 2 {
                        break;
                    }
                }
            }
            cur = curve.add(&cur, d1, &mut relation_ops);
            alpha = mr.add(alpha, 1, &mut relation_ops);
        }
    }

    // Stage 3: Bounded-D_cap 2-core contraction + Lead R3-L4 Block Wiedemann (b = 4)!
    let n_lp = lp_map.len();
    let core = build_bounded_2core(&rels, n_fb_total, n_lp, true, true, d_cap, &mr, &mut la_ops);
    let (d_hat, _) = block_wiedemann_target_ratio_b4(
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

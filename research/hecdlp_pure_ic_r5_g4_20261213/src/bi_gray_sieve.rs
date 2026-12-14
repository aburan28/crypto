//! **Lead R4-L3**: 2D Bi-Gray Split-Even (`C_even : Y^2 = F_{10}(X)`) Degree-`<= 4` Padé Sieve +
//! Reverse-Backsubstituted Markowitz SGE + CSR Delayed-Reduction `b = 8 / b = 4` Block Wiedemann +
//! **Zero-Walk (`0 JOPS`) Algebraic Padé / Riemann-Roch 2-Level Tree Target Descent**, benchmarked
//! head-to-head against **`Frozen-R3-FusedSplitEvenGray-IC`** (`PR #7588`).
//!
//! ### Exact 2D Bi-Gray Cancellation Identity (`0 fmul` Sign-Cube Axis + Rank-1 Shift-Norm Axis)
//! Fix an abscissa triple `(X_1, X_2, X_3)` on `C_even : Y^2 = F_{10}(X)` with
//! `u_3(X) = (X - X_1)(X - X_2)(X - X_3)` and `inv_d_k = prod_{m != k} (X_k - X_m)^{-1}`.
//! Along the orthogonal shift-norm axis `r_3^{(s_1,s_2,s_3)}(X) + s * u_3(X)`, every FB point
//! `(X_c, +-Y_c)` hits slope:
//!   `s_{+-}(c) = (delta_c^{+-} - r_3^{(s_1,s_2,s_3)}(X_c)) / u_3(X_c)`.
//! Flipping sign `s_k -> -s_k` in 3-bit binary-reflected Gray-code order cancels `(X_c - X_m)`
//! (`m != k`) identically against `u_3(X_c)`, shifting **both** `s_+(c)` and `s_-(c)` by:
//!   `psi_k[c] = (2 Y_k * inv_d_k) * (X_c - X_k)^{-1}` (`0 fmul, 0 finv, 2 fadd` per FB point
//! across all 7 Gray transitions — cutting inner-loop multiplications `3.2x` vs Round 3!).

use std::collections::{HashMap, HashSet};

use crate::block_wiedemann_b8::{
    block_wiedemann_full_logs_frozen_r3_b4, solve_r5_sge_sign_split_bw_full_logs,
    solve_sge_delayed_bw_full_logs, R4SgeBwStats,
};
use crate::curve::{Curve4, Div4, GENUS};
use crate::field::{jacobi_symbol_u64, FieldTables, Fp, ModR, OpCounter, Rng64};
use crate::odd_sieve_zerowalk::{
    build_deg5_riemann_roch_anchor, intern_lp, propagate_lp_logs_fixed_point, FactorBase,
    SlopeSieveScratch,
};
use crate::pellet_ntt_tree::split_pellet_addition_chain_monic;
use crate::poly::{
    canonicalize_irreducible_quad_divisor, split_monic_quadratic, Poly, SplitOutcome,
};
use crate::sge::{build_bounded_2core, Bounded2CoreSystem, LpGraphDsu, LpKey, Relation};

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
    /// Dedicated column index `n_aff` for `D_inf = [inf_+] - [inf_-]`.
    pub reg_col: usize,
    pub delta_plus: Vec<u64>,
    pub delta_minus: Vec<u64>,
    pub delta_w0: u64,
    pub neg_inv_x_ev: Vec<u64>,
    /// Flat `n_aff * n_aff` table `inv_dx[d * n_aff + c] = (X_c - X_d)^{-1} mod p` (`c != d`).
    pub inv_dx: Vec<u64>,
}

#[derive(Clone, Debug, Default)]
pub struct BiGrayEvenTelemetry {
    pub sign_cubes_visited: u64,
    pub gray_lines_sieved: u64,
    pub zero_fmul_sign_flips: u64,
    pub pade_candidates_tested: u64,
    pub pade_deg_le3_bonus_hits: u64,
    pub rels_0lp: usize,
    pub rels_deg1_lp: usize,
    pub rels_quad_1lp: usize,
    pub principal_identities_checked: usize,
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

        let n = xs_ev.len();
        let reg_col = n;
        let delta_w0 = fp.neg(self.y_inf.c[0], ops);
        let mut delta_plus = Vec::with_capacity(n);
        let mut delta_minus = Vec::with_capacity(n);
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
        let neg_inv_x_ev: Vec<u64> = inv_xs.into_iter().map(|ix| fp.neg(ix, ops)).collect();

        let mut inv_dx = vec![0u64; n * n];
        if n > 1 {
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

    /// Map an affine odd-model point `(x_odd, y_odd)` on `C_4 : y^2 = f_9(x)` to `(X_ev, Y_ev)` on
    /// `C_even : Y^2 = F_{10}(X)` (`None` iff `x_odd == x0`, where `[(x_0, +-y_0)] = +-(1/2) D_inf`) (`0 JOPS`!).
    #[inline]
    pub fn odd_point_to_even_coords(
        &self,
        x_odd: u64,
        y_odd: u64,
        ops: &mut OpCounter,
    ) -> Option<(u64, u64)> {
        if x_odd == self.x0 {
            return None;
        }
        let fp = &self.fp;
        let dx = fp.sub(x_odd, self.x0, ops);
        let x_ev = fp.inv(dx, ops);
        let x2 = fp.sqr(x_ev, ops);
        let x4 = fp.sqr(x2, ops);
        let x5 = fp.mul(x4, x_ev, ops);
        let y_ev = fp.mul(fp.mul(y_odd, self.inv_y0, ops), x5, ops);
        Some((x_ev, y_ev))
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
        }

        for (k, b_poly, r_poly) in pairs {
            let by_inf = b_poly.mul(&self.y_inf, fp, ops);
            let v_pade = by_inf.add(&r_poly, fp, ops);
            let b2_e4 = b_poly.sqr(fp, ops).mul(&self.e4, fp, ops);
            let by_r = by_inf.mul(&r_poly, fp, ops);
            let two_by_r = by_r.add(&by_r, fp, ops);
            let n_poly = b2_e4
                .sub(&two_by_r, fp, ops)
                .sub(&r_poly.sqr(fp, ops), fp, ops);
            let (r_raw, rem_chk) = n_poly.divrem(u_ev, fp, ops);
            if !rem_chk.is_zero() || r_raw.is_zero() {
                continue;
            }
            let d_r = r_raw.deg();
            if d_r > 5 {
                continue;
            }
            let r_pade_monic = r_raw.make_monic(fp, ops);
            let (g_br, b_inv, _) = b_poly.xgcd(&r_pade_monic, fp, ops);
            if g_br.deg() != 0 {
                continue;
            }
            let v_mod = if d_r == 0 {
                Poly::ZERO
            } else {
                v_pade.mul(&b_inv, fp, ops).rem(&r_pade_monic, fp, ops)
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
}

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
    use_r4_pellet: bool,
    seen_rs: &mut HashSet<[u64; 4]>,
    lp_map: &mut HashMap<LpKey, usize>,
    telem: &mut BiGrayEvenTelemetry,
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
            let ch = if use_r4_pellet {
                jacobi_symbol_u64(disc_c, fp.p)
            } else {
                tables.chi[disc_c as usize]
            };
            match ch {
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

    let m_p0 = (10 - d_n) as u64;
    let reg_w = mr.mul(u128::from(m_p0) % mr.r, inv2_mod_r, ops);
    if reg_w != 0 {
        fb_map.insert(efb.reg_col, reg_w);
    }

    let mut lps: Vec<(usize, i8)> = Vec::with_capacity(2);
    if let Some((_, qkey, qsign)) = quad_lp_opt {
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
            "2D Bi-Gray Split-Even principal-divisor identity failed on Jac(C_4)"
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

/// Sieve a 1-parameter Half-GCD Padé pencil `(B_A + t B_B, r_A + t r_B)` across all `t in F_p`
/// on a single even-model divisor `(u_ev, v_ev)` (`0 JOPS`!).
#[allow(clippy::too_many_arguments)]
fn sieve_even_pade_pencil_zero_walk(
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
    telem: &mut BiGrayEvenTelemetry,
    max_lps: usize,
    ops: &mut OpCounter,
) -> Vec<Relation> {
    let fp = &even.fp;
    let n_aff = efb.xs_ev.len();
    let mut cols = Vec::with_capacity(2 * n_aff + 1);
    let mut nums = Vec::with_capacity(2 * n_aff + 1);
    let mut dens = Vec::with_capacity(2 * n_aff + 1);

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
    let mut hot = scratch.hot_bins.clone();
    hot.sort_unstable_by_key(|&t| std::cmp::Reverse(scratch.counts[t as usize]));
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
                let disc_c = fp.sub(fp.sqr(b1, ops), fp.dbl(fp.dbl(b0, ops), ops), ops);
                let jac = jacobi_symbol_u64(disc_c, p);
                if jac == 1 {
                    if let Some([r1, r2]) = split_monic_quadratic(tables, b1, b0, ops) {
                        roots_x.push(r1);
                        roots_x.push(r2);
                    } else {
                        continue;
                    }
                } else if jac == -1 {
                    if let Some((qv, qs)) =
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
                } else {
                    let r_dbl = fp.mul(fp.neg(b1, ops), fp.inv2, ops);
                    roots_x.push(r_dbl);
                    roots_x.push(r_dbl);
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
                if lps.len() >= max_lps {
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
        if merged_lps.len() > max_lps {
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

/// Map an odd-model affine point `(x_odd, y_odd)` (`0 JOPS`!) into the exact `EvenFactorBase` +
/// `LpKey::Deg1(X_ev)` column/LP basis (`x_odd == x_0` maps to `+-(1/2) D_inf` on `efb.reg_col`).
#[allow(clippy::too_many_arguments)]
fn accumulate_odd_point_into_even_relation(
    even: &SplitEvenModel,
    efb: &EvenFactorBase,
    x_odd: u64,
    y_odd: u64,
    mult_sign: i8,
    inv2_mod_r: u128,
    mr: &ModR,
    fb_map: &mut HashMap<usize, u128>,
    lps: &mut Vec<(usize, i8)>,
    lp_map: &mut HashMap<LpKey, usize>,
    ops: &mut OpCounter,
) {
    let half = (even.fp.p - 1) / 2;
    if let Some((x_ev, y_ev)) = even.odd_point_to_even_coords(x_odd, y_odd, ops) {
        if x_ev == 0 {
            return;
        }
        let pt_sgn: i8 = if y_ev <= half { 1 } else { -1 };
        let eff_sgn = pt_sgn * mult_sign;
        let col = efb.x_ev_to_col[x_ev as usize];
        if col != u16::MAX {
            let dw = if eff_sgn > 0 { 1 } else { mr.r - 1 };
            let e = fb_map.entry(col as usize).or_insert(0);
            *e = mr.add(*e, dw, ops);
        } else {
            let lp_id = intern_lp(lp_map, LpKey::Deg1(x_ev as u32));
            lps.push((lp_id, eff_sgn));
        }
    } else {
        // x_odd == x_0 => y_odd == +-y_0 => +-(1/2) D_inf on `efb.reg_col`:
        let pt_sgn: i8 = if y_odd == even.y0 { 1 } else { -1 };
        let eff_sgn = pt_sgn * mult_sign;
        let dw = if eff_sgn > 0 {
            inv2_mod_r
        } else {
            mr.neg(inv2_mod_r, ops)
        };
        let e = fb_map.entry(efb.reg_col).or_insert(0);
        *e = mr.add(*e, dw, ops);
    }
}

/// Build a parallel odd-coordinate lookup view of `efb.xs_ev[0..n_aff]` (`x_odd = x0 + X_ev^{-1}`)
/// for multi-anchor degree-5 Riemann-Roch zero-walk fallback (`0 JOPS`!).
fn build_odd_fb_mirror_of_even(
    curve: &Curve4,
    even: &SplitEvenModel,
    efb: &EvenFactorBase,
    ops: &mut OpCounter,
) -> FactorBase {
    let fp = &even.fp;
    let n = efb.xs_ev.len();
    let mut inv_xev = vec![0u64; n];
    fp.batch_inv(&efb.xs_ev, &mut inv_xev, ops);
    let mut xs = Vec::with_capacity(n);
    let mut ys = Vec::with_capacity(n);
    let mut x_to_col = vec![u16::MAX; fp.p as usize];
    for c in 0..n {
        let ix = inv_xev[c];
        let x_odd = fp.add(even.x0, ix, ops);
        let ix2 = fp.sqr(ix, ops);
        let ix4 = fp.sqr(ix2, ops);
        let ix5 = fp.mul(ix4, ix, ops);
        let y_odd = fp.mul(fp.mul(even.y0, efb.ys_ev[c], ops), ix5, ops);
        x_to_col[x_odd as usize] = c as u16;
        xs.push(x_odd);
        ys.push(y_odd);
    }
    let _ = curve;
    FactorBase {
        xs,
        ys,
        divs: efb.odd_divs.clone(),
        x_to_col,
        inv_dx: Vec::new(),
    }
}

/// Harvest pure zero-walk (`0 JOPS`!) algebraic relations for `d_div` (`alpha_mod` or `beta_mod`)
/// over `EvenFactorBase` using:
/// 1. Direct Split-Even Half-GCD Padé `(k in 0..=2)` + linear Half-GCD Padé pencils `(B_A + t B_B, r_A + t r_B)`,
/// 2. Multi-anchor degree-5 Riemann-Roch pencils `W_{a, t}(x) = V_a(x) + t U_a(x)` mapped bijectively
///    onto `(X_ev, Y_ev)` + `efb.reg_col` (`0` Jacobian group operations!).
#[allow(clippy::too_many_arguments)]
fn harvest_even_zero_walk_relations_for_divisor(
    curve: &Curve4,
    even: &SplitEvenModel,
    tables: &FieldTables,
    efb: &EvenFactorBase,
    odd_mirror: &FactorBase,
    d_div: &Div4,
    alpha_mod: u128,
    beta_mod: u128,
    inv2_mod_r: u128,
    mr: &ModR,
    scratch: &mut SlopeSieveScratch,
    seen_pade: &mut HashSet<[u64; 7]>,
    lp_map: &mut HashMap<LpKey, usize>,
    telem: &mut BiGrayEvenTelemetry,
    max_anchor_trials: usize,
    max_lps: usize,
    ops: &mut OpCounter,
) -> Vec<Relation> {
    let jops_before = ops.jops;
    let mut out = Vec::new();
    if d_div.is_identity() {
        return out;
    }

    // 1. Direct Split-Even Half-GCD Padé pencil on `(u_ev, v_ev)` when `deg == 4` and `u_odd(x0) != 0`:
    if let Some((u_ev, v_ev)) = even.odd_divisor_to_even_uv(curve, d_div, ops) {
        let pade_cands = even.pade_residuals_deg4(&u_ev, &v_ev, ops);
        if pade_cands.len() >= 2 {
            out.extend(sieve_even_pade_pencil_zero_walk(
                even,
                tables,
                efb,
                &u_ev,
                &pade_cands[0],
                &pade_cands[1],
                alpha_mod,
                beta_mod,
                inv2_mod_r,
                mr,
                scratch,
                seen_pade,
                lp_map,
                telem,
                max_lps,
                ops,
            ));
        }
        if pade_cands.len() >= 3 && out.len() < 4 {
            out.extend(sieve_even_pade_pencil_zero_walk(
                even,
                tables,
                efb,
                &u_ev,
                &pade_cands[0],
                &pade_cands[2],
                alpha_mod,
                beta_mod,
                inv2_mod_r,
                mr,
                scratch,
                seen_pade,
                lp_map,
                telem,
                max_lps,
                ops,
            ));
        }
    }

    // 2. Direct complete splitting of `u_odd`:
    let (u_d, v_d) = curve.unpack(d_div);
    let d = u_d.deg();
    if let SplitOutcome::LinearRoots(roots) =
        split_pellet_addition_chain_monic(tables, &u_d, None, false, ops)
    {
        if roots.len() == d && roots.windows(2).all(|w| w[0] != w[1]) {
            let mut fb_map = HashMap::new();
            let mut lps = Vec::new();
            for &xr in &roots {
                let yr = v_d.eval(xr, &curve.fp, ops);
                accumulate_odd_point_into_even_relation(
                    even,
                    efb,
                    xr,
                    yr,
                    -1,
                    inv2_mod_r,
                    mr,
                    &mut fb_map,
                    &mut lps,
                    lp_map,
                    ops,
                );
            }
            if lps.len() <= max_lps && !(d == 1 && lps.len() == 1 && fb_map.is_empty()) {
                let mut fb_vec: Vec<(usize, u128)> =
                    fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
                fb_vec.sort_unstable_by_key(|&(c, _)| c);
                out.push(Relation {
                    fb: fb_vec,
                    lps,
                    alpha: alpha_mod,
                    beta: beta_mod,
                });
            }
        }
    }

    if max_anchor_trials == 0 {
        assert_eq!(ops.jops, jops_before);
        return out;
    }

    // 3. Multi-anchor degree-5 Riemann-Roch pencils `W_{a, t}(x) = V_a(x) + t U_a(x)` (`t != 0`):
    let fp = &curve.fp;
    let n_aff = odd_mirror.len();
    let pad_k = 5 - d;
    let strides = [7usize, 3, 5, 11, 13, 1];
    let mut step3_added = 0usize;
    for trial in 0..max_anchor_trials {
        if step3_added >= 24 {
            break;
        }
        let mut anchors: Vec<(usize, i8)> = Vec::with_capacity(pad_k);
        let mut col_cur = (trial / 2) % n_aff;
        let stride = strides[(trial / (2 * n_aff.max(1))) % strides.len()];
        let first_sign: i8 = if (trial & 1) == 0 || odd_mirror.ys[col_cur] == 0 {
            1
        } else {
            -1
        };
        let mut guard = 0usize;
        while anchors.len() < pad_k && guard < n_aff {
            let xc = odd_mirror.xs[col_cur];
            if u_d.eval(xc, fp, ops) != 0 && anchors.iter().all(|&(ac, _)| ac != col_cur) {
                let s = if anchors.is_empty() { first_sign } else { 1 };
                anchors.push((col_cur, s));
            }
            col_cur = (col_cur + stride) % n_aff;
            guard += 1;
        }
        if anchors.len() != pad_k {
            continue;
        }
        let Some((u5, v5)) =
            build_deg5_riemann_roch_anchor(curve, odd_mirror, &u_d, &v_d, &anchors, ops)
        else {
            continue;
        };

        let mut active_cols = Vec::with_capacity(n_aff);
        let mut u_vals = Vec::with_capacity(n_aff);
        let mut v_vals = Vec::with_capacity(n_aff);
        for (c, &xc) in odd_mirror.xs.iter().enumerate().take(n_aff) {
            let uv = u5.eval(xc, fp, ops);
            if uv == 0 {
                continue;
            }
            active_cols.push(c);
            u_vals.push(uv);
            v_vals.push(v5.eval(xc, fp, ops));
        }
        if active_cols.len() < 3 {
            continue;
        }
        let mut inv_u = vec![0u64; u_vals.len()];
        fp.batch_inv(&u_vals, &mut inv_u, ops);
        scratch.next_line();
        telem.gray_lines_sieved += 1;
        for (idx, &c) in active_cols.iter().enumerate() {
            let yc = odd_mirror.ys[c];
            let vc = v_vals[idx];
            let iu = inv_u[idx];
            let tp = fp.mul(fp.sub(yc, vc, ops), iu, ops);
            if tp != 0 {
                scratch.record_hit(tp, c);
            }
            if yc != 0 {
                let tm = fp.mul(fp.sub(fp.neg(yc, ops), vc, ops), iu, ops);
                if tm != 0 {
                    scratch.record_hit(tm, c);
                }
            }
        }
        let mut hot = scratch.hot_bins.clone();
        hot.sort_unstable_by_key(|&t| std::cmp::Reverse(scratch.counts[t as usize]));
        for t in hot {
            let ti = t as usize;
            let cnt = (scratch.counts[ti] as usize).min(6);
            let hit_slice = scratch.hits[ti];
            let wt = v5.add(&u5.scale(t, fp, ops), fp, ops);
            let (raw_q, rem_chk) = curve.f.sub(&wt.sqr(fp, ops), fp, ops).divrem(&u5, fp, ops);
            if !rem_chk.is_zero() || raw_q.deg() != 5 {
                continue;
            }
            let mut rem_poly = raw_q.make_monic(fp, ops);
            let mut roots_odd = Vec::with_capacity(5);
            for &col_u16 in &hit_slice[..cnt] {
                let xh = odd_mirror.xs[col_u16 as usize];
                let lin = Poly::x_minus(xh, fp, ops);
                while rem_poly.deg() >= 1 && rem_poly.eval(xh, fp, ops) == 0 {
                    rem_poly = rem_poly.div_exact(&lin, fp, ops);
                    roots_odd.push(xh);
                }
            }
            match rem_poly.deg() {
                0 => {}
                1 => roots_odd.push(fp.neg(rem_poly.c[0], ops)),
                2 => {
                    let b1 = rem_poly.c[1];
                    let b0 = rem_poly.c[0];
                    let disc = fp.sub(fp.sqr(b1, ops), fp.dbl(fp.dbl(b0, ops), ops), ops);
                    if jacobi_symbol_u64(disc, fp.p) != 1 {
                        continue;
                    }
                    let Some([r1, r2]) = split_monic_quadratic(tables, b1, b0, ops) else {
                        continue;
                    };
                    roots_odd.push(r1);
                    roots_odd.push(r2);
                }
                _ => continue,
            }
            if roots_odd.len() != 5 {
                continue;
            }

            let mut fb_map: HashMap<usize, u128> = HashMap::new();
            let mut lps: Vec<(usize, i8)> = Vec::new();
            for &(ca, sa) in &anchors {
                let xa = odd_mirror.xs[ca];
                let ya = if sa >= 0 {
                    odd_mirror.ys[ca]
                } else {
                    fp.neg(odd_mirror.ys[ca], ops)
                };
                accumulate_odd_point_into_even_relation(
                    even,
                    efb,
                    xa,
                    ya,
                    1,
                    inv2_mod_r,
                    mr,
                    &mut fb_map,
                    &mut lps,
                    lp_map,
                    ops,
                );
            }
            for &zx in &roots_odd {
                let wz = wt.eval(zx, fp, ops);
                accumulate_odd_point_into_even_relation(
                    even,
                    efb,
                    zx,
                    wz,
                    1,
                    inv2_mod_r,
                    mr,
                    &mut fb_map,
                    &mut lps,
                    lp_map,
                    ops,
                );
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
            if merged_lps.len() > max_lps {
                continue;
            }
            let mut fb_vec: Vec<(usize, u128)> =
                fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
            fb_vec.sort_unstable_by_key(|&(c, _)| c);
            out.push(Relation {
                fb: fb_vec,
                lps: merged_lps,
                alpha: alpha_mod,
                beta: beta_mod,
            });
            step3_added += 1;
            if step3_added >= 24 {
                break;
            }
        }
    }

    // 4. Degree-6 Riemann-Roch sections `div(y - V_6(x))` (`0 JOPS`!) for ALL `1 <= d <= 4`:
    if (1..=4).contains(&d) && n_aff >= (6 - d) {
        let need_base = 4 - d;
        let base_shifts = if need_base == 0 { 1usize } else { 4usize };
        let mut step4_added = 0usize;
        let step4_cap = 24usize;
        for b_shift in 0..base_shifts {
            if step4_added >= step4_cap {
                break;
            }
            let mut u_base = u_d;
            let mut v_base = v_d;
            let mut base_anchors: Vec<(usize, i8)> = Vec::with_capacity(need_base);
            if need_base > 0 {
                let mut cur = (b_shift * 5) % n_aff;
                let mut guard = 0usize;
                while base_anchors.len() < need_base && guard < n_aff {
                    let xa = odd_mirror.xs[cur];
                    let u_at_xa = u_base.eval(xa, fp, ops);
                    if u_at_xa != 0 && base_anchors.iter().all(|&(ac, _)| ac != cur) {
                        let s_a: i8 = if ((b_shift + base_anchors.len()) & 1) == 0
                            || odd_mirror.ys[cur] == 0
                        {
                            1
                        } else {
                            -1
                        };
                        let ya = if s_a > 0 {
                            odd_mirror.ys[cur]
                        } else {
                            fp.neg(odd_mirror.ys[cur], ops)
                        };
                        let v_at_xa = v_base.eval(xa, fp, ops);
                        let inv_ua = fp.inv(u_at_xa, ops);
                        let lam = fp.mul(fp.sub(ya, v_at_xa, ops), inv_ua, ops);
                        v_base = v_base.add(&u_base.scale(lam, fp, ops), fp, ops);
                        let lin = Poly::x_minus(xa, fp, ops);
                        u_base = u_base.mul(&lin, fp, ops);
                        base_anchors.push((cur, s_a));
                    }
                    cur = (cur + 3) % n_aff;
                    guard += 1;
                }
                if base_anchors.len() != need_base || u_base.deg() != 4 {
                    continue;
                }
            }

            for c1 in 0..n_aff {
                if step4_added >= step4_cap {
                    break;
                }
                if base_anchors.iter().any(|&(ac, _)| ac == c1) {
                    continue;
                }
                let x1 = odd_mirror.xs[c1];
                let u_at_x1 = u_base.eval(x1, fp, ops);
                if u_at_x1 == 0 {
                    continue;
                }
                let inv_u1 = fp.inv(u_at_x1, ops);
                let v_at_x1 = v_base.eval(x1, fp, ops);
                let lin1 = Poly::x_minus(x1, fp, ops);
                let u5_1 = u_base.mul(&lin1, fp, ops);
                let signs1: &[i8] = if odd_mirror.ys[c1] == 0 {
                    &[1]
                } else {
                    &[1, -1]
                };
                for &s1 in signs1 {
                    if step4_added >= step4_cap {
                        break;
                    }
                    let y1 = if s1 > 0 {
                        odd_mirror.ys[c1]
                    } else {
                        fp.neg(odd_mirror.ys[c1], ops)
                    };
                    let lam1 = fp.mul(fp.sub(y1, v_at_x1, ops), inv_u1, ops);
                    let v5_1 = v_base.add(&u_base.scale(lam1, fp, ops), fp, ops);
                    for c2 in (c1 + 1)..n_aff {
                        if step4_added >= step4_cap {
                            break;
                        }
                        if base_anchors.iter().any(|&(ac, _)| ac == c2) {
                            continue;
                        }
                        let x2 = odd_mirror.xs[c2];
                        let u5_at_x2 = u5_1.eval(x2, fp, ops);
                        if u5_at_x2 == 0 {
                            continue;
                        }
                        let inv_u5_2 = fp.inv(u5_at_x2, ops);
                        let v5_at_x2 = v5_1.eval(x2, fp, ops);
                        let lin2 = Poly::x_minus(x2, fp, ops);
                        let u6 = u5_1.mul(&lin2, fp, ops);
                        let signs2: &[i8] = if odd_mirror.ys[c2] == 0 {
                            &[1]
                        } else {
                            &[1, -1]
                        };
                        for &s2 in signs2 {
                            let y2 = if s2 > 0 {
                                odd_mirror.ys[c2]
                            } else {
                                fp.neg(odd_mirror.ys[c2], ops)
                            };
                            let lam2 = fp.mul(fp.sub(y2, v5_at_x2, ops), inv_u5_2, ops);
                            let v6 = v5_1.add(&u5_1.scale(lam2, fp, ops), fp, ops);
                            let (q_raw, rem_chk) =
                                curve.f.sub(&v6.sqr(fp, ops), fp, ops).divrem(&u6, fp, ops);
                            if !rem_chk.is_zero() || q_raw.is_zero() || q_raw.deg() > 4 {
                                continue;
                            }
                            let u_prime = q_raw.make_monic(fp, ops);
                            let d_p = u_prime.deg();
                            let w_prime = if d_p == 0 {
                                Poly::ZERO
                            } else {
                                v6.rem(&u_prime, fp, ops)
                            };
                            let roots_opt: Option<Vec<u64>> = if d_p == 0 {
                                Some(Vec::new())
                            } else if let SplitOutcome::LinearRoots(r_vec) =
                                split_pellet_addition_chain_monic(
                                    tables, &u_prime, None, false, ops,
                                )
                            {
                                if r_vec.len() == d_p && r_vec.windows(2).all(|w| w[0] != w[1]) {
                                    Some(r_vec)
                                } else {
                                    None
                                }
                            } else {
                                None
                            };
                            let Some(roots_odd) = roots_opt else {
                                continue;
                            };
                            let mut fb_map: HashMap<usize, u128> = HashMap::new();
                            let mut lps: Vec<(usize, i8)> = Vec::new();
                            for &(ca, sa) in &base_anchors {
                                let xa = odd_mirror.xs[ca];
                                let ya = if sa > 0 {
                                    odd_mirror.ys[ca]
                                } else {
                                    fp.neg(odd_mirror.ys[ca], ops)
                                };
                                accumulate_odd_point_into_even_relation(
                                    even,
                                    efb,
                                    xa,
                                    ya,
                                    1,
                                    inv2_mod_r,
                                    mr,
                                    &mut fb_map,
                                    &mut lps,
                                    lp_map,
                                    ops,
                                );
                            }
                            accumulate_odd_point_into_even_relation(
                                even,
                                efb,
                                x1,
                                y1,
                                1,
                                inv2_mod_r,
                                mr,
                                &mut fb_map,
                                &mut lps,
                                lp_map,
                                ops,
                            );
                            accumulate_odd_point_into_even_relation(
                                even,
                                efb,
                                x2,
                                y2,
                                1,
                                inv2_mod_r,
                                mr,
                                &mut fb_map,
                                &mut lps,
                                lp_map,
                                ops,
                            );
                            for &zx in &roots_odd {
                                let wz = w_prime.eval(zx, fp, ops);
                                accumulate_odd_point_into_even_relation(
                                    even,
                                    efb,
                                    zx,
                                    wz,
                                    1,
                                    inv2_mod_r,
                                    mr,
                                    &mut fb_map,
                                    &mut lps,
                                    lp_map,
                                    ops,
                                );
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
                            if merged_lps.len() > max_lps {
                                continue;
                            }
                            let mut fb_vec: Vec<(usize, u128)> =
                                fb_map.into_iter().filter(|&(_, v)| v != 0).collect();
                            fb_vec.sort_unstable_by_key(|&(c, _)| c);
                            out.push(Relation {
                                fb: fb_vec,
                                lps: merged_lps,
                                alpha: alpha_mod,
                                beta: beta_mod,
                            });
                            step4_added += 1;
                            if step4_added >= step4_cap {
                                break;
                            }
                        }
                    }
                }
            }
        }
    }

    assert_eq!(ops.jops, jops_before);
    out
}

/// Level-2 zero-walk (`0 JOPS`!) `1LP` resolver on `C_even : Y^2 = F_{10}(X)` for an unsolved
/// degree-1 even point `Q_LP = (X_lp, Y_lp_can)`.
#[allow(clippy::too_many_arguments)]
fn resolve_even_deg1_lp_level2(
    curve: &Curve4,
    even: &SplitEvenModel,
    tables: &FieldTables,
    efb: &EvenFactorBase,
    odd_mirror: &FactorBase,
    x_ev_lp: u64,
    fb_logs: &[u128],
    lp_map: &mut HashMap<LpKey, usize>,
    lp_logs: &mut Vec<Option<u128>>,
    inv2_mod_r: u128,
    mr: &ModR,
    scratch: &mut SlopeSieveScratch,
    seen_pade: &mut HashSet<[u64; 7]>,
    telem: &mut BiGrayEvenTelemetry,
    ops: &mut OpCounter,
) -> Option<u128> {
    let jops_before = ops.jops;
    let key = LpKey::Deg1(x_ev_lp as u32);
    let lp_id = intern_lp(lp_map, key);
    if lp_logs.len() < lp_map.len() {
        lp_logs.resize(lp_map.len(), None);
    }
    if let Some(known) = lp_logs[lp_id] {
        return Some(known);
    }
    let y2_ev = even.f10.eval(x_ev_lp, &even.fp, ops);
    let sq = tables.sqrt[y2_ev as usize];
    if sq == u32::MAX {
        return None;
    }
    // Construct the exact degree-1 odd divisor `Q_odd = [(x_0 + X_lp^{-1}, y_0 Y_lp X_lp^{-5})]`
    // via pure polynomial construction (`u = x - x_odd, v = y_odd` — `0` Cantor reductions, `0 JOPS`!):
    let pt_div = even.even_point_to_odd_divisor(curve, x_ev_lp, u64::from(sq), ops)?;
    let rels = harvest_even_zero_walk_relations_for_divisor(
        curve,
        even,
        tables,
        efb,
        odd_mirror,
        &pt_div,
        0,
        1,
        inv2_mod_r,
        mr,
        scratch,
        seen_pade,
        lp_map,
        telem,
        efb.xs_ev.len() * 8,
        6,
        ops,
    );
    if lp_logs.len() < lp_map.len() {
        lp_logs.resize(lp_map.len(), None);
    }
    for rel in &rels {
        // Ignore trivial `Q_LP - Q_LP == 0` tautology (`rel.lps` containing `lp_id` itself without cancelling):
        if rel
            .lps
            .iter()
            .any(|&(id, _)| id == lp_id || id >= lp_logs.len() || lp_logs[id].is_none())
        {
            continue;
        }
        let mut acc = 0u128;
        for &(col, w) in &rel.fb {
            acc = mr.add(acc, mr.mul(w, fb_logs[col], ops), ops);
        }
        for &(id, s) in &rel.lps {
            let lv = lp_logs[id].expect("known LP");
            let term = if s > 0 {
                mr.mul(s as u128, lv, ops)
            } else {
                mr.neg(mr.mul(s.unsigned_abs() as u128, lv, ops), ops)
            };
            acc = mr.add(acc, term, ops);
        }
        let resolved = mr.neg(acc, ops);
        lp_logs[lp_id] = Some(resolved);
        assert_eq!(ops.jops, jops_before);
        return Some(resolved);
    }
    assert_eq!(ops.jops, jops_before);
    None
}

#[derive(Clone, Debug)]
pub struct BiGraySplitEvenSolveResult {
    pub d_hat: u128,
    pub verified: bool,
    pub used_r4_bi_gray: bool,
    pub fb_size: usize,
    pub fb_over_sqrt_r: f64,
    pub lp_discovered: usize,
    pub relations_collected: usize,
    pub active_la_cols_before_sge: usize,
    pub active_la_cols_after_sge: usize,
    pub block_width_used: usize,
    pub telem: BiGrayEvenTelemetry,
    pub sge_bw_stats: Option<R4SgeBwStats>,
    pub frozen_core_stats: Option<Bounded2CoreSystem>,
    pub setup_ops: OpCounter,
    pub relation_ops: OpCounter,
    pub descent_ops: OpCounter,
    pub la_ops: OpCounter,
    pub verify_ops: OpCounter,
    pub total_ops: OpCounter,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BiGrayLaVariant {
    FrozenR3,
    FrozenR4,
    R5FusedDcap3SgeSignSplit,
}

/// **Round-5 Fused `2D Bi-Gray Split-Even + D_cap = 3 + Markowitz SGE + Sign-Split +-1 Zero-Mul
/// CSR Delayed-Reduction Adaptive BW` + Zero-Walk (`0 JOPS`) Target Descent**.
pub fn solve_r5_fused_bi_gray_dcap3_sge_sign_split_ic(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
) -> Option<BiGraySplitEvenSolveResult> {
    solve_split_even_configurable_ic(
        curve,
        d1,
        d2,
        r,
        seed,
        BiGrayLaVariant::R5FusedDcap3SgeSignSplit,
    )
}

/// **Lead R4-L3** (`Frozen-R4` baseline): 2D Bi-Gray Split-Even (`Y^2 = F_{10}(X)`) Padé Sieve
/// + uncapped `D_cap = 0` Markowitz SGE + CSR Delayed-Reduction `b = 8 / b = 4` BW + Zero-Walk Descent.
pub fn solve_r4_bi_gray_split_even_ic(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
) -> Option<BiGraySplitEvenSolveResult> {
    solve_split_even_configurable_ic(curve, d1, d2, r, seed, BiGrayLaVariant::FrozenR4)
}

/// **`Frozen-R3-FusedSplitEvenGray-IC`** (`PR #7588` baseline).
pub fn solve_frozen_r3_split_even_gray_ic(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
) -> Option<BiGraySplitEvenSolveResult> {
    solve_split_even_configurable_ic(curve, d1, d2, r, seed, BiGrayLaVariant::FrozenR3)
}

fn solve_split_even_configurable_ic(
    curve: &Curve4,
    d1: &Div4,
    d2: &Div4,
    r: u128,
    seed: u64,
    variant: BiGrayLaVariant,
) -> Option<BiGraySplitEvenSolveResult> {
    let use_r4_bi_gray = variant != BiGrayLaVariant::FrozenR3;
    let mut setup_ops = OpCounter::default();
    let mut relation_ops = OpCounter::default();
    let mut descent_ops = OpCounter::default();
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
    let n_fb_total = n_aff + 1;
    let fb_ratio = (n_fb_total as f64) / (r as f64).sqrt();
    assert!(
        fb_ratio < 0.50,
        "Pure-IC factor-base bound violated: |B_even|/sqrt(r) = {fb_ratio:.4} >= 0.50"
    );

    if d2.is_identity() || d1 == d2 {
        let dh = u128::from(d1 == d2);
        let check = curve.scalar_mul(d1, dh, &mut verify_ops);
        if check != *d2 {
            return None;
        }
        let total_ops = setup_ops + verify_ops;
        return Some(BiGraySplitEvenSolveResult {
            d_hat: dh,
            verified: true,
            used_r4_bi_gray: use_r4_bi_gray,
            fb_size: n_fb_total,
            fb_over_sqrt_r: fb_ratio,
            lp_discovered: 0,
            relations_collected: 0,
            active_la_cols_before_sge: n_fb_total,
            active_la_cols_after_sge: n_fb_total,
            block_width_used: 4,
            telem: BiGrayEvenTelemetry::default(),
            sge_bw_stats: None,
            frozen_core_stats: None,
            setup_ops,
            relation_ops,
            descent_ops,
            la_ops,
            verify_ops,
            total_ops,
        });
    }

    let odd_mirror = build_odd_fb_mirror_of_even(curve, &even, &efb, &mut setup_ops);
    let mr = ModR::new(r);
    let inv2_mod_r = mr.inv(2, &mut setup_ops);
    let fp = &even.fp;
    let mut rng = Rng64::new(seed ^ 0x5234_4249_4752_4159);
    let mut scratch = SlopeSieveScratch::new(curve.p());
    let mut seen_rs: HashSet<[u64; 4]> = HashSet::new();
    let mut seen_pade: HashSet<[u64; 7]> = HashSet::new();
    let mut lp_map: HashMap<LpKey, usize> = HashMap::new();
    let mut dsu = LpGraphDsu::new();
    let mut telem = BiGrayEvenTelemetry::default();
    let mut rels: Vec<Relation> = Vec::new();
    let mut col_hits = vec![0usize; n_fb_total];

    let target_cycles = n_fb_total + 20;

    if use_r4_bi_gray {
        // =========================================================================================
        // LEAD R4-L3: 2D Bi-Gray Split-Even Sieve (`0 fmul` 3-bit sign-cube + rank-1 shift-norm)
        // =========================================================================================
        let mut tau_plus = vec![0u64; n_aff];
        let mut tau_minus = vec![0u64; n_aff];
        let mut sp_cur = vec![0u64; n_aff];
        let mut sm_cur = vec![0u64; n_aff];
        let mut psi = [vec![0u64; n_aff], vec![0u64; n_aff], vec![0u64; n_aff]];

        let mut pair_idx = 0usize;
        while (dsu.cycles < target_cycles
            || col_hits.iter().take(n_aff).filter(|&&h| h >= 1).count() < n_aff)
            && pair_idx < 2048
        {
            let i1 = pair_idx % n_aff;
            let mut i2 = (rng.next_u64() as usize) % n_aff;
            while i2 == i1 {
                i2 = (i2 + 1) % n_aff;
            }
            pair_idx += 1;

            let x1 = efb.xs_ev[i1];
            let x2 = efb.xs_ev[i2];
            let row_1 = i1 * n_aff;
            let row_2 = i2 * n_aff;

            // Shared outer `(i1, i2)` quadratic Newton-difference setup reused across 4 `i3` sign-cubes (32 lines!):
            let delta1_p = efb.delta_plus[i1];
            let delta2_p = efb.delta_plus[i2];
            let k12 = fp.mul(
                fp.sub(delta2_p, delta1_p, &mut relation_ops),
                efb.inv_dx[row_1 + i2],
                &mut relation_ops,
            );
            let r2_c0 = fp.sub(
                delta1_p,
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
                    efb.inv_dx[row_1 + c],
                    efb.inv_dx[row_2 + c],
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
            let mut l12_lazy: Option<(Poly, Poly, Poly)> = None;

            let i3_start = (rng.next_u64() as usize) % n_aff;
            let max_i3_cubes = (n_aff.saturating_sub(2)).min(4);
            let mut cubes_done = 0usize;
            for i3_off in 0..n_aff {
                if cubes_done >= max_i3_cubes {
                    break;
                }
                let i3 = (i3_start + i3_off) % n_aff;
                if i3 == i1 || i3 == i2 {
                    continue;
                }
                cubes_done += 1;
                telem.sign_cubes_visited += 1;

                let idx_triple = [i1, i2, i3];
                let x3 = efb.xs_ev[i3];
                let row_3 = i3 * n_aff;

                // Lagrange denominator inverses at the 3 base abscissae (`3 fmul`, `0 finv`!):
                let inv_d1 = fp.mul(
                    efb.inv_dx[row_2 + i1],
                    efb.inv_dx[row_3 + i1],
                    &mut relation_ops,
                );
                let inv_d2 = fp.mul(
                    efb.inv_dx[row_1 + i2],
                    efb.inv_dx[row_3 + i2],
                    &mut relation_ops,
                );
                let inv_d3 = fp.mul(
                    efb.inv_dx[row_1 + i3],
                    efb.inv_dx[row_2 + i3],
                    &mut relation_ops,
                );
                let inv_d = [inv_d1, inv_d2, inv_d3];

                let m_i3 = tau_plus[i3];
                let mut s_w0 = fp.mul(
                    fp.sub(tau_w0, m_i3, &mut relation_ops),
                    efb.neg_inv_x_ev[i3],
                    &mut relation_ops,
                );

                for c in 0..n_aff {
                    if c == i1 || c == i2 || c == i3 {
                        continue;
                    }
                    let inv_diff = efb.inv_dx[row_3 + c];
                    sp_cur[c] = fp.mul(
                        fp.sub(tau_plus[c], m_i3, &mut relation_ops),
                        inv_diff,
                        &mut relation_ops,
                    );
                    sm_cur[c] = if efb.ys_ev[c] == 0 {
                        sp_cur[c]
                    } else {
                        fp.mul(
                            fp.sub(tau_minus[c], m_i3, &mut relation_ops),
                            inv_diff,
                            &mut relation_ops,
                        )
                    };
                }

                let mut psi_ready = [false; 3];
                let mut psi_w0 = [0u64; 3];
                let mut u3_lazy: Option<(Poly, [Poly; 3])> = None;
                let mut cur_signs: [i8; 3] = [1, 1, 1];
                let mut prev_gray = 0usize;

                // Traverse all 8 vertices of the 3-bit sign cube in binary-reflected Gray-code order:
                for g_step in 0..8usize {
                    let gray = g_step ^ (g_step >> 1);
                    if g_step > 0 {
                        let diff_bit = (gray ^ prev_gray).trailing_zeros() as usize;
                        prev_gray = gray;
                        let ik = idx_triple[diff_bit];
                        if efb.ys_ev[ik] == 0 {
                            cur_signs[diff_bit] = -cur_signs[diff_bit];
                            continue;
                        }
                        if !psi_ready[diff_bit] {
                            let two_yk = fp.dbl(efb.ys_ev[ik], &mut relation_ops);
                            let gk = fp.mul(two_yk, inv_d[diff_bit], &mut relation_ops);
                            psi_w0[diff_bit] = fp.mul(gk, efb.neg_inv_x_ev[ik], &mut relation_ops);
                            let row_k = ik * n_aff;
                            for c in 0..n_aff {
                                if c == i1 || c == i2 || c == i3 {
                                    continue;
                                }
                                psi[diff_bit][c] =
                                    fp.mul(gk, efb.inv_dx[row_k + c], &mut relation_ops);
                            }
                            psi_ready[diff_bit] = true;
                        }
                        let old_s = cur_signs[diff_bit];
                        cur_signs[diff_bit] = -old_s;
                        telem.zero_fmul_sign_flips += 1;

                        // ZERO-FMUL (`0 fmul, 0 finv, 2 fadd`/FB point) Gray sign-cube update!
                        if old_s == 1 {
                            s_w0 = fp.add(s_w0, psi_w0[diff_bit], &mut relation_ops);
                            let psi_slice = &psi[diff_bit];
                            for c in 0..n_aff {
                                if c == i1 || c == i2 || c == i3 {
                                    continue;
                                }
                                let pk = psi_slice[c];
                                sp_cur[c] = fp.add(sp_cur[c], pk, &mut relation_ops);
                                if efb.ys_ev[c] != 0 {
                                    sm_cur[c] = fp.add(sm_cur[c], pk, &mut relation_ops);
                                }
                            }
                        } else {
                            s_w0 = fp.sub(s_w0, psi_w0[diff_bit], &mut relation_ops);
                            let psi_slice = &psi[diff_bit];
                            for c in 0..n_aff {
                                if c == i1 || c == i2 || c == i3 {
                                    continue;
                                }
                                let pk = psi_slice[c];
                                sp_cur[c] = fp.sub(sp_cur[c], pk, &mut relation_ops);
                                if efb.ys_ev[c] != 0 {
                                    sm_cur[c] = fp.sub(sm_cur[c], pk, &mut relation_ops);
                                }
                            }
                        }
                    }

                    // Orthogonal Shift-Norm Axis: bucket `s_{+-}[c]` across all `s in F_p`:
                    scratch.next_line();
                    telem.gray_lines_sieved += 1;
                    scratch.record_hit(s_w0, W0_SENTINEL_COL as usize);
                    for c in 0..n_aff {
                        if c == i1 || c == i2 || c == i3 {
                            continue;
                        }
                        scratch.record_hit(sp_cur[c], c);
                        if efb.ys_ev[c] != 0 {
                            scratch.record_hit(sm_cur[c], c);
                        }
                    }

                    let s0_bonus = scratch.stamp[0] == scratch.cur_gen && scratch.counts[0] == 2;
                    if !s0_bonus && scratch.hot_bins.is_empty() {
                        continue;
                    }

                    let (ref u3, ref lag_basis) = *u3_lazy.get_or_insert_with(|| {
                        let (ref lin1, ref lin2, ref l_12) = *l12_lazy.get_or_insert_with(|| {
                            let l1 = Poly::x_minus(x1, fp, &mut relation_ops);
                            let l2 = Poly::x_minus(x2, fp, &mut relation_ops);
                            let l12 = l1.mul(&l2, fp, &mut relation_ops);
                            (l1, l2, l12)
                        });
                        let lin3 = Poly::x_minus(x3, fp, &mut relation_ops);
                        let l_23 = lin2.mul(&lin3, fp, &mut relation_ops);
                        let l_13 = lin1.mul(&lin3, fp, &mut relation_ops);
                        let u3_p = l_12.mul(&lin3, fp, &mut relation_ops);
                        (u3_p, [l_23, l_13, *l_12])
                    });

                    let mut r3_base = Poly::ZERO;
                    for k in 0..3 {
                        let ik = idx_triple[k];
                        let dk = if cur_signs[k] > 0 {
                            efb.delta_plus[ik]
                        } else {
                            efb.delta_minus[ik]
                        };
                        let w_k = fp.mul(dk, inv_d[k], &mut relation_ops);
                        r3_base = r3_base.add(
                            &lag_basis[k].scale(w_k, fp, &mut relation_ops),
                            fp,
                            &mut relation_ops,
                        );
                    }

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
                            cur_signs[0],
                            i2,
                            cur_signs[1],
                            i3,
                            cur_signs[2],
                            &r3_base,
                            u3,
                            s_param,
                            &hit_slice[..cnt],
                            inv2_mod_r,
                            &mr,
                            true,
                            &mut seen_rs,
                            &mut lp_map,
                            &mut telem,
                            &mut verify_ops,
                            &mut relation_ops,
                        ) {
                            for &(rc, _) in &rel.fb {
                                if rc < n_fb_total {
                                    col_hits[rc] += 1;
                                }
                            }
                            dsu.add_relation_lps(&rel.lps);
                            rels.push(rel);
                        }
                    }
                    if dsu.cycles >= target_cycles
                        && col_hits.iter().take(n_aff).filter(|&&h| h >= 1).count() == n_aff
                    {
                        break;
                    }
                }
                if dsu.cycles >= target_cycles
                    && col_hits.iter().take(n_aff).filter(|&&h| h >= 1).count() == n_aff
                {
                    break;
                }
            }
        }
    } else {
        // =========================================================================================
        // FROZEN-R3 BASELINE (`PR #7588`): 1D Split-Even Gray (`2 fmul`/pt per stepped triple)
        // =========================================================================================
        let mut tau_plus = vec![0u64; n_aff];
        let mut tau_minus = vec![0u64; n_aff];
        let mut block_idx = 0usize;
        while (dsu.cycles < target_cycles
            || col_hits.iter().take(n_aff).filter(|&&h| h >= 1).count() < n_aff)
            && block_idx < 8192
        {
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
            let mut u2_opt: Option<Poly> = None;

            for g_step in 0..gray_cap {
                let gray_idx = g_step ^ (g_step >> 1);
                if gray_idx >= gray_window {
                    continue;
                }
                let (d, s3) = signed_cands[gray_idx];
                let m_d = if s3 > 0 { tau_plus[d] } else { tau_minus[d] };
                scratch.next_line();
                telem.gray_lines_sieved += 1;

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
                let r3_base =
                    r2_poly.add(&u2.scale(m_d, fp, &mut relation_ops), fp, &mut relation_ops);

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
                        false,
                        &mut seen_rs,
                        &mut lp_map,
                        &mut telem,
                        &mut verify_ops,
                        &mut relation_ops,
                    ) {
                        for &(rc, _) in &rel.fb {
                            if rc < n_fb_total {
                                col_hits[rc] += 1;
                            }
                        }
                        dsu.add_relation_lps(&rel.lps);
                        rels.push(rel);
                    }
                }
                if dsu.cycles >= target_cycles
                    && col_hits.iter().take(n_aff).filter(|&&h| h >= 1).count() == n_aff
                {
                    break;
                }
            }
        }
    }
    assert_eq!(
        relation_ops.jops, 0,
        "Split-Even harvesting must use 0 JOPS"
    );

    // Stage 2: Zero-Walk (`0 JOPS`) Algebraic Padé / Riemann-Roch Coupling of `D_1` (`alpha = 1, beta = 0`)!
    let mut got_d1 = 0usize;
    for anchor_trials in [0usize, n_aff * 4] {
        let d1_cands = harvest_even_zero_walk_relations_for_divisor(
            curve,
            &even,
            &tables,
            &efb,
            &odd_mirror,
            d1,
            1,
            0,
            inv2_mod_r,
            &mr,
            &mut scratch,
            &mut seen_pade,
            &mut lp_map,
            &mut telem,
            anchor_trials,
            2,
            &mut relation_ops,
        );
        for rel in d1_cands {
            if dsu.would_form_cycle(&rel.lps) {
                dsu.add_relation_lps(&rel.lps);
                rels.push(rel);
                got_d1 += 1;
                if got_d1 >= 2 {
                    break;
                }
            }
        }
        if got_d1 > 0 {
            break;
        }
    }
    assert_eq!(
        relation_ops.jops, 0,
        "D_1 Split-Even coupling must use 0 JOPS"
    );
    if got_d1 == 0 {
        return None;
    }

    // Stage 3: Sparse Linear Algebra (`R5 Fused D_cap=3 + Markowitz SGE + Sign-Split BW` vs `Frozen-R4` vs `Frozen-R3`):
    let n_lp_cold = lp_map.len();
    let (fb_logs, mut lp_logs, cols_before, cols_after, bw_used, sge_bw_stats, frozen_core) =
        match variant {
            BiGrayLaVariant::R5FusedDcap3SgeSignSplit => {
                let dcap3_core = build_bounded_2core(
                    &rels,
                    n_fb_total,
                    n_lp_cold,
                    true,
                    false,
                    3,
                    &mr,
                    &mut la_ops,
                );
                let (v_full, st, _) = solve_r5_sge_sign_split_bw_full_logs(
                    &dcap3_core.rows,
                    dcap3_core.total_cols,
                    n_fb_total,
                    n_fb_total,
                    &mr,
                    &mut rng,
                    &mut la_ops,
                )?;
                let fb_l = v_full[..n_fb_total].to_vec();
                let mut lp_l = dcap3_core.reconstruct_lp_logs(&v_full, n_lp_cold, &mr, &mut la_ops);
                propagate_lp_logs_fixed_point(&rels, &fb_l, &mut lp_l, &mr, &mut la_ops);
                (
                    fb_l,
                    lp_l,
                    st.sge.active_cols_before,
                    st.sge.cols_after,
                    st.block_width_used,
                    Some(st),
                    Some(dcap3_core),
                )
            }
            BiGrayLaVariant::FrozenR4 => {
                let raw_core = build_bounded_2core(
                    &rels,
                    n_fb_total,
                    n_lp_cold,
                    true,
                    false,
                    0,
                    &mr,
                    &mut la_ops,
                );
                let (v_full, st) = solve_sge_delayed_bw_full_logs(
                    &raw_core.rows,
                    raw_core.total_cols,
                    n_fb_total,
                    n_fb_total,
                    &mr,
                    &mut rng,
                    &mut la_ops,
                )?;
                let fb_l = v_full[..n_fb_total].to_vec();
                let mut lp_l = raw_core.reconstruct_lp_logs(&v_full, n_lp_cold, &mr, &mut la_ops);
                propagate_lp_logs_fixed_point(&rels, &fb_l, &mut lp_l, &mr, &mut la_ops);
                (
                    fb_l,
                    lp_l,
                    st.sge.active_cols_before,
                    st.sge.cols_after,
                    st.block_width_used,
                    Some(st),
                    None,
                )
            }
            BiGrayLaVariant::FrozenR3 => {
                let core = build_bounded_2core(
                    &rels,
                    n_fb_total,
                    n_lp_cold,
                    true,
                    false,
                    3,
                    &mr,
                    &mut la_ops,
                );
                let (v_full, _) = block_wiedemann_full_logs_frozen_r3_b4(
                    &core.rows,
                    core.total_cols,
                    n_fb_total,
                    &mr,
                    &mut rng,
                    &mut la_ops,
                )?;
                let fb_l = v_full[..n_fb_total].to_vec();
                let mut lp_l = core.reconstruct_lp_logs(&v_full, n_lp_cold, &mr, &mut la_ops);
                propagate_lp_logs_fixed_point(&rels, &fb_l, &mut lp_l, &mr, &mut la_ops);
                let tc = core.total_cols;
                (fb_l, lp_l, tc, tc, 4, None, Some(core))
            }
        };

    // Stage 4: Zero-Walk (`0 JOPS`) Algebraic 2-Level Padé / Riemann-Roch Tree Target Descent on `D_2`:
    let mut d_hat_opt: Option<u128> = None;
    for anchor_trials in [0usize, n_aff * 4] {
        let d2_cands = harvest_even_zero_walk_relations_for_divisor(
            curve,
            &even,
            &tables,
            &efb,
            &odd_mirror,
            d2,
            0,
            1,
            inv2_mod_r,
            &mr,
            &mut scratch,
            &mut seen_pade,
            &mut lp_map,
            &mut telem,
            anchor_trials,
            6,
            &mut descent_ops,
        );
        if lp_logs.len() < lp_map.len() {
            lp_logs.resize(lp_map.len(), None);
        }

        // Try direct `0`-unknown-LP relations first:
        for rel in &d2_cands {
            if rel
                .lps
                .iter()
                .all(|&(id, _)| id < lp_logs.len() && lp_logs[id].is_some())
            {
                let mut acc = 0u128;
                for &(col, w) in &rel.fb {
                    acc = mr.add(
                        acc,
                        mr.mul(w, fb_logs[col], &mut descent_ops),
                        &mut descent_ops,
                    );
                }
                for &(id, s) in &rel.lps {
                    let lv = lp_logs[id].expect("known LP");
                    let term = if s > 0 {
                        mr.mul(s as u128, lv, &mut descent_ops)
                    } else {
                        mr.neg(
                            mr.mul(s.unsigned_abs() as u128, lv, &mut descent_ops),
                            &mut descent_ops,
                        )
                    };
                    acc = mr.add(acc, term, &mut descent_ops);
                }
                d_hat_opt = Some(mr.neg(acc, &mut descent_ops));
                break;
            }
        }
        if d_hat_opt.is_some() {
            break;
        }

        // Otherwise resolve up to `2` unknown degree-1 LPs via Level-2 zero-walk Padé/RR decomposition:
        for rel in &d2_cands {
            let mut unk_lps: Vec<usize> = Vec::with_capacity(2);
            let mut ok = true;
            for &(id, _) in &rel.lps {
                if (id >= lp_logs.len() || lp_logs[id].is_none()) && !unk_lps.contains(&id) {
                    if unk_lps.len() >= 2 {
                        ok = false;
                        break;
                    }
                    unk_lps.push(id);
                }
            }
            if !ok {
                continue;
            }
            for uid in unk_lps {
                let Some(x_ev_lp) = lp_map.iter().find_map(|(&k, &id)| {
                    if id == uid {
                        match k {
                            LpKey::Deg1(x) => Some(u64::from(x)),
                            _ => None,
                        }
                    } else {
                        None
                    }
                }) else {
                    ok = false;
                    break;
                };
                if resolve_even_deg1_lp_level2(
                    curve,
                    &even,
                    &tables,
                    &efb,
                    &odd_mirror,
                    x_ev_lp,
                    &fb_logs,
                    &mut lp_map,
                    &mut lp_logs,
                    inv2_mod_r,
                    &mr,
                    &mut scratch,
                    &mut seen_pade,
                    &mut telem,
                    &mut descent_ops,
                )
                .is_none()
                {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            let mut acc = 0u128;
            for &(col, w) in &rel.fb {
                acc = mr.add(
                    acc,
                    mr.mul(w, fb_logs[col], &mut descent_ops),
                    &mut descent_ops,
                );
            }
            for &(id, s) in &rel.lps {
                let Some(lv) = lp_logs[id] else {
                    ok = false;
                    break;
                };
                let term = if s > 0 {
                    mr.mul(s as u128, lv, &mut descent_ops)
                } else {
                    mr.neg(
                        mr.mul(s.unsigned_abs() as u128, lv, &mut descent_ops),
                        &mut descent_ops,
                    )
                };
                acc = mr.add(acc, term, &mut descent_ops);
            }
            if ok {
                d_hat_opt = Some(mr.neg(acc, &mut descent_ops));
                break;
            }
        }
        if d_hat_opt.is_some() {
            break;
        }
    }
    assert_eq!(
        descent_ops.jops, 0,
        "Split-Even target descent must use 0 JOPS"
    );
    let d_hat = d_hat_opt?;

    let check = curve.scalar_mul(d1, d_hat, &mut verify_ops);
    if check != *d2 {
        return None;
    }

    let total_ops = setup_ops + relation_ops + descent_ops + la_ops + verify_ops;
    Some(BiGraySplitEvenSolveResult {
        d_hat,
        verified: true,
        used_r4_bi_gray: use_r4_bi_gray,
        fb_size: n_fb_total,
        fb_over_sqrt_r: fb_ratio,
        lp_discovered: lp_map.len(),
        relations_collected: rels.len(),
        active_la_cols_before_sge: cols_before,
        active_la_cols_after_sge: cols_after,
        block_width_used: bw_used,
        telem,
        sge_bw_stats,
        frozen_core_stats: frozen_core,
        setup_ops,
        relation_ops,
        descent_ops,
        la_ops,
        verify_ops,
        total_ops,
    })
}

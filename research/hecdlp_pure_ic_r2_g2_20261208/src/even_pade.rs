//! Lead R2-L1: Balanced Split Even-Model (`Y^2 = F_6(X)`, `inf_+, inf_- in C(F_p)`)
//! Padé / Half-GCD Degree-2 Residual Norm Splitting & Zero-Group-Op Pair Harvester.
//!
//! Maps general `C_odd: y^2 = f_5(x)` via a rational non-Weierstrass anchor `(x0, y0)`
//! (`y0 != 0`) to `C_even: Y^2 = F_6(X)` (`X = 1/(x - x0)`, `Y = X^3 * y / y0`),
//! precomputes `Y_inf(X) = X^3 + g2*X^2 + g1*X + g0` with `deg(F_6 - Y_inf^2) <= 2`,
//! and extracts degree-2 (`deg <= g = 2`) Padé residual norms for both `k = 0` (`B = 1`)
//! and `k = 1` (`B = X + b0`), tracking `D_inf = [inf_+] - [inf_-] = 2[(x0, y0) - inf]`
//! as 1 dedicated sparse regulator column.

use crate::curve::{CurveG2, DivisorG2};
use crate::field::{
    batch_inv, fadd, fdbl, finv, fmul, fneg, fsqr, fsub, FieldTables, OpCount, Rng64,
};
use crate::linalg::{FactorBase, SignedPlace, ZRelation};

/// Split even-degree sextic model `Y^2 = F_6(X) = X^6 + a5*X^5 + a4*X^4 + a3*X^3 + a2*X^2 + a1*X`
/// derived birationally from `C_odd: y^2 = f_5(x)` at anchor `(x0, y0)`.
#[derive(Clone, Debug)]
pub struct SplitEvenModelG2 {
    pub p: u64,
    pub x0: u64,
    pub y0: u64,
    pub inv_y0: u64,
    /// `[a0=0, a1, a2, a3, a4, a5, 1]`
    pub f6: [u64; 7],
    /// `Y_inf(X) = X^3 + gamma[2]*X^2 + gamma[1]*X + gamma[0]`
    pub gamma: [u64; 3],
    /// `E_2(X) = F_6(X) - Y_inf(X)^2 = e2[2]*X^2 + e2[1]*X + e2[0]` (`deg <= 2`)
    pub e2: [u64; 3],
    /// Regulator divisor `D_inf = [inf_+] - [inf_-] = 2*[(x0, y0) - inf_odd]` on `Jac(C_2)`.
    pub regulator_div: DivisorG2,
}

#[derive(Clone, Copy)]
struct PendingQuad {
    pa: SignedPlace,
    pb: SignedPlace,
    r0: u64,
    r1: u64,
    l1: u64,
    l2: u64,
    disc: u64,
}

impl SplitEvenModelG2 {
    /// Deterministically select the first non-Weierstrass point `(x0, y0)` (`0 < y0 <= (p-1)/2`)
    /// and build the split sextic model `Y^2 = F_6(X)` with all setup operations charged.
    pub fn from_odd_curve(
        curve: &CurveG2,
        tables: &FieldTables,
        ops: &mut OpCount,
    ) -> Result<Self, String> {
        let p = curve.p;
        let mut anchor = None;
        for x in 0..p {
            let y2 = curve.eval_f(x, ops);
            if tables.chi[y2 as usize] == 1 {
                anchor = Some((x, tables.sqrt_tab[y2 as usize] as u64));
                break;
            }
        }
        let (x0, y0) = anchor.ok_or_else(|| "no non-Weierstrass F_p point on curve".to_string())?;

        // Taylor shift f_5(x0 + z) = z^5 + c4*z^4 + c3*z^3 + c2*z^2 + c1*z + c0 (c0 = y0^2):
        let mut c = curve.f;
        for k in 0..5 {
            for i in (k..5).rev() {
                let prod = fmul(p, c[i + 1], x0, ops);
                c[i] = fadd(p, c[i], prod, ops);
            }
        }
        let inv_y0_sq = finv(p, c[0], ops);
        let inv_y0 = fmul(p, y0, inv_y0_sq, ops);

        let a5 = fmul(p, c[1], inv_y0_sq, ops);
        let a4 = fmul(p, c[2], inv_y0_sq, ops);
        let a3 = fmul(p, c[3], inv_y0_sq, ops);
        let a2 = fmul(p, c[4], inv_y0_sq, ops);
        let a1 = inv_y0_sq;
        let f6 = [0, a1, a2, a3, a4, a5, 1];

        let inv2 = tables.inv2;
        let g2 = fmul(p, a5, inv2, ops);
        let g2_sq = fsqr(p, g2, ops);
        let g1 = fmul(p, fsub(p, a4, g2_sq, ops), inv2, ops);
        let two_g2_g1 = fdbl(p, fmul(p, g2, g1, ops), ops);
        let g0 = fmul(p, fsub(p, a3, two_g2_g1, ops), inv2, ops);

        let g1_sq = fsqr(p, g1, ops);
        let two_g2_g0 = fdbl(p, fmul(p, g2, g0, ops), ops);
        let e2_2 = fsub(p, a2, fadd(p, g1_sq, two_g2_g0, ops), ops);
        let e2_1 = fsub(p, a1, fdbl(p, fmul(p, g1, g0, ops), ops), ops);
        let e2_0 = fneg(p, fsqr(p, g0, ops), ops);

        let p0_div = curve
            .point_divisor(x0, y0, ops)
            .expect("anchor lies on curve");
        let regulator_div = curve.cantor_add(&p0_div, &p0_div, ops);

        Ok(Self {
            p,
            x0,
            y0,
            inv_y0,
            f6,
            gamma: [g0, g1, g2],
            e2: [e2_0, e2_1, e2_2],
            regulator_div,
        })
    }

    #[inline]
    pub fn eval_y_inf(&self, x_even: u64, ops: &mut OpCount) -> u64 {
        let p = self.p;
        let mut acc = fadd(p, x_even, self.gamma[2], ops);
        acc = fadd(p, fmul(p, acc, x_even, ops), self.gamma[1], ops);
        fadd(p, fmul(p, acc, x_even, ops), self.gamma[0], ops)
    }

    /// Map `(x, y)` on `C_odd` (`x != x0`) to `(X, Y)` on `C_even`.
    #[inline]
    pub fn odd_to_even_point(&self, x: u64, y: u64, ops: &mut OpCount) -> Option<(u64, u64)> {
        if x == self.x0 {
            return None;
        }
        let p = self.p;
        let x_ev = finv(p, fsub(p, x, self.x0, ops), ops);
        let x2 = fsqr(p, x_ev, ops);
        let x3 = fmul(p, x2, x_ev, ops);
        let y_ev = fmul(p, fmul(p, x3, y, ops), self.inv_y0, ops);
        Some((x_ev, y_ev))
    }

    /// Map `(X, Y)` on `C_even` back to `C_odd`: `X == 0` maps to `None` (`inf_odd`, identity!).
    #[inline]
    pub fn even_to_odd_point(&self, x_ev: u64, y_ev: u64, ops: &mut OpCount) -> Option<(u64, u64)> {
        if x_ev == 0 {
            return None;
        }
        let p = self.p;
        let inv_x = finv(p, x_ev, ops);
        let x_odd = fadd(p, self.x0, inv_x, ops);
        let inv_x2 = fsqr(p, inv_x, ops);
        let inv_x3 = fmul(p, inv_x2, inv_x, ops);
        let y_odd = fmul(p, fmul(p, self.y0, y_ev, ops), inv_x3, ops);
        Some((x_odd, y_odd))
    }

    /// Map a degree-2 Mumford divisor `[u_odd, v_odd]` (`u_odd(x0) != 0`) to `[U(X), V(X)]` on `C_even`.
    pub fn odd_to_even_divisor_deg2(
        &self,
        d_odd: &DivisorG2,
        ops: &mut OpCount,
    ) -> Option<([u64; 2], [u64; 2])> {
        if d_odd.deg != 2 {
            return None;
        }
        let p = self.p;
        let (u0, u1) = (d_odd.u[0], d_odd.u[1]);
        let (v0, v1) = (d_odd.v[0], d_odd.v[1]);

        let tu1 = fadd(p, fdbl(p, self.x0, ops), u1, ops);
        let tu0 = fadd(
            p,
            fadd(p, fsqr(p, self.x0, ops), fmul(p, u1, self.x0, ops), ops),
            u0,
            ops,
        );
        if tu0 == 0 {
            return None;
        }
        let inv_tu0 = finv(p, tu0, ops);
        let cap_u1 = fmul(p, tu1, inv_tu0, ops);
        let cap_u0 = inv_tu0;

        let tv1 = v1;
        let tv0 = fadd(p, fmul(p, v1, self.x0, ops), v0, ops);

        // X^3 == (U1^2 - U0)*X + U1*U0 (mod X^2 + U1*X + U0), X^2 == -U1*X - U0
        let u1_sq = fsqr(p, cap_u1, ops);
        let c_x3_1 = fsub(p, u1_sq, cap_u0, ops);
        let c_x3_0 = fmul(p, cap_u1, cap_u0, ops);

        let raw_v1 = fsub(p, fmul(p, tv0, c_x3_1, ops), fmul(p, tv1, cap_u1, ops), ops);
        let raw_v0 = fsub(p, fmul(p, tv0, c_x3_0, ops), fmul(p, tv1, cap_u0, ops), ops);
        let cap_v1 = fmul(p, raw_v1, self.inv_y0, ops);
        let cap_v0 = fmul(p, raw_v0, self.inv_y0, ops);
        Some(([cap_u0, cap_u1], [cap_v0, cap_v1]))
    }

    /// Lead R2-L1 Half-GCD / Padé Degree-2 Residual Norm Point Splitter on a degree-2 divisor `d_odd`.
    ///
    /// Tests BOTH `k = 1` (`deg B = 1, deg r = 0`, regulator weight `+2*D_inf`) and
    /// `k = 0` (`B = 1, deg r = 1`, regulator weight `+1*D_inf`).
    /// When the degree-2 Padé residual `R_Pade(X)` splits into `(X_3, X_4)` matching `max_lp`,
    /// emits the exact principal-divisor decomposition `d_odd + P_3 + P_4 + m_inf * D_inf = 0`!
    #[allow(clippy::too_many_arguments)]
    pub fn pade_split_divisor_deg2(
        &self,
        d_odd: &DivisorG2,
        fb: &FactorBase,
        tables: &FieldTables,
        t_mult: i64,
        rhs_mult: i64,
        max_lp: usize,
        ops: &mut OpCount,
    ) -> Option<ZRelation> {
        let p = self.p;
        let ([u0, u1], [v0, v1]) = self.odd_to_even_divisor_deg2(d_odd, ops)?;

        // delta(X) = (V(X) - Y_inf(X)) mod U(X) = delta1*X + delta0
        let m = fsub(p, u1, self.gamma[2], ops);
        let delta1 = fsub(
            p,
            fsub(p, fadd(p, u0, v1, ops), self.gamma[1], ops),
            fmul(p, m, u1, ops),
            ops,
        );
        let delta0 = fsub(p, fsub(p, v0, self.gamma[0], ops), fmul(p, m, u0, ops), ops);
        if delta1 == 0 {
            return None;
        }

        // Branch 1: Half-GCD k = 1 (`B(X) = X + b0`, `r(X) = r0`):
        let inv_d1 = finv(p, delta1, ops);
        let b0 = fsub(p, u1, fmul(p, delta0, inv_d1, ops), ops);
        let r0 = fsub(p, fmul(p, b0, delta0, ops), fmul(p, delta1, u0, ops), ops);
        if r0 != 0 {
            // Top coefficients of N^{(1)}(X) = (X + b0)^2 * E_2(X) - 2*r0*(X + b0)*Y_inf(X) - r0^2:
            let two_r0 = fdbl(p, r0, ops);
            let two_b0 = fdbl(p, b0, ops);
            let b0_sq = fsqr(p, b0, ops);
            let n4 = fsub(p, self.e2[2], two_r0, ops);
            if n4 != 0 {
                let b_yinf_3 = fadd(p, self.gamma[2], b0, ops);
                let n3 = fsub(
                    p,
                    fadd(p, self.e2[1], fmul(p, two_b0, self.e2[2], ops), ops),
                    fmul(p, two_r0, b_yinf_3, ops),
                    ops,
                );
                let b_yinf_2 = fadd(p, self.gamma[1], fmul(p, b0, self.gamma[2], ops), ops);
                let e_quad_2 = fadd(
                    p,
                    fadd(p, self.e2[0], fmul(p, two_b0, self.e2[1], ops), ops),
                    fmul(p, b0_sq, self.e2[2], ops),
                    ops,
                );
                let n2 = fsub(p, e_quad_2, fmul(p, two_r0, b_yinf_2, ops), ops);

                // Exact quadratic quotient R(X) = N(X) / (X^2 + u1*X + u0) = l2*X^2 + l1*X + l0:
                let l2 = n4;
                let l1 = fsub(p, n3, fmul(p, l2, u1, ops), ops);
                let l0 = fsub(
                    p,
                    fsub(p, n2, fmul(p, l1, u1, ops), ops),
                    fmul(p, l2, u0, ops),
                    ops,
                );
                let disc = fsub(
                    p,
                    fsqr(p, l1, ops),
                    fdbl(p, fdbl(p, fmul(p, l2, l0, ops), ops), ops),
                    ops,
                );
                if tables.chi[disc as usize] >= 0 {
                    let sd = tables.sqrt_tab[disc as usize] as u64;
                    let inv_2l2 = finv(p, fdbl(p, l2, ops), ops);
                    let neg_l1 = fneg(p, l1, ops);
                    let x3 = fmul(p, fadd(p, neg_l1, sd, ops), inv_2l2, ops);
                    let x4 = fmul(p, fsub(p, neg_l1, sd, ops), inv_2l2, ops);
                    let bx3 = fadd(p, x3, b0, ops);
                    let bx4 = fadd(p, x4, b0, ops);
                    if bx3 != 0 && bx4 != 0 {
                        let y3 = fadd(
                            p,
                            self.eval_y_inf(x3, ops),
                            fmul(p, r0, finv(p, bx3, ops), ops),
                            ops,
                        );
                        let y4 = fadd(
                            p,
                            self.eval_y_inf(x4, ops),
                            fmul(p, r0, finv(p, bx4, ops), ops),
                            ops,
                        );
                        let pl3 = self
                            .even_to_odd_point(x3, y3, ops)
                            .map_or(SignedPlace::ZeroTorsion, |(xo, yo)| {
                                fb.classify_affine_point(xo, yo)
                            });
                        let pl4 = self
                            .even_to_odd_point(x4, y4, ops)
                            .map_or(SignedPlace::ZeroTorsion, |(xo, yo)| {
                                fb.classify_affine_point(xo, yo)
                            });
                        let places = [pl3, pl4, SignedPlace::Regulator { mult: 2 }];
                        if let Some(rel) = ZRelation::from_signed_places(
                            fb, &places, t_mult, rhs_mult, max_lp, ops,
                        ) {
                            return Some(rel);
                        }
                    }
                }
            }
        }

        // Branch 2: Padé k = 0 (`B(X) = 1`, `r(X) = delta1*X + delta0`, regulator weight `+1*D_inf`):
        let l2 = fneg(p, fdbl(p, delta1, ops), ops);
        let n3 = fneg(
            p,
            fdbl(
                p,
                fadd(p, fmul(p, delta1, self.gamma[2], ops), delta0, ops),
                ops,
            ),
            ops,
        );
        let n2 = fsub(
            p,
            fsub(
                p,
                self.e2[2],
                fdbl(
                    p,
                    fadd(
                        p,
                        fmul(p, delta1, self.gamma[1], ops),
                        fmul(p, delta0, self.gamma[2], ops),
                        ops,
                    ),
                    ops,
                ),
                ops,
            ),
            fsqr(p, delta1, ops),
            ops,
        );
        let l1 = fsub(p, n3, fmul(p, l2, u1, ops), ops);
        let l0 = fsub(
            p,
            fsub(p, n2, fmul(p, l1, u1, ops), ops),
            fmul(p, l2, u0, ops),
            ops,
        );
        let disc = fsub(
            p,
            fsqr(p, l1, ops),
            fdbl(p, fdbl(p, fmul(p, l2, l0, ops), ops), ops),
            ops,
        );
        if tables.chi[disc as usize] < 0 {
            return None;
        }
        let sd = tables.sqrt_tab[disc as usize] as u64;
        let inv_2l2 = finv(p, fdbl(p, l2, ops), ops);
        let neg_l1 = fneg(p, l1, ops);
        let x3 = fmul(p, fadd(p, neg_l1, sd, ops), inv_2l2, ops);
        let x4 = fmul(p, fsub(p, neg_l1, sd, ops), inv_2l2, ops);
        let y3 = fadd(
            p,
            self.eval_y_inf(x3, ops),
            fadd(p, fmul(p, delta1, x3, ops), delta0, ops),
            ops,
        );
        let y4 = fadd(
            p,
            self.eval_y_inf(x4, ops),
            fadd(p, fmul(p, delta1, x4, ops), delta0, ops),
            ops,
        );
        let pl3 = self
            .even_to_odd_point(x3, y3, ops)
            .map_or(SignedPlace::ZeroTorsion, |(xo, yo)| {
                fb.classify_affine_point(xo, yo)
            });
        let pl4 = self
            .even_to_odd_point(x4, y4, ops)
            .map_or(SignedPlace::ZeroTorsion, |(xo, yo)| {
                fb.classify_affine_point(xo, yo)
            });
        let places = [pl3, pl4, SignedPlace::Regulator { mult: 1 }];
        ZRelation::from_signed_places(fb, &places, t_mult, rhs_mult, max_lp, ops)
    }

    /// Lead R2-L1 Zero-Group-Op Split-Even Degree-2 Padé Pair Harvester:
    ///
    /// Precomputes even-model FB coordinates `(X_c, Y_c, Y_inf(X_c))` and batch-inverts
    /// abscissa differences per anchor `a`, generating degree-2 quadratic Padé residuals
    /// (`deg = g = 2`, `10 FPM`/candidate, `1/2` split probability!) with batched root extraction.
    pub fn collect_even_pade_relations(
        &self,
        fb: &FactorBase,
        tables: &FieldTables,
        max_lp: usize,
        target_rels: usize,
        rng: &mut Rng64,
        ops: &mut OpCount,
    ) -> Vec<ZRelation> {
        let p = self.p;
        let nb = fb.fb_points.len();
        if nb < 3 {
            return Vec::new();
        }

        // Map all FB points to `C_even` once using 1 Montgomery batch inversion:
        let mut dxs = Vec::with_capacity(nb);
        for &(xo, _) in &fb.fb_points {
            dxs.push(fsub(p, xo, self.x0, ops));
        }
        let mut x_evs = vec![0u64; nb];
        batch_inv(p, &dxs, &mut x_evs, ops);

        let mut y_evs = Vec::with_capacity(nb);
        let mut y_infs = Vec::with_capacity(nb);
        for i in 0..nb {
            let xe = x_evs[i];
            let yo = fb.fb_points[i].1;
            let x3 = fmul(p, fsqr(p, xe, ops), xe, ops);
            let ye = fmul(p, fmul(p, x3, yo, ops), self.inv_y0, ops);
            y_evs.push(ye);
            y_infs.push(self.eval_y_inf(xe, ops));
        }

        let mut out_rels = Vec::with_capacity(target_rels + 16);
        let mut pending: Vec<PendingQuad> = Vec::with_capacity(64);

        let flush_pending = |pending: &mut Vec<PendingQuad>,
                             out_rels: &mut Vec<ZRelation>,
                             ops: &mut OpCount| {
            if pending.is_empty() {
                return;
            }
            let two_l2s: Vec<u64> = pending.iter().map(|q| fdbl(p, q.l2, ops)).collect();
            let mut inv_2l2s = vec![0u64; pending.len()];
            batch_inv(p, &two_l2s, &mut inv_2l2s, ops);

            let mut root_xs: Vec<u64> = Vec::with_capacity(pending.len() * 2);
            let mut root_ys: Vec<u64> = Vec::with_capacity(pending.len() * 2);
            for (i, q) in pending.iter().enumerate() {
                let sd = tables.sqrt_tab[q.disc as usize] as u64;
                let neg_l1 = fneg(p, q.l1, ops);
                let x3 = fmul(p, fadd(p, neg_l1, sd, ops), inv_2l2s[i], ops);
                let x4 = fmul(p, fsub(p, neg_l1, sd, ops), inv_2l2s[i], ops);
                let y3 = fadd(
                    p,
                    self.eval_y_inf(x3, ops),
                    fadd(p, fmul(p, q.r1, x3, ops), q.r0, ops),
                    ops,
                );
                let y4 = fadd(
                    p,
                    self.eval_y_inf(x4, ops),
                    fadd(p, fmul(p, q.r1, x4, ops), q.r0, ops),
                    ops,
                );
                root_xs.push(x3);
                root_xs.push(x4);
                root_ys.push(y3);
                root_ys.push(y4);
            }

            let mut inv_root_xs = vec![0u64; root_xs.len()];
            batch_inv(p, &root_xs, &mut inv_root_xs, ops);

            for (i, q) in pending.iter().enumerate() {
                let mut places = [
                    q.pa,
                    q.pb,
                    SignedPlace::ZeroTorsion,
                    SignedPlace::ZeroTorsion,
                    SignedPlace::Regulator { mult: 1 },
                ];
                for k in 0..2 {
                    let xe = root_xs[2 * i + k];
                    let ye = root_ys[2 * i + k];
                    if xe != 0 {
                        let ix = inv_root_xs[2 * i + k];
                        let xo = fadd(p, self.x0, ix, ops);
                        let ix3 = fmul(p, fsqr(p, ix, ops), ix, ops);
                        let yo = fmul(p, fmul(p, self.y0, ye, ops), ix3, ops);
                        places[2 + k] = fb.classify_affine_point(xo, yo);
                    }
                }
                if let Some(rel) = ZRelation::from_signed_places(fb, &places, 0, 0, max_lp, ops) {
                    out_rels.push(rel);
                }
            }
            pending.clear();
        };

        // Sweep anchors `a` and signs `sa, sb in {+1, -1}` with batched `(X_b - X_a)^{-1}`:
        let start_a = (rng.next_u64() as usize) % nb;
        for step_a in 0..(nb * 2) {
            if out_rels.len() >= target_rels {
                break;
            }
            let a = (start_a + step_a) % nb;
            let sgn_a: i32 = if step_a < nb { 1 } else { -1 };
            let xa = x_evs[a];
            let ya = if sgn_a > 0 {
                y_evs[a]
            } else {
                fneg(p, y_evs[a], ops)
            };
            let delta_a = fsub(p, ya, y_infs[a], ops);
            let pa = SignedPlace::Base {
                col: a as u32,
                mult: sgn_a,
            };

            let mut diff_xb: Vec<u64> = Vec::with_capacity(nb);
            for &xb in &x_evs {
                diff_xb.push(if xb == xa { 0 } else { fsub(p, xb, xa, ops) });
            }
            let mut inv_diff = vec![0u64; nb];
            batch_inv(p, &diff_xb, &mut inv_diff, ops);

            for b in 0..nb {
                if b == a || out_rels.len() >= target_rels {
                    continue;
                }
                let xb = x_evs[b];
                let s_ab = fadd(p, xa, xb, ops);
                let p_ab = fmul(p, xa, xb, ops);
                let inv_dx = inv_diff[b];

                for sgn_b in [1i32, -1i32] {
                    if b < a && sgn_a == sgn_b {
                        continue;
                    }
                    let yb = if sgn_b > 0 {
                        y_evs[b]
                    } else {
                        fneg(p, y_evs[b], ops)
                    };
                    let delta_b = fsub(p, yb, y_infs[b], ops);
                    let r1 = fmul(p, fsub(p, delta_b, delta_a, ops), inv_dx, ops);
                    if r1 == 0 {
                        continue;
                    }
                    let r0 = fsub(p, delta_a, fmul(p, r1, xa, ops), ops);

                    // Unnormalized quadratic quotient R(X) = N(X) / (X^2 - s_ab*X + p_ab):
                    let l2 = fneg(p, fdbl(p, r1, ops), ops);
                    let n3 = fneg(
                        p,
                        fdbl(p, fadd(p, fmul(p, r1, self.gamma[2], ops), r0, ops), ops),
                        ops,
                    );
                    let n2 = fsub(
                        p,
                        fsub(
                            p,
                            self.e2[2],
                            fdbl(
                                p,
                                fadd(
                                    p,
                                    fmul(p, r1, self.gamma[1], ops),
                                    fmul(p, r0, self.gamma[2], ops),
                                    ops,
                                ),
                                ops,
                            ),
                            ops,
                        ),
                        fsqr(p, r1, ops),
                        ops,
                    );
                    let l1 = fadd(p, n3, fmul(p, l2, s_ab, ops), ops);
                    let l0 = fsub(
                        p,
                        fadd(p, n2, fmul(p, l1, s_ab, ops), ops),
                        fmul(p, l2, p_ab, ops),
                        ops,
                    );
                    let disc = fsub(
                        p,
                        fsqr(p, l1, ops),
                        fdbl(p, fdbl(p, fmul(p, l2, l0, ops), ops), ops),
                        ops,
                    );
                    if tables.chi[disc as usize] < 0 {
                        continue;
                    }
                    pending.push(PendingQuad {
                        pa,
                        pb: SignedPlace::Base {
                            col: b as u32,
                            mult: sgn_b,
                        },
                        r0,
                        r1,
                        l1,
                        l2,
                        disc,
                    });
                    if pending.len() >= 64 {
                        flush_pending(&mut pending, &mut out_rels, ops);
                    }
                }
            }
            flush_pending(&mut pending, &mut out_rels, ops);
        }

        out_rels
    }
}

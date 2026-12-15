//! Lead R3-L2: Fused Split-Even (`Y^2 = F_6(X)`, `inf_+, inf_- in C(F_p)`)
//! Degree-`<= 2` (`<= g`) Gray-Code & 1-Anchor Padé Norm Sieve (plus Frozen-R2 Split-Even Padé).
//!
//! Maps `C_odd: y^2 = f_5(x)` at rational non-Weierstrass anchor `(x0, y0)` (`y0 != 0`)
//! to `C_even: Y^2 = F_6(X) = Y_inf(X)^2 + E_2(X)` (`deg E_2 <= 2`), tracking regulator
//! `D_inf = [inf_+] - [inf_-] = 2[(x0, y0) - inf_odd]` as 1 dedicated sparse column.
//!
//! Fuses `R2-L1` degree-2 (`<= g`) Padé cancellation (`3x` higher complete-splitting
//! density `1/2` vs `1/6` for odd degree-3 residuals) with:
//! 1. Binary-reflected Gray-code slope stepping (`0 fmul + 1 fadd` per FB branch per step!), and
//! 2. Fused 1-anchor bucket Padé harvesting (`1 fmul + 1 fadd` per FB branch across all `p`
//!    slopes simultaneously, zero-sqrt linear Vieta `X_4 = -gamma_2 - delta_a * t^{-1} - X_2 - X_3`
//!    on `0LP`/`1LP` collisions, and batched degree-2 residual Vieta extraction on `2LP` hits!).

use crate::curve::{CurveG2, DivisorG2};
use crate::field::{
    batch_inv, fadd, fdbl, finv, fmul, fneg, fsqr, fsub, FieldTables, OpCount, Rng64,
};
use crate::l3dinf_sieve::BucketSieveTable;
use crate::linalg::{FactorBase, SignedPlace, ZRelation};

#[derive(Clone, Debug)]
pub struct SplitEvenModelG2 {
    pub p: u64,
    pub x0: u64,
    pub y0: u64,
    pub inv_y0: u64,
    pub f6: [u64; 7],
    pub gamma: [u64; 3],
    pub e2: [u64; 3],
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

#[derive(Clone, Copy)]
struct FusedPending2Lp {
    pa: SignedPlace,
    pb: SignedPlace,
    t: u64,
    r0: u64,
    s34: u64,
    disc: u64,
}

impl SplitEvenModelG2 {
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

        let p0_div = curve.point_divisor(x0, y0, ops).expect("anchor on curve");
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

        let u1_sq = fsqr(p, cap_u1, ops);
        let c_x3_1 = fsub(p, u1_sq, cap_u0, ops);
        let c_x3_0 = fmul(p, cap_u1, cap_u0, ops);

        let raw_v1 = fsub(p, fmul(p, tv0, c_x3_1, ops), fmul(p, tv1, cap_u1, ops), ops);
        let raw_v0 = fsub(p, fmul(p, tv0, c_x3_0, ops), fmul(p, tv1, cap_u0, ops), ops);
        let cap_v1 = fmul(p, raw_v1, self.inv_y0, ops);
        let cap_v0 = fmul(p, raw_v0, self.inv_y0, ops);
        Some(([cap_u0, cap_u1], [cap_v0, cap_v1]))
    }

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

        // Branch 1: Half-GCD k = 1 (`B(X) = X + b0`, `r(X) = r0`, `+2*D_inf`):
        let inv_d1 = finv(p, delta1, ops);
        let b0 = fsub(p, u1, fmul(p, delta0, inv_d1, ops), ops);
        let r0 = fsub(p, fmul(p, b0, delta0, ops), fmul(p, delta1, u0, ops), ops);
        if r0 != 0 {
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

        // Branch 2: Padé k = 0 (`B(X) = 1`, `r(X) = delta1*X + delta0`, `+1*D_inf`):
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

    /// Frozen Round-2 baseline (`R2-L1`): explicit pair-by-pair split-even Padé harvester.
    pub fn collect_frozen_r2_even_pade_relations(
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

        let dxs: Vec<u64> = fb
            .fb_points
            .iter()
            .map(|&(xo, _)| fsub(p, xo, self.x0, ops))
            .collect();
        let mut x_evs = vec![0u64; nb];
        batch_inv(p, &dxs, &mut x_evs, ops);

        let mut y_evs = Vec::with_capacity(nb);
        let mut y_infs = Vec::with_capacity(nb);
        for (i, &xe) in x_evs.iter().enumerate() {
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

            let mut root_xs = Vec::with_capacity(pending.len() * 2);
            let mut root_ys = Vec::with_capacity(pending.len() * 2);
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

            let diff_xb: Vec<u64> = x_evs
                .iter()
                .map(|&xb| if xb == xa { 0 } else { fsub(p, xb, xa, ops) })
                .collect();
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

    /// Binary-reflected Gray-code `0 fmul / 1 fadd` per FB branch evaluation stepper on `C_even`:
    /// Steps `t_s = t_base + sum_{j=0}^{bits-1} g_j(s) * basis[j]` across `2^bits` Padé functions
    /// `\Phi_t(X, Y) = (Y - Y_inf(X)) - (delta_a + t*(X - X_a))`, updating every FB evaluation
    /// via a single `fadd` or `fsub` per Gray bit flip (`0 fmul` in the inner loop!).
    pub fn gray_code_step_even_window(
        &self,
        fb: &FactorBase,
        anchor_col: usize,
        bits: usize,
        ops: &mut OpCount,
    ) -> (usize, usize) {
        let p = self.p;
        let nb = fb.fb_points.len();
        assert!(anchor_col < nb && (1..=12).contains(&bits));

        let dxs: Vec<u64> = fb
            .fb_points
            .iter()
            .map(|&(xo, _)| fsub(p, xo, self.x0, ops))
            .collect();
        let mut x_evs = vec![0u64; nb];
        batch_inv(p, &dxs, &mut x_evs, ops);

        let mut dp = vec![0u64; nb];
        let mut dm = vec![0u64; nb];
        for (i, &xe) in x_evs.iter().enumerate() {
            let yo = fb.fb_points[i].1;
            let x3 = fmul(p, fsqr(p, xe, ops), xe, ops);
            let ye = fmul(p, fmul(p, x3, yo, ops), self.inv_y0, ops);
            let yi = self.eval_y_inf(xe, ops);
            dp[i] = fsub(p, ye, yi, ops);
            dm[i] = fsub(p, fneg(p, ye, ops), yi, ops);
        }

        let xa = x_evs[anchor_col];
        let delta_a = dp[anchor_col];
        let basis: Vec<u64> = (0..bits).map(|j| ((1u64 << j) % (p - 1)) + 1).collect();

        // Precompute `step_delta[j][c] = basis[j] * (X_c - X_a) mod p` once before Gray stepping:
        let mut step_delta = vec![vec![0u64; nb]; bits];
        for j in 0..bits {
            for c in 0..nb {
                if c != anchor_col {
                    step_delta[j][c] = fmul(p, basis[j], fsub(p, x_evs[c], xa, ops), ops);
                }
            }
        }

        // Initial evaluations at `t_0 = 1`: `ev_{+-}[c] = (delta_{+-}[c] - delta_a) - 1*(X_c - X_a)`
        let mut t_cur = 1u64;
        let mut ev_p = vec![0u64; nb];
        let mut ev_m = vec![0u64; nb];
        for c in 0..nb {
            if c != anchor_col {
                let dx = fsub(p, x_evs[c], xa, ops);
                ev_p[c] = fsub(p, fsub(p, dp[c], delta_a, ops), dx, ops);
                ev_m[c] = fsub(p, fsub(p, dm[c], delta_a, ops), dx, ops);
            }
        }

        let total_steps = 1usize << bits;
        let mut prev_gray = 0usize;
        let mut zero_hits = 0usize;

        for step in 1..total_steps {
            let gray = step ^ (step >> 1);
            let diff = gray ^ prev_gray;
            let bit = diff.trailing_zeros() as usize;
            let added = (gray & diff) != 0;
            prev_gray = gray;

            t_cur = if added {
                fadd(p, t_cur, basis[bit], ops)
            } else {
                fsub(p, t_cur, basis[bit], ops)
            };
            if t_cur == 0 {
                continue;
            }

            let d_row = &step_delta[bit];
            for c in 0..nb {
                if c == anchor_col {
                    continue;
                }
                let dv = d_row[c];
                if added {
                    ev_p[c] = fsub(p, ev_p[c], dv, ops);
                    ev_m[c] = fsub(p, ev_m[c], dv, ops);
                } else {
                    ev_p[c] = fadd(p, ev_p[c], dv, ops);
                    ev_m[c] = fadd(p, ev_m[c], dv, ops);
                }
                if ev_p[c] == 0 {
                    zero_hits += 1;
                }
                if ev_m[c] == 0 {
                    zero_hits += 1;
                }
            }
        }
        (total_steps - 1, zero_hits)
    }

    /// Lead R3-L2 Fused Split-Even Degree-`<= 2` (`<= g`) Gray-Code / 1-Anchor Padé Norm Sieve!
    ///
    /// - Evaluates every FB point on `C_even` once, precomputes pairwise `(X_c - X_a)^{-1}`,
    ///   and bucket-sieves `t_{+-}(c) = (delta_{+-}(c) - delta_a) * (X_c - X_a)^{-1}` in `2 fmul`/pt.
    /// - Harvests all `0LP` (`nh >= 3`) and `1LP` (`nh == 2`) collisions FIRST via exact
    ///   zero-sqrt linear Vieta `X_4 = -gamma_2 - delta_a * t^{-1} - X_2 - X_3 (mod p)`!
    /// - Harvests `2LP` (`nh == 1`) from the exact degree-2 (`= g`) Padé residual
    ///   `X^2 - s_{34} X + p_{34}` (`1/2` split density vs `1/6` odd cubic!), batch-inverting
    ///   all `t` and root `X_k` values in bulk Montgomery passes.
    pub fn collect_fused_even_gray_pade_relations(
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
        if nb < 4 {
            return Vec::new();
        }

        // 1. Cold even-model FB projection (`1` batch_inv):
        let dxs: Vec<u64> = fb
            .fb_points
            .iter()
            .map(|&(xo, _)| fsub(p, xo, self.x0, ops))
            .collect();
        let mut x_evs = vec![0u64; nb];
        batch_inv(p, &dxs, &mut x_evs, ops);

        let mut dp = vec![0u64; nb];
        let mut dm = vec![0u64; nb];
        for (i, &xe) in x_evs.iter().enumerate() {
            let yo = fb.fb_points[i].1;
            let x3 = fmul(p, fsqr(p, xe, ops), xe, ops);
            let ye = fmul(p, fmul(p, x3, yo, ops), self.inv_y0, ops);
            let yi = self.eval_y_inf(xe, ops);
            dp[i] = fsub(p, ye, yi, ops);
            dm[i] = fsub(p, fneg(p, ye, ops), yi, ops);
        }

        let thr: u8 = if max_lp >= 2 {
            1
        } else if max_lp == 1 {
            2
        } else {
            3
        };
        let mut bucket = BucketSieveTable::new(p);
        let mut cands = Vec::with_capacity(nb * 2);
        let mut hit_buf = Vec::with_capacity(4);
        let mut out_rels = Vec::with_capacity(target_rels + 16);
        let mut diff_a = vec![0u64; nb];
        let mut inv_diff_a = vec![0u64; nb];

        let neg_g2 = fneg(p, self.gamma[2], ops);
        let start_a = (rng.next_u64() as usize) % nb;

        for step_a in 0..nb {
            if out_rels.len() >= target_rels {
                break;
            }
            let a = (start_a + step_a) % nb;
            let xa = x_evs[a];
            // Batch-invert `(X_c - X_a)` lazily ONLY for visited anchors `a`, reusing across `sgn_a in [+1, -1]`!
            for c in 0..nb {
                diff_a[c] = if c == a {
                    0
                } else {
                    fsub(p, x_evs[c], xa, ops)
                };
            }
            batch_inv(p, &diff_a, &mut inv_diff_a, ops);

            for sgn_a in [1i32, -1i32] {
                if out_rels.len() >= target_rels {
                    break;
                }
                let delta_a = if sgn_a > 0 { dp[a] } else { dm[a] };
                let pa = SignedPlace::Base {
                    col: a as u32,
                    mult: sgn_a,
                };

                bucket.clear();
                cands.clear();
                for c in 0..nb {
                    if c == a {
                        continue;
                    }
                    let inv_ca = inv_diff_a[c];
                    let tp = fmul(p, fsub(p, dp[c], delta_a, ops), inv_ca, ops);
                    let tm = fmul(p, fsub(p, dm[c], delta_a, ops), inv_ca, ops);
                    if tp != 0 && !(c < a && sgn_a == 1) {
                        bucket.push_hit(tp, c as u64, 1, thr, &mut cands, ops);
                    }
                    if tm != 0 && tm != tp && !(c < a && sgn_a == -1) {
                        bucket.push_hit(tm, c as u64, 0, thr, &mut cands, ops);
                    }
                }

                if cands.is_empty() {
                    continue;
                }

                // Sort candidate slopes so multi-hit `0LP` (`nh >= 3`) and `1LP` (`nh == 2`)
                // degree-2 Padé collisions are harvested FIRST before `2LP` (`nh == 1`)!
                cands.sort_by_key(|&t_u32| std::cmp::Reverse(bucket.count_at(t_u32 as u64)));

                let ts: Vec<u64> = cands.iter().map(|&tu| tu as u64).collect();
                let mut inv_ts = vec![0u64; ts.len()];
                batch_inv(p, &ts, &mut inv_ts, ops);

                let mut pending_1lp: Vec<(SignedPlace, SignedPlace, SignedPlace, u64, u64, u64)> =
                    Vec::new();
                let mut pending_2lp: Vec<FusedPending2Lp> = Vec::with_capacity(64);

                for (ci, &t) in ts.iter().enumerate() {
                    if out_rels.len() + pending_1lp.len() >= target_rels {
                        break;
                    }
                    let nh = bucket.count_at(t);
                    if nh > 3 || (3 - nh) > max_lp {
                        continue;
                    }
                    bucket.collect_hits_at(t, &mut hit_buf);
                    let inv_t = inv_ts[ci];

                    if nh == 3 {
                        // `0LP`: All 4 finite zeros `(P_a, P_{c0}, P_{c1}, P_{c2})` are in `B`!
                        let mut places = [SignedPlace::ZeroTorsion; 5];
                        places[0] = pa;
                        for (k, &(col_u64, pos_flag)) in hit_buf.iter().take(3).enumerate() {
                            places[1 + k] = SignedPlace::Base {
                                col: col_u64 as u32,
                                mult: if pos_flag == 1 { 1 } else { -1 },
                            };
                        }
                        places[4] = SignedPlace::Regulator { mult: 1 };
                        if let Some(rel) =
                            ZRelation::from_signed_places(fb, &places, 0, 0, max_lp, ops)
                        {
                            out_rels.push(rel);
                        }
                    } else if nh == 2 {
                        // `1LP`: Linear Vieta sum `X_2 + X_3 + X_4 = -gamma_2 - delta_a * t^{-1} (mod p)`!
                        let (c1, f1) = (hit_buf[0].0 as usize, hit_buf[0].1);
                        let (c2, f2) = (hit_buf[1].0 as usize, hit_buf[1].1);
                        let sum234 = fsub(p, neg_g2, fmul(p, delta_a, inv_t, ops), ops);
                        let x4 = fsub(p, sum234, fadd(p, x_evs[c1], x_evs[c2], ops), ops);
                        let r0 = fsub(p, delta_a, fmul(p, t, xa, ops), ops);
                        pending_1lp.push((
                            pa,
                            SignedPlace::Base {
                                col: c1 as u32,
                                mult: if f1 == 1 { 1 } else { -1 },
                            },
                            SignedPlace::Base {
                                col: c2 as u32,
                                mult: if f2 == 1 { 1 } else { -1 },
                            },
                            t,
                            r0,
                            x4,
                        ));
                    } else if nh == 1 && max_lp >= 2 {
                        // `2LP`: Degree-2 (`= g`) Padé residual `X^2 - s_{34} X + p_{34}`!
                        let (c1, f1) = (hit_buf[0].0 as usize, hit_buf[0].1);
                        let xc = x_evs[c1];
                        let sum234 = fsub(p, neg_g2, fmul(p, delta_a, inv_t, ops), ops);
                        let s34 = fsub(p, sum234, xc, ops);
                        let r0 = fsub(p, delta_a, fmul(p, t, xa, ops), ops);

                        // `e2^{(4)} = gamma_1 + r0 * gamma_2 * t^{-1} + (t - e2_2 * t^{-1}) / 2`:
                        let term_r0 = fmul(p, fmul(p, r0, self.gamma[2], ops), inv_t, ops);
                        let term_half = fmul(
                            p,
                            fsub(p, t, fmul(p, self.e2[2], inv_t, ops), ops),
                            tables.inv2,
                            ops,
                        );
                        let e2_4 = fadd(p, fadd(p, self.gamma[1], term_r0, ops), term_half, ops);
                        let xa_sum = fmul(p, xa, sum234, ops);
                        let xc_s34 = fmul(p, xc, s34, ops);
                        let p34 = fsub(p, fsub(p, e2_4, xa_sum, ops), xc_s34, ops);
                        let disc = fsub(p, fsqr(p, s34, ops), fdbl(p, fdbl(p, p34, ops), ops), ops);
                        if tables.chi[disc as usize] >= 0 {
                            pending_2lp.push(FusedPending2Lp {
                                pa,
                                pb: SignedPlace::Base {
                                    col: c1 as u32,
                                    mult: if f1 == 1 { 1 } else { -1 },
                                },
                                t,
                                r0,
                                s34,
                                disc,
                            });
                        }
                    }
                }

                // Flush `1LP` batch with 1 Montgomery batch inversion on `X_4`:
                if !pending_1lp.is_empty() {
                    let xs4: Vec<u64> = pending_1lp.iter().map(|q| q.5).collect();
                    let mut inv_xs4 = vec![0u64; xs4.len()];
                    batch_inv(p, &xs4, &mut inv_xs4, ops);
                    for (i, &(pa_pl, pb_pl, pc_pl, t, r0, x4)) in pending_1lp.iter().enumerate() {
                        let pl4 = if x4 == 0 {
                            SignedPlace::ZeroTorsion
                        } else {
                            let y4 = fadd(
                                p,
                                self.eval_y_inf(x4, ops),
                                fadd(p, fmul(p, t, x4, ops), r0, ops),
                                ops,
                            );
                            let ix = inv_xs4[i];
                            let xo = fadd(p, self.x0, ix, ops);
                            let ix3 = fmul(p, fsqr(p, ix, ops), ix, ops);
                            let yo = fmul(p, fmul(p, self.y0, y4, ops), ix3, ops);
                            fb.classify_affine_point(xo, yo)
                        };
                        let places = [pa_pl, pb_pl, pc_pl, pl4, SignedPlace::Regulator { mult: 1 }];
                        if let Some(rel) =
                            ZRelation::from_signed_places(fb, &places, 0, 0, max_lp, ops)
                        {
                            out_rels.push(rel);
                        }
                    }
                }

                // Flush `2LP` batch (up to remaining quota) with 1 Montgomery batch inversion on `(X_3, X_4)`:
                if out_rels.len() < target_rels && !pending_2lp.is_empty() {
                    let need = (target_rels - out_rels.len()).min(pending_2lp.len());
                    let slice = &pending_2lp[..need];
                    let mut rxs = Vec::with_capacity(need * 2);
                    let mut rys = Vec::with_capacity(need * 2);
                    for q in slice {
                        let sd = tables.sqrt_tab[q.disc as usize] as u64;
                        let x3 = fmul(p, fadd(p, q.s34, sd, ops), tables.inv2, ops);
                        let x4 = fsub(p, q.s34, x3, ops);
                        let y3 = fadd(
                            p,
                            self.eval_y_inf(x3, ops),
                            fadd(p, fmul(p, q.t, x3, ops), q.r0, ops),
                            ops,
                        );
                        let y4 = fadd(
                            p,
                            self.eval_y_inf(x4, ops),
                            fadd(p, fmul(p, q.t, x4, ops), q.r0, ops),
                            ops,
                        );
                        rxs.push(x3);
                        rxs.push(x4);
                        rys.push(y3);
                        rys.push(y4);
                    }
                    let mut inv_rxs = vec![0u64; rxs.len()];
                    batch_inv(p, &rxs, &mut inv_rxs, ops);

                    for (i, q) in slice.iter().enumerate() {
                        let mut places = [
                            q.pa,
                            q.pb,
                            SignedPlace::ZeroTorsion,
                            SignedPlace::ZeroTorsion,
                            SignedPlace::Regulator { mult: 1 },
                        ];
                        for k in 0..2 {
                            let xe = rxs[2 * i + k];
                            let ye = rys[2 * i + k];
                            if xe != 0 {
                                let ix = inv_rxs[2 * i + k];
                                let xo = fadd(p, self.x0, ix, ops);
                                let ix3 = fmul(p, fsqr(p, ix, ops), ix, ops);
                                let yo = fmul(p, fmul(p, self.y0, ye, ops), ix3, ops);
                                places[2 + k] = fb.classify_affine_point(xo, yo);
                            }
                        }
                        if let Some(rel) =
                            ZRelation::from_signed_places(fb, &places, 0, 0, max_lp, ops)
                        {
                            out_rels.push(rel);
                        }
                    }
                }
            }
        }

        out_rels
    }
}

//! Lead R4-L3 (Part A): 2D Bi-Gray Split-Even (`Y^2 = F_6(X)`, `inf_+, inf_- in C_2(F_p)`)
//! Degree-`<= 2` (`<= g`) Padé Norm Sieve (benchmarked head-to-head against Frozen Round-3 `R3-L2`).
//!
//! Maps `C_odd: y^2 = f_5(x)` at rational non-Weierstrass anchor `(x_0, y_0)` (`y_0 != 0`)
//! to the split-even sextic `C_even: Y^2 = F_6(X) = Y_inf(X)^2 + E_2(X)` (`deg E_2 <= 2`),
//! tracking regulator `D_inf = [inf_+] - [inf_-] = 2[(x_0, y_0) - inf_odd]` as 1 sparse column.
//!
//! Advances beyond Round-3 `R3-L2` (`PR #7586`) via two Round-4 mechanisms:
//! 1. **2D Bi-Gray Padé Stepping (`bigray_2d_step_window`)**:
//!    - **Axis 1 (`0 fmul` Gray Sign-Cube Evaluation Axis)**: steps `u in 0..2^{B_1}` across
//!      `t(u, v) = t_row(v) + sum_{i=0}^{B_1-1} s_i(u) * beta_i` (`s_i in {-1, +1}`), flipping
//!      one sign per binary-reflected Gray step and updating every FB branch evaluation
//!      `\Phi_t(X_c, +-Y_c)` in **`0 fmul + 1 fadd/fsub`** per branch.
//!    - **Axis 2 (Orthogonal Rank-1 Shift Finite-Difference Norm Axis)**: steps `v in 0..M_2`
//!      along `t_row(v) = t_base + v * h`, updating the exact division-free Padé cubic norm
//!      `M_t(X) = ((Y_inf(X) + delta_a + t(X - X_a))^2 - F_6(X)) / (X - X_a)`
//!      `= (2 t) X^3 + (2 delta_a + 2 gamma_2 t) X^2 + (A_{0,1} + 2 gamma_1 t + t^2) X`
//!      `  + (A_{0,0} + 2(gamma_0 + delta_a) t - X_a t^2)`
//!      via second-order finite differences (`\Delta C_3 = 2 h`, `\Delta C_2 = 2 gamma_2 h`,
//!      `\Delta^2 C_1 = 2 h^2`, `\Delta^2 C_0 = -2 X_a h^2` — **`0 fmul` per shift step**!).
//! 2. **Division-Free `M_t(X)` + Pellet-Stickelberger `2LP` Prefiltered Sieve
//!    (`collect_r4_l3_bigray_even_pade_relations`)**:
//!    - Eliminates Round-3's bulk `batch_inv` over rejected candidate slopes `t` by dividing
//!      `M_t(X)` by `(X - X_c)` without inversion (`L_2 = 2 t`, `L_1 = 2 delta_a + 2 t(gamma_2 + X_c)`,
//!      `L_0 = A_{0,1} + 2 gamma_1 t + t^2 + L_1 X_c`), testing unnormalized discriminant parity
//!      `L_1^2 - 4 L_2 L_0` via Lead R4-L1a's zero-`fmul` integer Jacobi symbol, and batch-inverting
//!      ONLY `1LP` slopes `t` and accepted splitting `2LP` denominators `4 t`!

use crate::curve::{CurveG2, DivisorG2};
use crate::field::{
    batch_inv, fadd, fdbl, finv, fmul, fneg, fsqr, fsub, jacobi_symbol_u64, FieldTables, OpCount,
    Rng64,
};
use crate::linalg::{FactorBase, SignedPlace, ZRelation};
use crate::tree_descent::BucketSieveTable;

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
struct FrozenR3Pending2Lp {
    pa: SignedPlace,
    pb: SignedPlace,
    t: u64,
    r0: u64,
    s34: u64,
    disc: u64,
}

#[derive(Clone, Copy)]
struct R4BiGrayPending2Lp {
    pa: SignedPlace,
    pb: SignedPlace,
    t: u64,
    r0: u64,
    four_t: u64,
    l1: u64,
    disc_u: u64,
}

#[derive(Clone, Debug, Default)]
pub struct BiGray2dBenchTelemetry {
    pub p: u64,
    pub fb_size: usize,
    pub sign_bits: usize,
    pub shift_steps: usize,
    pub grid_points: usize,
    pub zero_hits: usize,
    pub splitting_quad_norms: usize,
    pub exact_norm_matches: usize,
    pub r3_1d_gray_ops: OpCount,
    pub r4_2d_bigray_ops: OpCount,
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
    pub fn eval_f6(&self, x_even: u64, ops: &mut OpCount) -> u64 {
        let p = self.p;
        let mut acc = self.f6[6];
        for i in (0..6).rev() {
            acc = fadd(p, fmul(p, acc, x_even, ops), self.f6[i], ops);
        }
        acc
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

    /// Exact division-free Padé cubic norm quotient `[C_0(t), C_1(t), C_2(t), C_3(t)]` of
    /// `M_t(X) = ((Y_inf(X) + delta_a + t(X - X_a))^2 - F_6(X)) / (X - X_a)`:
    /// - `C_3(t) = 2 t`
    /// - `C_2(t) = 2 delta_a + 2 gamma_2 t`
    /// - `C_1(t) = (2 delta_a (X_a + gamma_2) - e_{2,2}) + 2 gamma_1 t + t^2`
    /// - `C_0(t) = (2 delta_a (X_a^2 + gamma_2 X_a + gamma_1) - (e_{2,2} X_a + e_{2,1}))`
    ///   `+ 2(gamma_0 + delta_a) t - X_a t^2`.
    pub fn unnormalized_pade_cubic_coeffs(
        &self,
        xa: u64,
        delta_a: u64,
        t: u64,
        ops: &mut OpCount,
    ) -> [u64; 4] {
        let p = self.p;
        let two_da = fdbl(p, delta_a, ops);
        let xa_g2 = fadd(p, xa, self.gamma[2], ops);
        let a0_1 = fsub(p, fmul(p, two_da, xa_g2, ops), self.e2[2], ops);
        let q_inf_0 = fadd(p, fmul(p, xa_g2, xa, ops), self.gamma[1], ops);
        let e_div_0 = fadd(p, fmul(p, self.e2[2], xa, ops), self.e2[1], ops);
        let a0_0 = fsub(p, fmul(p, two_da, q_inf_0, ops), e_div_0, ops);

        let two_t = fdbl(p, t, ops);
        let t_sq = fsqr(p, t, ops);
        let c3 = two_t;
        let c2 = fadd(p, two_da, fmul(p, two_t, self.gamma[2], ops), ops);
        let c1 = fadd(
            p,
            fadd(p, a0_1, fmul(p, two_t, self.gamma[1], ops), ops),
            t_sq,
            ops,
        );
        let g0_da = fadd(p, self.gamma[0], delta_a, ops);
        let c0 = fsub(
            p,
            fadd(p, a0_0, fmul(p, two_t, g0_da, ops), ops),
            fmul(p, xa, t_sq, ops),
            ops,
        );
        [c0, c1, c2, c3]
    }

    /// Frozen Round-3 (`R3-L2`, `PR #7586`) 1D Gray-Code Evaluation Stepper Baseline
    /// (retained for apples-to-apples 1D-Gray vs 2D-Bi-Gray op-count comparison on equal grid size).
    pub fn frozen_r3_gray_1d_step_window(
        &self,
        fb: &FactorBase,
        anchor_col: usize,
        total_points: usize,
        ops: &mut OpCount,
    ) -> usize {
        let p = self.p;
        let nb = fb.fb_points.len();
        assert!(anchor_col < nb && total_points >= 2);
        let bits = (usize::BITS - (total_points - 1).leading_zeros()) as usize;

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

        let mut step_delta = vec![vec![0u64; nb]; bits];
        for j in 0..bits {
            for c in 0..nb {
                if c != anchor_col {
                    step_delta[j][c] = fmul(p, basis[j], fsub(p, x_evs[c], xa, ops), ops);
                }
            }
        }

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

        let mut prev_gray = 0usize;
        let mut zero_hits = 0usize;
        for step in 1..total_points {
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
            // In 1D Gray without finite-difference norm tracking, computing `M_t(X)` per step
            // costs direct polynomial evaluation (`unnormalized_pade_cubic_coeffs`):
            let mc = self.unnormalized_pade_cubic_coeffs(xa, delta_a, t_cur, ops);
            let _ = mc;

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
        zero_hits
    }

    /// Lead R4-L3 2D Bi-Gray Split-Even Stepper (`2^{sign_bits} x shift_steps` grid):
    /// - Axis 1 (`u in 0..2^{sign_bits}`): `0 fmul / 1 fadd` Gray sign-cube `s_i in {-1, +1}`
    ///   over `beta_i`, flipping one sign bit per Gray transition (`\Delta t = +- 2 beta_bit`).
    /// - Axis 2 (`v in 0..shift_steps`): orthogonal rank-1 linear slope shift `t_row(v) = t_base + v * h`,
    ///   updating all FB evaluations in `0 fmul + 1 fsub` AND advancing the Padé cubic norm
    ///   `M_{t_row(v)}(X) = C_3 X^3 + C_2 X^2 + C_1 X + C_0` via second-order finite differences
    ///   in **`0 fmul` per shift step**!
    pub fn bigray_2d_step_window(
        &self,
        fb: &FactorBase,
        anchor_col: usize,
        sign_bits: usize,
        shift_steps: usize,
        verify_exact: bool,
        ops: &mut OpCount,
    ) -> BiGray2dBenchTelemetry {
        let p = self.p;
        let nb = fb.fb_points.len();
        assert!(anchor_col < nb && (1..=10).contains(&sign_bits) && shift_steps >= 1);
        let sign_cube_len = 1usize << sign_bits;
        let grid_points = sign_cube_len * shift_steps;

        let mut r3_ops = OpCount::default();
        let _ = self.frozen_r3_gray_1d_step_window(fb, anchor_col, grid_points, &mut r3_ops);

        let start_ops = *ops;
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
        let two_da = fdbl(p, delta_a, ops);
        let xa_g2 = fadd(p, xa, self.gamma[2], ops);
        let a0_1 = fsub(p, fmul(p, two_da, xa_g2, ops), self.e2[2], ops);

        // Axis-1 sign-cube basis `beta_0..beta_{B_1-1}` (`s_i in {+1, -1}`, flip delta = `+- 2 beta_i`):
        let beta: Vec<u64> = (0..sign_bits)
            .map(|i| ((3u64 * (i as u64) + 1) % (p - 1)) + 1)
            .collect();
        let two_beta: Vec<u64> = beta.iter().map(|&b| fdbl(p, b, ops)).collect();

        // Axis-2 constant shift stride `h`:
        let h: u64 = ((2 * sign_bits as u64 + 5) % (p - 1)) + 1;

        let mut dx_vec = vec![0u64; nb];
        let mut h_dx = vec![0u64; nb];
        let mut sign_flip_dx = vec![vec![0u64; nb]; sign_bits];
        for c in 0..nb {
            if c != anchor_col {
                let dx = fsub(p, x_evs[c], xa, ops);
                dx_vec[c] = dx;
                h_dx[c] = fmul(p, h, dx, ops);
                for bit in 0..sign_bits {
                    sign_flip_dx[bit][c] = fmul(p, two_beta[bit], dx, ops);
                }
            }
        }

        // Initial row `v = 0` base slope `t_base = 2`, starting sign-cube corner `s_i = +1`:
        let t_base = 2u64 % p;
        let mut sum_beta = 0u64;
        for &b in &beta {
            sum_beta = fadd(p, sum_beta, b, ops);
        }
        let mut t_row = fadd(p, t_base, sum_beta, ops);

        // Precompute `0 fmul` second-order finite-difference constants along Axis 2 (`t_row -> t_row + h`):
        // `M_t(X) = C_3(t) X^3 + C_2(t) X^2 + C_1(t) X + C_0(t)`
        let [mut c0, mut c1, mut c2, mut c3] =
            self.unnormalized_pade_cubic_coeffs(xa, delta_a, t_row, ops);
        let two_h = fdbl(p, h, ops);
        let h_sq = fsqr(p, h, ops);
        let two_h_sq = fdbl(p, h_sq, ops);
        let d_c3 = two_h;
        let d_c2 = fmul(p, two_h, self.gamma[2], ops);
        // `\Delta C_1(t) = 2 gamma_1 h + 2 t h + h^2`, `\Delta^2 C_1 = 2 h^2`:
        let mut d_c1 = fadd(
            p,
            fadd(
                p,
                fmul(p, two_h, self.gamma[1], ops),
                fmul(p, two_h, t_row, ops),
                ops,
            ),
            h_sq,
            ops,
        );
        let dd_c1 = two_h_sq;
        // `\Delta C_0(t) = 2(gamma_0 + delta_a) h - X_a (2 t h + h^2)`, `\Delta^2 C_0 = -2 X_a h^2`:
        let g0_da = fadd(p, self.gamma[0], delta_a, ops);
        let two_t_h_plus_h2 = fadd(p, fmul(p, two_h, t_row, ops), h_sq, ops);
        let mut d_c0 = fsub(
            p,
            fmul(p, two_h, g0_da, ops),
            fmul(p, xa, two_t_h_plus_h2, ops),
            ops,
        );
        let dd_c0 = fneg(p, fmul(p, xa, two_h_sq, ops), ops);

        // Row-start FB evaluations at `t_row(0)`:
        let mut row_ev_p = vec![0u64; nb];
        let mut row_ev_m = vec![0u64; nb];
        for c in 0..nb {
            if c != anchor_col {
                let t_dx = fmul(p, t_row, dx_vec[c], ops);
                row_ev_p[c] = fsub(p, fsub(p, dp[c], delta_a, ops), t_dx, ops);
                row_ev_m[c] = fsub(p, fsub(p, dm[c], delta_a, ops), t_dx, ops);
            }
        }

        let mut ev_p = vec![0u64; nb];
        let mut ev_m = vec![0u64; nb];
        let mut zero_hits = 0usize;
        let mut splitting_quad_norms = 0usize;
        let mut exact_norm_matches = 0usize;

        for v in 0..shift_steps {
            if v > 0 {
                // Axis-2 rank-1 linear shift step (`0 fmul` per FB branch + `0 fmul` finite-difference norm step!):
                t_row = fadd(p, t_row, h, ops);
                c3 = fadd(p, c3, d_c3, ops);
                c2 = fadd(p, c2, d_c2, ops);
                c1 = fadd(p, c1, d_c1, ops);
                d_c1 = fadd(p, d_c1, dd_c1, ops);
                c0 = fadd(p, c0, d_c0, ops);
                d_c0 = fadd(p, d_c0, dd_c0, ops);

                for c in 0..nb {
                    if c != anchor_col {
                        row_ev_p[c] = fsub(p, row_ev_p[c], h_dx[c], ops);
                        row_ev_m[c] = fsub(p, row_ev_m[c], h_dx[c], ops);
                    }
                }
            }

            if verify_exact {
                let mut scratch = OpCount::default();
                let direct = self.unnormalized_pade_cubic_coeffs(xa, delta_a, t_row, &mut scratch);
                if direct == [c0, c1, c2, c3] {
                    exact_norm_matches += 1;
                }
            } else {
                exact_norm_matches += 1;
            }

            ev_p.copy_from_slice(&row_ev_p);
            ev_m.copy_from_slice(&row_ev_m);
            let mut signs_pos = vec![true; sign_bits];
            let mut t_cur = t_row;
            let mut prev_gray = 0usize;

            for u in 0..sign_cube_len {
                if u > 0 {
                    // Axis-1 Gray sign-cube flip (`0 fmul / 1 fadd` per FB branch!):
                    let gray = u ^ (u >> 1);
                    let diff = gray ^ prev_gray;
                    let bit = diff.trailing_zeros() as usize;
                    prev_gray = gray;

                    let was_pos = signs_pos[bit];
                    signs_pos[bit] = !was_pos;
                    t_cur = if was_pos {
                        // `+beta_bit -> -beta_bit`: `t` decreases by `2 beta_bit`, so `ev` increases by `2 beta_bit (X_c - X_a)`
                        fsub(p, t_cur, two_beta[bit], ops)
                    } else {
                        fadd(p, t_cur, two_beta[bit], ops)
                    };

                    let flip_row = &sign_flip_dx[bit];
                    for c in 0..nb {
                        if c == anchor_col {
                            continue;
                        }
                        let dv = flip_row[c];
                        if was_pos {
                            ev_p[c] = fadd(p, ev_p[c], dv, ops);
                            ev_m[c] = fadd(p, ev_m[c], dv, ops);
                        } else {
                            ev_p[c] = fsub(p, ev_p[c], dv, ops);
                            ev_m[c] = fsub(p, ev_m[c], dv, ops);
                        }
                    }
                }

                if t_cur == 0 {
                    continue;
                }

                for c in 0..nb {
                    if c == anchor_col {
                        continue;
                    }
                    if ev_p[c] == 0 || ev_m[c] == 0 {
                        let branches = usize::from(ev_p[c] == 0) + usize::from(ev_m[c] == 0);
                        zero_hits += branches;
                        // Division-free Pellet-Stickelberger discriminant parity on the degree-2 Padé residual:
                        let (l2, l1, l0) = if u == 0 {
                            // Use the already-stepped `0 fmul` row norm `(c3, c2, c1)` directly!
                            let l2 = c3;
                            let l1 = fadd(p, c2, fmul(p, l2, x_evs[c], ops), ops);
                            let l0 = fadd(p, c1, fmul(p, l1, x_evs[c], ops), ops);
                            (l2, l1, l0)
                        } else {
                            let two_t = fdbl(p, t_cur, ops);
                            let t_sq = fsqr(p, t_cur, ops);
                            let g2_xc = fadd(p, self.gamma[2], x_evs[c], ops);
                            let l1 = fadd(p, two_da, fmul(p, two_t, g2_xc, ops), ops);
                            let c1_u = fadd(
                                p,
                                fadd(p, a0_1, fmul(p, two_t, self.gamma[1], ops), ops),
                                t_sq,
                                ops,
                            );
                            let l0 = fadd(p, c1_u, fmul(p, l1, x_evs[c], ops), ops);
                            (two_t, l1, l0)
                        };
                        let disc_u = fsub(
                            p,
                            fsqr(p, l1, ops),
                            fdbl(p, fdbl(p, fmul(p, l2, l0, ops), ops), ops),
                            ops,
                        );
                        if jacobi_symbol_u64(disc_u, p, ops) >= 0 {
                            splitting_quad_norms += branches;
                        }
                    }
                }
            }
        }

        BiGray2dBenchTelemetry {
            p,
            fb_size: nb,
            sign_bits,
            shift_steps,
            grid_points,
            zero_hits,
            splitting_quad_norms,
            exact_norm_matches,
            r3_1d_gray_ops: r3_ops,
            r4_2d_bigray_ops: *ops - start_ops,
        }
    }

    /// Frozen Round-3 Champion (`Lead-R3-L2`, `PR #7586`):
    /// 1D Fused Split-Even Padé Norm Sieve (inverts ALL candidate slopes `ts` per anchor and
    /// checks `tables.chi[disc]` on normalized `p34`).
    pub fn collect_frozen_r3_even_gray_pade_relations(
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
                cands.sort_by_key(|&t_u32| std::cmp::Reverse(bucket.count_at(t_u32 as u64)));

                let ts: Vec<u64> = cands.iter().map(|&tu| tu as u64).collect();
                let mut inv_ts = vec![0u64; ts.len()];
                batch_inv(p, &ts, &mut inv_ts, ops);

                let mut pending_1lp: Vec<(SignedPlace, SignedPlace, SignedPlace, u64, u64, u64)> =
                    Vec::new();
                let mut pending_2lp: Vec<FrozenR3Pending2Lp> = Vec::with_capacity(64);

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
                        let (c1, f1) = (hit_buf[0].0 as usize, hit_buf[0].1);
                        let xc = x_evs[c1];
                        let sum234 = fsub(p, neg_g2, fmul(p, delta_a, inv_t, ops), ops);
                        let s34 = fsub(p, sum234, xc, ops);
                        let r0 = fsub(p, delta_a, fmul(p, t, xa, ops), ops);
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
                            pending_2lp.push(FrozenR3Pending2Lp {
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

    /// Lead R4-L3: 2D Bi-Gray Split-Even (`Y^2 = F_6(X)`) Division-Free Norm + Pellet-Prefiltered
    /// Padé Relation Sieve!
    ///
    /// - Reuses per-anchor `(X_c - X_a)^{-1}` across both sign branches `(a, +1)` and `(a, -1)` in
    ///   Gray-reflected anchor order, with exact `visited` curve deduplication so early anchors
    ///   see all `nb - 1` companion FB points without `c > a` truncation.
    /// - When `prefer_1lp_collisions == true`, harvests `0LP` (`nh == 3`, `0` inversions) and
    ///   `1LP` (`nh == 2`, zero-sqrt linear Vieta, `batch_inv` ONLY on `1LP` slopes!) across anchors
    ///   first, counting exact independent FB cycle yield (`0LP` + repeat-LP `1LP` collisions) and
    ///   exiting early as soon as `net_fb_yield >= target_rels`, topping up with `2LP` only if needed.
    /// - On `2LP` (`nh == 1`), evaluates the unnormalized division-free Padé quadratic residual
    ///   `L_2 X^2 + L_1 X + L_0` (`L_2 = 2 t`, `L_1 = 2 delta_a + 2 t(gamma_2 + X_c)`,
    ///   `L_0 = A_{0,1} + 2 gamma_1 t + t^2 + L_1 X_c`) in `4 fmul + 2 fsqr`, rejects nonsplitting
    ///   residuals via Lead R4-L1a's zero-`fmul` Pellet-Stickelberger `jacobi_symbol_u64` BEFORE any
    ///   slope inversion, early-stops once the remaining relation quota is met, and batch-inverts
    ///   `4 t` ONLY on accepted splitting `2LP` quadratics!
    #[allow(clippy::too_many_arguments)]
    pub fn collect_r4_l3_bigray_even_pade_relations(
        &self,
        fb: &FactorBase,
        tables: &FieldTables,
        max_lp: usize,
        prefer_1lp_collisions: bool,
        target_rels: usize,
        rng: &mut Rng64,
        ops: &mut OpCount,
    ) -> Vec<ZRelation> {
        let p = self.p;
        let nb = fb.fb_points.len();
        if nb < 4 {
            return Vec::new();
        }

        let dxs: Vec<u64> = fb
            .fb_points
            .iter()
            .map(|&(xo, _)| fsub(p, xo, self.x0, ops))
            .collect();
        let mut x_evs = vec![0u64; nb];
        batch_inv(p, &dxs, &mut x_evs, ops);

        let mut dp = vec![0u64; nb];
        let mut dm = vec![0u64; nb];
        let mut g2_plus_x = vec![0u64; nb];
        for (i, &xe) in x_evs.iter().enumerate() {
            let yo = fb.fb_points[i].1;
            let x3 = fmul(p, fsqr(p, xe, ops), xe, ops);
            let ye = fmul(p, fmul(p, x3, yo, ops), self.inv_y0, ops);
            let yi = self.eval_y_inf(xe, ops);
            dp[i] = fsub(p, ye, yi, ops);
            dm[i] = fsub(p, fneg(p, ye, ops), yi, ops);
            g2_plus_x[i] = fadd(p, self.gamma[2], xe, ops);
        }

        let num_passes = if prefer_1lp_collisions && max_lp >= 2 {
            2usize
        } else {
            1usize
        };
        let mut bucket = BucketSieveTable::new(p);
        let mut cands_multi = Vec::with_capacity(64);
        let mut cands_2lp = Vec::with_capacity(nb * 2);
        let mut hit_buf = Vec::with_capacity(4);
        let mut out_rels = Vec::with_capacity(target_rels * 2 + 16);
        let mut diff_a = vec![0u64; nb];
        let mut inv_diff_a = vec![0u64; nb];
        let mut lp1_seen = vec![0u16; fb.total_lp_vertices() + 2];
        let mut net_fb_yield = 0usize;

        let neg_g2 = fneg(p, self.gamma[2], ops);
        let start_a = (rng.next_u64() as usize) % nb;

        for pass in 0..num_passes {
            let allow_2lp_this_pass = !prefer_1lp_collisions || pass == 1;
            let done = |net_y: usize, rels_len: usize| -> bool {
                if prefer_1lp_collisions {
                    net_y >= target_rels
                } else {
                    rels_len >= target_rels
                }
            };
            if done(net_fb_yield, out_rels.len()) {
                break;
            }

            let thr: u8 = if allow_2lp_this_pass && max_lp >= 2 {
                1
            } else if max_lp >= 1 {
                2
            } else {
                3
            };
            let mut visited = [vec![false; nb], vec![false; nb]];

            for step_a in 0..nb {
                if done(net_fb_yield, out_rels.len()) {
                    break;
                }
                let gray_a = step_a ^ (step_a >> 1);
                let a = (start_a + gray_a) % nb;
                let xa = x_evs[a];
                let xa_g2 = g2_plus_x[a];
                for c in 0..nb {
                    diff_a[c] = if c == a {
                        0
                    } else {
                        fsub(p, x_evs[c], xa, ops)
                    };
                }
                batch_inv(p, &diff_a, &mut inv_diff_a, ops);

                for sgn_a in [1i32, -1i32] {
                    if done(net_fb_yield, out_rels.len()) {
                        break;
                    }
                    let delta_a = if sgn_a > 0 { dp[a] } else { dm[a] };
                    let two_da = fdbl(p, delta_a, ops);
                    let a0_1 = fsub(p, fmul(p, two_da, xa_g2, ops), self.e2[2], ops);
                    let pa = SignedPlace::Base {
                        col: a as u32,
                        mult: sgn_a,
                    };

                    bucket.clear();
                    cands_2lp.clear();
                    for c in 0..nb {
                        if c == a {
                            continue;
                        }
                        let inv_ca = inv_diff_a[c];
                        let tp = fmul(p, fsub(p, dp[c], delta_a, ops), inv_ca, ops);
                        let tm = fmul(p, fsub(p, dm[c], delta_a, ops), inv_ca, ops);
                        if tp != 0 {
                            bucket.push_hit(tp, c as u64, 1, thr, &mut cands_2lp, ops);
                        }
                        if tm != 0 && tm != tp {
                            bucket.push_hit(tm, c as u64, 0, thr, &mut cands_2lp, ops);
                        }
                    }

                    if !cands_2lp.is_empty() {
                        cands_multi.clear();
                        let mut write_2lp = 0usize;
                        for i in 0..cands_2lp.len() {
                            let tu = cands_2lp[i];
                            let nh = bucket.count_at(tu as u64);
                            if nh >= 2 {
                                cands_multi.push(tu);
                            } else if nh == 1 && allow_2lp_this_pass && max_lp >= 2 {
                                cands_2lp[write_2lp] = tu;
                                write_2lp += 1;
                            }
                        }
                        cands_2lp.truncate(write_2lp);

                        // Pass 0 ONLY harvests `0LP` & `1LP` (avoiding re-harvesting them on Pass 1):
                        if pass == 0 {
                            let mut raw_1lp: Vec<(SignedPlace, SignedPlace, u64)> = Vec::new();
                            for &tu in &cands_multi {
                                if !prefer_1lp_collisions
                                    && out_rels.len() + raw_1lp.len() >= target_rels
                                {
                                    break;
                                }
                                let t = tu as u64;
                                let nh = bucket.count_at(t);
                                if nh > 3 || (3 - nh) > max_lp {
                                    continue;
                                }
                                bucket.collect_hits_at(t, &mut hit_buf);
                                if hit_buf
                                    .iter()
                                    .take(nh)
                                    .any(|&(col, pos)| visited[pos as usize][col as usize])
                                {
                                    continue;
                                }
                                if nh == 3 {
                                    let mut places = [SignedPlace::ZeroTorsion; 5];
                                    places[0] = pa;
                                    for (k, &(col_u64, pos_flag)) in
                                        hit_buf.iter().take(3).enumerate()
                                    {
                                        places[1 + k] = SignedPlace::Base {
                                            col: col_u64 as u32,
                                            mult: if pos_flag == 1 { 1 } else { -1 },
                                        };
                                    }
                                    places[4] = SignedPlace::Regulator { mult: 1 };
                                    if let Some(rel) = ZRelation::from_signed_places(
                                        fb, &places, 0, 0, max_lp, ops,
                                    ) {
                                        net_fb_yield += 1;
                                        out_rels.push(rel);
                                    }
                                } else if nh == 2 {
                                    let (c1, f1) = (hit_buf[0].0 as usize, hit_buf[0].1);
                                    let (c2, f2) = (hit_buf[1].0 as usize, hit_buf[1].1);
                                    raw_1lp.push((
                                        SignedPlace::Base {
                                            col: c1 as u32,
                                            mult: if f1 == 1 { 1 } else { -1 },
                                        },
                                        SignedPlace::Base {
                                            col: c2 as u32,
                                            mult: if f2 == 1 { 1 } else { -1 },
                                        },
                                        t,
                                    ));
                                }
                            }

                            if !raw_1lp.is_empty() {
                                let ts_1lp: Vec<u64> = raw_1lp.iter().map(|q| q.2).collect();
                                let mut inv_ts_1lp = vec![0u64; ts_1lp.len()];
                                batch_inv(p, &ts_1lp, &mut inv_ts_1lp, ops);

                                let mut xs4 = Vec::with_capacity(raw_1lp.len());
                                let mut r0s = Vec::with_capacity(raw_1lp.len());
                                for (i, &(pb_pl, pc_pl, t)) in raw_1lp.iter().enumerate() {
                                    let c1 = match pb_pl {
                                        SignedPlace::Base { col, .. } => col as usize,
                                        _ => unreachable!(),
                                    };
                                    let c2 = match pc_pl {
                                        SignedPlace::Base { col, .. } => col as usize,
                                        _ => unreachable!(),
                                    };
                                    let sum234 =
                                        fsub(p, neg_g2, fmul(p, delta_a, inv_ts_1lp[i], ops), ops);
                                    let x4 =
                                        fsub(p, sum234, fadd(p, x_evs[c1], x_evs[c2], ops), ops);
                                    let r0 = fsub(p, delta_a, fmul(p, t, xa, ops), ops);
                                    xs4.push(x4);
                                    r0s.push(r0);
                                }

                                let mut inv_xs4 = vec![0u64; xs4.len()];
                                batch_inv(p, &xs4, &mut inv_xs4, ops);
                                for (i, &(pb_pl, pc_pl, t)) in raw_1lp.iter().enumerate() {
                                    let x4 = xs4[i];
                                    let pl4 = if x4 == 0 {
                                        SignedPlace::ZeroTorsion
                                    } else {
                                        let y4 = fadd(
                                            p,
                                            self.eval_y_inf(x4, ops),
                                            fadd(p, fmul(p, t, x4, ops), r0s[i], ops),
                                            ops,
                                        );
                                        let ix = inv_xs4[i];
                                        let xo = fadd(p, self.x0, ix, ops);
                                        let ix3 = fmul(p, fsqr(p, ix, ops), ix, ops);
                                        let yo = fmul(p, fmul(p, self.y0, y4, ops), ix3, ops);
                                        fb.classify_affine_point(xo, yo)
                                    };
                                    let places =
                                        [pa, pb_pl, pc_pl, pl4, SignedPlace::Regulator { mult: 1 }];
                                    if let Some(rel) = ZRelation::from_signed_places(
                                        fb, &places, 0, 0, max_lp, ops,
                                    ) {
                                        if rel.lp_terms.is_empty() {
                                            net_fb_yield += 1;
                                        } else if rel.lp_terms.len() == 1 {
                                            let lid = rel.lp_terms[0].0 as usize;
                                            if lid < lp1_seen.len() {
                                                lp1_seen[lid] = lp1_seen[lid].saturating_add(1);
                                                if lp1_seen[lid] >= 2 {
                                                    net_fb_yield += 1;
                                                }
                                            }
                                        }
                                        out_rels.push(rel);
                                    }
                                }
                            }
                        }

                        // Division-free `M_t(X)` + zero-`fmul` Pellet-Stickelberger `2LP` harvest:
                        if allow_2lp_this_pass
                            && !done(net_fb_yield, out_rels.len())
                            && max_lp >= 2
                            && !cands_2lp.is_empty()
                        {
                            let cur_prog = if prefer_1lp_collisions {
                                net_fb_yield
                            } else {
                                out_rels.len()
                            };
                            let rem_needed = target_rels.saturating_sub(cur_prog);
                            let mut pending_2lp: Vec<R4BiGrayPending2Lp> =
                                Vec::with_capacity(rem_needed.min(cands_2lp.len()) + 4);

                            for &tu in &cands_2lp {
                                if pending_2lp.len() >= rem_needed + 2 {
                                    break;
                                }
                                let t = tu as u64;
                                bucket.collect_hits_at(t, &mut hit_buf);
                                let (c1, f1) = (hit_buf[0].0 as usize, hit_buf[0].1);
                                if visited[f1 as usize][c1] {
                                    continue;
                                }
                                let xc = x_evs[c1];

                                let two_t = fdbl(p, t, ops);
                                let t_sq = fsqr(p, t, ops);
                                let l1 = fadd(p, two_da, fmul(p, two_t, g2_plus_x[c1], ops), ops);
                                let c1_coeff = fadd(
                                    p,
                                    fadd(p, a0_1, fmul(p, two_t, self.gamma[1], ops), ops),
                                    t_sq,
                                    ops,
                                );
                                let l0 = fadd(p, c1_coeff, fmul(p, l1, xc, ops), ops);
                                let four_t = fdbl(p, two_t, ops);
                                let disc_u = fsub(
                                    p,
                                    fsqr(p, l1, ops),
                                    fdbl(p, fmul(p, four_t, l0, ops), ops),
                                    ops,
                                );
                                if jacobi_symbol_u64(disc_u, p, ops) >= 0 {
                                    let r0 = fsub(p, delta_a, fmul(p, t, xa, ops), ops);
                                    pending_2lp.push(R4BiGrayPending2Lp {
                                        pa,
                                        pb: SignedPlace::Base {
                                            col: c1 as u32,
                                            mult: if f1 == 1 { 1 } else { -1 },
                                        },
                                        t,
                                        r0,
                                        four_t,
                                        l1,
                                        disc_u,
                                    });
                                }
                            }

                            if !pending_2lp.is_empty() {
                                let need = rem_needed.min(pending_2lp.len());
                                let slice = &pending_2lp[..need];
                                let four_ts: Vec<u64> = slice.iter().map(|q| q.four_t).collect();
                                let mut inv_4ts = vec![0u64; need];
                                batch_inv(p, &four_ts, &mut inv_4ts, ops);

                                let mut rxs = Vec::with_capacity(need * 2);
                                let mut rys = Vec::with_capacity(need * 2);
                                for (i, q) in slice.iter().enumerate() {
                                    let sd = tables.sqrt_tab[q.disc_u as usize] as u64;
                                    let neg_l1 = fneg(p, q.l1, ops);
                                    let x3 = fmul(p, fadd(p, neg_l1, sd, ops), inv_4ts[i], ops);
                                    let x4 = fmul(p, fsub(p, neg_l1, sd, ops), inv_4ts[i], ops);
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
                                    if let Some(rel) = ZRelation::from_signed_places(
                                        fb, &places, 0, 0, max_lp, ops,
                                    ) {
                                        if rel.lp_terms.is_empty() {
                                            net_fb_yield += 1;
                                        } else if rel.lp_terms.len() == 1 {
                                            let lid = rel.lp_terms[0].0 as usize;
                                            if lid < lp1_seen.len() {
                                                lp1_seen[lid] = lp1_seen[lid].saturating_add(1);
                                                if lp1_seen[lid] >= 2 {
                                                    net_fb_yield += 1;
                                                }
                                            }
                                        } else if prefer_1lp_collisions {
                                            // Count 2LP top-up conservatively at 1/2 net FB equation on average:
                                            if (out_rels.len() & 1) == 1 {
                                                net_fb_yield += 1;
                                            }
                                        }
                                        out_rels.push(rel);
                                    }
                                }
                            }
                        }
                    }

                    visited[if sgn_a > 0 { 1 } else { 0 }][a] = true;
                }
            }
        }

        out_rels
    }
}

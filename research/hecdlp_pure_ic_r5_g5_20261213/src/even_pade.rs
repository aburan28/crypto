//! Balanced Split Even-Model (`Y^2 = F_{12}(X)`, `infinity_+, infinity_- in C_5(F_p)`) Padé /
//! Half-GCD degree-`<= 5` residuals + **Lead R3-L2 Fused Split-Even Gray-Code Padé Norm Sieve**!
//!
//! For a 4-point base `(Q_1, Q_2, Q_3, Q_4)` on `Y^2 = F_{12}(X)` with fixed `u_4(X) = prod (X - X_j)`,
//! flipping the 4 signs `(eps_1, ..., eps_4) in {+-1}^4` in binary-reflected Gray code shifts
//! `r_4(X)` by `+-2 Y_j L_j(X)`, updating the sieve bucket coordinate `t_i = (Y_i - Y_inf(X_i) - r_4(X_i)) / u_4(X_i)`
//! in ONE SINGLE `fadd` (`0 fmul`, `0 finv`) per FB point via the exact Lagrange residue
//! `Delta_j[i] = (2 Y_j / u_4'(X_j)) / (X_i - X_j)`!
//! - Slots with `t == 0` cancel `X^{10}` identically, yielding exact **degree-`<= 5` Padé residuals**
//!   (`p0_mult = 12 - (4 + d_R) = 3`)!
//! - Slots with `t != 0` yield degree-6 split-even residuals (`p0_mult = 2`, `7x` smoother than
//!   Round 2's degree-7 Gray-code sieve!), amortized across `16 * p` candidate functions per 4-tuple!

use crate::curve::{Div5, HyperCurve5, GENUS};
use crate::field::{
    fp_add, fp_batch_inv, fp_inv, fp_mul, fp_neg, fp_sqr, fp_sub, sqrt_mod_uncounted, OpCounter,
};
use crate::poly::Poly;

#[derive(Clone, Debug)]
pub struct EvenModel5 {
    pub p: u64,
    pub x0: u64,
    pub y0: u64,
    pub inv_y0: u64,
    pub f12: Poly,
    pub y_inf: Poly,
    pub delta_inf: Poly,
}

#[derive(Clone, Debug)]
pub struct PadeResidual {
    pub k: usize,
    pub b_poly: Poly,
    pub a_poly: Poly,
    pub residual: Poly,
    pub d_res: usize,
    pub p0_mult: i64,
}

impl EvenModel5 {
    pub fn from_odd_curve(curve: &HyperCurve5, ops: &mut OpCounter) -> Result<Self, String> {
        let p = curve.p;
        for x in 0..p {
            let fx = curve.f.eval(x, p, ops);
            if fx == 0 {
                continue;
            }
            if let Some(y) = sqrt_mod_uncounted(fx, p) {
                if y != 0 {
                    return Self::from_odd_curve_at(curve, x, y.min(p - y), ops);
                }
            }
        }
        Err("No rational non-Weierstrass point found for split even model".into())
    }

    pub fn from_odd_curve_at(
        curve: &HyperCurve5,
        x0: u64,
        y0: u64,
        ops: &mut OpCounter,
    ) -> Result<Self, String> {
        let p = curve.p;
        if y0 == 0 || (y0 * y0) % p != curve.f.eval(x0, p, ops) {
            return Err("Point (x0, y0) must be a non-Weierstrass point on curve".into());
        }
        let inv_y0 = fp_inv(p, y0, ops);
        let inv_y0_sq = fp_sqr(p, inv_y0, ops);
        let shift_poly = Poly::from_slice(&[x0, 1], p);
        let f_shift = curve.f.compose(&shift_poly, p, ops);
        let mut f12_c = [0u64; 13];
        for k in 0..=11 {
            f12_c[12 - k] = fp_mul(p, f_shift.coeff(k), inv_y0_sq, ops);
        }
        let f12 = Poly::from_slice(&f12_c, p);
        if f12.deg() != 12 || f12.lead() != 1 {
            return Err("Split even model F_{12} is not monic of degree 12".into());
        }

        let inv2 = fp_inv(p, 2 % p, ops);
        let mut y_c = [0u64; 7];
        y_c[6] = 1;
        for step in 0..6 {
            let target_deg = 11 - step;
            let c_idx = 5 - step;
            let mut sum = 0u64;
            for i in (c_idx + 1)..=6 {
                let j = target_deg - i;
                if j > c_idx && j <= 6 {
                    sum = fp_add(p, sum, fp_mul(p, y_c[i], y_c[j], ops), ops);
                }
            }
            let diff = fp_sub(p, f12.coeff(target_deg), sum, ops);
            y_c[c_idx] = fp_mul(p, diff, inv2, ops);
        }
        let y_inf = Poly::from_slice(&y_c, p);
        let delta_inf = f12.sub(&y_inf.sqr(p, ops), p, ops);
        debug_assert!(delta_inf.deg() <= GENUS as isize);

        Ok(Self {
            p,
            x0,
            y0,
            inv_y0,
            f12,
            y_inf,
            delta_inf,
        })
    }

    #[inline]
    pub fn map_odd_point_to_even(
        &self,
        ox: u64,
        oy: u64,
        ops: &mut OpCounter,
    ) -> Option<(u64, u64)> {
        let p = self.p;
        if ox == self.x0 {
            return None;
        }
        let dx = fp_sub(p, ox, self.x0, ops);
        let big_x = fp_inv(p, dx, ops);
        let x2 = fp_sqr(p, big_x, ops);
        let x4 = fp_sqr(p, x2, ops);
        let x6 = fp_mul(p, x4, x2, ops);
        let big_y = fp_mul(p, fp_mul(p, oy, self.inv_y0, ops), x6, ops);
        Some((big_x, big_y))
    }

    #[inline]
    pub fn map_even_point_to_odd(
        &self,
        big_x: u64,
        big_y: u64,
        ops: &mut OpCounter,
    ) -> Option<(u64, u64)> {
        let p = self.p;
        if big_x == 0 {
            return None;
        }
        let inv_x = fp_inv(p, big_x, ops);
        let x = fp_add(p, self.x0, inv_x, ops);
        let ix2 = fp_sqr(p, inv_x, ops);
        let ix4 = fp_sqr(p, ix2, ops);
        let ix6 = fp_mul(p, ix4, ix2, ops);
        let y = fp_mul(p, fp_mul(p, self.y0, big_y, ops), ix6, ops);
        Some((x, y))
    }

    pub fn map_odd_divisor_to_even(&self, d: &Div5, ops: &mut OpCounter) -> Option<(Poly, Poly)> {
        if d.deg as usize != GENUS {
            return None;
        }
        let p = self.p;
        let (u_odd, v_odd) = d.to_polys();
        let shift = Poly::from_slice(&[self.x0, 1], p);
        let u_sh = u_odd.compose(&shift, p, ops);
        let a0 = u_sh.coeff(0);
        if a0 == 0 {
            return None;
        }
        let inv_a0 = fp_inv(p, a0, ops);
        let mut ue_c = [0u64; 6];
        for j in 0..=5 {
            ue_c[5 - j] = fp_mul(p, u_sh.coeff(j), inv_a0, ops);
        }
        let u_even = Poly::from_slice(&ue_c, p);
        if u_even.deg() != 5 {
            return None;
        }
        let v_sh = v_odd.compose(&shift, p, ops);
        let mut ve_raw_c = [0u64; 7];
        for j in 0..=4 {
            ve_raw_c[6 - j] = fp_mul(p, v_sh.coeff(j), self.inv_y0, ops);
        }
        let v_raw = Poly::from_slice(&ve_raw_c, p);
        let v_even = v_raw.rem(&u_even, p, ops);
        Some((u_even, v_even))
    }

    pub fn pade_degree5_residuals(
        &self,
        u_even: &Poly,
        v_even: &Poly,
        ops: &mut OpCounter,
    ) -> Vec<PadeResidual> {
        let p = self.p;
        let mut out = Vec::with_capacity(3);
        let w = v_even.sub(&self.y_inf, p, ops).rem(u_even, p, ops);
        if w.is_zero() {
            return out;
        }
        let mut r_prev = *u_even;
        let mut r_cur = w;
        let mut t_prev = Poly::ZERO;
        let mut t_cur = Poly::constant(1, p);

        while !r_cur.is_zero() {
            let k = t_cur.deg();
            if (0..=2).contains(&k) && r_cur.deg() <= 4 - k {
                let k_u = k as usize;
                let lc_t = t_cur.lead();
                let inv_lc = if lc_t == 1 { 1 } else { fp_inv(p, lc_t, ops) };
                let b_poly = t_cur.scale(inv_lc, p, ops);
                let r_poly = r_cur.scale(inv_lc, p, ops);
                let coprime = k_u == 0 || b_poly.gcd_monic(&r_poly, p, ops).deg() == 0;
                if coprime {
                    let a_poly = b_poly.mul(&self.y_inf, p, ops).add(&r_poly, p, ops);
                    let b2_d = b_poly.sqr(p, ops).mul(&self.delta_inf, p, ops);
                    let two_byr =
                        b_poly
                            .mul(&self.y_inf, p, ops)
                            .mul(&r_poly, p, ops)
                            .scale(2 % p, p, ops);
                    let r2 = r_poly.sqr(p, ops);
                    let norm = b2_d.sub(&two_byr, p, ops).sub(&r2, p, ops);
                    if !norm.is_zero() && norm.deg() >= 5 {
                        let (quot, rem) = norm.divrem(u_even, p, ops);
                        if rem.is_zero() && quot.deg() >= 1 && quot.deg() <= GENUS as isize {
                            let d_res = quot.deg() as usize;
                            let p0_mult = (2 * k_u as i64) + 12 - (5 + d_res as i64);
                            out.push(PadeResidual {
                                k: k_u,
                                b_poly,
                                a_poly,
                                residual: quot.make_monic(p, ops),
                                d_res,
                                p0_mult,
                            });
                        }
                    }
                }
            }
            if t_cur.deg() >= 2 {
                break;
            }
            let (q, r_next) = r_prev.divrem(&r_cur, p, ops);
            let t_next = t_prev.sub(&q.mul(&t_cur, p, ops), p, ops);
            r_prev = r_cur;
            r_cur = r_next;
            t_prev = t_cur;
            t_cur = t_next;
        }
        out
    }

    pub fn eval_pade_root_point(
        &self,
        res: &PadeResidual,
        big_x: u64,
        ops: &mut OpCounter,
    ) -> Option<(u64, u64)> {
        let p = self.p;
        let bx = res.b_poly.eval(big_x, p, ops);
        if bx == 0 {
            return None;
        }
        let ax = res.a_poly.eval(big_x, p, ops);
        let big_y = if bx == 1 {
            ax
        } else {
            fp_mul(p, ax, fp_inv(p, bx, ops), ops)
        };
        Some((big_x, big_y))
    }

    pub fn batch_map_fb_to_even(
        &self,
        odd_fb: &[(u64, u64)],
        ops: &mut OpCounter,
    ) -> Vec<(usize, u64, u64, u64)> {
        let p = self.p;
        let mut indices = Vec::with_capacity(odd_fb.len());
        let mut dxs = Vec::with_capacity(odd_fb.len());
        for (idx, &(x, _)) in odd_fb.iter().enumerate() {
            if x != self.x0 {
                indices.push(idx);
                dxs.push(fp_sub(p, x, self.x0, ops));
            }
        }
        let xs_even = fp_batch_inv(p, &dxs, ops);
        let mut out = Vec::with_capacity(indices.len());
        for (pos, &fb_idx) in indices.iter().enumerate() {
            let big_x = xs_even[pos];
            let x2 = fp_sqr(p, big_x, ops);
            let x4 = fp_sqr(p, x2, ops);
            let x6 = fp_mul(p, x4, x2, ops);
            let y_odd = odd_fb[fb_idx].1;
            let big_y = fp_mul(p, fp_mul(p, y_odd, x6, ops), self.inv_y0, ops);
            let y_inf_x = self.y_inf.eval(big_x, p, ops);
            out.push((fb_idx, big_x, big_y, y_inf_x));
        }
        out
    }

    /// Exact Vieta `(e1, e2, d_res, p0_mult)` for degree-4 `r_poly` (norm deg 10) OR degree-3 `r_poly`
    /// (`t == 0` exact Padé cancellation -> norm deg `<= 9`, `d_res <= 5 = g`, `p0_mult = 12 - (d_base + d_res)`!).
    pub fn fast_vieta_top2_general(
        &self,
        u_base: &Poly,
        r_poly: &Poly,
        ops: &mut OpCounter,
    ) -> Option<(u64, u64, usize, i64)> {
        let p = self.p;
        let d_base = u_base.deg() as usize;
        let r_deg = r_poly.deg();
        if r_deg == 4 {
            let d_res = 10 - d_base;
            let r4 = r_poly.coeff(4);
            let r3 = r_poly.coeff(3);
            let r2 = r_poly.coeff(2);
            let y5 = self.y_inf.coeff(5);
            let y4 = self.y_inf.coeff(4);
            let two = 2 % p;
            let n10 = fp_neg(p, fp_mul(p, two, r4, ops), ops);
            let t9 = fp_add(p, r3, fp_mul(p, y5, r4, ops), ops);
            let n9 = fp_neg(p, fp_mul(p, two, t9, ops), ops);
            let t8 = fp_add(
                p,
                r2,
                fp_add(p, fp_mul(p, y5, r3, ops), fp_mul(p, y4, r4, ops), ops),
                ops,
            );
            let n8 = fp_sub(
                p,
                fp_neg(p, fp_mul(p, two, t8, ops), ops),
                fp_sqr(p, r4, ops),
                ops,
            );
            let inv_n10 = fp_inv(p, n10, ops);
            let m9 = fp_mul(p, n9, inv_n10, ops);
            let m8 = fp_mul(p, n8, inv_n10, ops);
            let u1 = u_base.coeff(d_base - 1);
            let u2 = u_base.coeff(d_base - 2);
            let q1 = fp_sub(p, m9, u1, ops);
            let q2 = fp_sub(p, fp_sub(p, m8, fp_mul(p, q1, u1, ops), ops), u2, ops);
            return Some((
                fp_neg(p, q1, ops),
                q2,
                d_res,
                12 - (d_base as i64 + d_res as i64),
            ));
        }
        // Degree `<= 3` (`t == 0` exact Padé cancellation -> `deg R <= 5 = g`!):
        let two_yr = self.y_inf.mul(r_poly, p, ops).scale(2 % p, p, ops);
        let norm = self
            .delta_inf
            .sub(&two_yr, p, ops)
            .sub(&r_poly.sqr(p, ops), p, ops);
        if norm.is_zero() || norm.deg() <= d_base as isize {
            return None;
        }
        let (quot, rem) = norm.divrem(u_base, p, ops);
        if !rem.is_zero() || quot.deg() < 2 {
            return None;
        }
        let q_monic = quot.make_monic(p, ops);
        let d_res = q_monic.deg() as usize;
        let e1 = fp_neg(p, q_monic.coeff(d_res - 1), ops);
        let e2 = q_monic.coeff(d_res - 2);
        Some((e1, e2, d_res, 12 - (d_base as i64 + d_res as i64)))
    }

    pub fn recover_odd_point_from_even_root(
        &self,
        big_x: u64,
        r_poly: &Poly,
        ops: &mut OpCounter,
    ) -> Option<(u64, u64)> {
        let p = self.p;
        if big_x == 0 {
            return None;
        }
        let big_y = fp_add(
            p,
            self.y_inf.eval(big_x, p, ops),
            r_poly.eval(big_x, p, ops),
            ops,
        );
        self.map_even_point_to_odd(big_x, big_y, ops)
    }
}

/// Round-2 2-parameter Gray-code step table (`b_i(a) = s_i - a * X_i`, frozen baseline).
pub struct GrayCodeStepTable {
    pub p: u64,
    pub deltas: Vec<Vec<u64>>,
}

impl GrayCodeStepTable {
    pub fn build(p: u64, xs_even: &[u64], max_bits: usize, ops: &mut OpCounter) -> Self {
        let mut deltas = Vec::with_capacity(max_bits);
        deltas.push(xs_even.to_vec());
        for bit in 1..max_bits {
            let prev = &deltas[bit - 1];
            let mut next = Vec::with_capacity(prev.len());
            for &v in prev {
                next.push(fp_add(p, v, v, ops));
            }
            deltas.push(next);
        }
        Self { p, deltas }
    }

    #[inline]
    pub fn apply_step(
        &self,
        b_cur: &mut [u64],
        bit: usize,
        bit_went_zero_to_one: bool,
        ops: &mut OpCounter,
    ) {
        let p = self.p;
        let delta = &self.deltas[bit];
        if bit_went_zero_to_one {
            for (slot, &d) in b_cur.iter_mut().zip(delta.iter()) {
                *slot = fp_sub(p, *slot, d, ops);
            }
        } else {
            for (slot, &d) in b_cur.iter_mut().zip(delta.iter()) {
                *slot = fp_add(p, *slot, d, ops);
            }
        }
    }
}

/// Lead R3-L2: Fused Split-Even 4-Point Gray-Code Padé Norm Stepper!
/// Given 4 fixed even-model points `(X_0..X_3, Y_0..Y_3)` (`Y_j != 0`) with `u_4(X) = prod (X - X_j)`,
/// precomputes the 4 exact Lagrange-residue update vectors:
///   `delta_t[j][pos] = (2 * Y_j / u_4'(X_j)) / (X_pos - X_j) mod p`
/// AND the 4 Lagrange basis polynomials `two_y_l[j] = 2 * Y_j * L_j(X)` (`deg <= 3`).
/// Flipping sign `j` (`+Y_j -> -Y_j` when bit `j` goes `0 -> 1`) shifts:
///   `r_4_new = r_4_old - two_y_l[j]`
///   `t_new[pos] = t_old[pos] + delta_t[j][pos]`  (strictly `1 fadd`, `0 fmul`, `0 finv` per FB point!)
pub struct FusedEvenGray4 {
    pub p: u64,
    pub u4: Poly,
    pub two_y_l: [Poly; 4],
    pub delta_t: [Vec<u64>; 4],
    pub inv_u4: Vec<u64>,
}

impl FusedEvenGray4 {
    /// Build the 4-bit Gray-code residue table for unique active even-model FB x-coordinates `xs_act`
    /// using ONE single Montgomery batch inversion for ALL `4 + 4 * xs_act.len()` denominators,
    /// AND derive `inv_u4[pos] = 1 / u_4(X_pos)` directly from the same reciprocals!
    pub fn build(
        p: u64,
        xs4: [u64; 4],
        ys4: [u64; 4],
        xs_act: &[u64],
        ops: &mut OpCounter,
    ) -> Self {
        let mut u4 = Poly::constant(1, p);
        for &x in &xs4 {
            u4 = u4.mul(&Poly::x_minus(x, p), p, ops);
        }
        // Compute u4'(X_j) = prod_{m != j} (X_j - X_m) and batch-invert all 4 together with (X_pos - X_j)!
        let m = xs_act.len();
        let mut all_denoms = Vec::with_capacity(4 + 4 * m);
        for j in 0..4 {
            let mut prod = 1u64;
            for k in 0..4 {
                if k != j {
                    prod = fp_mul(p, prod, fp_sub(p, xs4[j], xs4[k], ops), ops);
                }
            }
            all_denoms.push(prod);
        }
        for &xj in &xs4 {
            for &xi in xs_act {
                all_denoms.push(fp_sub(p, xi, xj, ops));
            }
        }
        let all_invs = fp_batch_inv(p, &all_denoms, ops);

        let mut two_y_l = [Poly::ZERO; 4];
        let mut delta_t: [Vec<u64>; 4] = [
            Vec::with_capacity(m),
            Vec::with_capacity(m),
            Vec::with_capacity(m),
            Vec::with_capacity(m),
        ];
        for j in 0..4 {
            let two_yj = fp_add(p, ys4[j], ys4[j], ops);
            let scale_j = fp_mul(p, two_yj, all_invs[j], ops); // 2 * Y_j / u4'(X_j)
            let mut lj_num = Poly::constant(1, p);
            for (k, &xk) in xs4.iter().enumerate() {
                if k != j {
                    lj_num = lj_num.mul(&Poly::x_minus(xk, p), p, ops);
                }
            }
            two_y_l[j] = lj_num.scale(scale_j, p, ops);
            let base = 4 + j * m;
            for pos in 0..m {
                delta_t[j].push(fp_mul(p, scale_j, all_invs[base + pos], ops));
            }
        }
        let mut inv_u4 = Vec::with_capacity(m);
        for pos in 0..m {
            let p01 = fp_mul(p, all_invs[4 + pos], all_invs[4 + m + pos], ops);
            let p23 = fp_mul(p, all_invs[4 + 2 * m + pos], all_invs[4 + 3 * m + pos], ops);
            inv_u4.push(fp_mul(p, p01, p23, ops));
        }
        Self {
            p,
            u4,
            two_y_l,
            delta_t,
            inv_u4,
        }
    }

    /// Flip sign bit `j` on both `+Y_i` and `-Y_i` tracks simultaneously (`1 fadd`, `0 fmul`, `0 finv`
    /// per signed FB point!).
    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub fn apply_sign_flip_pair(
        &self,
        r4: &mut Poly,
        t_pos: &mut [u64],
        t_neg: &mut [u64],
        has_neg: &[bool],
        bit: usize,
        bit_went_0_to_1: bool,
        ops: &mut OpCounter,
    ) {
        let p = self.p;
        let dt = &self.delta_t[bit];
        if bit_went_0_to_1 {
            *r4 = r4.sub(&self.two_y_l[bit], p, ops);
            for i in 0..dt.len() {
                let d = dt[i];
                t_pos[i] = fp_add(p, t_pos[i], d, ops);
                if has_neg[i] {
                    t_neg[i] = fp_add(p, t_neg[i], d, ops);
                }
            }
        } else {
            *r4 = r4.add(&self.two_y_l[bit], p, ops);
            for i in 0..dt.len() {
                let d = dt[i];
                t_pos[i] = fp_sub(p, t_pos[i], d, ops);
                if has_neg[i] {
                    t_neg[i] = fp_sub(p, t_neg[i], d, ops);
                }
            }
        }
    }

    /// Flip sign bit `j`: `bit_went_0_to_1 == true` means `eps_j: +1 -> -1`, so `r_4 -= two_y_l[j]`
    /// and `t_cur[pos] += delta_t[j][pos]` (`1 fadd`, `0 fmul`, `0 finv` per FB point!).
    #[inline]
    pub fn apply_sign_flip(
        &self,
        r4: &mut Poly,
        t_cur: &mut [u64],
        bit: usize,
        bit_went_0_to_1: bool,
        ops: &mut OpCounter,
    ) {
        let p = self.p;
        let dt = &self.delta_t[bit];
        if bit_went_0_to_1 {
            *r4 = r4.sub(&self.two_y_l[bit], p, ops);
            for (slot, &d) in t_cur.iter_mut().zip(dt.iter()) {
                *slot = fp_add(p, *slot, d, ops);
            }
        } else {
            *r4 = r4.add(&self.two_y_l[bit], p, ops);
            for (slot, &d) in t_cur.iter_mut().zip(dt.iter()) {
                *slot = fp_sub(p, *slot, d, ops);
            }
        }
    }
}

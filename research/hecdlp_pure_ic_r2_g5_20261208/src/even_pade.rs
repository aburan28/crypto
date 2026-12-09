//! Lead R2-L1 & Lead R2-L3 (Part A): Balanced Split Even-Model (`Y^2 = F_{12}(X)`,
//! `infinity_+, infinity_- in C_5(F_p)`) Padé / Half-GCD Degree-5 Residual Splitting,
//! 4-Point Rank-1 Amortized Even-Model Sieve (`t_i = (s_i - s_4)/(X_i - X_4)`), and
//! 3-Point Binary-Reflected Gray-Code 2-Parameter Even-Model Sieve (`b_i(a) = s_i - a * X_i`,
//! ZERO `fmul` / ZERO `finv` / `1 fadd` per FB point!).

use crate::curve::{Div5, HyperCurve5, GENUS};
use crate::field::{
    fp_add, fp_inv, fp_mul, fp_neg, fp_sqr, fp_sub, inv_mod_u64_uncounted, sqrt_mod_uncounted,
    OpCounter,
};
use crate::poly::Poly;

/// Balanced split even-degree model `Y^2 = F_{12}(X)` birationally isomorphic to `y^2 = f_{11}(x)`
/// via a rational non-Weierstrass point `(x0, y0)` (`y0 != 0`):
///   `X = 1 / (x - x0)`, `Y = y * X^6 / y0`,
///   `x = x0 + 1 / X`, `y = y0 * Y / X^6`.
/// Under this map, `infinity_odd <-> (0, 0)`, `(x0, +y0) <-> infinity_+`, `(x0, -y0) <-> infinity_-`,
/// so the regulator base point is `P_0 = [(x0, +y0)] - [infinity_odd]` (`D_inf = 2 * P_0`).
#[derive(Clone, Debug)]
pub struct EvenModel5 {
    pub p: u64,
    pub x0: u64,
    pub y0: u64,
    pub inv_y0: u64,
    pub f12: Poly,
    /// Unique monic degree-6 polynomial `Y_inf(X) = X^6 + c_5 X^5 + ... + c_0` such that
    /// `deg(F_{12}(X) - Y_inf(X)^2) <= 5`.
    pub y_inf: Poly,
    /// `delta_inf(X) = F_{12}(X) - Y_inf(X)^2` (`deg <= 5`).
    pub delta_inf: Poly,
}

/// One Padé / Half-GCD approximant `(B, r, A = B * Y_inf + r, R = (B^2 F_{12} - A^2)/u)`
/// with `deg B = k <= 2`, `deg r <= 4 - k`, and `deg R <= 5 = g`!
#[derive(Clone, Debug)]
pub struct PadeResidual {
    pub k: usize,
    pub b_poly: Poly,
    pub a_poly: Poly,
    pub residual: Poly, // monic or scaled; exact quotient `(B^2 F_{12} - A^2) / u_even`
    pub d_res: usize,
    pub p0_mult: i64, // exact multiplicity `2*k + 12 - (5 + d_res)` of regulator `P_0`!
}

impl EvenModel5 {
    /// Construct the balanced split even model from the first rational non-Weierstrass point
    /// `(x0, y0)` (`y0 != 0`) of `curve`, charging all setup ops to `ops`.
    pub fn from_odd_curve(curve: &HyperCurve5, ops: &mut OpCounter) -> Result<Self, String> {
        let p = curve.p;
        let mut chosen = None;
        for x in 0..p {
            let fx = curve.f.eval(x, p, ops);
            if fx == 0 {
                continue;
            }
            if let Some(y) = sqrt_mod_uncounted(fx, p) {
                if y != 0 {
                    let yc = y.min(p - y);
                    chosen = Some((x, yc));
                    break;
                }
            }
        }
        let Some((x0, y0)) = chosen else {
            return Err("No rational non-Weierstrass point found for split even model".into());
        };
        Self::from_odd_curve_at(curve, x0, y0, ops)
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

        // Expand f_shift(t) = f_{11}(x0 + t) = sum_{k=0}^{11} c_k t^k.
        let shift_poly = Poly::from_slice(&[x0, 1], p);
        let f_shift = curve.f.compose(&shift_poly, p, ops);
        // F_{12}(X) = inv_y0^2 * sum_{k=0}^{11} c_k X^{12 - k} (monic deg 12, F_{12}(0) = 0).
        let mut f12_c = [0u64; 13];
        for k in 0..=11 {
            f12_c[12 - k] = fp_mul(p, f_shift.coeff(k), inv_y0_sq, ops);
        }
        let f12 = Poly::from_slice(&f12_c, p);
        if f12.deg() != 12 || f12.lead() != 1 {
            return Err("Split even model F_{12} is not monic of degree 12".into());
        }

        // Compute Y_inf(X) = X^6 + c_5 X^5 + ... + c_0 such that deg(F_{12} - Y_inf^2) <= 5.
        let inv2 = fp_inv(p, 2 % p, ops);
        let mut y_c = [0u64; 7];
        y_c[6] = 1;
        for step in 0..6 {
            let target_deg = 11 - step; // 11, 10, 9, 8, 7, 6
            let c_idx = 5 - step; // 5, 4, 3, 2, 1, 0
                                  // Sum of y_c[i] * y_c[j] with i + j == target_deg, i > c_idx, j > c_idx.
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

    /// Map an odd-model affine point `(x, y)` (`x != x0`) to the even model `(X, Y)`.
    #[inline]
    pub fn map_odd_point_to_even(&self, x: u64, y: u64, ops: &mut OpCounter) -> Option<(u64, u64)> {
        let p = self.p;
        if x == self.x0 {
            return None;
        }
        let dx = fp_sub(p, x, self.x0, ops);
        let big_x = fp_inv(p, dx, ops);
        let x2 = fp_sqr(p, big_x, ops);
        let x4 = fp_sqr(p, x2, ops);
        let x6 = fp_mul(p, x4, x2, ops);
        let big_y = fp_mul(p, fp_mul(p, y, x6, ops), self.inv_y0, ops);
        Some((big_x, big_y))
    }

    /// Map an even-model affine point `(X, Y)` (`X != 0`) back to the odd model `(x, y)`.
    /// Returns `None` for `(0, 0) = infinity_odd` (which contributes `0` on `Jac(C_5)`).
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

    /// Map an odd-model degree-5 Mumford divisor `D = [u_odd, v_odd]` (`u_odd(x0) != 0`) directly
    /// to `(u_even(X), v_even(X))` on `Y^2 = F_{12}(X)` in `O(g^2)` ops (ZERO root-finding!).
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

    /// Lead R2-L1: Compute Half-GCD / Padé approximants `r(X) == B(X) (v_even - Y_inf) (mod u_even)`
    /// for `k = deg B in {0, 1, 2}` (`deg r <= 4 - k`), yielding up to 3 independent degree-`<= 5`
    /// residual polynomials `R_k(X) = (B^2 F_{12} - (B Y_inf + r)^2) / u_even`!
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

        // Extended Euclidean / Half-GCD sequence preserving `r_cur == t_cur * w (mod u_even)`.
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
                // Check coprimality gcd(B, r) == 1 (guarantees no spurious common zeros on B = 0).
                let coprime = if k_u == 0 {
                    true
                } else {
                    b_poly.gcd_monic(&r_poly, p, ops).deg() == 0
                };
                if coprime {
                    let a_poly = b_poly.mul(&self.y_inf, p, ops).add(&r_poly, p, ops);
                    // Compute norm `B^2 F_{12} - A^2 = B^2 * delta_inf - 2 B Y_inf r - r^2`
                    // (degree <= 10, saving high-degree cancellation work!).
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

    /// Evaluate the exact `(X, Y)` coordinate of a root `X_m` of `R_k(X)` where `B(X_m) Y_m = A(X_m)`.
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

    /// Precompute uncounted/counted inverse of `y0` helper for batch mapping FB points to even model.
    pub fn batch_map_fb_to_even(
        &self,
        odd_fb: &[(u64, u64)],
        ops: &mut OpCounter,
    ) -> Vec<(usize, u64, u64, u64)> {
        // Returns `(fb_idx, X_i, Y_i, Y_inf(X_i))` for all FB points with `x_i != x0`!
        let p = self.p;
        let mut indices = Vec::with_capacity(odd_fb.len());
        let mut dxs = Vec::with_capacity(odd_fb.len());
        for (idx, &(x, _y)) in odd_fb.iter().enumerate() {
            if x != self.x0 {
                indices.push(idx);
                dxs.push(fp_sub(p, x, self.x0, ops));
            }
        }
        let xs_even = crate::field::fp_batch_inv(p, &dxs, ops);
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

    /// Helper: compute the exact monic residual `R(X) = (F_{12}(X) - (Y_inf(X) + r_poly(X))^2) / u_base(X)`
    /// for a sieve function `h(X, Y) = Y - (Y_inf(X) + r_poly(X))` vanishing on `u_base`.
    /// Returns `(monic_residual, deg_res, p0_mult = 12 - (deg(u_base) + deg_res))`.
    pub fn sieve_residual_from_r(
        &self,
        u_base: &Poly,
        r_poly: &Poly,
        ops: &mut OpCounter,
    ) -> Option<(Poly, usize, i64)> {
        let p = self.p;
        let two_yr = self.y_inf.mul(r_poly, p, ops).scale(2 % p, p, ops);
        let r2 = r_poly.sqr(p, ops);
        let norm = self.delta_inf.sub(&two_yr, p, ops).sub(&r2, p, ops);
        if norm.is_zero() {
            return None;
        }
        let (quot, rem) = norm.divrem(u_base, p, ops);
        if !rem.is_zero() || quot.deg() < 1 {
            return None;
        }
        let d_base = u_base.deg() as usize;
        let d_res = quot.deg() as usize;
        let p0_mult = 12 - (d_base as i64 + d_res as i64);
        Some((quot.make_monic(p, ops), d_res, p0_mult))
    }

    /// Exact fast Vieta sum & product coefficients `(e1, e2)` for a degree-6 or degree-7 residual
    /// `R(X) = (delta_inf - 2 Y_inf r - r^2) / u_base` when `r` has degree 4 (`lead(r) = lc_r != 0`):
    /// Leading term of `norm` is `-2 * lc_r * X^{10}`, so monic `R(X)` has degree `10 - deg(u_base)`
    /// and its top 3 coefficients `(c_{d-1}, c_{d-2})` give `e_1 = sum(roots) = -c_{d-1}` and
    /// `e_2 = sum_{i<j} r_i r_j = c_{d-2}` in `O(1)` ops (NO full polynomial division needed!).
    pub fn fast_vieta_top2(
        &self,
        u_base: &Poly,
        r_poly: &Poly,
        ops: &mut OpCounter,
    ) -> Option<(u64, u64, usize, i64)> {
        let p = self.p;
        if r_poly.deg() != 4 {
            return None;
        }
        let d_base = u_base.deg() as usize;
        debug_assert!(d_base == 3 || d_base == 4);
        let d_res = 10 - d_base; // 6 for d_base=4, 7 for d_base=3
        let r4 = r_poly.coeff(4);
        let r3 = r_poly.coeff(3);
        let r2 = r_poly.coeff(2);
        let y6 = self.y_inf.coeff(6); // == 1
        let y5 = self.y_inf.coeff(5);
        let y4 = self.y_inf.coeff(4);
        let _ = y6;

        // Top 3 coeffs of `norm = delta_inf - 2 Y_inf r - r^2` at degrees 10, 9, 8:
        // deg(delta_inf) <= 5, deg(r^2) == 8 (r4^2 X^8).
        // [X^10] norm = -2 * r4
        // [X^9]  norm = -2 * (r3 + y5 * r4)
        // [X^8]  norm = -2 * (r2 + y5 * r3 + y4 * r4) - r4^2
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
        // Divide top 3 coeffs by n10 to make norm monic: m10 = 1, m9 = n9/n10, m8 = n8/n10.
        let inv_n10 = fp_inv(p, n10, ops);
        let m9 = fp_mul(p, n9, inv_n10, ops);
        let m8 = fp_mul(p, n8, inv_n10, ops);

        // Monic u_base = X^d + u_{d-1} X^{d-1} + u_{d-2} X^{d-2} + ...
        // Monic R = X^{d_res} + q1 X^{d_res-1} + q2 X^{d_res-2} + ...
        // Matching X^9: m9 = q1 + u_{d-1}  =>  q1 = m9 - u_{d-1}
        // Matching X^8: m8 = q2 + q1 * u_{d-1} + u_{d-2}  =>  q2 = m8 - q1 * u_{d-1} - u_{d-2}
        let u1 = u_base.coeff(d_base - 1);
        let u2 = u_base.coeff(d_base - 2);
        let q1 = fp_sub(p, m9, u1, ops);
        let q2 = fp_sub(p, fp_sub(p, m8, fp_mul(p, q1, u1, ops), ops), u2, ops);

        let e1 = fp_neg(p, q1, ops);
        let e2 = q2;
        let p0_mult = 12 - (d_base as i64 + d_res as i64); // == 2!
        Some((e1, e2, d_res, p0_mult))
    }

    /// Evaluate `Y = Y_inf(X) + r_poly(X)` at a recovered cofactor root `X` and map back to odd `(x, y)`
    /// (zero extra inversions if caller batches `X^{-1}`, or 1 `finv` here).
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

/// Precomputed Gray-code step tables for Lead R2-L3 Rank-1 Gray-Code Sliding-Window Sieve:
/// For a 3-point even-model base `(Q_1, Q_2, Q_3)` with `u_3(X), r_3(X)`, each FB point
/// `Q_i = (X_i, Y_i)` has precomputed `s_i = (Y_i - Y_inf(X_i) - r_3(X_i)) / u_3(X_i)`.
/// Stepping `a` along the binary reflected Gray code flips 1 bit `bit` (`a_new = a_old ^ (1 << bit)`),
/// updating `b_i(a) = s_i - a * X_i mod p` in ONE SINGLE `fadd` (`0 fmul`, `0 finv`) per FB point!
pub struct GrayCodeStepTable {
    pub p: u64,
    pub max_bits: usize,
    /// `deltas[bit][pos] = (2^bit * X_pos) mod p` for all active FB positions `pos`.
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
        Self {
            p,
            max_bits,
            deltas,
        }
    }

    /// Apply a single Gray-code rank-1 update (`add_delta == true` when bit turned 1 -> 0,
    /// `add_delta == false` when bit turned 0 -> 1 since `b_i(a) = s_i - a * X_i`):
    /// costs strictly `1 fadd` per FB point, `0 fmul`, `0 finv`!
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

/// Exact inverse mod `p` helper re-exported for tests/helpers.
#[inline]
pub fn uncounted_inv(a: u64, p: u64) -> u64 {
    inv_mod_u64_uncounted(a, p)
}

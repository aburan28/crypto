//! Lead R2-L1: Balanced Split Even-Model (`Y^2 = F_{18}(X)`, `infty_+, infty_- in C(F_p)`)
//! Padé / Half-GCD Degree-8 Residual Norm Splitting & Sieve.
//!
//! Maps a general ordinary odd-model curve `C_8: y^2 = f_{17}(x)` via a rational
//! non-Weierstrass point `P_0 = (x_0, y_0)` (`y_0 != 0`) to a monic split even-degree
//! model `C_8^even: Y^2 = F_{18}(X)` with truncated infinity series
//! `Y_inf(X) = X^9 + c_8 X^8 + ... + c_0` satisfying `deg(F_{18} - Y_inf^2) <= 8`.
//!
//! For any degree-8 Mumford divisor `(U(X), V(X))`, Half-GCD / XGCD produces up to 5
//! balanced Padé convergents `(B_k, r_k)` (`deg B_k = k <= 4`, `deg r_k <= 7 - k`) with
//! `r_k == B_k (V - Y_inf) (mod U)`. Because `deg(B_k Y_inf r_k) = k + 9 + (7 - k) = 16`,
//! `k` cancels identically and the residual norm
//! `R_Pade(X) = ((B_k Y_inf + r_k)^2 - B_k^2 F_{18}(X)) / U(X)`
//! has exact degree `<= 8 = g` (one full degree below Round 1's degree-9 odd-model pencil).
//!
//! The regulator divisor `D_inf = [infty_+] - [W_0] = psi([P_0] - [infty_odd])`
//! (with `2 D_inf = [infty_+] - [infty_-]`) is tracked explicitly as 1 dedicated sparse
//! column via the exact principal-divisor identity:
//! `D_U + psi^{-1}(R_Pade, V_R) + (2*deg(B_k) + 18 - deg(U) - deg(R_Pade)) * D_inf == O`.

use crate::bigint::Prng;
use crate::curve::{Curve8, Div8, GENUS};
use crate::field::Poly;
use crate::splitting::{
    canonicalize_quad_place, extract_irreducible_quads, extract_linear_roots, FactorBase1,
    QuadPlace, SplitDecomposition, SplitMode,
};

/// Birational split even-degree model `Y^2 = F_{18}(X)` of `C_8: y^2 = f_{17}(x)`
/// centered at rational non-Weierstrass point `P_0 = (x_0, y_0)`.
#[derive(Clone, Debug)]
pub struct EvenModel8 {
    pub p: u64,
    pub x0: u64,
    pub y0: u64,
    pub inv_y0: u64,
    pub inv_y0_sq: u64,
    /// Factor-base index of `P_0 = (x_0, y_0)` (regulator column `D_inf`) and its sign.
    pub p0_fb_idx: usize,
    pub p0_sign: i8,
    /// Monic degree-18 polynomial `F_{18}(X)`.
    pub f_even: Poly,
    /// Truncated square-root series `Y_inf(X) = X^9 + c_8 X^8 + ... + c_0`
    /// with `deg(F_{18}(X) - Y_inf(X)^2) <= 8`.
    pub y_inf: Poly,
    /// Precomputed `Delta_inf(X) = Y_inf(X)^2 - F_{18}(X)` (`deg <= 8`).
    pub delta_inf: Poly,
    /// Affine even-model coordinates `(X, Y_canon)` for every FB point `i != p0_fb_idx`.
    /// Entry `p0_fb_idx` is `None` (it sits at `infty_+`).
    pub fb_even_xy: Vec<Option<(u64, u64)>>,
    /// Map `X in 0..p` -> `Some(fb_idx)` for affine even-model points (`X = 0` is `W_0`).
    pub by_even_x: Vec<Option<usize>>,
    /// True if `F_{18}(X) == 0` (Weierstrass point on even model, including `X = 0`).
    pub is_even_weierstrass: Vec<bool>,
}

/// One balanced Padé convergent `(B, r)` yielding a degree-`<= 8` residual `(R, V_R)`.
#[derive(Clone, Debug)]
pub struct PadeResidual {
    pub deg_b: usize,
    pub b_poly: Poly,
    pub r_poly: Poly,
    pub resid_u: Poly,
    pub resid_v: Poly,
    /// Exact integer coefficient of `D_inf = [P_0] - [infty_odd]` in
    /// `D_U + psi^{-1}(resid_u, resid_v) + reg_coeff * D_inf == 0`.
    pub reg_coeff: i32,
}

impl EvenModel8 {
    /// Construct the split even-degree model `Y^2 = F_{18}(X)` from `curve` and `fb`,
    /// charging all field operations to `curve.k`.
    pub fn build(curve: &Curve8, fb: &FactorBase1) -> Result<Self, String> {
        let k = &curve.k;
        let p = k.p;
        if fb.is_empty() {
            return Err("No non-Weierstrass rational point available for split even model".into());
        }
        // Choose first canonical FB point P_0 = (x_0, y_0)
        let p0_fb_idx = 0usize;
        let x0 = fb.places[p0_fb_idx].x;
        let y0 = fb.places[p0_fb_idx].y_canon;
        let p0_sign = 1i8;
        let inv_y0 = k.inv(y0);
        let inv_y0_sq = k.sqr(inv_y0);

        // Expand f_shift(z) = f_{17}(x_0 + z)
        let f_shift = k.poly_shift_x(&curve.f, x0);
        // F_{18}(X) = y_0^{-2} * sum_{j=0}^{17} f_shift[j] * X^{18 - j}
        let mut f_even = Poly::ZERO;
        f_even.n = 19;
        for j in 0..=17 {
            let cj = f_shift.coeff(j);
            if cj != 0 {
                f_even.c[18 - j] = k.mul(cj, inv_y0_sq);
            }
        }
        f_even.c[18] = 1;
        f_even.trim();
        debug_assert_eq!(f_even.deg(), 18);
        debug_assert_eq!(f_even.c[18], 1);

        // Compute Y_inf(X) = X^9 + c_8 X^8 + ... + c_0 such that deg(F_{18} - Y_inf^2) <= 8
        let inv2 = (p + 1) >> 1;
        let mut y_inf = Poly::ZERO;
        y_inf.n = 10;
        y_inf.c[9] = 1;
        for m in (0..=8).rev() {
            let target = f_even.coeff(9 + m);
            let mut sum = 0u64;
            for i in (m + 1)..=8 {
                let j = 9 + m - i;
                if j > m && j <= 8 {
                    let prod = k.mul(y_inf.c[i], y_inf.c[j]);
                    sum = k.add(sum, prod);
                }
            }
            let diff = k.sub(target, sum);
            y_inf.c[m] = k.mul(diff, inv2);
        }
        let y_inf_sq = k.poly_sqr(&y_inf);
        let delta_inf = k.poly_sub(&y_inf_sq, &f_even);
        debug_assert!(
            delta_inf.is_zero() || delta_inf.deg() <= GENUS,
            "deg(Y_inf^2 - F_18) must be <= 8, got {}",
            delta_inf.deg()
        );

        // Map all affine FB points via psi(x, y) = (X = (x - x_0)^{-1}, Y = y * y_0^{-1} * X^9)
        let mut diffs = vec![0u64; fb.len()];
        for (i, pl) in fb.places.iter().enumerate() {
            if i != p0_fb_idx {
                diffs[i] = k.sub(pl.x, x0);
            }
        }
        let inv_diffs = k.batch_inv(&diffs);
        let mut fb_even_xy = vec![None; fb.len()];
        let mut by_even_x = vec![None; p as usize];
        let mut is_even_weierstrass = vec![false; p as usize];
        is_even_weierstrass[0] = true; // W_0 = (0, 0) = psi(infty_odd)

        for (i, pl) in fb.places.iter().enumerate() {
            if i == p0_fb_idx {
                continue;
            }
            let x_e = inv_diffs[i];
            let x2 = k.sqr(x_e);
            let x4 = k.sqr(x2);
            let x8 = k.sqr(x4);
            let x9 = k.mul(x8, x_e);
            let y_e = k.mul(k.mul(pl.y_canon, inv_y0), x9);
            fb_even_xy[i] = Some((x_e, y_e));
            by_even_x[x_e as usize] = Some(i);
        }
        // Mark odd-model Weierstrass points mapped to even-model X-coordinates
        for x in 0..p {
            if fb.is_weierstrass_x[x as usize] && x != x0 {
                let x_e = k.inv(k.sub(x, x0));
                is_even_weierstrass[x_e as usize] = true;
            }
        }

        Ok(Self {
            p,
            x0,
            y0,
            inv_y0,
            inv_y0_sq,
            p0_fb_idx,
            p0_sign,
            f_even,
            y_inf,
            delta_inf,
            fb_even_xy,
            by_even_x,
            is_even_weierstrass,
        })
    }

    /// Push forward an odd-model Mumford divisor `(u_odd, v_odd)` (`deg <= 8`) with
    /// `u_odd(x_0) != 0` to its affine even-model Mumford pair `(U(X), V(X))`.
    pub fn pushforward_divisor(&self, curve: &Curve8, d: &Div8) -> Option<(Poly, Poly)> {
        if d.is_identity() {
            return Some((Poly::ONE, Poly::ZERO));
        }
        let k = &curve.k;
        let (u_odd, v_odd) = curve.unpack(d);
        let u_shift = k.poly_shift_x(&u_odd, self.x0);
        let c0 = u_shift.coeff(0);
        if c0 == 0 {
            return None; // Support contains P_0 or -P_0
        }
        let du = u_odd.deg();
        let inv_c0 = k.inv(c0);
        let mut u_even = Poly::ZERO;
        u_even.n = du + 1;
        for j in 0..=du {
            u_even.c[du - j] = k.mul(u_shift.coeff(j), inv_c0);
        }
        u_even.c[du] = 1;
        u_even.trim();

        let v_shift = k.poly_shift_x(&v_odd, self.x0);
        // X^9 * v_shift(1/X) = sum_{j=0}^{du-1} v_shift[j] * X^{9 - j}
        let mut x9_v = Poly::ZERO;
        x9_v.n = 10;
        for j in 0..du {
            let vj = v_shift.coeff(j);
            if vj != 0 {
                x9_v.c[9 - j] = vj;
            }
        }
        x9_v.trim();
        let v_scaled = k.poly_scale(&x9_v, self.inv_y0);
        let v_even = k.poly_rem(&v_scaled, &u_even);
        Some((u_even, v_even))
    }

    /// Resolve an affine even-model point `(X, Y)` back to `(fb_idx, sign)` on `C_8`,
    /// returning `Ok(None)` for Weierstrass points (including `W_0 = (0, 0)`).
    #[inline]
    pub fn resolve_even_point(
        &self,
        x_e: u64,
        y_e: u64,
    ) -> Result<Option<(usize, i8)>, &'static str> {
        if y_e == 0 {
            if self.is_even_weierstrass[x_e as usize] {
                return Ok(None);
            }
            return Err("even-model y=0 point is not Weierstrass");
        }
        let idx = self.by_even_x[x_e as usize].ok_or("even X not in factor base")?;
        let (_, y_c) = self.fb_even_xy[idx].ok_or("even FB point missing")?;
        if y_e == y_c {
            Ok(Some((idx, 1)))
        } else if y_e + y_c == self.p {
            Ok(Some((idx, -1)))
        } else {
            Err("even-model Y coordinate mismatch")
        }
    }

    /// Pull back an irreducible even-model quadratic divisor `[X^2 + q1*X + q0, v1*X + v0]`
    /// to its canonical odd-model `QuadPlace` on `C_8`.
    pub fn pullback_quad(
        &self,
        curve: &Curve8,
        q_even: &Poly,
        v_even: &Poly,
    ) -> Result<Option<(QuadPlace, i8)>, &'static str> {
        let k = &curve.k;
        let q0 = q_even.coeff(0);
        let q1 = q_even.coeff(1);
        if q0 == 0 {
            return Err("irreducible quadratic cannot have root X = 0");
        }
        let inv_q0 = k.inv(q0);
        // z = x - x_0 = X^{-1}: z^2 + (q1/q0) z + (1/q0) = 0
        let z_quad = Poly::from_slice(&[inv_q0, k.mul(q1, inv_q0), 1]);
        // Shift z = x - x_0 -> q_odd(x) = z_quad(x - x_0)
        let neg_x0 = k.neg(self.x0);
        let q_odd = k.poly_shift_x(&z_quad, neg_x0);

        // v_odd(x) = y_0 * (v1 * z^8 + v0 * z^9) mod q_odd(x), where z = x - x_0
        let z_poly = Poly::from_slice(&[neg_x0, 1]);
        let z2 = k.poly_sqr_mod(&z_poly, &q_odd);
        let z4 = k.poly_sqr_mod(&z2, &q_odd);
        let z8 = k.poly_sqr_mod(&z4, &q_odd);
        let z9 = k.poly_mul_mod(&z8, &z_poly, &q_odd);
        let term1 = k.poly_scale(&z8, v_even.coeff(1));
        let term0 = k.poly_scale(&z9, v_even.coeff(0));
        let v_odd = k.poly_scale(&k.poly_add(&term1, &term0), self.y0);
        let v_odd = k.poly_rem(&v_odd, &q_odd);
        canonicalize_quad_place(
            k,
            q_odd.coeff(0),
            q_odd.coeff(1),
            v_odd.coeff(0),
            v_odd.coeff(1),
        )
    }

    /// Compute all balanced Padé / Half-GCD convergents `(B_k, r_k)` (`deg B_k <= 4`)
    /// for `(U(X), V(X))` (`deg U <= 8`), each yielding a degree-`<= 8` residual norm
    /// `R_Pade(X) = ((B_k Y_inf + r_k)^2 - B_k^2 F_{18}(X)) / U(X)`.
    pub fn pade_convergents(
        &self,
        curve: &Curve8,
        u_even: &Poly,
        v_even: &Poly,
    ) -> Vec<PadeResidual> {
        let k = &curve.k;
        let du = u_even.deg();
        if du == 0 || du > GENUS {
            return Vec::new();
        }
        // W = (V - Y_inf) mod U
        let y_inf_mod = k.poly_rem(&self.y_inf, u_even);
        let w = k.poly_sub(v_even, &y_inf_mod);
        if w.is_zero() {
            return Vec::new();
        }

        let max_k = GENUS / 2; // 4
        let mut out = Vec::with_capacity(max_k + 1);

        let mut r_prev = *u_even;
        let mut b_prev = Poly::ZERO;
        let mut r_cur = w;
        let mut b_cur = Poly::ONE;

        while !r_cur.is_zero() && b_cur.deg() <= max_k {
            let deg_b = b_cur.deg();
            let deg_r = r_cur.deg();
            if deg_b + deg_r < du {
                // Compute norm N(X) = B^2 (Y_inf^2 - F_{18}) + 2 B Y_inf r + r^2
                // Using precomputed delta_inf = Y_inf^2 - F_{18} (`deg <= 8`) keeps
                // every intermediate degree <= 16 instead of 26!
                let b_sq = k.poly_sqr(&b_cur);
                let term_delta = k.poly_mul(&b_sq, &self.delta_inf);
                let br = k.poly_mul(&b_cur, &r_cur);
                let br_y = k.poly_mul(&br, &self.y_inf);
                let term_cross = k.poly_add(&br_y, &br_y);
                let term_r2 = k.poly_sqr(&r_cur);
                let norm = k.poly_add(&k.poly_add(&term_delta, &term_cross), &term_r2);

                let (resid_raw, rem_zero) = k.poly_div_rem(&norm, u_even);
                debug_assert!(rem_zero.is_zero(), "U must divide Padé norm exactly");

                if !resid_raw.is_zero() && resid_raw.deg() <= GENUS {
                    let resid_u = k.poly_make_monic(&resid_raw);
                    let deg_res = resid_u.deg();
                    // Check gcd(B, resid_u) == 1 so Y_j = Y_inf + r/B is well-defined on resid_u
                    let (g_br, s_inv_b, _) = k.poly_xgcd(&b_cur, &resid_u);
                    if g_br.n == 1 {
                        // V_R = (Y_inf + r * B^{-1}) mod resid_u
                        let r_over_b = k.poly_mul_mod(&r_cur, &s_inv_b, &resid_u);
                        let y_inf_r = k.poly_rem(&self.y_inf, &resid_u);
                        let resid_v = k.poly_add(&y_inf_r, &r_over_b);
                        let reg_coeff = (2 * deg_b + 18) as i32 - (du + deg_res) as i32;
                        out.push(PadeResidual {
                            deg_b,
                            b_poly: b_cur,
                            r_poly: r_cur,
                            resid_u,
                            resid_v,
                            reg_coeff,
                        });
                    }
                }
            }

            if b_cur.deg() == max_k {
                break;
            }
            let (q, r_next) = k.poly_div_rem(&r_prev, &r_cur);
            let b_next = k.poly_sub(&b_prev, &k.poly_mul(&q, &b_cur));
            r_prev = r_cur;
            b_prev = b_cur;
            r_cur = r_next;
            b_cur = b_next;
        }
        out
    }

    /// Factor an even-model residual `(resid_u, resid_v)` under `mode` (`Quad2Lp` / `Quad1Lp` / `PelletB1`),
    /// pulling every degree-1 and irreducible degree-2 place back to canonical `C_8` indices,
    /// and appending the exact `reg_coeff * D_inf` term!
    ///
    /// Returns `decomp` such that `D_U + decomp == 0` on `Jac(C_8)` (i.e. `D_U = -decomp`).
    pub fn split_even_residual(
        &self,
        curve: &Curve8,
        res: &PadeResidual,
        mode: SplitMode,
        rng: &mut Prng,
    ) -> Option<SplitDecomposition> {
        let k = &curve.k;
        let mut decomp =
            self.split_even_poly_inner(curve, &res.resid_u, &res.resid_v, mode, rng)?;
        // Add regulator term `reg_coeff * [P_0 - inf]`
        decomp.accumulate_deg1(self.p0_fb_idx, res.reg_coeff * i32::from(self.p0_sign));
        decomp.canonicalize();
        let _ = k;
        Some(decomp)
    }

    fn split_even_poly_inner(
        &self,
        curve: &Curve8,
        u: &Poly,
        v: &Poly,
        mode: SplitMode,
        rng: &mut Prng,
    ) -> Option<SplitDecomposition> {
        let k = &curve.k;
        if u.n <= 1 {
            return Some(SplitDecomposition::default());
        }
        let u_mon = k.poly_make_monic(u);
        let d_u = u_mon.deg();

        // Handle repeated factors cleanly
        let du = k.poly_deriv(&u_mon);
        let sqf_g = k.poly_gcd(&u_mon, &du);
        if sqf_g.n > 1 {
            let (u_red, _) = k.poly_div_rem(&u_mon, &sqf_g);
            let mut d1 =
                self.split_even_poly_inner(curve, &k.poly_make_monic(&u_red), v, mode, rng)?;
            let d2 = self.split_even_poly_inner(curve, &sqf_g, v, mode, rng)?;
            d1.add_scaled(&d2, 1);
            d1.canonicalize();
            let max_q = match mode {
                SplitMode::PelletB1 => 0,
                SplitMode::Quad1Lp => 1,
                SplitMode::Quad2Lp => 2,
                SplitMode::FullB2 => 8,
            };
            if d1.quad_terms.len() <= max_q {
                return Some(d1);
            }
            return None;
        }

        if mode == SplitMode::PelletB1 && k.pellet_disc_legendre(&u_mon) != 1 {
            return None;
        }

        let h1 = k.poly_pow_mod(Poly::X, k.p, &u_mon);
        let g1 = k.poly_gcd(&k.poly_sub(&h1, &Poly::X), &u_mon);
        let deg_g1 = g1.deg();
        let deg_rem = d_u - deg_g1;
        let max_quad_deg = match mode {
            SplitMode::PelletB1 => 0,
            SplitMode::Quad1Lp => 2,
            SplitMode::Quad2Lp => 4,
            SplitMode::FullB2 => d_u,
        };
        if deg_rem > max_quad_deg || !deg_rem.is_multiple_of(2) {
            return None;
        }

        let mut decomp = SplitDecomposition::default();
        if deg_rem > 0 {
            let (q_rem_raw, _) = k.poly_div_rem(&u_mon, &g1);
            let q_rem = k.poly_make_monic(&q_rem_raw);
            if deg_rem > 2 {
                let h1_q = k.poly_rem(&h1, &q_rem);
                let h2_q = k.poly_compose_mod(&h1_q, &h1_q, &q_rem);
                if h2_q != Poly::X {
                    return None;
                }
            }
            let mut quads = Vec::new();
            extract_irreducible_quads(k, &q_rem, rng, &mut quads);
            if quads.len() * 2 != deg_rem {
                return None;
            }
            for q in quads {
                let v_q = k.poly_rem(v, &q);
                match self.pullback_quad(curve, &q, &v_q) {
                    Ok(Some((qp, sgn))) => decomp.accumulate_quad(qp, i32::from(sgn)),
                    Ok(None) => {}
                    Err(_) => return None,
                }
            }
        }
        if deg_g1 > 0 {
            let mut roots = Vec::with_capacity(deg_g1);
            extract_linear_roots(k, &g1, rng, &mut roots);
            if roots.len() != deg_g1 {
                return None;
            }
            for x_e in roots {
                let y_e = k.poly_eval(v, x_e);
                match self.resolve_even_point(x_e, y_e) {
                    Ok(Some((idx, sgn))) => decomp.accumulate_deg1(idx, i32::from(sgn)),
                    Ok(None) => {}
                    Err(_) => return None,
                }
            }
        }
        decomp.canonicalize();
        Some(decomp)
    }

    /// Pull an even-model Mumford divisor `(U_even, V_even)` back to an exact `Div8`
    /// on `Jac(C_8)` (used to certify the exact principal-divisor identity on `Jac(C_8)`!).
    pub fn pullback_divisor_to_jac(&self, curve: &Curve8, u_even: &Poly, v_even: &Poly) -> Div8 {
        let k = &curve.k;
        if u_even.n <= 1 {
            return Div8::IDENTITY;
        }
        // Strip factor X = 0 if present (corresponds to W_0 = infty_odd, which is identity!)
        let mut u_work = k.poly_make_monic(u_even);
        while u_work.n > 1 && u_work.c[0] == 0 {
            let (q, _) = k.poly_div_rem(&u_work, &Poly::X);
            u_work = q;
        }
        if u_work.n <= 1 {
            return Div8::IDENTITY;
        }
        let d = u_work.deg();
        let inv_c0 = k.inv(u_work.c[0]);
        // u_z(z) = c0^{-1} * z^d * u_work(1/z)
        let mut u_z = Poly::ZERO;
        u_z.n = d + 1;
        for j in 0..=d {
            u_z.c[d - j] = k.mul(u_work.coeff(j), inv_c0);
        }
        u_z.c[d] = 1;
        u_z.trim();
        let neg_x0 = k.neg(self.x0);
        let u_odd = k.poly_shift_x(&u_z, neg_x0);

        // v_odd(x) = y_0 * sum_{j=0}^{d-1} v_even[j] * z^{9 - j} mod u_odd(x), z = x - x_0
        let z_poly = Poly::from_slice(&[neg_x0, 1]);
        let mut z_pows = [Poly::ONE; 10];
        for i in 1..10 {
            z_pows[i] = k.poly_mul_mod(&z_pows[i - 1], &z_poly, &u_odd);
        }
        let mut v_sum = Poly::ZERO;
        for j in 0..v_even.n {
            let vj = v_even.c[j];
            if vj != 0 && j <= 9 {
                let term = k.poly_scale(&z_pows[9 - j], vj);
                v_sum = k.poly_add(&v_sum, &term);
            }
        }
        let v_odd = k.poly_rem(&k.poly_scale(&v_sum, self.y0), &u_odd);
        curve.reduce(u_odd, v_odd)
    }

    /// Build a zero-Cantor degree-8 even-model Mumford divisor `(U_8, V_8)` from 8
    /// distinct affine FB indices `fb_idxs` with signs `signs` (`+1` or `-1`).
    /// Also returns the exact FB-side terms `sum_{r=0}^7 signs[r] * P_{fb_idxs[r]}`.
    pub fn build_fb_tuple_divisor(
        &self,
        curve: &Curve8,
        fb_idxs: &[usize; GENUS],
        signs: &[i8; GENUS],
    ) -> Option<(Poly, Poly, SplitDecomposition)> {
        let k = &curve.k;
        let mut xs = [0u64; GENUS];
        let mut ys = [0u64; GENUS];
        let mut lhs = SplitDecomposition::default();
        for r in 0..GENUS {
            let idx = fb_idxs[r];
            let (xe, yc) = self.fb_even_xy[idx]?;
            xs[r] = xe;
            ys[r] = if signs[r] >= 0 { yc } else { k.neg(yc) };
            lhs.accumulate_deg1(idx, i32::from(signs[r]));
        }
        // Build U_8(X) = prod (X - xs[r]) and Lagrange-interpolate V_8(X)
        let mut u = Poly::ONE;
        for &xe in &xs {
            let lin = Poly::from_slice(&[k.neg(xe), 1]);
            u = k.poly_mul(&u, &lin);
        }
        // Compute U'(xs[r]) and batch-invert once
        let du = k.poly_deriv(&u);
        let mut denoms = [0u64; GENUS];
        for r in 0..GENUS {
            denoms[r] = k.poly_eval(&du, xs[r]);
            if denoms[r] == 0 {
                return None;
            }
        }
        let invs = k.batch_inv(&denoms);
        let mut v = Poly::ZERO;
        for r in 0..GENUS {
            let lin = Poly::from_slice(&[k.neg(xs[r]), 1]);
            let (basis, _) = k.poly_div_rem(&u, &lin);
            let scale = k.mul(ys[r], invs[r]);
            v = k.poly_add(&v, &k.poly_scale(&basis, scale));
        }
        lhs.canonicalize();
        Some((u, v, lhs))
    }
}

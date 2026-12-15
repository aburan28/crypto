//! Unified Multi-Genus (`g = 2..=9`) Birational Split-Even Model `Y^2 = F_{2g+2}(X)`
//! (`infty_+, infty_- in C_g(F_p)`) and 2D Bi-Gray Padé Norm Sieve:
//! - **Axis 1 (`0 fmul` Gray Sign-Cube Axis)**: Binary-reflected Gray code updating every FB
//!   hitting slope `t_j^+/-(sigma)` in `0 fmul, 0 finv, 2 fadd` via exact `U_g(X)` cancellation.
//! - **Axis 2 (`0 fmul` Second-Order Finite-Difference Shift Axis)**: Orthogonal shift
//!   `t(v) = t_0 + v * h` updating `R_{sigma, t}(X) = R_0(X) + 2 t A_0(X) + t^2 U_g(X)` in
//!   `0 fmul, 0 finv` per step.
//! - Exact principal-divisor regulator identity:
//!   `D_base + psi^{-1}(R, V_R) + (g + 2 - deg(R)) * D_inf == O` in `Jac(C_g)(F_p)`.

use crate::bigint::Prng;
use crate::curve::CurveG;
use crate::field::{OpCounter, Poly};
use crate::pellet_ntt::{pellet_disc_legendre, poly_pow_x_p_fast_monic};
use crate::splitting::{
    canonicalize_quad_place, extract_irreducible_quads, extract_linear_roots, FactorBase1,
    SplitDecomposition, SplitMode,
};

#[derive(Clone, Debug)]
pub struct EvenModelG {
    pub genus: usize,
    pub p: u64,
    pub x0: u64,
    pub y0: u64,
    pub inv_y0: u64,
    pub inv_y0_sq: u64,
    pub p0_fb_idx: usize,
    pub p0_sign: i8,
    pub f_even: Poly,
    pub y_inf: Poly,
    pub delta_inf: Poly,
    pub fb_even_xy: Vec<Option<(u64, u64)>>,
    pub by_even_x: Vec<Option<usize>>,
    pub is_even_weierstrass: Vec<bool>,
}

impl EvenModelG {
    pub fn build(curve: &CurveG, fb: &FactorBase1) -> Result<Self, String> {
        let g = curve.genus;
        let deg_f = 2 * g + 1;
        let deg_even = 2 * g + 2;
        let k = &curve.k;
        let p = k.p;
        if fb.is_empty() {
            return Err("No non-Weierstrass rational point available for split even model".into());
        }
        let p0_fb_idx = 0usize;
        let x0 = fb.places[p0_fb_idx].x;
        let y0 = fb.places[p0_fb_idx].y_canon;
        let p0_sign = 1i8;
        let inv_y0 = k.inv(y0);
        let inv_y0_sq = k.sqr(inv_y0);

        let f_shift = k.poly_shift_x(&curve.f, x0);
        let mut f_even = Poly::ZERO;
        f_even.n = deg_even + 1;
        for j in 0..=deg_f {
            let cj = f_shift.coeff(j);
            if cj != 0 {
                f_even.c[deg_even - j] = k.mul(cj, inv_y0_sq);
            }
        }
        f_even.c[deg_even] = 1;
        f_even.trim();
        debug_assert_eq!(f_even.deg(), deg_even);

        let inv2 = (p + 1) >> 1;
        let mut y_inf = Poly::ZERO;
        y_inf.n = g + 2;
        y_inf.c[g + 1] = 1;
        for m in (0..=g).rev() {
            let target = f_even.coeff(g + 1 + m);
            let mut sum = 0u64;
            for i in (m + 1)..=g {
                let j = g + 1 + m - i;
                if j > m && j <= g {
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
            delta_inf.is_zero() || delta_inf.deg() <= g,
            "deg(Y_inf^2 - F_{{2g+2}}) must be <= {g}"
        );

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
        is_even_weierstrass[0] = true;

        for (i, pl) in fb.places.iter().enumerate() {
            if i == p0_fb_idx {
                continue;
            }
            let x_e = inv_diffs[i];
            let x_gp1 = k.pow(x_e, (g + 1) as u64);
            let y_e = k.mul(k.mul(pl.y_canon, inv_y0), x_gp1);
            fb_even_xy[i] = Some((x_e, y_e));
            by_even_x[x_e as usize] = Some(i);
        }
        for x in 0..p {
            if fb.is_weierstrass_x[x as usize] && x != x0 {
                let x_e = k.inv(k.sub(x, x0));
                is_even_weierstrass[x_e as usize] = true;
            }
        }

        Ok(Self {
            genus: g,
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

    #[inline]
    pub fn resolve_even_point(
        &self,
        x_e: u64,
        y_e: u64,
    ) -> Result<Option<(usize, i8)>, &'static str> {
        if x_e == 0 || y_e == 0 {
            if self.is_even_weierstrass[x_e as usize] {
                return Ok(None);
            }
            return Err("even point with Y=0 is not Weierstrass");
        }
        let idx = self.by_even_x[x_e as usize].ok_or("even X not in primary FB")?;
        let (_, y_c) = self.fb_even_xy[idx].ok_or("missing even FB coords")?;
        if y_e == y_c {
            Ok(Some((idx, 1)))
        } else if y_e + y_c == self.p {
            Ok(Some((idx, -1)))
        } else {
            Err("even Y mismatch")
        }
    }

    pub fn pullback_even_quad(
        &self,
        curve: &CurveG,
        q_e: &Poly,
        v_e: &Poly,
    ) -> Result<Option<(crate::splitting::QuadPlace, i8)>, &'static str> {
        let k = &curve.k;
        let q0 = q_e.coeff(0);
        let q1 = q_e.coeff(1);
        if q0 == 0 {
            return Err("even quadratic has root X=0");
        }
        let inv_q0 = k.inv(q0);
        let z_poly = Poly::from_slice(&[inv_q0, k.mul(q1, inv_q0), 1]);
        let q_odd = k.poly_shift_x(&z_poly, k.neg(self.x0));
        let q_odd_m = k.poly_make_monic(&q_odd);

        let z_lin = Poly::from_slice(&[0, 1]);
        let z_gp1 = k.poly_pow_mod(z_lin, (self.genus + 1) as u64, &z_poly);
        let x_of_z = Poly::from_slice(&[k.neg(q1), k.neg(q0)]);
        let ve_of_z = k.poly_add(
            &Poly::from_slice(&[v_e.coeff(0)]),
            &k.poly_scale(&x_of_z, v_e.coeff(1)),
        );
        let y_of_z = k.poly_scale(&k.poly_mul_mod(&ve_of_z, &z_gp1, &z_poly), self.y0);
        let v_odd = k.poly_rem(&k.poly_shift_x(&y_of_z, k.neg(self.x0)), &q_odd_m);
        canonicalize_quad_place(
            k,
            q_odd_m.coeff(0),
            q_odd_m.coeff(1),
            v_odd.coeff(0),
            v_odd.coeff(1),
        )
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct BiGrayStats {
    pub tuples_processed: u64,
    pub gray_steps: u64,
    pub fb_updates: u64,
    pub fd_shift_steps: u64,
    pub fd_exact_matches: u64,
    pub deg_g_hot_tested: u64,
    pub deg_gp1_hot_tested: u64,
    pub deg_g_relations: u64,
    pub deg_gp1_relations: u64,
    pub pellet_aborts: u64,
    pub gray_step_fmul: u64,
    pub fd_step_fmul: u64,
    pub step_fadd: u64,
}

pub struct BiGrayEvenSieveG {
    pub genus: usize,
    pub p: u64,
    pub t_pos: Vec<u64>,
    pub t_neg: Vec<u64>,
    pub hit_counts: Vec<u16>,
    pub touched_t: Vec<usize>,
    pub stats: BiGrayStats,
}

impl BiGrayEvenSieveG {
    pub fn new(genus: usize, p: u64, fb_len: usize) -> Self {
        Self {
            genus,
            p,
            t_pos: vec![0u64; fb_len],
            t_neg: vec![0u64; fb_len],
            hit_counts: vec![0u16; p as usize],
            touched_t: Vec::with_capacity(2 * fb_len + 8),
            stats: BiGrayStats::default(),
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn run_fd_shift_axis_check(
        &mut self,
        curve: &CurveG,
        even: &EvenModelG,
        u_base: &Poly,
        a0: &Poly,
        t0: u64,
        step_h: u64,
        shift_steps: usize,
    ) -> (OpCounter, usize) {
        let k = &curve.k;
        let g = curve.genus;
        let a0_sq = k.poly_sqr(a0);
        let diff0 = k.poly_sub(&a0_sq, &even.f_even);
        let (r0, rem0) = k.poly_div_rem(&diff0, u_base);
        debug_assert!(rem0.is_zero(), "U_g divides A_0^2 - F_{{2g+2}}");

        let two_a0 = k.poly_add(a0, a0);
        let t0_sq = k.sqr(t0);
        let mut r_cur = k.poly_add(
            &r0,
            &k.poly_add(&k.poly_scale(&two_a0, t0), &k.poly_scale(u_base, t0_sq)),
        );
        let h_sq = k.sqr(step_h);
        let two_t0_h = k.mul(k.add(t0, t0), step_h);
        let mut delta1 = k.poly_add(
            &k.poly_scale(&two_a0, step_h),
            &k.poly_scale(u_base, k.add(two_t0_h, h_sq)),
        );
        let delta2 = k.poly_scale(u_base, k.add(h_sq, h_sq));

        let ops_step_0 = k.ops();
        let mut matches = 0usize;
        let mut t_val = t0;
        for _v in 0..shift_steps {
            let ops_before_step = k.ops();
            let mut next_r = Poly::ZERO;
            let len_r = (g + 2).max(r_cur.n).max(delta1.n);
            next_r.n = len_r;
            for (i, slot) in next_r.c.iter_mut().enumerate().take(len_r) {
                *slot = k.add(r_cur.coeff(i), delta1.coeff(i));
            }
            next_r.trim();
            let mut next_d1 = Poly::ZERO;
            let len_d = (g + 2).max(delta1.n).max(delta2.n);
            next_d1.n = len_d;
            for (i, slot) in next_d1.c.iter_mut().enumerate().take(len_d) {
                *slot = k.add(delta1.coeff(i), delta2.coeff(i));
            }
            next_d1.trim();
            let step_d = k.ops().delta_since(ops_before_step);
            self.stats.fd_step_fmul += step_d.fmul + step_d.fsqr;
            self.stats.step_fadd += step_d.fadd;
            self.stats.fd_shift_steps += 1;

            r_cur = next_r;
            delta1 = next_d1;
            t_val = k.add(t_val, step_h);

            let saved_ops = curve.ops();
            let saved_jops = curve.jops();
            let a_t = k.poly_add(a0, &k.poly_scale(u_base, t_val));
            let diff_t = k.poly_sub(&k.poly_sqr(&a_t), &even.f_even);
            let (r_direct, rem_direct) = k.poly_div_rem(&diff_t, u_base);
            if rem_direct.is_zero() && r_direct == r_cur {
                matches += 1;
                self.stats.fd_exact_matches += 1;
            }
            curve.restore_counters(saved_ops, saved_jops);
        }
        (k.ops().delta_since(ops_step_0), matches)
    }

    #[allow(clippy::too_many_arguments)]
    pub fn sweep_2d_tuple(
        &mut self,
        curve: &CurveG,
        fb: &FactorBase1,
        even: &EvenModelG,
        base_idxs: &[usize],
        mode: SplitMode,
        min_hits_deg_g: u16,
        min_hits_deg_gp1: u16,
        max_out: usize,
        rng: &mut Prng,
        out: &mut Vec<SplitDecomposition>,
    ) {
        let g = curve.genus;
        debug_assert_eq!(base_idxs.len(), g);
        let k = &curve.k;
        let m = fb.len();
        if m <= g + 1 || out.len() >= max_out {
            return;
        }
        self.stats.tuples_processed += 1;

        let mut bx = Vec::with_capacity(g);
        let mut by = Vec::with_capacity(g);
        let mut is_base = vec![false; m];
        for &idx in base_idxs {
            let Some((xe, ye)) = even.fb_even_xy[idx] else {
                return;
            };
            bx.push(xe);
            by.push(ye);
            is_base[idx] = true;
        }

        let mut u_base = Poly::ONE;
        for &xr in &bx {
            let lin = Poly::from_slice(&[k.neg(xr), 1]);
            u_base = k.poly_mul(&u_base, &lin);
        }

        let mut w_denom = vec![1u64; g];
        for r in 0..g {
            let mut d = 1u64;
            for j in 0..g {
                if j != r {
                    d = k.mul(d, k.sub(bx[r], bx[j]));
                }
            }
            w_denom[r] = d;
        }
        let w_inv = k.batch_inv(&w_denom);

        let mut yinf_at_base = vec![0u64; g];
        let mut lagrange_basis = Vec::with_capacity(g);
        for r in 0..g {
            yinf_at_base[r] = k.poly_eval(&even.y_inf, bx[r]);
            let lin = Poly::from_slice(&[k.neg(bx[r]), 1]);
            let (q_r, _) = k.poly_div_rem(&u_base, &lin);
            lagrange_basis.push(k.poly_scale(&q_r, w_inv[r]));
        }

        let mut active_fb = Vec::with_capacity(m);
        for (j, slot) in even.fb_even_xy.iter().enumerate() {
            if !is_base[j] && slot.is_some() {
                active_fb.push(j);
            }
        }
        let na = active_fb.len();

        let mut batch_in = Vec::with_capacity(na * (g + 1));
        for &j in &active_fb {
            let (xj, _) = even.fb_even_xy[j].unwrap();
            batch_in.push(k.poly_eval(&u_base, xj));
            for &xr in &bx {
                batch_in.push(k.sub(xj, xr));
            }
        }
        let batch_out = k.batch_inv(&batch_in);

        let mut signs = vec![1i8; g];
        let mut r_poly = Poly::ZERO;
        for r in 0..g {
            let val = k.sub(by[r], yinf_at_base[r]);
            let term = k.poly_scale(&lagrange_basis[r], val);
            r_poly = k.poly_add(&r_poly, &term);
        }
        let mut a_poly = k.poly_add(&even.y_inf, &r_poly);

        let mut delta_t = vec![vec![0u64; na]; g];
        for r in 0..g {
            let two_by_w = k.mul(k.add(by[r], by[r]), w_inv[r]);
            for pos in 0..na {
                let inv_diff = batch_out[pos * (g + 1) + 1 + r];
                delta_t[r][pos] = k.mul(two_by_w, inv_diff);
            }
        }

        for (pos, &j) in active_fb.iter().enumerate() {
            let (xj, yj) = even.fb_even_xy[j].unwrap();
            let inv_u = batch_out[pos * (g + 1)];
            let ax = k.poly_eval(&a_poly, xj);
            self.t_pos[j] = k.mul(k.sub(yj, ax), inv_u);
            self.t_neg[j] = k.mul(k.sub(k.neg(yj), ax), inv_u);
        }

        let gray_bits = g.min(8);
        let total_states = 1usize << gray_bits;

        for step in 0..total_states {
            if out.len() >= max_out {
                break;
            }
            if step > 0 {
                let flip_bit = step.trailing_zeros() as usize;
                let old_sign = signs[flip_bit];
                signs[flip_bit] = -old_sign;
                let two_by = k.add(by[flip_bit], by[flip_bit]);
                let delta_a = k.poly_scale(&lagrange_basis[flip_bit], two_by);
                if old_sign > 0 {
                    a_poly = k.poly_sub(&a_poly, &delta_a);
                } else {
                    a_poly = k.poly_add(&a_poly, &delta_a);
                }

                let ops_fb0 = k.ops();
                let dt_row = &delta_t[flip_bit];
                if old_sign > 0 {
                    for (pos, &j) in active_fb.iter().enumerate() {
                        let d = dt_row[pos];
                        self.t_pos[j] = k.add(self.t_pos[j], d);
                        self.t_neg[j] = k.add(self.t_neg[j], d);
                    }
                } else {
                    for (pos, &j) in active_fb.iter().enumerate() {
                        let d = dt_row[pos];
                        self.t_pos[j] = k.sub(self.t_pos[j], d);
                        self.t_neg[j] = k.sub(self.t_neg[j], d);
                    }
                }
                let fb_d = k.ops().delta_since(ops_fb0);
                self.stats.gray_step_fmul += fb_d.fmul + fb_d.fsqr;
                self.stats.step_fadd += fb_d.fadd;
                self.stats.gray_steps += 1;
                self.stats.fb_updates += (2 * na) as u64;
            }

            self.touched_t.clear();
            for &j in &active_fb {
                let tp = self.t_pos[j] as usize;
                if self.hit_counts[tp] == 0 {
                    self.touched_t.push(tp);
                }
                self.hit_counts[tp] = self.hit_counts[tp].saturating_add(1);

                let tn = self.t_neg[j] as usize;
                if self.hit_counts[tn] == 0 {
                    self.touched_t.push(tn);
                }
                self.hit_counts[tn] = self.hit_counts[tn].saturating_add(1);
            }

            let mut hot_slopes: Vec<u64> = Vec::new();
            for &t_idx in &self.touched_t {
                let cnt = self.hit_counts[t_idx];
                let thresh = if t_idx == 0 {
                    min_hits_deg_g
                } else {
                    min_hits_deg_gp1
                };
                if cnt >= thresh {
                    hot_slopes.push(t_idx as u64);
                }
                self.hit_counts[t_idx] = 0;
            }
            if min_hits_deg_gp1 == 0 {
                hot_slopes.clear();
                for t_val in 0..self.p {
                    hot_slopes.push(t_val);
                }
            } else if min_hits_deg_g == 0 && !hot_slopes.contains(&0) {
                hot_slopes.push(0);
            }

            for t in hot_slopes {
                if out.len() >= max_out {
                    break;
                }
                let is_t0 = t == 0;
                if is_t0 {
                    self.stats.deg_g_hot_tested += 1;
                } else {
                    self.stats.deg_gp1_hot_tested += 1;
                }

                let a_t = if is_t0 {
                    a_poly
                } else {
                    k.poly_add(&a_poly, &k.poly_scale(&u_base, t))
                };
                let diff = k.poly_sub(&k.poly_sqr(&a_t), &even.f_even);
                if diff.is_zero() {
                    continue;
                }
                let (r_raw, rem_z) = k.poly_div_rem(&diff, &u_base);
                debug_assert!(rem_z.is_zero());
                if r_raw.is_zero() {
                    continue;
                }
                let r_mon = k.poly_make_monic(&r_raw);
                let deg_res = r_mon.deg();

                let chi = pellet_disc_legendre(k, &r_mon);
                if mode == SplitMode::PelletB1 && deg_res >= 2 && chi == -1 {
                    self.stats.pellet_aborts += 1;
                    continue;
                }

                let x_poly = Poly::from_slice(&[0, 1]);
                let h1 = poly_pow_x_p_fast_monic(k, &r_mon);
                let g1 = k.poly_gcd(&k.poly_sub(&h1, &x_poly), &r_mon);

                let mut cof = r_mon;
                let mut dec = SplitDecomposition::default();
                let mut valid = true;

                for r in 0..g {
                    dec.accumulate_deg1(base_idxs[r], i32::from(signs[r]));
                }

                if g1.deg() > 0 {
                    let mut cur_g = g1;
                    while cur_g.deg() > 0 && valid {
                        let mut roots = Vec::new();
                        extract_linear_roots(k, &cur_g, rng, &mut roots);
                        for r_root in roots {
                            while k.poly_eval(&cof, r_root) == 0 {
                                let lin = Poly::from_slice(&[k.neg(r_root), 1]);
                                let (q, _) = k.poly_div_rem(&cof, &lin);
                                cof = q;
                                let ye = k.poly_eval(&a_t, r_root);
                                match even.resolve_even_point(r_root, ye) {
                                    Ok(Some((fb_i, sgn))) => {
                                        dec.accumulate_deg1(fb_i, i32::from(sgn));
                                    }
                                    Ok(None) => {}
                                    Err(_) => {
                                        valid = false;
                                        break;
                                    }
                                }
                            }
                        }
                        cur_g = k.poly_gcd(&g1, &cof);
                    }
                }
                if !valid {
                    continue;
                }

                let dc = cof.deg();
                if dc == 0 {
                    // Fully split over FB
                } else if mode == SplitMode::PelletB1 {
                    continue;
                } else if dc == 2 {
                    let cof_m = k.poly_make_monic(&cof);
                    let v_e = k.poly_rem(&a_t, &cof_m);
                    match even.pullback_even_quad(curve, &cof_m, &v_e) {
                        Ok(Some((qp, sgn))) => dec.accumulate_quad(qp, i32::from(sgn)),
                        Ok(None) => {}
                        Err(_) => continue,
                    }
                } else if (dc == 4 && mode == SplitMode::Quad2Lp)
                    || (dc >= 4 && dc.is_multiple_of(2) && mode == SplitMode::FullB2)
                {
                    if dc == 4 && chi == -1 {
                        self.stats.pellet_aborts += 1;
                        continue;
                    }
                    let cof_m = k.poly_make_monic(&cof);
                    let h1_q = k.poly_rem(&h1, &cof_m);
                    let h2 = k.poly_compose_mod(&h1_q, &h1_q, &cof_m);
                    let g2 = k.poly_gcd(&k.poly_sub(&h2, &x_poly), &cof_m);
                    if g2.deg() != dc {
                        continue;
                    }
                    let mut quads = Vec::new();
                    extract_irreducible_quads(k, &cof_m, rng, &mut quads);
                    if quads.len() != dc / 2 {
                        continue;
                    }
                    let mut ok_q = true;
                    for qm in quads {
                        let v_e = k.poly_rem(&a_t, &qm);
                        match even.pullback_even_quad(curve, &qm, &v_e) {
                            Ok(Some((qp, sgn))) => dec.accumulate_quad(qp, i32::from(sgn)),
                            Ok(None) => {}
                            Err(_) => {
                                ok_q = false;
                                break;
                            }
                        }
                    }
                    if !ok_q {
                        continue;
                    }
                } else {
                    continue;
                }

                let reg_coeff = (g as i32) + 2 - (deg_res as i32);
                dec.accumulate_deg1(even.p0_fb_idx, reg_coeff * i32::from(even.p0_sign));
                dec.canonicalize();

                if !dec.deg1_terms.is_empty() || !dec.quad_terms.is_empty() {
                    if is_t0 {
                        self.stats.deg_g_relations += 1;
                    } else {
                        self.stats.deg_gp1_relations += 1;
                    }
                    out.push(dec);
                }
            }
        }
    }
}

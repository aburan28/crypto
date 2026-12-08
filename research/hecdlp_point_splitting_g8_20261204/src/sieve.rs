//! Leads G8-L2 & G8-L3:
//! - Lead G8-L2: Degree-9 function-pencil sieve `R_t(x) = (f_{17} - (v + t*u)^2) / u`
//!   built from 8 factor-base points, with Montgomery batch inversion across `F_p`
//!   and algebraic Newton-Vieta extraction of `0LP`, `Quad-1LP`, and `Quad-2LP` cofactors.
//! - Lead G8-L3: Pole-cancellation (`u(x_j) == 0`, Mumford weight drop `8 -> 7`)
//!   and Collision-Pencil pair-cancellation (`t_j == t_k`, residual degree drop `9 -> 7`)
//!   for coordinate-only individual logarithms on `Jac(C_8)(F_p)`.

use std::collections::HashSet;

use crate::bigint::Prng;
use crate::curve::{Curve8, Div8, GENUS};
use crate::field::{Fp, OpCounter, Poly};
use crate::splitting::{
    canonicalize_quad_place, extract_irreducible_quadratics, extract_linear_roots,
    split_polynomial_pair, FactorBase1, QuadPlace, SplitDecomposition, SplitMode,
};

/// A homogeneous principal-divisor relation `sum c_i P_i + sum e_j Q_j = 0` in `Jac(C_8)(F_p)`.
#[derive(Clone, Debug)]
pub struct Relation {
    pub deg1_terms: Vec<(usize, i32)>,
    pub quad_terms: Vec<(QuadPlace, i32)>,
}

/// Configuration for the Lead G8-L2 degree-9 function-pencil sieve.
#[derive(Clone, Copy, Debug)]
pub struct PencilSieveConfig {
    /// Maximum number of irreducible quadratic large primes accepted per relation (`0`, `1`, or `2`).
    pub max_quad_lps: usize,
    /// Minimum distinct rational roots in `R_t` required to inspect a sieve bucket `t`.
    pub min_bucket_hits: usize,
}

impl PencilSieveConfig {
    pub const ZERO_LP: Self = Self {
        max_quad_lps: 0,
        min_bucket_hits: 8,
    };
    pub const QUAD_1LP: Self = Self {
        max_quad_lps: 1,
        min_bucket_hits: 7,
    };
    pub const QUAD_2LP: Self = Self {
        max_quad_lps: 2,
        min_bucket_hits: 5,
    };
}

/// Statistics collected during pencil sieving or target collision-pencil splitting.
#[derive(Clone, Copy, Debug, Default)]
pub struct SieveStats {
    pub pencils_run: u64,
    pub candidate_t_total: u64,
    pub buckets_inspected: u64,
    pub hits_0lp: u64,
    pub hits_quad_1lp: u64,
    pub hits_quad_2lp: u64,
    pub pair_collisions_t: u64,
    pub triple_plus_collisions_t: u64,
    pub pole_cancellations: u64,
}

/// Build monic degree-8 `u(x) = prod (x - x_j)` and Lagrange interpolant `v(x)` (`deg <= 7`)
/// with `v(x_j) = s_j * y_j` using a single Montgomery batch inversion, plus `R_0 = (f - v^2)/u`.
pub fn build_fb_base_pencil(
    curve: &Curve8,
    fb: &FactorBase1,
    idxs: &[usize; GENUS],
    signs: &[i8; GENUS],
) -> (Poly, Poly, Poly) {
    let k = &curve.k;
    let p = k.p;
    let mut xs = [0u64; GENUS];
    let mut ys = [0u64; GENUS];
    for j in 0..GENUS {
        let pl = fb.places[idxs[j]];
        xs[j] = pl.x;
        ys[j] = if signs[j] >= 0 {
            pl.y_canon
        } else {
            k.neg(pl.y_canon)
        };
    }

    // u(x) = prod_{j=0}^7 (x - x_j)
    let mut u = Poly::constant(1);
    for &xj in &xs {
        let lin = Poly::monic_linear(p, xj);
        u = k.poly_mul(&u, &lin);
    }

    // Lagrange denominators d_j = prod_{m != j} (x_j - x_m), batch-inverted in 1 finv!
    let mut denoms = [1u64; GENUS];
    for j in 0..GENUS {
        let mut prod = 1u64;
        for m in 0..GENUS {
            if m != j {
                let diff = k.sub(xs[j], xs[m]);
                prod = k.mul(prod, diff);
            }
        }
        denoms[j] = prod;
    }
    let mut inv_denoms = [0u64; GENUS];
    k.batch_inv(&denoms, &mut inv_denoms);

    // v(x) = sum_{j=0}^7 (y_j * inv_denom_j) * (u(x) / (x - x_j))
    let mut v = Poly::ZERO;
    v.n = GENUS;
    for j in 0..GENUS {
        let weight = k.mul(ys[j], inv_denoms[j]);
        // Synthetic division q_j(x) = u(x) / (x - x_j) (deg 7)
        let mut q_j = [0u64; GENUS];
        let mut acc = u.c[GENUS]; // 1
        q_j[GENUS - 1] = acc;
        for d in (0..(GENUS - 1)).rev() {
            acc = k.add(u.c[d + 1], k.mul(acc, xs[j]));
            q_j[d] = acc;
        }
        for d in 0..GENUS {
            let term = k.mul(weight, q_j[d]);
            v.c[d] = k.add(v.c[d], term);
        }
    }
    v.trim();

    let v2 = k.poly_sqr(&v);
    let num = k.poly_sub(&curve.f, &v2);
    let (r0, rem) = k.poly_divrem(&num, &u);
    debug_assert!(rem.is_zero(), "(f - v^2)/u must be exact for base pencil");
    debug_assert_eq!(r0.deg(), GENUS + 1);
    (u, v, r0)
}

/// Extract exact decomposition of a degree-9 residual `R_t(x) = R_0 - 2*t*v - t^2*u`
/// with `v_t(x) = v(x) + t*u(x)` given the list of distinct rational roots `hit_xs`
/// found by the sieve bucket `t`.
fn extract_residual_deg9(
    k: &Fp,
    fb: &FactorBase1,
    r_t: &Poly,
    v_t: &Poly,
    hit_xs: &[u64],
    max_quad_lps: usize,
    rng: &mut Prng,
) -> Option<SplitDecomposition> {
    debug_assert_eq!(r_t.deg(), 9);
    let p = k.p;
    let mut dec = SplitDecomposition::default();

    // Fast Newton-Vieta path for 9 hits (`0LP`), 8 hits (missing 9th root by Vieta),
    // and 7 hits (`Quad-1LP` cofactor `q_1 = c_8 + S_1`, `q_0 = c_7 + q_1*S_1 - e_2`)!
    if hit_xs.len() == 9 {
        let mut sum_r = 0u64;
        for &rx in hit_xs {
            sum_r = k.add(sum_r, rx);
        }
        // Vieta checksum: c_8 == -sum_r mod p
        if k.add(r_t.c[8], sum_r) != 0 {
            return None;
        }
        // Verify exact divisibility by multiplying linear factors only if needed;
        // check constant term `c_0 == -prod(r_i)` and exact division on all 9 roots!
        let mut rem_poly = *r_t;
        for &rx in hit_xs {
            let lin = Poly::monic_linear(p, rx);
            let (q, rem) = k.poly_divrem(&rem_poly, &lin);
            if !rem.is_zero() {
                return None;
            }
            rem_poly = q;
            let y = k.poly_eval(v_t, rx);
            if let Some((idx, sign)) = fb.resolve_point(rx, y).ok()? {
                dec.accumulate_deg1(idx, i32::from(sign));
            }
        }
        if rem_poly.deg() == 0 {
            dec.compact();
            return Some(dec);
        }
        return None;
    }

    if hit_xs.len() == 8 {
        let mut sum_r = 0u64;
        for &rx in hit_xs {
            sum_r = k.add(sum_r, rx);
        }
        // Missing 9th root via Vieta: `r_9 = -(c_8 + sum_r) mod p`
        let r9 = k.neg(k.add(r_t.c[8], sum_r));
        if k.poly_eval(r_t, r9) != 0 {
            return None;
        }
        let mut rem_poly = *r_t;
        for &rx in hit_xs.iter().chain(core::iter::once(&r9)) {
            let lin = Poly::monic_linear(p, rx);
            let (q, rem) = k.poly_divrem(&rem_poly, &lin);
            if !rem.is_zero() {
                return None;
            }
            rem_poly = q;
            let y = k.poly_eval(v_t, rx);
            if let Some((idx, sign)) = fb.resolve_point(rx, y).ok()? {
                dec.accumulate_deg1(idx, i32::from(sign));
            }
        }
        if rem_poly.deg() == 0 {
            dec.compact();
            return Some(dec);
        }
        return None;
    }

    if hit_xs.len() == 7 {
        // Vieta symmetric-sum extraction of quadratic cofactor `Q_2(x) = x^2 + q1*x + q0`
        let mut s1 = 0u64;
        let mut s2 = 0u64;
        for &rx in hit_xs {
            s1 = k.add(s1, rx);
            s2 = k.add(s2, k.sqr(rx));
        }
        let inv2 = k.inv(2 % p);
        let e2 = k.mul(k.sub(k.sqr(s1), s2), inv2);
        let q1 = k.add(r_t.c[8], s1);
        let q0 = k.sub(k.add(r_t.c[7], k.mul(q1, s1)), e2);

        let disc = k.sub(k.sqr(q1), k.mul(4 % p, q0));
        let leg = k.legendre(disc);
        if leg == -1 && max_quad_lps == 0 {
            return None;
        }
        // Verify exact division `R_t(x) / prod(x - r_i) == x^2 + q1*x + q0`
        let mut rem_poly = *r_t;
        for &rx in hit_xs {
            let lin = Poly::monic_linear(p, rx);
            let (q, rem) = k.poly_divrem(&rem_poly, &lin);
            if !rem.is_zero() {
                return None;
            }
            rem_poly = q;
            let y = k.poly_eval(v_t, rx);
            if let Some((idx, sign)) = fb.resolve_point(rx, y).ok()? {
                dec.accumulate_deg1(idx, i32::from(sign));
            }
        }
        if rem_poly.deg() != 2 || rem_poly.c[0] != q0 || rem_poly.c[1] != q1 {
            return None;
        }
        if leg == -1 {
            let v_mod_q = k.poly_rem(v_t, &rem_poly);
            let v0 = if v_mod_q.n >= 1 { v_mod_q.c[0] } else { 0 };
            let v1 = if v_mod_q.n >= 2 { v_mod_q.c[1] } else { 0 };
            if let Some((qp, sign)) = canonicalize_quad_place(k, q0, q1, v0, v1).ok()? {
                dec.accumulate_quad(qp, i32::from(sign));
            }
            dec.compact();
            return Some(dec);
        } else {
            // `Q_2` splits over `F_p` (repeated root or root shared with `u`) -> 0LP!
            let s = k.sqrt(disc)?;
            let neg_q1 = k.neg(q1);
            let ra = k.mul(k.add(neg_q1, s), inv2);
            let rb = k.mul(k.sub(neg_q1, s), inv2);
            for rx in [ra, rb] {
                let y = k.poly_eval(v_t, rx);
                if let Some((idx, sign)) = fb.resolve_point(rx, y).ok()? {
                    dec.accumulate_deg1(idx, i32::from(sign));
                }
            }
            dec.compact();
            return Some(dec);
        }
    }

    // General path (`hit_xs.len() in 5..=6`, or `> 9` impossible): divide out known roots
    let mut rem_poly = *r_t;
    for &rx in hit_xs {
        let lin = Poly::monic_linear(p, rx);
        let (q, rem) = k.poly_divrem(&rem_poly, &lin);
        if !rem.is_zero() {
            return None;
        }
        rem_poly = q;
        let y = k.poly_eval(v_t, rx);
        if let Some((idx, sign)) = fb.resolve_point(rx, y).ok()? {
            dec.accumulate_deg1(idx, i32::from(sign));
        }
    }
    let rem_deg = rem_poly.deg();
    if rem_deg == 0 {
        dec.compact();
        return Some(dec);
    }

    // Handle any remaining linear factors (shared with `u` or repeated) + up to `max_quad_lps` quadratics
    let h1 = k.poly_pow_x_mod(p, &rem_poly);
    let g1 = k.poly_gcd(&k.poly_sub(&h1, &Poly::x_poly()), &rem_poly);
    if g1.deg() > 0 {
        let mut extra_roots = Vec::with_capacity(g1.deg());
        extract_linear_roots(k, &g1, rng, &mut extra_roots);
        for rx in extra_roots {
            let lin = Poly::monic_linear(p, rx);
            let mut mult = 0i32;
            while rem_poly.deg() > 0 && k.poly_eval(&rem_poly, rx) == 0 {
                rem_poly = k.poly_divrem(&rem_poly, &lin).0;
                mult += 1;
            }
            let y = k.poly_eval(v_t, rx);
            if let Some((idx, sign)) = fb.resolve_point(rx, y).ok()? {
                dec.accumulate_deg1(idx, mult * i32::from(sign));
            }
        }
    }

    let q_deg = rem_poly.deg();
    if q_deg == 0 {
        dec.compact();
        return Some(dec);
    }
    if !q_deg.is_multiple_of(2) || (q_deg / 2) > max_quad_lps {
        return None;
    }
    let d_rem = k.poly_deriv(&rem_poly);
    if k.poly_gcd(&rem_poly, &d_rem).deg() != 0 {
        return None;
    }
    if q_deg == 2 {
        let v_mod_q = k.poly_rem(v_t, &rem_poly);
        let v0 = if v_mod_q.n >= 1 { v_mod_q.c[0] } else { 0 };
        let v1 = if v_mod_q.n >= 2 { v_mod_q.c[1] } else { 0 };
        if let Some((qp, sign)) =
            canonicalize_quad_place(k, rem_poly.c[0], rem_poly.c[1], v0, v1).ok()?
        {
            dec.accumulate_quad(qp, i32::from(sign));
        }
        dec.compact();
        return Some(dec);
    }
    // `q_deg == 4`: `Quad-2LP` modular composition check
    let r1 = k.poly_rem(&h1, &rem_poly);
    let r2 = k.poly_compose_mod(&r1, &r1, &rem_poly);
    if r2 != Poly::x_poly() {
        return None;
    }
    let mut quads = Vec::with_capacity(2);
    extract_irreducible_quadratics(k, &rem_poly, &r1, rng, &mut quads);
    for (q0, q1) in quads {
        let qp_poly = Poly::monic_quadratic(q0, q1);
        let v_mod_q = k.poly_rem(v_t, &qp_poly);
        let v0 = if v_mod_q.n >= 1 { v_mod_q.c[0] } else { 0 };
        let v1 = if v_mod_q.n >= 2 { v_mod_q.c[1] } else { 0 };
        if let Some((qp, sign)) = canonicalize_quad_place(k, q0, q1, v0, v1).ok()? {
            dec.accumulate_quad(qp, i32::from(sign));
        }
    }
    dec.compact();
    Some(dec)
}

/// Run ONE degree-9 function pencil `R_t(x) = R_0 - 2*t*v - t^2*u` over all `t in F_p`,
/// appending harvested homogeneous relations to `out_rels`.
#[allow(clippy::too_many_arguments)]
pub fn run_one_relation_pencil(
    curve: &Curve8,
    fb: &FactorBase1,
    base_idxs: &[usize; GENUS],
    base_signs: &[i8; GENUS],
    cfg: PencilSieveConfig,
    rng: &mut Prng,
    out_rels: &mut Vec<Relation>,
    stats: &mut SieveStats,
) {
    let k = &curve.k;
    let p = k.p as usize;
    let (u, v, r0) = build_fb_base_pencil(curve, fb, base_idxs, base_signs);

    // Collect all rational x-coordinates (FB + rational Weierstrass points):
    // - If `u(x) != 0`: `R_t(x) == 0` at `t = (+-y - v(x)) / u(x)` (2 slopes, or 1 if y=0).
    // - If `u(x) == 0` and `v(x) != 0`: `R_t(x) = R_0(x) - 2*t*v(x) == 0` at the unique
    //   tangent slope `t_self = R_0(x) / (2 * v(x))`! Batch-invert all denominators together!
    let mut eval_xs = Vec::with_capacity(fb.places.len() + 4);
    let mut eval_ys = Vec::with_capacity(fb.places.len() + 4);
    let mut denoms = Vec::with_capacity(fb.places.len() + 4);
    let mut v_or_r0_vals = Vec::with_capacity(fb.places.len() + 4);
    let mut is_self_root = Vec::with_capacity(fb.places.len() + 4);

    for pl in &fb.places {
        let ux = k.poly_eval(&u, pl.x);
        let vx = k.poly_eval(&v, pl.x);
        if ux == 0 {
            if vx != 0 {
                let two_vx = k.add(vx, vx);
                let r0x = k.poly_eval(&r0, pl.x);
                eval_xs.push(pl.x);
                eval_ys.push(pl.y_canon);
                denoms.push(two_vx);
                v_or_r0_vals.push(r0x);
                is_self_root.push(true);
            }
        } else {
            eval_xs.push(pl.x);
            eval_ys.push(pl.y_canon);
            denoms.push(ux);
            v_or_r0_vals.push(vx);
            is_self_root.push(false);
        }
    }
    for (x_usize, &is_w) in fb.is_weierstrass_x.iter().enumerate() {
        if !is_w {
            continue;
        }
        let x = x_usize as u64;
        let ux = k.poly_eval(&u, x);
        if ux == 0 {
            continue;
        }
        let vx = k.poly_eval(&v, x);
        eval_xs.push(x);
        eval_ys.push(0);
        denoms.push(ux);
        v_or_r0_vals.push(vx);
        is_self_root.push(false);
    }

    let mut inv_denoms = vec![0u64; denoms.len()];
    k.batch_inv(&denoms, &mut inv_denoms);

    // Two-pass flat counting sieve over t in 0..p (zero per-bucket heap allocations!).
    let mut counts = vec![0u16; p];
    let mut slope_a = vec![0u32; eval_xs.len()];
    let mut slope_b = vec![u32::MAX; eval_xs.len()];
    for i in 0..eval_xs.len() {
        let y = eval_ys[i];
        let inv_d = inv_denoms[i];
        if is_self_root[i] {
            let r0x = v_or_r0_vals[i];
            let t_self = k.mul(r0x, inv_d) as usize;
            k.charge(OpCounter {
                fadd: 1,
                ..OpCounter::default()
            });
            counts[t_self] += 1;
            slope_a[i] = t_self as u32;
        } else if y == 0 {
            let vx = v_or_r0_vals[i];
            let t0 = k.mul(k.neg(vx), inv_d) as usize;
            k.charge(OpCounter {
                fadd: 1,
                ..OpCounter::default()
            });
            counts[t0] += 1;
            slope_a[i] = t0 as u32;
        } else {
            let vx = v_or_r0_vals[i];
            let t_pos = k.mul(k.sub(y, vx), inv_d) as usize;
            let neg_y = k.neg(y);
            let t_neg = k.mul(k.sub(neg_y, vx), inv_d) as usize;
            k.charge(OpCounter {
                fadd: 2,
                ..OpCounter::default()
            });
            counts[t_pos] += 1;
            slope_a[i] = t_pos as u32;
            if t_neg != t_pos {
                counts[t_neg] += 1;
                slope_b[i] = t_neg as u32;
            }
        }
    }

    stats.pencils_run += 1;
    stats.candidate_t_total += p as u64;

    let mut hot_buckets: Vec<usize> = Vec::new();
    for (t_usize, &c_u16) in counts.iter().enumerate() {
        let c = c_u16 as usize;
        if c == 2 {
            stats.pair_collisions_t += 1;
        } else if c >= 3 {
            stats.triple_plus_collisions_t += 1;
        }
        if c >= cfg.min_bucket_hits {
            hot_buckets.push(t_usize);
        }
    }
    if hot_buckets.is_empty() {
        return;
    }

    let mut hits = Vec::with_capacity(12);
    for t_usize in hot_buckets {
        hits.clear();
        let t_u32 = t_usize as u32;
        for i in 0..eval_xs.len() {
            if slope_a[i] == t_u32 || slope_b[i] == t_u32 {
                hits.push(eval_xs[i]);
            }
        }
        stats.buckets_inspected += 1;
        let t = t_usize as u64;
        let two_t = k.add(t, t);
        let t_sq = k.sqr(t);
        let term_2tv = k.poly_scale(&v, two_t);
        let term_t2u = k.poly_scale(&u, t_sq);
        let r_t = k.poly_sub(&k.poly_sub(&r0, &term_2tv), &term_t2u);
        let v_t = k.poly_add(&v, &k.poly_scale(&u, t));

        if let Some(mut dec) =
            extract_residual_deg9(k, fb, &r_t, &v_t, &hits, cfg.max_quad_lps, rng)
        {
            match dec.quad_terms.len() {
                0 => stats.hits_0lp += 1,
                1 => stats.hits_quad_1lp += 1,
                2 => stats.hits_quad_2lp += 1,
                _ => {}
            }
            // Add base divisor `[u, v] = sum_{j=0}^7 base_signs[j] * P_{base_idxs[j]}`
            // because `div(y - v_t) = [u, v] + [R_t, v_t] = 0`!
            for j in 0..GENUS {
                dec.accumulate_deg1(base_idxs[j], i32::from(base_signs[j]));
            }
            dec.compact();
            if !dec.deg1_terms.is_empty() || !dec.quad_terms.is_empty() {
                out_rels.push(Relation {
                    deg1_terms: dec.deg1_terms,
                    quad_terms: dec.quad_terms,
                });
            }
        }
    }
}

/// Lead G8-L3 Target Splitter: attempt to split an arbitrary coordinate-only
/// reduced divisor `div = [u(x), v(x)]` over `fb` and an optional set of known
/// solved quadratic places `known_quads` (or orbit representatives via `quad_filter`).
///
/// Combines:
/// 1. Direct pole-cancellation (`u(x_j) == 0`, dropping Mumford degree `8 -> 7` / `-> 6`)
/// 2. Collision-Pencil pair/multi-cancellation (`t_{j, s1} == t_{k, s2}` on `v_t = v + t*u`,
///    dropping residual degree `9 -> 7` / `-> 6` in one `O(|FB|)` scan per walk step!)
///
/// Returns `Some(dec)` such that `div == sum c_i P_i + sum e_j Q_j` in `Jac(C_8)(F_p)`!
pub fn try_split_target_collision_pencil<F>(
    curve: &Curve8,
    fb: &FactorBase1,
    div: &Div8,
    max_quad_lps: usize,
    mut quad_allowed: F,
    rng: &mut Prng,
    stats: &mut SieveStats,
) -> Option<SplitDecomposition>
where
    F: FnMut(&QuadPlace) -> bool,
{
    if div.is_identity() {
        return Some(SplitDecomposition::default());
    }
    let k = &curve.k;
    let p = k.p as usize;
    let (u, v) = curve.unpack(div);

    // Step 1: Evaluate u(x_k), v(x_k) once across all rational x-coords, catching
    // direct pole cancellations `u(x_k) == 0` (`D_step +- P_k` weight drop 8 -> 7)!
    let mut dropped_u = u;
    let mut dropped_terms: Vec<(usize, i32)> = Vec::new();
    let mut eval_xs = Vec::with_capacity(fb.places.len() + 4);
    let mut eval_ys = Vec::with_capacity(fb.places.len() + 4);
    let mut u_vals = Vec::with_capacity(fb.places.len() + 4);
    let mut v_vals = Vec::with_capacity(fb.places.len() + 4);

    for (fb_idx, pl) in fb.places.iter().enumerate() {
        let ux = k.poly_eval(&u, pl.x);
        let vx = k.poly_eval(&v, pl.x);
        if ux == 0 {
            let lin = Poly::monic_linear(k.p, pl.x);
            let mut mult = 0i32;
            while dropped_u.deg() > 0 && k.poly_eval(&dropped_u, pl.x) == 0 {
                dropped_u = k.poly_divrem(&dropped_u, &lin).0;
                mult += 1;
            }
            if mult > 0 {
                let sign = if vx == pl.y_canon { 1i32 } else { -1i32 };
                dropped_terms.push((fb_idx, mult * sign));
                stats.pole_cancellations += 1;
            }
        } else {
            eval_xs.push(pl.x);
            eval_ys.push(pl.y_canon);
            u_vals.push(ux);
            v_vals.push(vx);
        }
    }
    for (x_usize, &is_w) in fb.is_weierstrass_x.iter().enumerate() {
        if !is_w {
            continue;
        }
        let x = x_usize as u64;
        let ux = k.poly_eval(&u, x);
        let vx = k.poly_eval(&v, x);
        if ux == 0 {
            let lin = Poly::monic_linear(k.p, x);
            while dropped_u.deg() > 0 && k.poly_eval(&dropped_u, x) == 0 {
                dropped_u = k.poly_divrem(&dropped_u, &lin).0;
                stats.pole_cancellations += 1;
            }
        } else {
            eval_xs.push(x);
            eval_ys.push(0);
            u_vals.push(ux);
            v_vals.push(vx);
        }
    }

    // If pole cancellation dropped degree to <= 4 (or 0!), or dropped `<= 2*max_quad_lps`
    // residual degree, check direct split immediately!
    if dropped_u.deg() == 0 {
        let mut dec = SplitDecomposition::default();
        for (idx, c) in dropped_terms {
            dec.accumulate_deg1(idx, c);
        }
        dec.compact();
        stats.hits_0lp += 1;
        return Some(dec);
    }
    if dropped_u.deg() <= 2 * max_quad_lps && dropped_u.deg() % 2 == 0 {
        let v_drop = k.poly_rem(&v, &dropped_u);
        let mode = match max_quad_lps {
            0 => SplitMode::NaiveB1,
            1 => SplitMode::Quad1Lp,
            _ => SplitMode::Quad2Lp,
        };
        if let Some(mut rem_dec) = split_polynomial_pair(k, fb, &dropped_u, &v_drop, mode, rng) {
            if rem_dec.quad_terms.iter().all(|(qp, _)| quad_allowed(qp)) {
                for (idx, c) in dropped_terms {
                    rem_dec.accumulate_deg1(idx, c);
                }
                rem_dec.compact();
                return Some(rem_dec);
            }
        }
    }

    // Step 2: Collision-Pencil Target Splitter (`v_t = v + t*u`, `deg(u) == 8` -> `deg(R_t) == 9`)
    if u.deg() != GENUS {
        return None;
    }
    let mut inv_u = vec![0u64; u_vals.len()];
    k.batch_inv(&u_vals, &mut inv_u);

    let mut counts = vec![0u16; p];
    let mut slope_a = vec![0u32; eval_xs.len()];
    let mut slope_b = vec![u32::MAX; eval_xs.len()];
    for i in 0..eval_xs.len() {
        let y = eval_ys[i];
        let vx = v_vals[i];
        let inv_ux = inv_u[i];
        if y == 0 {
            let t0 = k.mul(k.neg(vx), inv_ux) as usize;
            k.charge(OpCounter {
                fadd: 1,
                ..OpCounter::default()
            });
            counts[t0] += 1;
            slope_a[i] = t0 as u32;
        } else {
            let t_pos = k.mul(k.sub(y, vx), inv_ux) as usize;
            let t_neg = k.mul(k.sub(k.neg(y), vx), inv_ux) as usize;
            k.charge(OpCounter {
                fadd: 2,
                ..OpCounter::default()
            });
            counts[t_pos] += 1;
            slope_a[i] = t_pos as u32;
            if t_neg != t_pos {
                counts[t_neg] += 1;
                slope_b[i] = t_neg as u32;
            }
        }
    }

    stats.pencils_run += 1;
    stats.candidate_t_total += p as u64;

    let min_hits = match max_quad_lps {
        0 => 8usize,
        1 => 7usize,
        2 => 5usize,
        _ => 3usize,
    };

    let mut hot_buckets: Vec<usize> = Vec::new();
    for (t_usize, &c_u16) in counts.iter().enumerate() {
        let c = c_u16 as usize;
        if c == 2 {
            stats.pair_collisions_t += 1;
        } else if c >= 3 {
            stats.triple_plus_collisions_t += 1;
        }
        if c >= min_hits {
            hot_buckets.push(t_usize);
        }
    }
    if hot_buckets.is_empty() {
        return None;
    }

    // Compute R_0 lazily only if at least one bucket reaches `min_hits`!
    let mut r0_opt: Option<Poly> = None;
    let mut hits = Vec::with_capacity(12);

    for t_usize in hot_buckets {
        hits.clear();
        let t_u32 = t_usize as u32;
        for i in 0..eval_xs.len() {
            if slope_a[i] == t_u32 || slope_b[i] == t_u32 {
                hits.push(eval_xs[i]);
            }
        }
        stats.buckets_inspected += 1;
        let r0 = match r0_opt {
            Some(poly) => poly,
            None => {
                let v2 = k.poly_sqr(&v);
                let num = k.poly_sub(&curve.f, &v2);
                let (q, rem) = k.poly_divrem(&num, &u);
                debug_assert!(rem.is_zero());
                r0_opt = Some(q);
                q
            }
        };
        let t = t_usize as u64;
        let two_t = k.add(t, t);
        let t_sq = k.sqr(t);
        let r_t = k.poly_sub(
            &k.poly_sub(&r0, &k.poly_scale(&v, two_t)),
            &k.poly_scale(&u, t_sq),
        );
        let v_t = k.poly_add(&v, &k.poly_scale(&u, t));

        if let Some(mut dec) = extract_residual_deg9(k, fb, &r_t, &v_t, &hits, max_quad_lps, rng) {
            if !dec.quad_terms.iter().all(|(qp, _)| quad_allowed(qp)) {
                continue;
            }
            // Principal divisor identity: `div + [R_t, v_t] = 0  ==>  div = -[R_t, v_t]`!
            for entry in &mut dec.deg1_terms {
                entry.1 = -entry.1;
            }
            for entry in &mut dec.quad_terms {
                entry.1 = -entry.1;
            }
            match dec.quad_terms.len() {
                0 => stats.hits_0lp += 1,
                1 => stats.hits_quad_1lp += 1,
                2 => stats.hits_quad_2lp += 1,
                _ => {}
            }
            return Some(dec);
        }
    }
    None
}

/// Convenience wrapper for `try_split_target_collision_pencil` when known quadratic places
/// are tracked in a `HashSet<QuadPlace>`.
pub fn try_split_target_with_known_quads(
    curve: &Curve8,
    fb: &FactorBase1,
    div: &Div8,
    known_quads: &HashSet<QuadPlace>,
    max_quad_lps: usize,
    rng: &mut Prng,
    stats: &mut SieveStats,
) -> Option<SplitDecomposition> {
    try_split_target_collision_pencil(
        curve,
        fb,
        div,
        max_quad_lps,
        |qp| known_quads.contains(qp),
        rng,
        stats,
    )
}

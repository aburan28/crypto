//! Lead G9-L2:
//! 1. Degree-10 Function-Pencil Sieve `R_t(x) = (f_{19}(x) - (v(x) + t u(x))^2) / u(x)` (`0` group ops,
//!    `1` batched field inversion across the factor base per hub).
//! 2. Enge-Gaudry Factor-Base 10-Tuple Smooth-Input Single-Step Cantor Reduction (`deg 10 -> deg <= 9` in 1 step).
//! 3. Collision-Pencil Splitter (`t_j == t_k` across `m >= 2` factor-base points, dropping residual degree
//!    from `10` to `10 - m <= 8, 7, 6`).

use std::collections::BTreeMap;

use crate::field::OpCounter;
use crate::jacobian::{Div9, HypCurve9};
use crate::poly::{lagrange_interpolate, Poly};
use crate::splitting::{split_polynomial_divisor, PrimePlace, SplitDecomposition, SplitMode};
use crate::u256::Rng64;

#[derive(Clone, Debug)]
pub struct PencilRelation {
    pub t_param: u64,
    pub collision_multiplicity: usize,
    pub residual_degree: usize,
    /// Terms from `div(y - (v + t*u))_0 - D_hub`, satisfying `D_hub + sum(coeff * place) == 0` in `Jac(C_9)`.
    pub r_t_terms: Vec<(PrimePlace, i64)>,
    pub num_quadratics: usize,
}

/// Construct a canonically reduced degree-9 hub divisor `D_hub = sum_{j=0}^8 s_j [P_{i_j} - inf]`
/// directly by polynomial interpolation (`0` Cantor reduction steps!).
pub fn build_9tuple_hub(
    curve: &HypCurve9,
    fb: &[(u64, u64)],
    choices: &[(usize, i64)],
    ops: &mut OpCounter,
) -> Div9 {
    assert_eq!(
        choices.len(),
        9,
        "9-tuple hub requires 9 distinct FB points"
    );
    let fp = &curve.fp;
    let mut xs = Vec::with_capacity(9);
    let mut ys = Vec::with_capacity(9);
    let mut u = Poly::one(fp.p);
    for &(idx, sign) in choices {
        let (x, y_canon) = fb[idx];
        let y = if sign >= 0 {
            y_canon
        } else {
            fp.neg(y_canon, ops)
        };
        xs.push(x);
        ys.push(y);
        let lin = Poly::from_vec(vec![fp.neg(x, ops), 1], fp.p);
        u = u.mul(&lin, fp, ops);
    }
    let v = lagrange_interpolate(&xs, &ys, fp, ops);
    Div9 { u, v }
}

/// Enge-Gaudry 10-tuple smooth-input single-step Cantor reduction:
/// Given 10 distinct signed degree-1 factor-base points `s_j P_{i_j}`, computes
/// `sum_{j=0}^9 s_j [P_{i_j} - inf] = [u', v']` (`deg u' <= 9`) in ONE polynomial division step.
pub fn reduce_10tuple_single_step(
    curve: &HypCurve9,
    fb: &[(u64, u64)],
    choices: &[(usize, i64)],
    ops: &mut OpCounter,
) -> Div9 {
    assert_eq!(
        choices.len(),
        10,
        "10-tuple single-step reduction requires 10 distinct FB points"
    );
    let fp = &curve.fp;
    let mut xs = Vec::with_capacity(10);
    let mut ys = Vec::with_capacity(10);
    let mut u10 = Poly::one(fp.p);
    for &(idx, sign) in choices {
        let (x, y_canon) = fb[idx];
        let y = if sign >= 0 {
            y_canon
        } else {
            fp.neg(y_canon, ops)
        };
        xs.push(x);
        ys.push(y);
        let lin = Poly::from_vec(vec![fp.neg(x, ops), 1], fp.p);
        u10 = u10.mul(&lin, fp, ops);
    }
    let v9 = lagrange_interpolate(&xs, &ys, fp, ops);
    let v9_sq = v9.sqr(fp, ops);
    let num = curve.f.sub(&v9_sq, fp, ops);
    let (u_raw, rem) = num.div_rem(&u10, fp, ops);
    debug_assert!(rem.is_zero(), "10-tuple division must be exact");
    if u_raw.is_zero() {
        return curve.zero();
    }
    let u_next = u_raw.monic(fp, ops);
    let v_next = v9.neg(fp, ops).rem(&u_next, fp, ops);
    Div9 {
        u: u_next,
        v: v_next,
    }
}

/// Sieve the degree-10 function pencil `R_t(x) = (f_{19}(x) - (v(x) + t u(x))^2) / u(x)` across `t in F_p`
/// for a degree-9 divisor `hub = [u, v]`, testing buckets with `>= min_hits` factor-base hits
/// (highest collision multiplicity `m` first, so `m >= 2` tests degree `10 - m <= 8` residuals first!).
#[allow(clippy::too_many_arguments)]
pub fn sieve_pencil_for_divisor(
    curve: &HypCurve9,
    fb: &[(u64, u64)],
    hub: &Div9,
    min_hits: usize,
    max_candidates_to_test: usize,
    max_relations_out: usize,
    mode: SplitMode,
    rng: &mut Rng64,
    trials_counter: &mut u64,
    ops: &mut OpCounter,
) -> Vec<PencilRelation> {
    let fp = &curve.fp;
    if hub.u.deg() != 9 {
        return Vec::new();
    }

    // R_0(x) = (f_{19}(x) - v(x)^2) / u(x) (exact division, monic of degree 10).
    let v_sq = hub.v.sqr(fp, ops);
    let (r0, rem0) = curve.f.sub(&v_sq, fp, ops).div_rem(&hub.u, fp, ops);
    debug_assert!(rem0.is_zero());

    // Evaluate u(x_i), v(x_i) across all FB points and batch-invert u(x_i) in 1 finv!
    let mut u_vals = Vec::with_capacity(fb.len());
    let mut v_vals = Vec::with_capacity(fb.len());
    for &(x_i, _) in fb {
        u_vals.push(hub.u.eval(x_i, fp, ops));
        v_vals.push(hub.v.eval(x_i, fp, ops));
    }
    let inv_u = fp.batch_inv(&u_vals, ops);

    let p_usize = fp.p as usize;
    let mut buckets: Vec<Vec<(usize, i64)>> = vec![Vec::new(); p_usize];
    for (i, &(_x_i, y_i)) in fb.iter().enumerate() {
        let iu = inv_u[i];
        if iu == 0 {
            continue;
        }
        let vi = v_vals[i];
        // +y_i: t = (y_i - v(x_i)) * u(x_i)^{-1} mod p
        let t_pos = fp.mul(fp.sub(y_i, vi, ops), iu, ops) as usize;
        buckets[t_pos].push((i, 1));
        // -y_i: t = (-y_i - v(x_i)) * u(x_i)^{-1} mod p (distinct from t_pos since y_i != 0)
        let neg_yi = fp.neg(y_i, ops);
        let t_neg = fp.mul(fp.sub(neg_yi, vi, ops), iu, ops) as usize;
        buckets[t_neg].push((i, -1));
    }

    let mut candidate_ts: Vec<(usize, u64)> = buckets
        .iter()
        .enumerate()
        .filter_map(|(t, hits)| {
            if hits.len() >= min_hits {
                Some((hits.len(), t as u64))
            } else {
                None
            }
        })
        .collect();
    // Sort highest collision count `m` first (lowest residual degree `10 - m` first!), breaking ties deterministically.
    candidate_ts.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

    let two_v = hub.v.add(&hub.v, fp, ops);
    let mut out = Vec::new();

    for (tested, (m_hits, t)) in candidate_ts.into_iter().enumerate() {
        if tested >= max_candidates_to_test || out.len() >= max_relations_out {
            break;
        }
        *trials_counter += 1;

        // v_t(x) = v(x) + t * u(x)
        let t_u = hub.u.scale(t, fp, ops);
        let v_t = hub.v.add(&t_u, fp, ops);
        // R_t(x) = R_0(x) - 2*t*v(x) - t^2 * u(x)
        let t_two_v = two_v.scale(t, fp, ops);
        let t_sq = fp.sqr(t, ops);
        let t2_u = hub.u.scale(t_sq, fp, ops);
        let mut q_res = r0.sub(&t_two_v, fp, ops).sub(&t2_u, fp, ops);

        // Divide out each known distinct root x_i in buckets[t]!
        let hits = &buckets[t as usize];
        let mut valid_div = true;
        for &(fb_idx, _sign) in hits {
            let x_i = fb[fb_idx].0;
            let (q_next, rem_val) = q_res.div_rem_linear(x_i, fp, ops);
            if rem_val != 0 {
                valid_div = false;
                break;
            }
            q_res = q_next;
        }
        if !valid_div {
            continue;
        }
        let res_deg = q_res.deg().max(0) as usize;
        let q_monic = q_res.monic(fp, ops);

        let Some(SplitDecomposition {
            terms: rem_terms,
            two_torsion_deg: _,
            num_quadratics,
            num_cubics: _,
        }) = split_polynomial_divisor(curve, &q_monic, &v_t, mode, rng, ops)
        else {
            continue;
        };

        let mut merged: BTreeMap<PrimePlace, i64> = BTreeMap::new();
        for &(fb_idx, sign) in hits {
            let (x, y_canon) = fb[fb_idx];
            *merged.entry(PrimePlace::Deg1 { x, y_canon }).or_insert(0) += sign;
        }
        for (place, coeff) in rem_terms {
            *merged.entry(place).or_insert(0) += coeff;
        }
        let r_t_terms: Vec<(PrimePlace, i64)> =
            merged.into_iter().filter(|&(_, c)| c != 0).collect();

        out.push(PencilRelation {
            t_param: t,
            collision_multiplicity: m_hits,
            residual_degree: res_deg,
            r_t_terms,
            num_quadratics,
        });
    }

    out
}

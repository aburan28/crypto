//! Purely algebraic `#Jac(C_9)(F_p)` certification via `p`-adic Monsky-Washnitzer (Kedlaya)
//! cohomology and exact degree-18 Weil `L`-polynomial `L_C(T) in Z[T]`.

use crate::field::{pow_raw, OpCounter};
use crate::jacobian::{HypCurve9, DEG_F, GENUS};
use crate::u256::{factor_u256, ModR, Rng64, U256};

#[derive(Clone, Debug)]
pub struct CertifiedOrder {
    pub jacobian_order: U256,
    pub l_poly: Vec<i128>,
    pub prime_factors: Vec<(U256, u32)>,
    pub largest_prime: U256,
}

pub fn count_curve_fp(curve: &HypCurve9) -> i128 {
    let p = curve.fp.p;
    let mut dummy = OpCounter::default();
    let mut count = 1i128;
    for x in 0..p {
        let fx = curve.f.eval(x, &curve.fp, &mut dummy);
        if fx == 0 {
            count += 1;
        } else if pow_raw(fx, (p - 1) / 2, p) == 1 {
            count += 2;
        }
    }
    count
}

/// Exact `#Jac(C_9)(F_p)` and degree-18 Weil `L`-polynomial `L_C(T)` via Kedlaya's algorithm
/// in `Mont128`-accelerated `ModR` (`U256`), cross-certified by `#C(F_p)`, functional equation
/// `c_{18-k} == p^{9-k} c_k`, and `[#Jac] D == 0` on 5 independent divisors.
pub fn kedlaya_order_g9(curve: &HypCurve9) -> CertifiedOrder {
    let p = curve.fp.p;
    assert!(p >= 19 && (p & 1) == 1);

    let n_prec: usize = 9;
    let k_terms: usize = if p <= 23 { n_prec + 3 } else { n_prec + 2 };
    let slack: usize = 6;
    let tot_exp: usize = k_terms + slack;

    let mut p_pows = Vec::with_capacity(tot_exp + 1);
    p_pows.push(U256::ONE);
    for _ in 0..tot_exp {
        let prev = *p_pows.last().unwrap();
        p_pows.push(prev.mul_u64(p));
    }
    let mod_q = ModR::new(p_pows[tot_exp]);
    let mod_pn = ModR::new(p_pows[n_prec]);

    let q_lift: Vec<U256> = (0..=DEG_F)
        .map(|i| U256::from_u64(curve.f.coeff(i)))
        .collect();
    let mut dq_lift = vec![U256::ZERO; DEG_F];
    for i in 1..=DEG_F {
        dq_lift[i - 1] = mod_q.mul(U256::from_u64(i as u64), q_lift[i]);
    }

    let mut init_ops = OpCounter::default();
    let df_fp = curve.f.deriv(&curve.fp, &mut init_ops);
    let (g_bez, _u0_fp, v0_fp) = curve.f.xgcd(&df_fp, &curve.fp, &mut init_ops);
    assert_eq!(g_bez.deg(), 0);
    let mut v_bez = vec![U256::ZERO; DEG_F];
    for (i, slot) in v_bez.iter_mut().enumerate().take(DEG_F) {
        *slot = U256::from_u64(v0_fp.coeff(i));
    }
    for _ in 0..6 {
        let v_dq = poly_mul_modq(&v_bez, &dq_lift, &mod_q);
        let mut one_minus = poly_neg_modq(&v_dq, &mod_q);
        if one_minus.is_empty() {
            one_minus.push(U256::ONE);
        } else {
            one_minus[0] = mod_q.add(one_minus[0], U256::ONE);
        }
        let (_u_cur, rem_e_neg) = poly_div_rem_monic_modq(&one_minus, &q_lift, &mod_q);
        if rem_e_neg.iter().all(U256::is_zero) {
            break;
        }
        let ev = poly_mul_modq(&rem_e_neg, &v_bez, &mod_q);
        let v_plus_ev = poly_add_modq(&v_bez, &ev, &mod_q);
        let (_, mut v_next) = poly_div_rem_monic_modq(&v_plus_ev, &q_lift, &mod_q);
        v_next.resize(DEG_F, U256::ZERO);
        v_bez = v_next;
    }

    let mut q_xp = vec![U256::ZERO; DEG_F * (p as usize) + 1];
    for i in 0..=DEG_F {
        q_xp[i * (p as usize)] = q_lift[i];
    }
    let q_pow_p = poly_pow_modq(&q_lift, p, &mod_q);
    let delta_q = poly_sub_modq(&q_xp, &q_pow_p, &mod_q);

    let mut binom_coeff = vec![U256::ZERO; k_terms];
    let mut binom_cur = U256::ONE;
    for (k, slot) in binom_coeff.iter_mut().enumerate() {
        *slot = mod_q.mul(binom_cur, p_pows[slack + 1]);
        if k + 1 < k_terms {
            let num = mod_q.neg(U256::from_u64((2 * k + 1) as u64));
            let den_raw = (2 * (k + 1)) as u64;
            let (vp, den_unit) = strip_p_u64(den_raw, p);
            assert_eq!(vp, 0);
            let inv_den = mod_q.inv(U256::from_u64(den_unit)).unwrap();
            binom_cur = mod_q.mul(binom_cur, mod_q.mul(num, inv_den));
        }
    }

    let r_max = ((2 * k_terms - 1) * (p as usize) - 1) / 2;
    let delta_q_digits = base_q_digits(&delta_q, &q_lift, &mod_q);
    let mut delta_k_digits: Vec<Vec<U256>> = vec![vec![U256::ONE]];
    let mut s_neg_base: Vec<Vec<U256>> = vec![Vec::new(); r_max + 1];
    let mut s_pos_base: Vec<Vec<U256>> = Vec::new();

    for (k, &b_coeff) in binom_coeff.iter().enumerate().take(k_terms) {
        let denom_odd = (p as isize) * (2 * (k as isize) + 1);
        for (u_idx, du) in delta_k_digits.iter().enumerate() {
            if du.iter().all(U256::is_zero) {
                continue;
            }
            let scaled = poly_scale_modq(du, b_coeff, &mod_q);
            if scaled.iter().all(U256::is_zero) {
                continue;
            }
            let odd_pow = denom_odd - 2 * (u_idx as isize);
            if odd_pow >= 1 {
                let r = ((odd_pow - 1) / 2) as usize;
                s_neg_base[r] = poly_add_modq(&s_neg_base[r], &scaled, &mod_q);
            } else {
                let m = ((1 - odd_pow) / 2) as usize;
                if s_pos_base.len() <= m {
                    s_pos_base.resize(m + 1, Vec::new());
                }
                s_pos_base[m] = poly_add_modq(&s_pos_base[m], &scaled, &mod_q);
            }
        }
        if k + 1 < k_terms {
            delta_k_digits = base_q_mul(&delta_k_digits, &delta_q_digits, &q_lift, &mod_q);
        }
    }

    let mut xp_m1_mon = vec![U256::ZERO; p as usize];
    xp_m1_mon[(p as usize) - 1] = U256::ONE;
    let xp_m1_digits = base_q_digits(&xp_m1_mon, &q_lift, &mod_q);

    let mut xp_mon = vec![U256::ZERO; (p as usize) + 1];
    xp_mon[p as usize] = U256::ONE;
    let xp_digits = base_q_digits(&xp_mon, &q_lift, &mod_q);

    let (mut cur_neg, mut cur_pos) = mul_laurent_by_base_q(
        &s_neg_base,
        &s_pos_base,
        &xp_m1_digits,
        &q_lift,
        &mod_q,
        r_max,
    );

    let dim = 2 * GENUS;
    let mut q_pows: Vec<Vec<U256>> = vec![vec![U256::ONE]];
    let mut frob_mat = vec![vec![U256::ZERO; dim]; dim];

    for (col_i, frob_col_out) in frob_mat.iter_mut().enumerate().take(dim) {
        let mut c_neg = cur_neg.clone();
        let b_pos_q = cur_pos.clone();

        for r in (1..=r_max).rev() {
            if c_neg[r].iter().all(U256::is_zero) {
                continue;
            }
            let cr = std::mem::take(&mut c_neg[r]);
            let cr_v = poly_mul_modq(&cr, &v_bez, &mod_q);
            let (_, t_poly) = poly_div_rem_monic_modq(&cr_v, &q_lift, &mod_q);
            let t_dq = poly_mul_modq(&t_poly, &dq_lift, &mod_q);
            let cr_minus_tdq = poly_sub_modq(&cr, &t_dq, &mod_q);
            let (s_poly, rem_zero) = poly_div_rem_monic_modq(&cr_minus_tdq, &q_lift, &mod_q);
            debug_assert!(rem_zero.iter().all(U256::is_zero));

            let dt = poly_deriv_modq(&t_poly, &mod_q);
            let two_dt = poly_scale_modq(&dt, U256::from_u64(2), &mod_q);
            let denom = (2 * r - 1) as u64;
            let term2 = poly_exact_div_scalar(&two_dt, denom, p, &p_pows, &mod_q);
            let contrib = poly_add_modq(&s_poly, &term2, &mod_q);
            c_neg[r - 1] = poly_add_modq(&c_neg[r - 1], &contrib, &mod_q);
        }

        let mut b0 = std::mem::take(&mut c_neg[0]);
        for (m, bm) in b_pos_q.iter().enumerate().skip(1) {
            if bm.iter().all(U256::is_zero) {
                continue;
            }
            while q_pows.len() <= m {
                let next = poly_mul_modq(q_pows.last().unwrap(), &q_lift, &mod_q);
                q_pows.push(next);
            }
            let term = poly_mul_modq(bm, &q_pows[m], &mod_q);
            b0 = poly_add_modq(&b0, &term, &mod_q);
        }

        if b0.len() > dim {
            for deg_m in (dim..b0.len()).rev() {
                let lead_c = b0[deg_m];
                if lead_c.is_zero() {
                    continue;
                }
                let k = deg_m - dim;
                let denom = (2 * k + DEG_F) as u64;
                let ratio = scalar_exact_div(lead_c, denom, p, &p_pows, &mod_q);
                for (j, &qj) in q_lift.iter().enumerate().take(DEG_F + 1) {
                    if k == 0 && j == 0 {
                        continue;
                    }
                    let pos = k + j - 1;
                    let w_u64 = (2 * k + j) as u64;
                    if qj.is_zero() || w_u64 == 0 {
                        continue;
                    }
                    let coeff_j = mod_q.mul(U256::from_u64(w_u64), qj);
                    let sub = mod_q.mul(ratio, coeff_j);
                    b0[pos] = mod_q.sub(b0[pos], sub);
                }
                b0[deg_m] = U256::ZERO;
            }
        }

        let p_slack = p_pows[slack];
        for (row_r, slot) in frob_col_out.iter_mut().enumerate() {
            let raw_val = b0.get(row_r).copied().unwrap_or(U256::ZERO);
            let (q_exact, rem_slack) = raw_val.div_rem(&p_slack);
            assert!(rem_slack.is_zero(), "Kedlaya valuation check failed");
            *slot = mod_pn.reduce(q_exact);
        }

        if col_i + 1 < dim {
            let (next_neg, next_pos) =
                mul_laurent_by_base_q(&cur_neg, &cur_pos, &xp_digits, &q_lift, &mod_q, r_max);
            cur_neg = next_neg;
            cur_pos = next_pos;
        }
    }

    let mut m_std = vec![vec![U256::ZERO; dim]; dim];
    for c in 0..dim {
        for r in 0..dim {
            m_std[r][c] = frob_mat[c][r];
        }
    }

    let mut traces = vec![U256::ZERO; dim + 1];
    let mut m_pow = m_std.clone();
    for (r, tr_slot) in traces.iter_mut().enumerate().take(13).skip(1) {
        let mut tr = U256::ZERO;
        for (idx, row) in m_pow.iter().enumerate() {
            tr = mod_pn.add(tr, row[idx]);
        }
        *tr_slot = tr;
        if r < 12 {
            m_pow = mat_mul_mod(&m_pow, &m_std, &mod_pn);
        }
    }

    let mut c_mod = vec![U256::ZERO; dim + 1];
    c_mod[0] = U256::ONE;
    for k in 1..=12 {
        let mut sum = U256::ZERO;
        for j in 1..=k {
            sum = mod_pn.add(sum, mod_pn.mul(traces[j], c_mod[k - j]));
        }
        let inv_k = mod_pn.inv(U256::from_u64(k as u64)).unwrap();
        c_mod[k] = mod_pn.mul(mod_pn.neg(sum), inv_k);
    }

    let pn_val = p_pows[n_prec];
    let half_pn = pn_val.shr1();
    let pn_i128 = pn_val.as_u128_checked().unwrap() as i128;

    let mut l_poly = vec![0i128; dim + 1];
    l_poly[0] = 1;
    for k in 1..=GENUS {
        let v = c_mod[k];
        let v_u128 = v.as_u128_checked().unwrap() as i128;
        l_poly[k] = if v > half_pn {
            v_u128 - pn_i128
        } else {
            v_u128
        };
    }
    for k in 0..GENUS {
        let p_pow = (p as i128).pow((GENUS - k) as u32);
        l_poly[dim - k] = p_pow * l_poly[k];
    }

    let n1 = count_curve_fp(curve);
    assert_eq!(l_poly[1], n1 - ((p as i128) + 1));
    for k_chk in 10..=12 {
        let expected_mod = if l_poly[k_chk] >= 0 {
            mod_pn.reduce(U256::from_u128(l_poly[k_chk] as u128))
        } else {
            mod_pn.neg(mod_pn.reduce(U256::from_u128((-l_poly[k_chk]) as u128)))
        };
        assert_eq!(c_mod[k_chk], expected_mod);
    }

    let order_i128: i128 = l_poly.iter().sum();
    assert!(order_i128 > 0);
    let order = U256::from_u128(order_i128 as u128);

    // Certify [#Jac] D == 0 on 5 random divisors.
    let mut rng = Rng64::new(0xC0FF_EE19_2026_1208 ^ p);
    let mut ops = OpCounter::default();
    for _ in 0..5 {
        let d = curve.random_divisor(&mut rng, &mut ops);
        assert!(curve.is_zero(&curve.scalar_mul(&order, &d, &mut ops)));
    }

    let factors = factor_u256(order);
    let largest_prime = factors.last().map(|x| x.0).unwrap_or(order);
    CertifiedOrder {
        jacobian_order: order,
        l_poly,
        prime_factors: factors,
        largest_prime,
    }
}

fn strip_p_u64(mut v: u64, p: u64) -> (usize, u64) {
    let mut e = 0usize;
    while v > 0 && v.is_multiple_of(p) {
        v /= p;
        e += 1;
    }
    (e, v)
}

fn scalar_exact_div(val: U256, denom: u64, p: u64, p_pows: &[U256], mod_q: &ModR) -> U256 {
    if val.is_zero() {
        return U256::ZERO;
    }
    let (vp, unit) = strip_p_u64(denom, p);
    let shifted = if vp == 0 {
        val
    } else {
        let (q, rem) = val.div_rem(&p_pows[vp]);
        assert!(rem.is_zero());
        q
    };
    let inv_u = mod_q.inv(U256::from_u64(unit)).unwrap();
    mod_q.mul(shifted, inv_u)
}

fn poly_exact_div_scalar(
    a: &[U256],
    denom: u64,
    p: u64,
    p_pows: &[U256],
    mod_q: &ModR,
) -> Vec<U256> {
    let (vp, unit) = strip_p_u64(denom, p);
    let inv_u = mod_q.inv(U256::from_u64(unit)).unwrap();
    let mut out = Vec::with_capacity(a.len());
    for &c in a {
        if c.is_zero() {
            out.push(U256::ZERO);
        } else {
            let shifted = if vp == 0 {
                c
            } else {
                let (q, rem) = c.div_rem(&p_pows[vp]);
                assert!(rem.is_zero());
                q
            };
            out.push(mod_q.mul(shifted, inv_u));
        }
    }
    trim_modq(&mut out);
    out
}

#[inline]
fn trim_modq(v: &mut Vec<U256>) {
    while v.last().is_some_and(U256::is_zero) {
        v.pop();
    }
}

fn poly_add_modq(a: &[U256], b: &[U256], mod_q: &ModR) -> Vec<U256> {
    let n = a.len().max(b.len());
    let mut out = vec![U256::ZERO; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(U256::ZERO);
        let bv = b.get(i).copied().unwrap_or(U256::ZERO);
        *slot = mod_q.add(av, bv);
    }
    trim_modq(&mut out);
    out
}

fn poly_sub_modq(a: &[U256], b: &[U256], mod_q: &ModR) -> Vec<U256> {
    let n = a.len().max(b.len());
    let mut out = vec![U256::ZERO; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(U256::ZERO);
        let bv = b.get(i).copied().unwrap_or(U256::ZERO);
        *slot = mod_q.sub(av, bv);
    }
    trim_modq(&mut out);
    out
}

fn poly_neg_modq(a: &[U256], mod_q: &ModR) -> Vec<U256> {
    let mut out: Vec<U256> = a.iter().map(|&c| mod_q.neg(c)).collect();
    trim_modq(&mut out);
    out
}

fn poly_scale_modq(a: &[U256], s: U256, mod_q: &ModR) -> Vec<U256> {
    if s.is_zero() || a.is_empty() {
        return Vec::new();
    }
    let mut out: Vec<U256> = a.iter().map(|&c| mod_q.mul(c, s)).collect();
    trim_modq(&mut out);
    out
}

fn poly_deriv_modq(a: &[U256], mod_q: &ModR) -> Vec<U256> {
    if a.len() <= 1 {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(a.len() - 1);
    for (i, &c) in a.iter().enumerate().skip(1) {
        out.push(mod_q.mul(U256::from_u64(i as u64), c));
    }
    trim_modq(&mut out);
    out
}

fn poly_mul_modq(a: &[U256], b: &[U256], mod_q: &ModR) -> Vec<U256> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![U256::ZERO; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if av.is_zero() {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            if bv.is_zero() {
                continue;
            }
            out[i + j] = mod_q.add(out[i + j], mod_q.mul(av, bv));
        }
    }
    trim_modq(&mut out);
    out
}

fn poly_pow_modq(base: &[U256], mut exp: u64, mod_q: &ModR) -> Vec<U256> {
    let mut b = base.to_vec();
    let mut acc = vec![U256::ONE];
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = poly_mul_modq(&acc, &b, mod_q);
        }
        exp >>= 1;
        if exp > 0 {
            b = poly_mul_modq(&b, &b, mod_q);
        }
    }
    acc
}

fn poly_div_rem_monic_modq(a: &[U256], monic_den: &[U256], mod_q: &ModR) -> (Vec<U256>, Vec<U256>) {
    let d_deg = monic_den.len() - 1;
    if a.len() <= d_deg {
        let mut rem = a.to_vec();
        trim_modq(&mut rem);
        return (Vec::new(), rem);
    }
    let mut rem = a.to_vec();
    let q_len = rem.len() - d_deg;
    let mut quot = vec![U256::ZERO; q_len];
    for shift in (0..q_len).rev() {
        let top = rem[shift + d_deg];
        if top.is_zero() {
            continue;
        }
        quot[shift] = top;
        rem[shift + d_deg] = U256::ZERO;
        for (j, &dj) in monic_den.iter().enumerate().take(d_deg) {
            if !dj.is_zero() {
                rem[shift + j] = mod_q.sub(rem[shift + j], mod_q.mul(top, dj));
            }
        }
    }
    trim_modq(&mut quot);
    trim_modq(&mut rem);
    (quot, rem)
}

fn base_q_digits(poly: &[U256], monic_q: &[U256], mod_q: &ModR) -> Vec<Vec<U256>> {
    if poly.is_empty() {
        return Vec::new();
    }
    let mut cur = poly.to_vec();
    let mut digits = Vec::new();
    while !cur.is_empty() {
        let (q, r) = poly_div_rem_monic_modq(&cur, monic_q, mod_q);
        digits.push(r);
        cur = q;
    }
    digits
}

fn base_q_mul(a: &[Vec<U256>], b: &[Vec<U256>], monic_q: &[U256], mod_q: &ModR) -> Vec<Vec<U256>> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![Vec::new(); a.len() + b.len() + 1];
    for (i, ai) in a.iter().enumerate() {
        if ai.iter().all(U256::is_zero) {
            continue;
        }
        for (j, bj) in b.iter().enumerate() {
            if bj.iter().all(U256::is_zero) {
                continue;
            }
            let prod = poly_mul_modq(ai, bj, mod_q);
            let (q_carry, rem0) = poly_div_rem_monic_modq(&prod, monic_q, mod_q);
            if !rem0.is_empty() {
                out[i + j] = poly_add_modq(&out[i + j], &rem0, mod_q);
            }
            if !q_carry.is_empty() {
                out[i + j + 1] = poly_add_modq(&out[i + j + 1], &q_carry, mod_q);
            }
        }
    }
    while out.last().is_some_and(|v| v.iter().all(U256::is_zero)) {
        out.pop();
    }
    out
}

fn mul_laurent_by_base_q(
    s_neg: &[Vec<U256>],
    s_pos: &[Vec<U256>],
    factor_digits: &[Vec<U256>],
    monic_q: &[U256],
    mod_q: &ModR,
    r_max: usize,
) -> (Vec<Vec<U256>>, Vec<Vec<U256>>) {
    let mut out_neg = vec![Vec::new(); r_max + 1];
    let mut out_pos: Vec<Vec<U256>> = Vec::new();

    for (r, sr) in s_neg.iter().enumerate() {
        if sr.iter().all(U256::is_zero) {
            continue;
        }
        for (v, fv) in factor_digits.iter().enumerate() {
            if fv.iter().all(U256::is_zero) {
                continue;
            }
            let prod = poly_mul_modq(sr, fv, mod_q);
            let (q_carry, rem0) = poly_div_rem_monic_modq(&prod, monic_q, mod_q);
            for (carry, piece) in [(0usize, rem0), (1usize, q_carry)] {
                if piece.is_empty() {
                    continue;
                }
                let shift = v + carry;
                if shift <= r {
                    let nr = r - shift;
                    out_neg[nr] = poly_add_modq(&out_neg[nr], &piece, mod_q);
                } else {
                    let m = shift - r;
                    if out_pos.len() <= m {
                        out_pos.resize(m + 1, Vec::new());
                    }
                    out_pos[m] = poly_add_modq(&out_pos[m], &piece, mod_q);
                }
            }
        }
    }
    for (m, sm) in s_pos.iter().enumerate().skip(1) {
        if sm.iter().all(U256::is_zero) {
            continue;
        }
        for (v, fv) in factor_digits.iter().enumerate() {
            if fv.iter().all(U256::is_zero) {
                continue;
            }
            let prod = poly_mul_modq(sm, fv, mod_q);
            let (q_carry, rem0) = poly_div_rem_monic_modq(&prod, monic_q, mod_q);
            for (carry, piece) in [(0usize, rem0), (1usize, q_carry)] {
                if piece.is_empty() {
                    continue;
                }
                let nm = m + v + carry;
                if out_pos.len() <= nm {
                    out_pos.resize(nm + 1, Vec::new());
                }
                out_pos[nm] = poly_add_modq(&out_pos[nm], &piece, mod_q);
            }
        }
    }
    (out_neg, out_pos)
}

fn mat_mul_mod(a: &[Vec<U256>], b: &[Vec<U256>], mod_r: &ModR) -> Vec<Vec<U256>> {
    let n = a.len();
    let mut out = vec![vec![U256::ZERO; n]; n];
    for i in 0..n {
        for k in 0..n {
            let aik = a[i][k];
            if aik.is_zero() {
                continue;
            }
            for j in 0..n {
                if !b[k][j].is_zero() {
                    out[i][j] = mod_r.add(out[i][j], mod_r.mul(aik, b[k][j]));
                }
            }
        }
    }
    out
}

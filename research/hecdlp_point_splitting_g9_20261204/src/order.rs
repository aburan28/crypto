//! Exact `#Jac(C_9)(F_p)` order engines (100% algebraic, zero BSGS/collision walks):
//! 1. Exact cyclotomic Jacobi-sum norm in `Z[zeta_{19}]` for `y^2 = x^{19} + a` (`p = 1 mod 38`).
//! 2. Exact `p`-adic Monsky-Washnitzer (Kedlaya) Frobenius matrix & Weil `L`-polynomial for
//!    general smooth monic `y^2 = f_{19}(x)` over odd primes `p >= 19`.

use crate::field::{pow_raw, Fp, OpCounter};
use crate::jacobian::{HypCurve9, DEG_F, GENUS};
use crate::u256::{factor_u256, ModR, Rng64, U256};

#[derive(Clone, Debug)]
pub struct CertifiedOrder {
    pub jacobian_order: U256,
    pub l_poly: Option<Vec<i128>>,
    pub prime_factors: Vec<(U256, u32)>,
    pub largest_prime: U256,
}

/// Exact `#Jac(C_9)(F_p)` for `C_9 : y^2 = x^{19} + a` over `p == 1 mod 38` via Jacobi sums
/// in `Z[zeta_{19}]`:
/// `pi_1 = -sum_{x in F_p^*} psi(x) chi_2(x + a)`, `#Jac = N_{Q(zeta_{19})/Q}(1 - pi_1)`.
pub fn jacobi_sum_order_g9(p: u64, a: u64) -> CertifiedOrder {
    assert_eq!(
        (p - 1) % 38,
        0,
        "jacobi_sum_order_g9 requires p == 1 mod 38"
    );
    let a = a % p;
    assert_ne!(a, 0);
    let fp = Fp::new(p);
    let g = fp.primitive_root();

    let mut dlog = vec![0usize; p as usize];
    let mut cur = 1u64;
    for e in 0..(p - 1) as usize {
        dlog[cur as usize] = e;
        cur = (((cur as u128) * (g as u128)) % (p as u128)) as u64;
    }

    // e1 = 1 - pi_1 = 1 + sum_{x=1}^{p-1} chi_2(x + a) * zeta_{19}^{dlog[x] mod 19}.
    let mut e1 = [0i128; 19];
    e1[0] = 1;
    for x in 1..p {
        let w = (x + a) % p;
        if w == 0 {
            continue;
        }
        let chi2 = if (dlog[w as usize] & 1) == 0 {
            1i128
        } else {
            -1i128
        };
        let idx = dlog[x as usize] % 19;
        e1[idx] += chi2;
    }
    reduce_cyc19(&mut e1);

    let mut acc = [0i128; 19];
    acc[0] = 1;
    for j in 1..=9usize {
        let s_pos = galois_conj19(&e1, j);
        let s_neg = galois_conj19(&e1, 19 - j);
        let pair = mul_cyc19(&s_pos, &s_neg);
        acc = mul_cyc19(&acc, &pair);
    }
    for &coeff in &acc[1..19] {
        assert_eq!(
            coeff, 0,
            "Jacobi-sum norm in Z[zeta_19] must lie in Z, got non-zero cyclotomic coeff"
        );
    }
    assert!(acc[0] > 0, "Jacobi-sum norm must be positive");
    let order = U256::from_u128(acc[0] as u128);

    // Programmatically certify [#Jac] D == 0 on 5 random divisors of Jac(C_9)(F_p).
    let curve = HypCurve9::new_jacobi_x19(p, a);
    certify_order_annihilates(&curve, &order);

    let factors = factor_u256(order);
    let largest_prime = factors.last().map(|x| x.0).unwrap_or(order);
    CertifiedOrder {
        jacobian_order: order,
        l_poly: None,
        prime_factors: factors,
        largest_prime,
    }
}

#[inline]
fn reduce_cyc19(v: &mut [i128; 19]) {
    let top = v[18];
    if top != 0 {
        for slot in v.iter_mut() {
            *slot -= top;
        }
    }
}

fn galois_conj19(v: &[i128; 19], sigma: usize) -> [i128; 19] {
    let mut out = [0i128; 19];
    for (m, &val) in v.iter().enumerate() {
        out[(m * sigma) % 19] += val;
    }
    reduce_cyc19(&mut out);
    out
}

fn mul_cyc19(a: &[i128; 19], b: &[i128; 19]) -> [i128; 19] {
    let mut out = [0i128; 19];
    for i in 0..18 {
        if a[i] == 0 {
            continue;
        }
        for j in 0..18 {
            if b[j] == 0 {
                continue;
            }
            out[(i + j) % 19] += a[i] * b[j];
        }
    }
    reduce_cyc19(&mut out);
    out
}

/// Exact `#C_9(F_p)` affine + infinity point count (`a_1 = #C(F_p) - (p + 1)`).
pub fn count_curve_fp(curve: &HypCurve9) -> i128 {
    let p = curve.fp.p;
    let mut dummy = OpCounter::default();
    let mut count = 1i128; // point at infinity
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

/// Exact `#Jac(C_9)(F_p)` and degree-18 Weil `L`-polynomial `L_C(T) = sum_{k=0}^{18} c_k T^k`
/// for any smooth monic degree-19 curve `y^2 = f_{19}(x)` over odd `p >= 19`, via `p`-adic
/// Monsky-Washnitzer cohomology (Kedlaya's algorithm) in exact `U256` arithmetic.
pub fn kedlaya_order_g9(curve: &HypCurve9) -> CertifiedOrder {
    let p = curve.fp.p;
    assert!(p >= 19 && (p & 1) == 1);

    // Required precision N: |c_9| <= C(18, 9) * p^{4.5} = 48620 * p^{4.5}; 2 * |c_9| < p^N.
    // N = 9 suffices for all p >= 19 (97240 * 19^{4.5} = 5.56e10 < 19^9 = 3.23e11; 97240 * 59^{4.5} = 9.1e12 < 59^9 = 8.66e15).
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

    // Lift Q(x) = f_{19}(x) and Q'(x) over Z/p^{tot_exp}Z.
    let q_lift: Vec<U256> = (0..=DEG_F)
        .map(|i| U256::from_u64(curve.f.coeff(i)))
        .collect();
    let mut dq_lift = vec![U256::ZERO; DEG_F];
    for i in 1..=DEG_F {
        dq_lift[i - 1] = mod_q.mul(U256::from_u64(i as u64), q_lift[i]);
    }

    // Hensel-lift Bezout relation U(x)*Q(x) + V(x)*Q'(x) == 1 mod p^{tot_exp}, deg(V) < 19.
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
    // Verify Bezout lift: 1 - V*Q' must be divisible by Q mod p^{tot_exp}.
    {
        let v_dq = poly_mul_modq(&v_bez, &dq_lift, &mod_q);
        let mut one_minus = poly_neg_modq(&v_dq, &mod_q);
        if one_minus.is_empty() {
            one_minus.push(U256::ONE);
        } else {
            one_minus[0] = mod_q.add(one_minus[0], U256::ONE);
        }
        let (_u_chk, rem_chk) = poly_div_rem_monic_modq(&one_minus, &q_lift, &mod_q);
        assert!(
            rem_chk.iter().all(U256::is_zero),
            "Hensel Bezout lift failed mod p^M"
        );
    }

    // Compute E(x) = Q(x^p) - Q(x)^p mod p^{tot_exp}.
    let mut q_xp = vec![U256::ZERO; DEG_F * (p as usize) + 1];
    for i in 0..=DEG_F {
        q_xp[i * (p as usize)] = q_lift[i];
    }
    let q_pow_p = poly_pow_modq(&q_lift, p, &mod_q);
    let delta_q = poly_sub_modq(&q_xp, &q_pow_p, &mod_q);

    // Precompute E(x)^k in base-Q(x) expansion for k = 0..n_prec, weighted by binom(-1/2, k).
    // Series S = sum_{k=0}^{n_prec - 1} binom(-1/2, k) * delta_q^k * Q(x)^{p*(n_prec - 1 - k)} / Q(x)^{p*(n_prec - 1)}
    // More directly: represent Laurent-in-Q polynomial sum_{r=0}^{r_max} A_r(x) / y^{2r + 1} with deg(A_r) < 19!
    // For fixed k: term is binom(-1/2, k) * x^{p*i + p - 1} * delta_q(x)^k / y^{p*(2k + 1)}.
    // Expanding N_{i,k}(x) = p * binom(-1/2, k) * x^{p*i + p - 1} * delta_q(x)^k in base Q(x):
    // N_{i,k}(x) = sum_{s >= 0} c_s(x) Q(x)^s, and Q(x)^s / y^{p*(2k+1)} = 1 / y^{p*(2k+1) - 2s}.
    // Notice deg(delta_q) <= 19*p, so deg(N_{i,k}) <= 18*p - 1 + 19*p*k = p*(19*k + 18) - 1,
    // hence s <= floor((p*(19*k + 18) - 1) / 19) = p*k + floor((18*p - 1)/19).
    // Compare 2*s with p*(2k + 1):
    // 2*s <= 2*p*k + 2*floor((18*p - 1)/19); can 2*s exceed p*(2k+1) = 2*p*k + p?
    // Yes! Because 2*(18/19)*p = (36/19)*p > p! When 2*s > p*(2k+1), p*(2k+1) - 2*s = -(2*m - 1) < 0,
    // meaning Q(x)^m / y (positive odd power of y, i.e., B(x) * Q(x)^m dx / y), which simply contributes
    // c_s(x) * Q(x)^m directly to the r = 0 polynomial B_0(x) dx / y!

    // Precompute binom(-1/2, k) * p * p^{slack} mod p^{tot_exp} for k = 0..n_prec.
    // Remember: all numbers in MW reduction are scaled by p^{slack} so exact division by p^e
    // just divides the integer representative by p^e!
    let mut binom_coeff = vec![U256::ZERO; k_terms];
    let mut binom_cur = U256::ONE; // mod p^{tot_exp} (before p^{slack} scaling)
    for (k, slot) in binom_coeff.iter_mut().enumerate() {
        // Multiply by outer p (from d(x^p) = p x^{p-1} dx) and by p^{slack}.
        let scaled = mod_q.mul(binom_cur, p_pows[slack + 1]);
        *slot = scaled;
        if k + 1 < k_terms {
            // Next binom(-1/2, k+1) = binom(-1/2, k) * (-(2k + 1)) / (2*(k + 1)).
            let num = mod_q.neg(U256::from_u64((2 * k + 1) as u64));
            let den_raw = (2 * (k + 1)) as u64;
            let (vp, den_unit) = strip_p_u64(den_raw, p);
            assert_eq!(
                vp, 0,
                "k+1 < k_terms = 13 < 19 <= p so p never divides 2(k+1)"
            );
            let inv_den = mod_q.inv(U256::from_u64(den_unit)).unwrap();
            binom_cur = mod_q.mul(binom_cur, mod_q.mul(num, inv_den));
        }
    }

    // Compute common series S(x, y) = p * p^{slack} * y^{-p} * sum_{k=0}^{k_terms-1} binom(-1/2, k) * (delta_q / Q^p)^k
    // ONCE in base-Q Laurent form: sum_{r=0}^{r_max} s_neg[r](x) / y^{2r + 1} (deg s_neg[r] < 19)!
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

    // Multiply S(x, y) by x^{p-1} once for col_i = 0, then step col_i -> col_i + 1 by multiplying by x^p
    // (which has only <= floor(p/19) + 1 <= 4 base-Q digits!).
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

    let dim = 2 * GENUS; // 18
    let mut q_pows: Vec<Vec<U256>> = vec![vec![U256::ONE]];
    let mut frob_mat = vec![vec![U256::ZERO; dim]; dim];

    for (col_i, frob_col_out) in frob_mat.iter_mut().enumerate().take(dim) {
        let mut c_neg = cur_neg.clone();
        let b_pos_q = cur_pos.clone();

        // Step A: Reduce negative powers dx / y^{2r + 1} from r = r_max down to r = 1:
        // C_r(x) = S(x) Q(x) + T(x) Q'(x) => add S(x) + 2/(2r - 1) * T'(x) into C_{r - 1}(x).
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

        // Step B: Combine positive powers sum_{m >= 1} b_pos_q[m] * Q(x)^m into B_0(x) = c_neg[0],
        // then reduce deg(B_0) >= 2g = 18 down to deg <= 17 via d(x^k y) = ((k + 19/2) x^{k+18} + ...) dx / y!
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
                let k = deg_m - dim; // deg_m = k + 2g = k + 18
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

        // Divide out the p^{slack} scaling: every entry in b0[0..18] MUST be divisible by p^{slack}!
        let p_slack = p_pows[slack];
        for (row_r, slot) in frob_col_out.iter_mut().enumerate() {
            let raw_val = b0.get(row_r).copied().unwrap_or(U256::ZERO);
            let (q_exact, rem_slack) = raw_val.div_rem(&p_slack);
            assert!(
                rem_slack.is_zero(),
                "Kedlaya cohomology entry (row={}, col={}) not divisible by p^slack",
                row_r,
                col_i
            );
            *slot = mod_pn.reduce(q_exact);
        }

        if col_i + 1 < dim {
            let (next_neg, next_pos) =
                mul_laurent_by_base_q(&cur_neg, &cur_pos, &xp_digits, &q_lift, &mod_q, r_max);
            cur_neg = next_neg;
            cur_pos = next_pos;
        }
    }

    // Note: frob_mat[row][col] currently has [col][row] due to loop variable naming! Transpose to standard M[row][col].
    let mut m_std = vec![vec![U256::ZERO; dim]; dim];
    for c in 0..dim {
        for r in 0..dim {
            m_std[r][c] = frob_mat[c][r];
        }
    }

    // Compute traces Tr(F^r) mod p^{n_prec} for r = 1..=9 and recover L_C(T) = 1 + c_1 T + ... + c_{18} T^{18}
    // via Newton identities: k * c_k + sum_{j=1}^k Tr(F^j) * c_{k - j} = 0 (since L_C(T) = det(I - T F)).
    // Also compute up to k = 12 to cross-check functional equation c_{18 - k} == p^{9 - k} c_k mod p^{n_prec}!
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
            let prod = mod_pn.mul(traces[j], c_mod[k - j]);
            sum = mod_pn.add(sum, prod);
        }
        let neg_sum = mod_pn.neg(sum);
        // Since p >= 19 and k <= 12 < 19 <= p, gcd(k, p) == 1!
        let inv_k = mod_pn.inv(U256::from_u64(k as u64)).unwrap();
        c_mod[k] = mod_pn.mul(neg_sum, inv_k);
    }

    // Recover signed integers c_0..c_9 in (-p^{n_prec}/2, p^{n_prec}/2) and apply functional equation for c_{10}..c_{18}.
    let pn_val = p_pows[n_prec];
    let half_pn = pn_val.shr1();
    let pn_i128 = pn_val
        .as_u128_checked()
        .expect("p^10 fits in u128 for p <= 1000") as i128;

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

    // Cross-certification 1: c_1 == #C(F_p) - (p + 1).
    let n1 = count_curve_fp(curve);
    let expected_c1 = n1 - ((p as i128) + 1);
    assert_eq!(
        l_poly[1], expected_c1,
        "Kedlaya c_1 mismatch against #C(F_p)"
    );

    // Cross-certification 2: c_{10}, c_{11}, c_{12} from matrix trace match functional equation mod p^{n_prec}!
    for k_chk in 10..=12 {
        let expected_mod = if l_poly[k_chk] >= 0 {
            mod_pn.reduce(U256::from_u128(l_poly[k_chk] as u128))
        } else {
            mod_pn.neg(mod_pn.reduce(U256::from_u128((-l_poly[k_chk]) as u128)))
        };
        assert_eq!(
            c_mod[k_chk], expected_mod,
            "Kedlaya functional equation failed at k={}",
            k_chk
        );
    }

    // #Jac(C_9)(F_p) = L_C(1) = sum_{k=0}^{18} l_poly[k].
    let order_i128: i128 = l_poly.iter().sum();
    assert!(
        order_i128 > 0,
        "Kedlaya non-positive L(1)={} at p={}, l_poly={:?}",
        order_i128,
        p,
        l_poly
    );
    let order = U256::from_u128(order_i128 as u128);

    // Cross-certification 3: [#Jac(C_9)(F_p)] D == 0 on 5 random divisors!
    certify_order_annihilates(curve, &order);

    let factors = factor_u256(order);
    let largest_prime = factors.last().map(|x| x.0).unwrap_or(order);
    CertifiedOrder {
        jacobian_order: order,
        l_poly: Some(l_poly),
        prime_factors: factors,
        largest_prime,
    }
}

fn certify_order_annihilates(curve: &HypCurve9, order: &U256) {
    let mut rng = Rng64::new(0xC0FF_EE19_2026_1205 ^ curve.fp.p);
    let mut ops = OpCounter::default();
    for _ in 0..5 {
        let d = curve.random_divisor(&mut rng, &mut ops);
        let prod = curve.scalar_mul(order, &d, &mut ops);
        assert!(
            curve.is_zero(&prod),
            "Certified order {} failed to annihilate divisor on Jac(C_9)(F_{})",
            order,
            curve.fp.p
        );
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
        assert!(
            rem.is_zero(),
            "scalar_exact_div: valuation underflow dividing by p^{}",
            vp
        );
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
                assert!(rem.is_zero(), "poly_exact_div_scalar valuation underflow");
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
            let prod = mod_q.mul(av, bv);
            out[i + j] = mod_q.add(out[i + j], prod);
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
    debug_assert_eq!(monic_den[d_deg], U256::ONE);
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
                let sub = mod_q.mul(top, dj);
                rem[shift + j] = mod_q.sub(rem[shift + j], sub);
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

    // Negative part: s_neg[r] * Q(x)^v / y^{2r + 1} = s_neg[r] / y^{2(r - v) + 1}.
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
    // Positive part: s_pos[m] * Q(x)^m * Q(x)^v / y = s_pos[m] * Q(x)^{m + v} / y.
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
                    let prod = mod_r.mul(aik, b[k][j]);
                    out[i][j] = mod_r.add(out[i][j], prod);
                }
            }
        }
    }
    out
}

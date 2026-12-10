//! Pure-algebraic exact genus-6 Jacobian order computation (zero collision/walk algorithms):
//! 1. Kedlaya Monsky-Washnitzer `p`-adic Frobenius cohomology (`kedlaya_order_g6`) over `Z/p^N Z`
//!    in native `u128`, computing the exact Weil `L`-polynomial `L(T)` and `#J(C_6)(F_p) = L(1)`
//!    for general asymmetric curves up to `p > 1000`.
//! 2. Independent small-prime `#C(F_{p^k})` (`k = 1..4`) + `6 x 6` Cartier-Manin cross-check.

use crate::curve::{cartier_manin_matrix_g6, HypCurve6};
use crate::field::{fp_add, fp_mul, fp_neg, mod_u128_inv_raw, mod_u128_mul_raw, OpCounter, Rng64};
use crate::poly::{det_fp, lagrange_interp, Poly};

// ── Mod-p^N polynomial helpers (u128) for Kedlaya cohomology ───────────

#[inline]
fn z_add(a: u128, b: u128, m: u128) -> u128 {
    let diff = m - a;
    if b >= diff {
        b - diff
    } else {
        a + b
    }
}

#[inline]
fn z_sub(a: u128, b: u128, m: u128) -> u128 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
fn z_neg(a: u128, m: u128) -> u128 {
    if a == 0 {
        0
    } else {
        m - a
    }
}

#[inline]
fn z_mul(a: u128, b: u128, m: u128) -> u128 {
    mod_u128_mul_raw(a, b, m)
}

fn trim_zpoly(v: &mut Vec<u128>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn zpoly_add(a: &[u128], b: &[u128], m: u128) -> Vec<u128> {
    let n = a.len().max(b.len());
    let mut out = vec![0u128; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = *a.get(i).unwrap_or(&0);
        let bv = *b.get(i).unwrap_or(&0);
        *slot = z_add(av, bv, m);
    }
    trim_zpoly(&mut out);
    out
}

fn zpoly_sub(a: &[u128], b: &[u128], m: u128) -> Vec<u128> {
    let n = a.len().max(b.len());
    let mut out = vec![0u128; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = *a.get(i).unwrap_or(&0);
        let bv = *b.get(i).unwrap_or(&0);
        *slot = z_sub(av, bv, m);
    }
    trim_zpoly(&mut out);
    out
}

fn zpoly_scale(a: &[u128], s: u128, m: u128) -> Vec<u128> {
    if s == 0 || a.is_empty() {
        return Vec::new();
    }
    let mut out: Vec<u128> = a.iter().map(|&v| z_mul(v, s, m)).collect();
    trim_zpoly(&mut out);
    out
}

/// Fast Karatsuba multiplication over `Z/mZ` (`u128`).
fn zpoly_mul(a: &[u128], b: &[u128], m: u128) -> Vec<u128> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let na = a.len();
    let nb = b.len();
    if na.min(nb) < 32 {
        let mut out = vec![0u128; na + nb - 1];
        for (i, &av) in a.iter().enumerate() {
            if av == 0 {
                continue;
            }
            for (j, &bv) in b.iter().enumerate() {
                if bv != 0 {
                    out[i + j] = z_add(out[i + j], z_mul(av, bv, m), m);
                }
            }
        }
        trim_zpoly(&mut out);
        return out;
    }
    // Split balanced on the larger side if unbalanced, or midpoint
    if na > 2 * nb {
        let mut out = vec![0u128; na + nb - 1];
        let mut off = 0usize;
        while off < na {
            let end = (off + nb).min(na);
            let prod = zpoly_mul(&a[off..end], b, m);
            for (i, &v) in prod.iter().enumerate() {
                out[off + i] = z_add(out[off + i], v, m);
            }
            off = end;
        }
        trim_zpoly(&mut out);
        return out;
    }
    if nb > 2 * na {
        return zpoly_mul(b, a, m);
    }
    let mid = na.max(nb) / 2;
    let a0 = &a[..mid.min(na)];
    let a1 = if na > mid { &a[mid..] } else { &[] };
    let b0 = &b[..mid.min(nb)];
    let b1 = if nb > mid { &b[mid..] } else { &[] };
    let z0 = zpoly_mul(a0, b0, m);
    let z2 = zpoly_mul(a1, b1, m);
    let sa = zpoly_add(a0, a1, m);
    let sb = zpoly_add(b0, b1, m);
    let z1 = zpoly_sub(&zpoly_sub(&zpoly_mul(&sa, &sb, m), &z0, m), &z2, m);
    let mut out = vec![0u128; na + nb - 1];
    for (i, &v) in z0.iter().enumerate() {
        out[i] = z_add(out[i], v, m);
    }
    for (i, &v) in z1.iter().enumerate() {
        if i + mid < out.len() {
            out[i + mid] = z_add(out[i + mid], v, m);
        }
    }
    for (i, &v) in z2.iter().enumerate() {
        if i + 2 * mid < out.len() {
            out[i + 2 * mid] = z_add(out[i + 2 * mid], v, m);
        }
    }
    trim_zpoly(&mut out);
    out
}

fn zpoly_pow(base: &[u128], mut exp: u64, m: u128) -> Vec<u128> {
    let mut acc = vec![1u128];
    let mut cur = base.to_vec();
    while exp > 0 {
        if exp & 1 == 1 {
            acc = zpoly_mul(&acc, &cur, m);
        }
        exp >>= 1;
        if exp > 0 {
            cur = zpoly_mul(&cur, &cur, m);
        }
    }
    acc
}

/// Divide `a` by monic polynomial `q` over `Z/mZ`, returning `(quotient, remainder)`.
fn zpoly_div_rem_monic(a: &[u128], q: &[u128], m: u128) -> (Vec<u128>, Vec<u128>) {
    let dq = q.len() - 1;
    debug_assert_eq!(q[dq], 1);
    if a.len() <= dq {
        let mut r = a.to_vec();
        trim_zpoly(&mut r);
        return (Vec::new(), r);
    }
    let mut r = a.to_vec();
    let mut quot = vec![0u128; a.len() - dq];
    for shift in (0..=(a.len() - 1 - dq)).rev() {
        let c = r[shift + dq];
        if c != 0 {
            quot[shift] = c;
            r[shift + dq] = 0;
            for j in 0..dq {
                let qj = q[j];
                if qj != 0 {
                    r[shift + j] = z_sub(r[shift + j], z_mul(c, qj, m), m);
                }
            }
        }
    }
    r.truncate(dq);
    trim_zpoly(&mut r);
    trim_zpoly(&mut quot);
    (quot, r)
}

/// Hensel-lift Bézout relation `R * Q + S * Q' == 1 (mod p^N)` with `deg R < 12, deg S < 13`.
fn lift_bezout_q_qderiv(f_fp: &Poly, p: u64, mod_pn: u128) -> (Vec<u128>, Vec<u128>) {
    let mut ops = OpCounter::new();
    let df_fp = f_fp.deriv(&mut ops);
    let (g, r0_fp, s0_fp) = f_fp.xgcd(&df_fp, &mut ops);
    assert_eq!(g.deg(), 0, "Kedlaya requires squarefree f");

    let q_z: Vec<u128> = (0..=13).map(|i| f_fp.coeff(i) as u128).collect();
    let dq_z: Vec<u128> = (1..=13)
        .map(|i| ((i as u128) * (f_fp.coeff(i) as u128)) % mod_pn)
        .collect();

    let mut r_z: Vec<u128> = r0_fp.c.iter().map(|&v| v as u128).collect();
    let mut s_z: Vec<u128> = s0_fp.c.iter().map(|&v| v as u128).collect();
    let mut cur_mod = p as u128;
    while cur_mod < mod_pn {
        let next_mod = cur_mod.saturating_mul(cur_mod).min(mod_pn);
        // e = 1 - (R*Q + S*Q') mod next_mod
        let rq = zpoly_mul(&r_z, &q_z, next_mod);
        let sdq = zpoly_mul(&s_z, &dq_z, next_mod);
        let sum = zpoly_add(&rq, &sdq, next_mod);
        let e = zpoly_sub(&[1u128], &sum, next_mod);
        // Update: R <- R + R*e, S <- S + S*e, then reduce S mod Q to keep deg S < 13, deg R < 12
        let r_new = zpoly_add(&r_z, &zpoly_mul(&r_z, &e, next_mod), next_mod);
        let s_new = zpoly_add(&s_z, &zpoly_mul(&s_z, &e, next_mod), next_mod);
        let (q_s, s_red) = zpoly_div_rem_monic(&s_new, &q_z, next_mod);
        let r_red = zpoly_add(&r_new, &zpoly_mul(&q_s, &dq_z, next_mod), next_mod);
        r_z = r_red;
        s_z = s_red;
        cur_mod = next_mod;
    }
    (r_z, s_z)
}

/// Divide a polynomial over `Z/mod_pn Z` by an integer `den > 0` that may carry factors of `p`.
/// Writes `den = p^v * u` (`gcd(u, p) == 1`), performs exact division by `p^v` on coefficients,
/// and scales by `u^{-1} mod mod_pn`.
fn zpoly_div_int(poly: &[u128], den: u64, p: u64, mod_pn: u128) -> Vec<u128> {
    let mut u = den as u128;
    let mut pv = 1u128;
    let pu = p as u128;
    while u.is_multiple_of(pu) {
        u /= pu;
        pv *= pu;
    }
    let inv_u = mod_u128_inv_raw(u, mod_pn).expect("unit part invertible mod p^N");
    let mut out: Vec<u128> = poly
        .iter()
        .map(|&c| {
            let c_div = if pv == 1 { c } else { c / pv };
            z_mul(c_div, inv_u, mod_pn)
        })
        .collect();
    trim_zpoly(&mut out);
    out
}

/// Signed centered representative of `x mod m` in `(-m/2, m/2]`.
fn center_mod(x: u128, m: u128) -> i128 {
    let xm = x % m;
    if xm > m / 2 {
        -((m - xm) as i128)
    } else {
        xm as i128
    }
}

/// Compute characteristic polynomial `det(I_12 - T * M)` mod `mod_out` via Faddeev-LeVerrier
/// (exact over `Z/p^N Z` for any odd `p > 12`, since `1..=12` are all units mod `p`!).
fn charpoly_12_mod_pn(mat: &[[u128; 12]; 12], mod_out: u128) -> [u128; 7] {
    // det(I - T*M) = 1 + c_1 T + ... + c_12 T^12
    // Newton identities: k * c_k = -sum_{j=1}^k c_{k-j} * Tr(M^j), with c_0 = 1.
    let mut traces = [0u128; 7];
    let mut cur = [[0u128; 12]; 12];
    for (i, row) in cur.iter_mut().enumerate() {
        row[i] = 1;
    }
    for tr_slot in traces.iter_mut().skip(1) {
        let mut next = [[0u128; 12]; 12];
        for i in 0..12 {
            for j in 0..12 {
                let mut acc = 0u128;
                for k in 0..12 {
                    acc = z_add(acc, z_mul(cur[i][k], mat[k][j], mod_out), mod_out);
                }
                next[i][j] = acc;
            }
        }
        cur = next;
        let mut tr = 0u128;
        for (i, row) in cur.iter().enumerate() {
            tr = z_add(tr, row[i], mod_out);
        }
        *tr_slot = tr;
    }
    let mut c = [0u128; 7];
    c[0] = 1;
    for k in 1..=6usize {
        let mut acc = 0u128;
        for j in 1..=k {
            acc = z_add(acc, z_mul(c[k - j], traces[j], mod_out), mod_out);
        }
        let inv_k = mod_u128_inv_raw(k as u128, mod_out).expect("k <= 6 invertible mod p^N");
        c[k] = z_mul(z_neg(acc, mod_out), inv_k, mod_out);
    }
    c
}

/// Exact Weil `L`-polynomial coefficients `[1, a_1, ..., a_6]` and Jacobian order `#J(C_6)(F_p)`
/// via Kedlaya's Monsky-Washnitzer `p`-adic Frobenius cohomology (`p > 13`, zero non-IC walks).
pub fn kedlaya_lpoly_and_order_g6(curve: &HypCurve6) -> Option<([i128; 7], u128)> {
    let p = curve.p;
    if p <= 13 {
        return None;
    }
    let pu = p as u128;
    // Choose precision N such that p^N > 2 * 924 * p^3 = 1848 * p^3
    let n_prec: u32 = if p >= 47 {
        5
    } else if p >= 29 {
        6
    } else {
        7
    };
    // Guard digits for p-adic denominator valuation loss across both vertical & horizontal reduction
    let guard: u32 = if p >= 29 { 2 } else { 3 };
    let n_work = n_prec + guard;
    let mod_out = pu.checked_pow(n_prec)?;
    let mod_work = pu.checked_pow(n_work)?;

    let q_z: Vec<u128> = (0..=13).map(|i| curve.f.coeff(i) as u128).collect();
    let dq_z: Vec<u128> = (1..=13)
        .map(|i| ((i as u128) * (curve.f.coeff(i) as u128)) % mod_work)
        .collect();
    let (_bez_r, bez_s) = lift_bezout_q_qderiv(&curve.f, p, mod_work);

    // Build Q(x^p) and Q(x)^p mod p^{n_work}, and Delta(x) = (Q(x^p) - Q(x)^p) / p
    let q_pow_p = zpoly_pow(&q_z, p, mod_work);
    let mut q_xp = vec![0u128; 13 * (p as usize) + 1];
    for (k, &ck) in q_z.iter().enumerate() {
        q_xp[k * (p as usize)] = ck;
    }
    let diff = zpoly_sub(&q_xp, &q_pow_p, mod_work);
    let mut delta = Vec::with_capacity(diff.len());
    for &c in &diff {
        debug_assert!(c.is_multiple_of(pu));
        delta.push(c / pu);
    }
    trim_zpoly(&mut delta);

    // Build Q-adic Laurent expansion of Q(x^p)^{-1/2} * y = sum_{m=0}^{base_pole} h_laurent[m] Q(x)^{-m}
    // directly term-by-term for j = 0..=max_j, working mod p^{n_work - j} so Delta^j never computes Q^{p*k}!
    let max_j = (n_work - 1) as usize;
    let inv2 = mod_u128_inv_raw(2, mod_work)?;
    let mut binom_half = vec![1u128; max_j + 1];
    for j in 1..=max_j {
        let num = z_neg((2 * j - 1) as u128, mod_work);
        let inv_j = mod_u128_inv_raw(j as u128, mod_work)?;
        binom_half[j] = z_mul(
            z_mul(binom_half[j - 1], num, mod_work),
            z_mul(inv2, inv_j, mod_work),
            mod_work,
        );
    }

    let base_pole = (p as usize) * max_j + ((p - 1) / 2) as usize;
    let mut h_laurent: Vec<Vec<u128>> = vec![Vec::new(); base_pole + 1];
    let mut delta_pow = vec![1u128];
    let mut p_pow_j = 1u128;
    let mut mod_rem = mod_work;

    for (j, &bh) in binom_half.iter().enumerate().take(max_j + 1) {
        let pole_j = (p as usize) * j + ((p - 1) / 2) as usize;
        // Expand delta_pow (mod p^{n_work - j}) in base Q(x) and add binom(-1/2, j) * p^j * digit to pole (pole_j - s)
        let coeff_j = z_mul(bh, p_pow_j, mod_work);
        let mut cur = delta_pow.clone();
        let mut s = 0usize;
        while !cur.is_empty() && s <= pole_j {
            let (quot, rem) = zpoly_div_rem_monic(&cur, &q_z, mod_rem);
            if !rem.is_empty() {
                let lifted: Vec<u128> = rem.iter().map(|&v| z_mul(v, coeff_j, mod_work)).collect();
                h_laurent[pole_j - s] = zpoly_add(&h_laurent[pole_j - s], &lifted, mod_work);
            }
            cur = quot;
            s += 1;
        }
        if j < max_j {
            mod_rem /= pu;
            let delta_mod: Vec<u128> = delta.iter().map(|&v| v % mod_rem).collect();
            let dp_mod: Vec<u128> = delta_pow.iter().map(|&v| v % mod_rem).collect();
            delta_pow = zpoly_mul(&dp_mod, &delta_mod, mod_rem);
            p_pow_j = z_mul(p_pow_j, pu, mod_work);
        }
    }

    // Precompute Q-adic expansions of x^{p-1} and x^p (each has only ~p/13 + 1 terms of deg < 13!)
    let expand_monomial_q = |deg_x: usize| -> Vec<Vec<u128>> {
        let mut mono = vec![0u128; deg_x + 1];
        mono[deg_x] = 1;
        let mut digits = Vec::with_capacity(deg_x / 13 + 2);
        let mut cur = mono;
        while !cur.is_empty() {
            let (quot, rem) = zpoly_div_rem_monic(&cur, &q_z, mod_work);
            digits.push(rem);
            cur = quot;
        }
        digits
    };

    // Multiply a Q-adic Laurent series (pole_coeffs[0..=max_m], poly_part_q[0..]) by a Q-adic polynomial `factor_q`
    // where element s of `factor_q` multiplies by Q(x)^s.
    let mul_laurent_by_qpoly = |pole_in: &[Vec<u128>],
                                poly_in: &[Vec<u128>],
                                factor_q: &[Vec<u128>]|
     -> (Vec<Vec<u128>>, Vec<Vec<u128>>) {
        let max_p = pole_in.len() - 1;
        let max_pos = poly_in.len() + factor_q.len() + 2;
        let mut pole_out: Vec<Vec<u128>> = vec![Vec::new(); max_p + 1];
        let mut poly_out: Vec<Vec<u128>> = vec![Vec::new(); max_pos];

        let mut add_term = |signed_exp: isize, prod: Vec<u128>| {
            if prod.is_empty() {
                return;
            }
            let (q_carry, rem) = zpoly_div_rem_monic(&prod, &q_z, mod_work);
            if !rem.is_empty() {
                if signed_exp <= 0 {
                    let m = (-signed_exp) as usize;
                    pole_out[m] = zpoly_add(&pole_out[m], &rem, mod_work);
                } else {
                    let idx = signed_exp as usize;
                    if idx >= poly_out.len() {
                        poly_out.resize(idx + 1, Vec::new());
                    }
                    poly_out[idx] = zpoly_add(&poly_out[idx], &rem, mod_work);
                }
            }
            if !q_carry.is_empty() {
                let next_exp = signed_exp + 1;
                if next_exp <= 0 {
                    let m = (-next_exp) as usize;
                    pole_out[m] = zpoly_add(&pole_out[m], &q_carry, mod_work);
                } else {
                    let idx = next_exp as usize;
                    if idx >= poly_out.len() {
                        poly_out.resize(idx + 1, Vec::new());
                    }
                    poly_out[idx] = zpoly_add(&poly_out[idx], &q_carry, mod_work);
                }
            }
        };

        for (m, a_m) in pole_in.iter().enumerate() {
            if a_m.is_empty() {
                continue;
            }
            for (sf, f_s) in factor_q.iter().enumerate() {
                if !f_s.is_empty() {
                    let prod = zpoly_mul(a_m, f_s, mod_work);
                    add_term((sf as isize) - (m as isize), prod);
                }
            }
        }
        for (sp, b_s) in poly_in.iter().enumerate().skip(1) {
            if b_s.is_empty() {
                continue;
            }
            for (sf, f_s) in factor_q.iter().enumerate() {
                if !f_s.is_empty() {
                    let prod = zpoly_mul(b_s, f_s, mod_work);
                    add_term((sp + sf) as isize, prod);
                }
            }
        }
        while poly_out.len() > 1 && poly_out.last().is_some_and(|v| v.is_empty()) {
            poly_out.pop();
        }
        (pole_out, poly_out)
    };

    // Scale h_laurent by p once (from d(x^p) = p x^{p-1} dx)
    for slot in &mut h_laurent {
        if !slot.is_empty() {
            *slot = zpoly_scale(slot, pu, mod_work);
        }
    }
    let xpm1_q = expand_monomial_q((p as usize) - 1);
    let xp_q = expand_monomial_q(p as usize);
    let (mut cur_pole, mut cur_poly_q) = mul_laurent_by_qpoly(&h_laurent, &[Vec::new()], &xpm1_q);

    let mut frob_mat = [[0u128; 12]; 12];

    for col in 0..12usize {
        // Clone current Q-adic Laurent representation and reduce vertically + horizontally
        let mut pole_coeffs = cur_pole.clone();

        // Vertical reduction: reduce m = base_pole down to m = 1
        for m in (1..=base_pole).rev() {
            let a_m = std::mem::take(&mut pole_coeffs[m]);
            if a_m.is_empty() {
                continue;
            }
            let a_s = zpoly_mul(&a_m, &bez_s, mod_work);
            let (_, v) = zpoly_div_rem_monic(&a_s, &q_z, mod_work);
            let v_dq = zpoly_mul(&v, &dq_z, mod_work);
            let diff_av = zpoly_sub(&a_m, &v_dq, mod_work);
            let (u, rem_check) = zpoly_div_rem_monic(&diff_av, &q_z, mod_work);
            debug_assert!(rem_check.is_empty());

            let mut dv = Vec::with_capacity(v.len().saturating_sub(1));
            for (deg_i, &c) in v.iter().enumerate().skip(1) {
                dv.push(z_mul(c, deg_i as u128, mod_work));
            }
            trim_zpoly(&mut dv);
            let two_dv = zpoly_scale(&dv, 2, mod_work);
            let scaled_dv = zpoly_div_int(&two_dv, (2 * m - 1) as u64, p, mod_work);
            let contrib = zpoly_add(&u, &scaled_dv, mod_work);
            pole_coeffs[m - 1] = zpoly_add(&pole_coeffs[m - 1], &contrib, mod_work);
        }

        // Convert positive Q-power polynomial part cur_poly_q back to x-basis via Horner in Q(x)
        let mut poly_part: Vec<u128> = Vec::new();
        for sp in (1..cur_poly_q.len()).rev() {
            poly_part = zpoly_mul(&poly_part, &q_z, mod_work);
            if !cur_poly_q[sp].is_empty() {
                poly_part = zpoly_add(&poly_part, &cur_poly_q[sp], mod_work);
            }
        }
        if !poly_part.is_empty() {
            poly_part = zpoly_mul(&poly_part, &q_z, mod_work);
        }
        let mut total = zpoly_add(&pole_coeffs[0], &poly_part, mod_work);

        // Horizontal reduction: reduce deg(total) down to <= 11
        while total.len() > 12 {
            let k = total.len() - 1;
            let ck = total[k];
            if ck == 0 {
                total.pop();
                continue;
            }
            let mut exact_poly = vec![0u128; k + 1];
            let coeff_q = (2 * (k - 12)) as u128;
            for (j, &qj) in q_z.iter().enumerate() {
                if k + j >= 13 && qj != 0 {
                    exact_poly[k - 13 + j] = z_add(
                        exact_poly[k - 13 + j],
                        z_mul(coeff_q, qj, mod_work),
                        mod_work,
                    );
                }
            }
            for (j, &dqj) in dq_z.iter().enumerate() {
                if dqj != 0 {
                    exact_poly[k - 12 + j] = z_add(exact_poly[k - 12 + j], dqj, mod_work);
                }
            }
            let scaled_exact = zpoly_scale(&exact_poly, ck, mod_work);
            let sub_poly = zpoly_div_int(&scaled_exact, (2 * k - 11) as u64, p, mod_work);
            total = zpoly_sub(&total, &sub_poly, mod_work);
            if total.len() > k {
                total.truncate(k);
                trim_zpoly(&mut total);
            }
        }

        for (row, slot) in frob_mat.iter_mut().enumerate() {
            slot[col] = *total.get(row).unwrap_or(&0) % mod_out;
        }

        if col + 1 < 12 {
            let (next_pole, next_poly) = mul_laurent_by_qpoly(&cur_pole, &cur_poly_q, &xp_q);
            cur_pole = next_pole;
            cur_poly_q = next_poly;
        }
    }

    let c_mod = charpoly_12_mod_pn(&frob_mat, mod_out);
    let mut a = [0i128; 7];
    a[0] = 1;
    for k in 1..=6usize {
        a[k] = center_mod(c_mod[k], mod_out);
    }

    let pf = p as i128;
    let p2 = pf * pf;
    let p3 = p2 * pf;
    let p4 = p3 * pf;
    let p5 = p4 * pf;
    let p6 = p5 * pf;
    let ord_i128 = 1
        + a[1]
        + a[2]
        + a[3]
        + a[4]
        + a[5]
        + a[6]
        + pf * a[5]
        + p2 * a[4]
        + p3 * a[3]
        + p4 * a[2]
        + p5 * a[1]
        + p6;
    if ord_i128 <= 0 {
        return None;
    }
    let ord = ord_i128 as u128;

    // Certify algebraically on Jac(C_6)(F_p): [ord] D == O for 4 independent random divisors
    let mut ops = OpCounter::new();
    let mut rng = Rng64::from_tagged("kedlaya_cert", p, curve.f.coeff(0) ^ curve.f.coeff(3));
    for _ in 0..4 {
        let d = curve.random_divisor(&mut rng, &mut ops);
        if !curve.is_zero(&curve.scalar_mul(ord, &d, &mut ops)) {
            return None;
        }
    }
    Some((a, ord))
}

/// Convenience wrapper returning only `#J(C_6)(F_p)` via Kedlaya cohomology.
pub fn kedlaya_order_g6(curve: &HypCurve6) -> Option<u128> {
    kedlaya_lpoly_and_order_g6(curve).map(|(_, ord)| ord)
}

/// Independent Cartier-Manin `det(I_6 - T * M) mod p` (`a_k mod p` for `k = 0..=6`)
/// for cross-checking Kedlaya's `L`-polynomial coefficients modulo `p`.
pub fn cartier_manin_lpoly_mod_p(f: &Poly, ops: &mut OpCounter) -> [u64; 7] {
    let p = f.p;
    let m_cm = cartier_manin_matrix_g6(f, ops);
    let mut ts = Vec::with_capacity(7);
    let mut vals = Vec::with_capacity(7);
    for t in 0..=6u64 {
        let mut mat = vec![vec![0u64; 6]; 6];
        for r in 0..6 {
            for c in 0..6 {
                let tm = fp_mul(t % p, m_cm[r][c], p, ops);
                let neg_tm = fp_neg(tm, p, ops);
                mat[r][c] = if r == c {
                    fp_add(1, neg_tm, p, ops)
                } else {
                    neg_tm
                };
            }
        }
        ts.push(t % p);
        vals.push(det_fp(mat, 6, p, ops));
    }
    let poly = lagrange_interp(&ts, &vals, p, ops);
    let mut out = [0u64; 7];
    for (k, slot) in out.iter_mut().enumerate() {
        *slot = poly.coeff(k);
    }
    out
}

/// Direct point count `#C_6(F_p)` (`a_1 = #C_6(F_p) - (p + 1)`) for independent cross-check.
pub fn count_curve_points_fp(f: &Poly) -> i128 {
    let p = f.p;
    let mut ops = OpCounter::new();
    let leg = crate::field::build_legendre_table(p, &mut ops);
    let mut n1 = 1i128; // point at infinity
    for x in 0..p {
        let fx = f.eval(x, &mut ops);
        n1 += 1 + (leg[fx as usize] as i128);
    }
    n1
}

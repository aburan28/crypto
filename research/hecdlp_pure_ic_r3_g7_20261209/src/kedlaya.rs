//! Pure-algebraic Kedlaya / Monsky-Washnitzer `p`-adic cohomology point counter for
//! general ordinary genus-7 hyperelliptic curves `C_7 : y^2 = f_{15}(x)` over odd primes `p >= 17`.
//!
//! Zero generic collision-walk primitives: computes the exact Frobenius matrix `M_F` on
//! `H^1_MW(C_7) (mod p^N)` (`N = 7`, working precision `N_work = 9` in `u128`), recovers
//! `a_1..a_7` of `L(T)` via Newton's identities, and returns exact `#J(C_7)(F_p) = L(1)`.

use crate::curve::{Curve7, GENUS};
use crate::field::{add_mod_u128, inv_mod_u128, mul_mod_u128, sub_mod_u128};

const DIM: usize = 2 * GENUS; // 14

#[derive(Clone, Debug)]
struct ZpPoly {
    c: Vec<u128>,
}

impl ZpPoly {
    fn zero() -> Self {
        Self { c: Vec::new() }
    }

    fn normalize(&mut self) {
        while self.c.last() == Some(&0) {
            self.c.pop();
        }
    }

    fn deg(&self) -> isize {
        self.c.len() as isize - 1
    }

    fn add(&self, rhs: &Self, m: u128) -> Self {
        let n = self.c.len().max(rhs.c.len());
        let mut out = vec![0u128; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = rhs.c.get(i).copied().unwrap_or(0);
            *slot = add_mod_u128(a, b, m);
        }
        let mut r = Self { c: out };
        r.normalize();
        r
    }

    fn sub(&self, rhs: &Self, m: u128) -> Self {
        let n = self.c.len().max(rhs.c.len());
        let mut out = vec![0u128; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = rhs.c.get(i).copied().unwrap_or(0);
            *slot = sub_mod_u128(a, b, m);
        }
        let mut r = Self { c: out };
        r.normalize();
        r
    }

    fn scale(&self, s: u128, m: u128) -> Self {
        let sr = s % m;
        if sr == 0 || self.c.is_empty() {
            return Self::zero();
        }
        let mut out: Vec<u128> = self.c.iter().map(|&v| mul_mod_u128(v, sr, m)).collect();
        while out.last() == Some(&0) {
            out.pop();
        }
        Self { c: out }
    }

    fn mul(&self, rhs: &Self, m: u128) -> Self {
        if self.c.is_empty() || rhs.c.is_empty() {
            return Self::zero();
        }
        let mut out = vec![0u128; self.c.len() + rhs.c.len() - 1];
        for (i, &ai) in self.c.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in rhs.c.iter().enumerate() {
                if bj != 0 {
                    out[i + j] = add_mod_u128(out[i + j], mul_mod_u128(ai, bj, m), m);
                }
            }
        }
        let mut r = Self { c: out };
        r.normalize();
        r
    }

    fn deriv(&self, m: u128) -> Self {
        if self.c.len() <= 1 {
            return Self::zero();
        }
        let mut out = vec![0u128; self.c.len() - 1];
        for i in 1..self.c.len() {
            out[i - 1] = mul_mod_u128(self.c[i], i as u128, m);
        }
        let mut r = Self { c: out };
        r.normalize();
        r
    }

    /// Exact division by a polynomial whose leading coefficient is a unit mod `m`.
    fn div_rem(&self, divisor: &Self, m: u128) -> (Self, Self) {
        let d_len = divisor.c.len();
        assert!(d_len > 0);
        if self.c.len() < d_len {
            return (Self::zero(), self.clone());
        }
        let inv_lead = inv_mod_u128(*divisor.c.last().unwrap(), m).expect("unit lead mod p^N");
        let mut rem = self.c.clone();
        let mut q = vec![0u128; self.c.len() - d_len + 1];
        while rem.len() >= d_len {
            let shift = rem.len() - d_len;
            let rl = *rem.last().unwrap();
            rem.pop();
            if rl != 0 {
                let fac = mul_mod_u128(rl, inv_lead, m);
                q[shift] = fac;
                for (j, &dj) in divisor.c[..(d_len - 1)].iter().enumerate() {
                    if dj != 0 {
                        rem[shift + j] = sub_mod_u128(rem[shift + j], mul_mod_u128(fac, dj, m), m);
                    }
                }
            }
            while rem.last() == Some(&0) {
                rem.pop();
            }
        }
        let mut qp = Self { c: q };
        qp.normalize();
        (qp, Self { c: rem })
    }
}

/// Hensel-lifts Bezout cofactors `R * F + S * F' == 1 (mod p^N)` from `F_p` to `Z/p^N Z`.
fn bezout_lift_mod_pn(f: &ZpPoly, df: &ZpPoly, p: u64, n_work: u32) -> (ZpPoly, ZpPoly) {
    let p_u128 = p as u128;
    // Initial Bezout mod p via Euclidean algorithm.
    let mut old_r = ZpPoly {
        c: f.c.iter().map(|&v| v % p_u128).collect(),
    };
    old_r.normalize();
    let mut r = ZpPoly {
        c: df.c.iter().map(|&v| v % p_u128).collect(),
    };
    r.normalize();
    let mut old_s = ZpPoly { c: vec![1] };
    let mut s = ZpPoly::zero();
    let mut old_t = ZpPoly::zero();
    let mut t = ZpPoly { c: vec![1] };
    while !r.c.is_empty() {
        let (q, rem) = old_r.div_rem(&r, p_u128);
        old_r = r;
        r = rem;
        let ns = old_s.sub(&q.mul(&s, p_u128), p_u128);
        old_s = s;
        s = ns;
        let nt = old_t.sub(&q.mul(&t, p_u128), p_u128);
        old_t = t;
        t = nt;
    }
    assert_eq!(old_r.c.len(), 1, "f must be squarefree mod p");
    let inv_g = inv_mod_u128(old_r.c[0], p_u128).unwrap();
    let mut r_cur = old_s.scale(inv_g, p_u128);
    let mut s_cur = old_t.scale(inv_g, p_u128);

    // Quadratic Hensel lifting: `m -> m^2` until `m >= p^{n_work}`.
    let target_m = p_u128.pow(n_work);
    let mut cur_m = p_u128;
    while cur_m < target_m {
        let next_m = cur_m.saturating_mul(cur_m).min(target_m);
        // `err = 1 - (R F + S F') mod next_m`, then `R <- R + R*err mod F'`, `S <- S + S*err mod F`.
        let rf_sf = r_cur.mul(f, next_m).add(&s_cur.mul(df, next_m), next_m);
        let one = ZpPoly { c: vec![1] };
        let err = one.sub(&rf_sf, next_m);
        let r_new = r_cur.add(&r_cur.mul(&err, next_m), next_m);
        let s_new = s_cur.add(&s_cur.mul(&err, next_m), next_m);
        // Reduce `(r_new, s_new)` so `deg(r_new) < deg(df)` and `deg(s_new) < deg(f)`.
        let (q_s, s_red) = s_new.div_rem(f, next_m);
        let r_red = r_new.add(&q_s.mul(df, next_m), next_m);
        r_cur = r_red;
        s_cur = s_red;
        cur_m = next_m;
    }
    (r_cur, s_cur)
}

/// Computes exact `#J(C_7)(F_p)` for ANY general ordinary genus-7 curve `C_7 : y^2 = f_{15}(x)`
/// over odd prime `p >= 17` (`p <= 47`) via Kedlaya's Monsky-Washnitzer `p`-adic cohomology algorithm.
pub fn kedlaya_jac_order_g7(curve: &Curve7) -> u128 {
    let p = curve.p;
    assert!(
        (17..=59).contains(&p),
        "u128 Kedlaya g=7 supports primes 17 <= p <= 59"
    );
    let p_u128 = p as u128;
    let n_prec: u32 = 7; // 6864 * p^{3.5} < p^7 for all p >= 17!
    let n_work: u32 = n_prec + 2; // 2 guard digits for division by `p` in vertical/horizontal reductions
    let m_work = p_u128.pow(n_work);
    let m_prec = p_u128.pow(n_prec);

    let f = ZpPoly {
        c: curve.f.c[..curve.f.len]
            .iter()
            .map(|&v| v as u128)
            .collect(),
    };
    let df = f.deriv(m_work);
    let (_bez_r, bez_s) = bezout_lift_mod_pn(&f, &df, p, n_work);

    // Precompute `F(x)^p mod m_work` and `Delta(x) = F(x^p) - F(x)^p mod m_work` (divisible by `p`).
    let mut f_pow_p = ZpPoly { c: vec![1] };
    let mut base = f.clone();
    let mut e = p;
    while e > 0 {
        if e & 1 == 1 {
            f_pow_p = f_pow_p.mul(&base, m_work);
        }
        e >>= 1;
        if e > 0 {
            base = base.mul(&base, m_work);
        }
    }
    let mut f_xp = vec![0u128; 15 * (p as usize) + 1];
    for (i, &ci) in f.c.iter().enumerate() {
        f_xp[i * (p as usize)] = ci;
    }
    let mut f_xp_poly = ZpPoly { c: f_xp };
    f_xp_poly.normalize();
    let delta = f_xp_poly.sub(&f_pow_p, m_work);

    // Precompute `c_k = C(-1/2, k) mod m_work` and `delta^k mod m_work` for `k = 0..n_prec`.
    let inv2 = inv_mod_u128(2, m_work).unwrap();
    let mut binom_half = vec![1u128; n_prec as usize];
    for k in 1..(n_prec as usize) {
        // C(-1/2, k) = C(-1/2, k-1) * (-(2k - 1)) / (2k)
        let num = m_work - (2 * k as u128 - 1);
        let inv_k = inv_mod_u128(k as u128, m_work).unwrap();
        let step = mul_mod_u128(mul_mod_u128(num, inv2, m_work), inv_k, m_work);
        binom_half[k] = mul_mod_u128(binom_half[k - 1], step, m_work);
    }

    let mut delta_pows: Vec<ZpPoly> = Vec::with_capacity(n_prec as usize);
    delta_pows.push(ZpPoly { c: vec![1] });
    for k in 1..(n_prec as usize) {
        let next = delta_pows[k - 1].mul(&delta, m_work);
        delta_pows.push(next);
    }

    // Build the `14 x 14` Frobenius matrix `M_F` column by column!
    let mut mf = [[0u128; DIM]; DIM];

    #[allow(clippy::needless_range_loop)]
    for col in 0..DIM {
        // Start with the highest pole order `m_max = (p * (n_prec - 1) + (p - 1) / 2)`?
        // Term `k` has `y^{-(2 p k + p)} = y^{-(2 m_k + 1)}` where `m_k = p * k + (p - 1) / 2`!
        let max_k = (n_prec as usize) - 1;
        let max_m = (p as usize) * max_k + ((p as usize) - 1) / 2;
        let shift_x = (p as usize) * col + (p as usize) - 1;

        let mut cur_a = ZpPoly::zero();
        for m in (1..=max_m).rev() {
            // If `m == p * k + (p - 1) / 2`, add `p * x^{shift_x} * binom_half[k] * delta^k`!
            let half_p = ((p as usize) - 1) / 2;
            if m >= half_p && (m - half_p).is_multiple_of(p as usize) {
                let k = (m - half_p) / (p as usize);
                if k <= max_k {
                    let scalar = mul_mod_u128(p_u128, binom_half[k], m_work);
                    let scaled = delta_pows[k].scale(scalar, m_work);
                    if !scaled.c.is_empty() {
                        let mut shifted = vec![0u128; scaled.c.len() + shift_x];
                        shifted[shift_x..].copy_from_slice(&scaled.c);
                        cur_a = cur_a.add(&ZpPoly { c: shifted }, m_work);
                    }
                }
            }
            if cur_a.c.is_empty() {
                continue;
            }
            // Vertical reduction: `A * y^{-(2m+1)} dx == (U + 2/(2m-1) * V') * y^{-(2m-1)} dx`!
            let (u_part, v_part) = {
                // `A = (A * bez_r) * F + (A * bez_s) * F'`, reduced so `deg(V) < 15`.
                let (_, v_red) = cur_a.mul(&bez_s, m_work).div_rem(&f, m_work);
                let u_num = cur_a.sub(&v_red.mul(&df, m_work), m_work);
                let (u_red, _rem) = u_num.div_rem(&f, m_work);
                (u_red, v_red)
            };
            let dv = v_part.deriv(m_work);
            let denom = (2 * m - 1) as u128;
            let scaled_dv = if denom.is_multiple_of(p_u128) {
                // Divide `2 * dv` by `p` exactly in `Z/p^{n_work} Z`, then multiply by `(denom / p)^{-1}`.
                let two_dv = dv.scale(2, m_work);
                let inv_d = inv_mod_u128(denom / p_u128, m_work).unwrap();
                let mut out = vec![0u128; two_dv.c.len()];
                for (i, &val) in two_dv.c.iter().enumerate() {
                    out[i] = mul_mod_u128(val / p_u128, inv_d, m_work);
                }
                let mut zp = ZpPoly { c: out };
                zp.normalize();
                zp
            } else {
                let factor = mul_mod_u128(2, inv_mod_u128(denom, m_work).unwrap(), m_work);
                dv.scale(factor, m_work)
            };
            cur_a = u_part.add(&scaled_dv, m_work);
        }

        // Horizontal reduction (`m == 0`, reduce `deg(cur_a)` down to `<= 13`).
        while cur_a.deg() >= DIM as isize {
            let d = cur_a.deg() as usize;
            let lead = cur_a.c[d];
            if lead == 0 {
                cur_a.normalize();
                continue;
            }
            let denom = (2 * d - 13) as u128;
            let shift = d - 14;
            // `H(x) = 2 * (d - 14) * x^{shift - 1}?` Wait: `x^{shift} * (2*shift*F + x*F')` has degree `d`
            // and leading coeff `2 * shift + 15 = 2*d - 13`!
            // Actually `d(x^{shift} y) = (shift * x^{shift-1} * F + 1/2 * x^{shift} * F') y^{-1} dx`!
            // Wait: when `shift == 0` (`d == 14`), `d(y) = (1/2) F' y^{-1} dx` (leading coeff `15/2`).
            let factor = if denom.is_multiple_of(p_u128) {
                let two_lead = mul_mod_u128(2, lead, m_work);
                let inv_d = inv_mod_u128(denom / p_u128, m_work).unwrap();
                mul_mod_u128(two_lead / p_u128, inv_d, m_work)
            } else {
                mul_mod_u128(
                    mul_mod_u128(2, lead, m_work),
                    inv_mod_u128(denom, m_work).unwrap(),
                    m_work,
                )
            };
            // Subtract `factor * (shift * x^{shift-1} F + 1/2 * x^{shift} F')`?
            // Equivalently multiply by `1/2`: `factor_half = lead / (d - 14 + 15/2) = 2*lead / (2d - 13)`,
            // so `factor_half * shift * x^{shift-1} * F + (factor_half / 2) * x^{shift} * F'`.
            if shift > 0 {
                let c_f = mul_mod_u128(factor, shift as u128, m_work);
                for (i, &fi) in f.c.iter().enumerate() {
                    let deg_i = shift - 1 + i;
                    if deg_i < cur_a.c.len() {
                        cur_a.c[deg_i] =
                            sub_mod_u128(cur_a.c[deg_i], mul_mod_u128(c_f, fi, m_work), m_work);
                    }
                }
            }
            let c_df = mul_mod_u128(factor, inv2, m_work);
            for (i, &dfi) in df.c.iter().enumerate() {
                let deg_i = shift + i;
                if deg_i < cur_a.c.len() {
                    cur_a.c[deg_i] =
                        sub_mod_u128(cur_a.c[deg_i], mul_mod_u128(c_df, dfi, m_work), m_work);
                }
            }
            cur_a.c[d] = 0;
            cur_a.normalize();
        }

        for (row, mf_row) in mf.iter_mut().enumerate().take(DIM) {
            mf_row[col] = cur_a.c.get(row).copied().unwrap_or(0) % m_prec;
        }
    }

    // Compute traces `t_k = Tr(M_F^k) mod m_prec` for `k = 1..=7` and recover `a_1..a_7` via Newton's identities!
    let mut cur_pow = [[0u128; DIM]; DIM];
    for (i, row) in cur_pow.iter_mut().enumerate() {
        row[i] = 1;
    }
    let mut traces = [0u128; 8];
    for t_slot in traces.iter_mut().skip(1) {
        let mut next = [[0u128; DIM]; DIM];
        for i in 0..DIM {
            for k in 0..DIM {
                let aik = cur_pow[i][k];
                if aik == 0 {
                    continue;
                }
                for j in 0..DIM {
                    if mf[k][j] != 0 {
                        next[i][j] =
                            add_mod_u128(next[i][j], mul_mod_u128(aik, mf[k][j], m_prec), m_prec);
                    }
                }
            }
        }
        cur_pow = next;
        let mut tr = 0u128;
        for (i, row) in cur_pow.iter().enumerate() {
            tr = add_mod_u128(tr, row[i], m_prec);
        }
        *t_slot = tr;
    }

    // Elementary symmetric sums `e_k` (`a_k = (-1)^k e_k`): `k * e_k = sum_{i=1}^k (-1)^{i-1} e_{k-i} t_i (mod m_prec)`.
    let mut e_mod = [0u128; 8];
    e_mod[0] = 1;
    for k in 1..=7 {
        let mut s = 0u128;
        for i in 1..=k {
            let term = mul_mod_u128(e_mod[k - i], traces[i], m_prec);
            s = if (i - 1) % 2 == 0 {
                add_mod_u128(s, term, m_prec)
            } else {
                sub_mod_u128(s, term, m_prec)
            };
        }
        let inv_k = inv_mod_u128(k as u128, m_prec).unwrap();
        e_mod[k] = mul_mod_u128(s, inv_k, m_prec);
    }

    // Lift `a_k = (-1)^k e_k` to symmetric signed integer in `(-m_prec/2, m_prec/2]`.
    let half_m = m_prec / 2;
    let mut a_int = [0i128; 8];
    a_int[0] = 1;
    for k in 1..=7 {
        let ak_mod = if k % 2 == 0 {
            e_mod[k]
        } else {
            sub_mod_u128(0, e_mod[k], m_prec)
        };
        a_int[k] = if ak_mod > half_m {
            (ak_mod as i128) - (m_prec as i128)
        } else {
            ak_mod as i128
        };
    }

    // `L(1) = 1 + p^7 + sum_{k=1}^6 a_k * (1 + p^{7 - k}) + a_7`.
    let p_i128 = p as i128;
    let mut l_at_1 = 1i128 + p_i128.pow(7);
    for (k, &ak) in a_int.iter().enumerate().take(7).skip(1) {
        l_at_1 += ak * (1 + p_i128.pow((7 - k) as u32));
    }
    l_at_1 += a_int[7];
    assert!(l_at_1 > 0, "Kedlaya L(1) must be positive");
    l_at_1 as u128
}

/// Certified ordinary general asymmetric genus-7 rung with exact Kedlaya `#J(C_7)(F_p)`
/// and prime subgroup `r | #J` satisfying `gcd(r, #J/r) == 1`, `|FB| < 0.5*sqrt(r)`,
/// and non-degenerate embedding degree (`p^k != 1 mod r` for `1 <= k <= 12`).
#[derive(Clone, Debug)]
pub struct KedlayaRung7 {
    pub p: u64,
    pub curve: Curve7,
    pub jac_order: u128,
    pub r: u128,
    pub fb1_size: usize,
}

pub fn select_canonical_kedlaya_rung(p: u64) -> KedlayaRung7 {
    use crate::field::{fp_pow, gcd_u128, is_prime_u128, trial_factor_u128, OpCounter, Rng64};

    let mut rng = Rng64::new(0x2026_1208_7777 ^ p);
    for _ in 0..512 {
        let mut coeffs = [0u64; 16];
        coeffs[15] = 1;
        for c in coeffs.iter_mut().take(15) {
            *c = 1 + rng.gen_range_u64(p - 1);
        }
        let Ok(curve) = Curve7::try_new_ordinary_general(p, &coeffs) else {
            continue;
        };
        let mut dummy = OpCounter::new();
        let mut fb_cnt = 0usize;
        for x in 0..p {
            let fx = curve.f.eval(x, p, &mut dummy);
            if fx != 0 && fp_pow(p, fx, (p - 1) / 2, &mut dummy) == 1 {
                fb_cnt += 1;
            }
        }
        let min_fb = if p >= 37 {
            24
        } else if p >= 31 {
            22
        } else {
            12
        };
        if fb_cnt < min_fb {
            continue;
        }
        let jac_ord = kedlaya_jac_order_g7(&curve);
        let factors = trial_factor_u128(jac_ord);
        for &r in factors.iter().rev() {
            if !is_prime_u128(r) || r <= 10_000 {
                continue;
            }
            if (fb_cnt as f64) >= 0.5 * (r as f64).sqrt() {
                continue;
            }
            if gcd_u128(r, jac_ord / r) != 1 {
                continue;
            }
            if curve
                .validate_order_non_degenerate(Some(jac_ord), r)
                .is_err()
            {
                continue;
            }
            return KedlayaRung7 {
                p,
                curve,
                jac_order: jac_ord,
                r,
                fb1_size: fb_cnt,
            };
        }
    }
    panic!("failed to select canonical Kedlaya rung for p={p}");
}

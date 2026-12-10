//! Pure-algebraic Monsky-Washnitzer `p`-adic cohomology (Kedlaya's algorithm) for computing
//! the exact Frobenius characteristic polynomial `L(T)` and exact Jacobian order `#J(C_5)(F_p) = L(1)`
//! on ANY general ordinary non-special genus-5 curve `y^2 = f_{11}(x)` over odd primes `p >= 13`.
//!
//! Zero generic group walks, zero collision tables: 100% algebraic `p`-adic cohomology with
//! stack-allocated 192-bit CIOS Montgomery arithmetic mod `p^W` (`W = 14..15`), Karatsuba
//! polynomial multiplication, Hensel-lifted Bezout vertical reduction, and horizontal reduction,
//! cross-checked against `N_1 = #C_5(F_p)`, Hasse-Witt trace, and random-divisor annihilation.

use crate::curve::{assert_ordinary_nonspecial_curve, CurveCertification, HyperCurve5, GENUS};
use crate::field::{
    inv_mod_u64_uncounted, is_prime_u128, largest_prime_factor_u128, BigUint, OpCounter,
};
use crate::poly::Poly;

// ============================================================================
// Fixed-width 192-bit CIOS Montgomery ring `Z / p^W Z` (`p^W < 2^188`, `p` odd)
// ============================================================================

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct U192([u64; 3]);

impl U192 {
    const ZERO: Self = Self([0, 0, 0]);
    const ONE: Self = Self([1, 0, 0]);

    #[inline]
    fn from_u64(v: u64) -> Self {
        Self([v, 0, 0])
    }

    #[inline]
    fn is_zero(self) -> bool {
        self.0 == [0, 0, 0]
    }

    #[inline]
    fn cmp_raw(self, rhs: Self) -> std::cmp::Ordering {
        for i in (0..3).rev() {
            if self.0[i] != rhs.0[i] {
                return self.0[i].cmp(&rhs.0[i]);
            }
        }
        std::cmp::Ordering::Equal
    }

    #[inline]
    fn add_raw(self, rhs: Self) -> (Self, bool) {
        let mut out = [0u64; 3];
        let mut carry = 0u128;
        for i in 0..3 {
            let s = self.0[i] as u128 + rhs.0[i] as u128 + carry;
            out[i] = s as u64;
            carry = s >> 64;
        }
        (Self(out), carry != 0)
    }

    #[inline]
    fn sub_raw(self, rhs: Self) -> (Self, bool) {
        let mut out = [0u64; 3];
        let mut borrow = 0i128;
        for i in 0..3 {
            let mut d = self.0[i] as i128 - rhs.0[i] as i128 - borrow;
            if d < 0 {
                d += 1i128 << 64;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out[i] = d as u64;
        }
        (Self(out), borrow != 0)
    }

    fn mul_u64_raw(self, k: u64) -> Self {
        let mut out = [0u64; 3];
        let mut carry = 0u128;
        for i in 0..3 {
            let p = self.0[i] as u128 * k as u128 + carry;
            out[i] = p as u64;
            carry = p >> 64;
        }
        debug_assert_eq!(carry, 0);
        Self(out)
    }

    fn div_rem_u64(self, d: u64) -> (Self, u64) {
        let mut q = [0u64; 3];
        let mut rem = 0u128;
        let dd = d as u128;
        for i in (0..3).rev() {
            let cur = (rem << 64) | (self.0[i] as u128);
            q[i] = (cur / dd) as u64;
            rem = cur % dd;
        }
        (Self(q), rem as u64)
    }

    fn to_biguint(self) -> BigUint {
        let mut b = BigUint {
            limbs: self.0.to_vec(),
        };
        b.trim();
        b
    }
}

#[derive(Clone, Copy, Debug)]
struct ZpRing {
    p: u64,
    m: U192,
    m_inv: u64, // -m[0]^{-1} mod 2^64
    r_one: U192,
    r2: U192,
}

impl ZpRing {
    fn new(p: u64, w: u32) -> Self {
        let mut m = U192::ONE;
        for _ in 0..w {
            m = m.mul_u64_raw(p);
        }
        debug_assert!(
            m.0[2] < (1u64 << 61),
            "p^W must fit comfortably in 189 bits"
        );
        // Compute m[0]^{-1} mod 2^64 via Newton's method.
        let m0 = m.0[0];
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(m0.wrapping_mul(inv)));
        }
        let m_inv = inv.wrapping_neg();

        // Compute R = 2^192 mod m and R^2 = 2^384 mod m by repeated doubling.
        let mut cur = U192::ONE;
        for _ in 0..192 {
            cur = Self::double_mod(cur, m);
        }
        let r_one = cur;
        for _ in 0..192 {
            cur = Self::double_mod(cur, m);
        }
        let r2 = cur;
        Self {
            p,
            m,
            m_inv,
            r_one,
            r2,
        }
    }

    #[inline]
    fn double_mod(a: U192, m: U192) -> U192 {
        let (s, carry) = a.add_raw(a);
        if carry || s.cmp_raw(m) != std::cmp::Ordering::Less {
            s.sub_raw(m).0
        } else {
            s
        }
    }

    #[inline]
    fn add(&self, a: U192, b: U192) -> U192 {
        let (s, carry) = a.add_raw(b);
        if carry || s.cmp_raw(self.m) != std::cmp::Ordering::Less {
            s.sub_raw(self.m).0
        } else {
            s
        }
    }

    #[inline]
    fn sub(&self, a: U192, b: U192) -> U192 {
        let (d, borrow) = a.sub_raw(b);
        if borrow {
            d.add_raw(self.m).0
        } else {
            d
        }
    }

    #[inline]
    fn neg(&self, a: U192) -> U192 {
        if a.is_zero() {
            U192::ZERO
        } else {
            self.m.sub_raw(a).0
        }
    }

    /// CIOS Montgomery multiplication: returns `a * b * R^{-1} mod m`.
    #[inline]
    fn mul(&self, a: U192, b: U192) -> U192 {
        let mut t = [0u64; 5];
        for &a_limb in &a.0 {
            let ai = a_limb as u128;
            let mut c = 0u128;
            for j in 0..3 {
                let prod = (t[j] as u128) + ai * (b.0[j] as u128) + c;
                t[j] = prod as u64;
                c = prod >> 64;
            }
            let sum = (t[3] as u128) + c;
            t[3] = sum as u64;
            t[4] = (sum >> 64) as u64;

            let q = t[0].wrapping_mul(self.m_inv) as u128;
            let mut c2 = ((t[0] as u128) + q * (self.m.0[0] as u128)) >> 64;
            for j in 1..3 {
                let prod = (t[j] as u128) + q * (self.m.0[j] as u128) + c2;
                t[j - 1] = prod as u64;
                c2 = prod >> 64;
            }
            let sum2 = (t[3] as u128) + c2;
            t[2] = sum2 as u64;
            t[3] = t[4] + ((sum2 >> 64) as u64);
            t[4] = 0;
        }
        let res = U192([t[0], t[1], t[2]]);
        if t[3] != 0 || res.cmp_raw(self.m) != std::cmp::Ordering::Less {
            res.sub_raw(self.m).0
        } else {
            res
        }
    }

    #[inline]
    fn encode_raw(&self, x: U192) -> U192 {
        self.mul(x, self.r2)
    }

    #[inline]
    #[allow(clippy::wrong_self_convention)]
    fn from_u64(&self, v: u64) -> U192 {
        self.encode_raw(U192::from_u64(v))
    }

    #[inline]
    fn decode(&self, a: U192) -> U192 {
        self.mul(a, U192::ONE)
    }

    /// Invert a unit `a` (`gcd(a, p) == 1`) in `Z/p^W Z` via mod-`p` inverse + Hensel lifting.
    fn inv_unit(&self, a: U192) -> U192 {
        let a_raw = self.decode(a);
        let (_, a_mod_p) = a_raw.div_rem_u64(self.p);
        debug_assert_ne!(a_mod_p, 0, "inv_unit called on non-unit mod p");
        let inv0 = inv_mod_u64_uncounted(a_mod_p, self.p);
        let mut x = self.from_u64(inv0);
        let two = self.from_u64(2);
        // 5 Hensel steps lift precision 1 -> 2 -> 4 -> 8 -> 16 -> 32 >= W.
        for _ in 0..5 {
            let ax = self.mul(a, x);
            let corr = self.sub(two, ax);
            x = self.mul(x, corr);
        }
        x
    }

    /// Exact division by `p` on an encoded element whose canonical value is divisible by `p`.
    /// Returns `None` if not divisible by `p`.
    #[inline]
    fn exact_div_p(&self, a: U192) -> Option<U192> {
        let raw = self.decode(a);
        let (q, rem) = raw.div_rem_u64(self.p);
        if rem != 0 {
            None
        } else {
            Some(self.encode_raw(q))
        }
    }
}

// ============================================================================
// Polynomial operations over `ZpRing` (`Vec<U192>`, Karatsuba + Newton divrem)
// ============================================================================

const ZP_KARA_CUTOFF: usize = 24;

fn zp_poly_trim(a: &mut Vec<U192>) {
    while matches!(a.last(), Some(v) if v.is_zero()) {
        a.pop();
    }
}

fn zp_poly_add(a: &[U192], b: &[U192], ring: &ZpRing) -> Vec<U192> {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { U192::ZERO };
        let bv = if i < b.len() { b[i] } else { U192::ZERO };
        out.push(ring.add(av, bv));
    }
    zp_poly_trim(&mut out);
    out
}

fn zp_poly_sub(a: &[U192], b: &[U192], ring: &ZpRing) -> Vec<U192> {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { U192::ZERO };
        let bv = if i < b.len() { b[i] } else { U192::ZERO };
        out.push(ring.sub(av, bv));
    }
    zp_poly_trim(&mut out);
    out
}

fn zp_poly_mul_schoolbook(a: &[U192], b: &[U192], ring: &ZpRing) -> Vec<U192> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![U192::ZERO; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai.is_zero() {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj.is_zero() {
                continue;
            }
            let p = ring.mul(ai, bj);
            out[i + j] = ring.add(out[i + j], p);
        }
    }
    out
}

fn zp_poly_mul(a: &[U192], b: &[U192], ring: &ZpRing) -> Vec<U192> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    if a.len().min(b.len()) <= ZP_KARA_CUTOFF {
        let mut out = zp_poly_mul_schoolbook(a, b, ring);
        zp_poly_trim(&mut out);
        return out;
    }
    let n = a.len().max(b.len());
    let mid = n / 2;
    let a_lo = &a[..a.len().min(mid)];
    let a_hi = if a.len() > mid { &a[mid..] } else { &[] };
    let b_lo = &b[..b.len().min(mid)];
    let b_hi = if b.len() > mid { &b[mid..] } else { &[] };

    let z0 = zp_poly_mul(a_lo, b_lo, ring);
    let z2 = zp_poly_mul(a_hi, b_hi, ring);
    let a_sum = zp_poly_add(a_lo, a_hi, ring);
    let b_sum = zp_poly_add(b_lo, b_hi, ring);
    let z1 = zp_poly_mul(&a_sum, &b_sum, ring);

    let mut out = vec![U192::ZERO; a.len() + b.len() - 1];
    for (i, &v) in z0.iter().enumerate() {
        out[i] = ring.add(out[i], v);
    }
    for (i, &v) in z2.iter().enumerate() {
        if i + 2 * mid < out.len() {
            out[i + 2 * mid] = ring.add(out[i + 2 * mid], v);
        }
    }
    let mid_len = z1.len().max(z0.len()).max(z2.len());
    for i in 0..mid_len {
        let v1 = if i < z1.len() { z1[i] } else { U192::ZERO };
        let v0 = if i < z0.len() { z0[i] } else { U192::ZERO };
        let v2 = if i < z2.len() { z2[i] } else { U192::ZERO };
        let m = ring.sub(ring.sub(v1, v0), v2);
        if i + mid < out.len() && !m.is_zero() {
            out[i + mid] = ring.add(out[i + mid], m);
        }
    }
    zp_poly_trim(&mut out);
    out
}

fn zp_poly_mul_trunc(a: &[U192], b: &[U192], trunc: usize, ring: &ZpRing) -> Vec<U192> {
    if trunc == 0 || a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let a_s = &a[..a.len().min(trunc)];
    let b_s = &b[..b.len().min(trunc)];
    let mut out = zp_poly_mul(a_s, b_s, ring);
    if out.len() > trunc {
        out.truncate(trunc);
    }
    zp_poly_trim(&mut out);
    out
}

fn zp_inv_series(f: &[U192], k: usize, ring: &ZpRing) -> Vec<U192> {
    let mut g = vec![ring.r_one];
    let two = ring.from_u64(2);
    let mut prec = 1usize;
    while prec < k {
        let next = (prec * 2).min(k);
        let fg = zp_poly_mul_trunc(f, &g, next, ring);
        let mut rhs = vec![U192::ZERO; next];
        for (i, slot) in rhs.iter_mut().enumerate() {
            let v = if i < fg.len() { fg[i] } else { U192::ZERO };
            *slot = if i == 0 {
                ring.sub(two, v)
            } else {
                ring.neg(v)
            };
        }
        zp_poly_trim(&mut rhs);
        g = zp_poly_mul_trunc(&g, &rhs, next, ring);
        prec = next;
    }
    g
}

fn zp_divrem_monic_with_inv(
    a: &[U192],
    b: &[U192],
    inv_rev_b_full: Option<&[U192]>,
    ring: &ZpRing,
) -> (Vec<U192>, Vec<U192>) {
    let bn = b.len();
    debug_assert!(bn >= 1 && b[bn - 1] == ring.r_one);
    if a.len() < bn {
        return (Vec::new(), a.to_vec());
    }
    let deg_a = a.len() - 1;
    let deg_b = bn - 1;
    let k = deg_a - deg_b + 1;
    if k < 24 || deg_b < 24 {
        let mut r = a.to_vec();
        let mut q = vec![U192::ZERO; k];
        for shift in (0..k).rev() {
            let top = r[shift + deg_b];
            if top.is_zero() {
                continue;
            }
            q[shift] = top;
            r[shift + deg_b] = U192::ZERO;
            for j in 0..deg_b {
                if !b[j].is_zero() {
                    let sub = ring.mul(top, b[j]);
                    r[shift + j] = ring.sub(r[shift + j], sub);
                }
            }
        }
        r.truncate(deg_b);
        zp_poly_trim(&mut q);
        zp_poly_trim(&mut r);
        return (q, r);
    }
    let owned_inv;
    let inv_slice: &[U192] = if let Some(cached) = inv_rev_b_full {
        if cached.len() >= k {
            &cached[..k]
        } else {
            let mut rev_b = Vec::with_capacity((deg_b + 1).min(k));
            for i in 0..(deg_b + 1).min(k) {
                rev_b.push(b[deg_b - i]);
            }
            owned_inv = zp_inv_series(&rev_b, k, ring);
            &owned_inv
        }
    } else {
        let mut rev_b = Vec::with_capacity((deg_b + 1).min(k));
        for i in 0..(deg_b + 1).min(k) {
            rev_b.push(b[deg_b - i]);
        }
        owned_inv = zp_inv_series(&rev_b, k, ring);
        &owned_inv
    };
    let mut rev_a = Vec::with_capacity(k);
    for i in 0..k {
        rev_a.push(a[deg_a - i]);
    }
    let rev_q = zp_poly_mul_trunc(&rev_a, inv_slice, k, ring);
    let mut q = vec![U192::ZERO; k];
    for i in 0..rev_q.len().min(k) {
        q[k - 1 - i] = rev_q[i];
    }
    zp_poly_trim(&mut q);
    let qb = zp_poly_mul(&q, b, ring);
    let mut r = vec![U192::ZERO; deg_b];
    for i in 0..deg_b {
        let av = if i < a.len() { a[i] } else { U192::ZERO };
        let qbv = if i < qb.len() { qb[i] } else { U192::ZERO };
        r[i] = ring.sub(av, qbv);
    }
    zp_poly_trim(&mut r);
    (q, r)
}

fn zp_divrem_monic(a: &[U192], b: &[U192], ring: &ZpRing) -> (Vec<U192>, Vec<U192>) {
    zp_divrem_monic_with_inv(a, b, None, ring)
}

/// Divide-and-conquer base-`f(x)` conversion using precomputed powers `f^{2^level}` and cached Newton inverses.
fn to_base_f_rec(
    poly: &[U192],
    f_pows: &[Vec<U192>],
    f_pows_inv: &[Vec<U192>],
    level: usize,
    ring: &ZpRing,
    out: &mut Vec<[U192; 11]>,
) {
    if poly.is_empty() {
        return;
    }
    if poly.len() <= 11 {
        let mut digit = [U192::ZERO; 11];
        digit[..poly.len()].copy_from_slice(poly);
        out.push(digit);
        return;
    }
    let mut lv = level;
    while lv > 0 && f_pows[lv].len() > poly.len() {
        lv -= 1;
    }
    if lv == 0 {
        let (q, r) = zp_divrem_monic_with_inv(poly, &f_pows[0], Some(&f_pows_inv[0]), ring);
        let mut d0 = [U192::ZERO; 11];
        d0[..r.len().min(11)].copy_from_slice(&r[..r.len().min(11)]);
        out.push(d0);
        if !q.is_empty() {
            to_base_f_rec(&q, f_pows, f_pows_inv, 0, ring, out);
        }
        return;
    }
    let step = 1usize << lv;
    let (q, r) = zp_divrem_monic_with_inv(poly, &f_pows[lv], Some(&f_pows_inv[lv]), ring);
    let start_len = out.len();
    to_base_f_rec(&r, f_pows, f_pows_inv, lv - 1, ring, out);
    if !q.is_empty() {
        while out.len() < start_len + step {
            out.push([U192::ZERO; 11]);
        }
        to_base_f_rec(&q, f_pows, f_pows_inv, lv, ring, out);
    }
}

/// Hensel-lift Bezout identity `R(x) f(x) + S(x) f'(x) = 1 mod p^W` with `deg R < 10`, `deg S < 11`.
fn lift_bezout_f_df(
    f_fp: &Poly,
    f_zp: &[U192],
    df_zp: &[U192],
    ring: &ZpRing,
) -> (Vec<U192>, Vec<U192>) {
    let p = ring.p;
    let mut ops = OpCounter::default();
    let df_fp = f_fp.deriv(p, &mut ops);
    let (g, r0_fp, s0_fp) = f_fp.xgcd(&df_fp, p, &mut ops);
    assert_eq!(g.deg(), 0, "f must be squarefree for Kedlaya");

    let mut r: Vec<U192> = (0..r0_fp.n).map(|i| ring.from_u64(r0_fp.c[i])).collect();
    let mut s: Vec<U192> = (0..s0_fp.n).map(|i| ring.from_u64(s0_fp.c[i])).collect();
    let one = vec![ring.r_one];

    // Quadratic Hensel lifting: 5 iterations lift mod p -> mod p^32 >= p^W.
    for _ in 0..5 {
        let rf = zp_poly_mul(&r, f_zp, ring);
        let sdf = zp_poly_mul(&s, df_zp, ring);
        let sum = zp_poly_add(&rf, &sdf, ring);
        let err = zp_poly_sub(&one, &sum, ring);
        if err.is_empty() {
            break;
        }
        let dr_raw = zp_poly_mul(&r, &err, ring);
        let ds_raw = zp_poly_mul(&s, &err, ring);
        // Reduce ds_raw modulo f_zp so deg(s) < 11, transferring quotient * df_zp to dr.
        let (q, ds) = zp_divrem_monic(&ds_raw, f_zp, ring);
        let q_df = zp_poly_mul(&q, df_zp, ring);
        let dr = zp_poly_add(&dr_raw, &q_df, ring);
        r = zp_poly_add(&r, &dr, ring);
        s = zp_poly_add(&s, &ds, ring);
    }
    (r, s)
}

/// Exact Kedlaya cohomology result for a genus-5 curve.
#[derive(Clone, Debug)]
pub struct KedlayaResult {
    pub p: u64,
    pub l_coeffs: [i128; 2 * GENUS + 1], // L(T) = 1 + a1 T + ... + p^5 T^10
    pub jacobian_order: u128,
    pub largest_prime_r: u128,
    pub n1_points: u64,
    pub hw_trace_matches: bool,
    pub annihilates_random_divisors: bool,
    pub cert: CurveCertification,
}

/// Compute `L(T)` and exact `#J(C_5)(F_p)` purely algebraically via Kedlaya's Monsky-Washnitzer
/// cohomology algorithm for any general ordinary non-special genus-5 curve `y^2 = f_{11}(x)`.
pub fn kedlaya_jacobian_order_g5(curve: &HyperCurve5) -> Result<KedlayaResult, String> {
    let p = curve.p;
    let cert_pre = assert_ordinary_nonspecial_curve(curve, None, None)?;

    // Choose p-adic precision N sufficient to lift all Weil-bounded coefficients a_1..a_5:
    // |a_5| <= 252 * p^{5/2} => need p^N > 504 * p^{5/2}, i.e., N = 4 for p >= 73, N = 5 for p < 73.
    let n_prec: u32 = if p >= 73 { 4 } else { 5 };
    let m_terms: usize = if n_prec == 4 { 4 } else { 5 };
    // Working precision W absorbs worst-case sequential p-divisions in vertical + horizontal reductions.
    let w_work: u32 = if n_prec == 4 { 14 } else { 15 };
    let ring = ZpRing::new(p, w_work);

    // Lift monic degree-11 f(x) and f'(x) to Z/p^W Z.
    let f_zp: Vec<U192> = (0..=11).map(|i| ring.from_u64(curve.f.coeff(i))).collect();
    let mut df_zp = Vec::with_capacity(11);
    for (i, &f_i) in f_zp.iter().enumerate().take(12).skip(1) {
        let ci = ring.mul(f_i, ring.from_u64(i as u64));
        df_zp.push(ci);
    }
    zp_poly_trim(&mut df_zp);

    let (bez_r, bez_s) = lift_bezout_f_df(&curve.f, &f_zp, &df_zp, &ring);

    // Precompute powers f(x)^{2^lv} and their cached Newton reciprocals for fast base-f conversion!
    let mut f_pows: Vec<Vec<U192>> = vec![f_zp.clone()];
    while f_pows.last().unwrap().len() <= ((m_terms + 1) * (p as usize) + 12) * 11 {
        let prev = f_pows.last().unwrap();
        f_pows.push(zp_poly_mul(prev, prev, &ring));
    }
    let mut f_pows_inv: Vec<Vec<U192>> = Vec::with_capacity(f_pows.len());
    for fp in &f_pows {
        let d = fp.len() - 1;
        if d < 24 {
            f_pows_inv.push(Vec::new());
        } else {
            let rev: Vec<U192> = (0..=d).map(|i| fp[d - i]).collect();
            f_pows_inv.push(zp_inv_series(&rev, d + 1, &ring));
        }
    }

    // Precompute the 3 fixed 11x11 vertical-reduction linear maps on basis {1, x, ..., x^10}:
    // For each j in 0..11:
    //   x^j * S = Q1 * f + U (deg U < 11)
    //   part1 = x^j * R + Q1 * f' = part1_q * f + part1_r
    //   two_du = 2 * U'(x) (deg < 10)
    let two_enc = ring.from_u64(2);
    let mut vmap_r = [[U192::ZERO; 11]; 11];
    let mut vmap_q = [[U192::ZERO; 11]; 11];
    let mut vmap_du = [[U192::ZERO; 10]; 11];
    for j in 0..11 {
        let mut xj = vec![U192::ZERO; j + 1];
        xj[j] = ring.r_one;
        let a_r = zp_poly_mul(&xj, &bez_r, &ring);
        let a_s_bez = zp_poly_mul(&xj, &bez_s, &ring);
        let (q1, u_poly) = zp_divrem_monic(&a_s_bez, &f_zp, &ring);
        let q1_df = zp_poly_mul(&q1, &df_zp, &ring);
        let part1 = zp_poly_add(&a_r, &q1_df, &ring);
        let (p1_q, p1_r) = zp_divrem_monic(&part1, &f_zp, &ring);
        for (k, &v) in p1_r.iter().enumerate() {
            vmap_r[j][k] = v;
        }
        for (k, &v) in p1_q.iter().enumerate() {
            vmap_q[j][k] = v;
        }
        for deg_k in 1..u_poly.len() {
            vmap_du[j][deg_k - 1] = ring.mul(
                two_enc,
                ring.mul(u_poly[deg_k], ring.from_u64(deg_k as u64)),
            );
        }
    }

    // Build f(x)^p via binary powering.
    let mut f_pow_p = vec![ring.r_one];
    let mut f_base = f_zp.clone();
    let mut exp = p;
    while exp > 0 {
        if (exp & 1) == 1 {
            f_pow_p = zp_poly_mul(&f_pow_p, &f_base, &ring);
        }
        exp >>= 1;
        if exp > 0 {
            f_base = zp_poly_mul(&f_base, &f_base, &ring);
        }
    }

    // Build f(x^p) sparsely (degree 11*p).
    let mut f_xp = vec![U192::ZERO; 11 * (p as usize) + 1];
    for (k, &fk) in f_zp.iter().enumerate() {
        f_xp[k * (p as usize)] = fk;
    }
    zp_poly_trim(&mut f_xp);

    // Compute delta(x) = f(x^p) - f(x)^p (every coeff divisible by p!).
    let delta = zp_poly_sub(&f_xp, &f_pow_p, &ring);

    // Precompute binomial coefficients binom(-1/2, k) mod p^W for k = 0..m_terms.
    let mut binom = vec![ring.r_one; m_terms];
    let mut num_acc = ring.r_one;
    let mut den_acc = ring.r_one;
    for (k, slot) in binom.iter_mut().enumerate().take(m_terms).skip(1) {
        // (-1/2 - (k - 1)) / k = -(2k - 1) / (2k)
        let num_f = ring.neg(ring.from_u64((2 * k - 1) as u64));
        let den_f = ring.from_u64((2 * k) as u64);
        num_acc = ring.mul(num_acc, num_f);
        den_acc = ring.mul(den_acc, den_f);
        *slot = ring.mul(num_acc, ring.inv_unit(den_acc));
    }

    // Build combined numerator Q(x) = p * sum_{k=0}^{m_terms-1} binom(-1/2, k) * delta(x)^k * f(x)^{p*(m_terms-1-k)}
    // over common denominator f(x)^{s_max} where s_max = p * (m_terms - 1) + (p - 1) / 2.
    let s_max = (p as usize) * (m_terms - 1) + ((p - 1) / 2) as usize;
    let mut f_pow_p_pows: Vec<Vec<U192>> = vec![vec![ring.r_one]];
    for _ in 1..m_terms {
        let prev = f_pow_p_pows.last().unwrap();
        f_pow_p_pows.push(zp_poly_mul(prev, &f_pow_p, &ring));
    }
    let mut q_num: Vec<U192> = Vec::new();
    let mut delta_pow = vec![ring.r_one];
    let p_enc = ring.from_u64(p);
    for k in 0..m_terms {
        let coeff = ring.mul(p_enc, binom[k]);
        let mut term = zp_poly_mul(&delta_pow, &f_pow_p_pows[m_terms - 1 - k], &ring);
        for c in &mut term {
            *c = ring.mul(*c, coeff);
        }
        q_num = zp_poly_add(&q_num, &term, &ring);
        if k + 1 < m_terms {
            delta_pow = zp_poly_mul(&delta_pow, &delta, &ring);
        }
    }

    // Precompute (v_p, inv_unit) for all vertical denominators (2s - 1), s = 1..=s_max ONCE!
    let mut vert_inv = vec![(0u32, U192::ZERO); s_max + 1];
    for (s, slot) in vert_inv.iter_mut().enumerate().skip(1) {
        let mut denom = (2 * s - 1) as u64;
        let mut v_p = 0u32;
        while denom.is_multiple_of(p) {
            denom /= p;
            v_p += 1;
        }
        *slot = (v_p, ring.inv_unit(ring.from_u64(denom)));
    }

    // Reduce sigma(omega_i) = x^{p*i + p - 1} * Q(x) / f(x)^{s_max} * dx/(2y) for i = 0..10.
    let mut frob_mat = [[U192::ZERO; 2 * GENUS]; 2 * GENUS];

    #[allow(clippy::needless_range_loop)]
    for i in 0..(2 * GENUS) {
        let x_shift = (p as usize) * i + (p as usize) - 1;
        let mut shifted = vec![U192::ZERO; x_shift + q_num.len()];
        shifted[x_shift..].copy_from_slice(&q_num);
        zp_poly_trim(&mut shifted);

        // Convert shifted(x) to base f(x): shifted(x) = sum_j digits[j](x) * f(x)^j.
        let mut digits: Vec<[U192; 11]> = Vec::new();
        to_base_f_rec(
            &shifted,
            &f_pows,
            &f_pows_inv,
            f_pows.len() - 1,
            &ring,
            &mut digits,
        );

        let mut pole = vec![[U192::ZERO; 11]; s_max + 1];
        for (s, slot) in pole.iter_mut().enumerate().take(s_max + 1).skip(1) {
            let idx = s_max - s;
            if idx < digits.len() {
                *slot = digits[idx];
            }
        }
        let mut pos_poly: Vec<U192> = if digits.len() > s_max {
            let extra = &digits[s_max..];
            let mut acc: Vec<U192> = extra.last().unwrap().to_vec();
            zp_poly_trim(&mut acc);
            for d_slice in extra[..extra.len() - 1].iter().rev() {
                acc = zp_poly_mul(&acc, &f_zp, &ring);
                let mut d_vec = d_slice.to_vec();
                zp_poly_trim(&mut d_vec);
                acc = zp_poly_add(&acc, &d_vec, &ring);
            }
            acc
        } else {
            Vec::new()
        };

        let mut p_shift: u32 = 0;

        // Allocation-free vertical reduction using precomputed 11x11 maps `vmap_r`, `vmap_q`, `vmap_du`!
        for s in (1..=s_max).rev() {
            let a_s = pole[s];
            if a_s.iter().all(|c| c.is_zero()) {
                continue;
            }
            let mut p1_r = [U192::ZERO; 11];
            let mut p1_q = [U192::ZERO; 11];
            let mut two_du = [U192::ZERO; 10];
            for j in 0..11 {
                let aj = a_s[j];
                if aj.is_zero() {
                    continue;
                }
                for k in 0..11 {
                    if !vmap_r[j][k].is_zero() {
                        p1_r[k] = ring.add(p1_r[k], ring.mul(aj, vmap_r[j][k]));
                    }
                    if !vmap_q[j][k].is_zero() {
                        p1_q[k] = ring.add(p1_q[k], ring.mul(aj, vmap_q[j][k]));
                    }
                }
                for k in 0..10 {
                    if !vmap_du[j][k].is_zero() {
                        two_du[k] = ring.add(two_du[k], ring.mul(aj, vmap_du[j][k]));
                    }
                }
            }
            let (v_p, inv_u) = vert_inv[s];
            for c in &mut two_du {
                if !c.is_zero() {
                    *c = ring.mul(*c, inv_u);
                }
            }
            for _ in 0..v_p {
                let mut all_div = true;
                let mut div_buf = [U192::ZERO; 10];
                for k in 0..10 {
                    if let Some(q_c) = ring.exact_div_p(two_du[k]) {
                        div_buf[k] = q_c;
                    } else {
                        all_div = false;
                        break;
                    }
                }
                if all_div {
                    two_du = div_buf;
                } else {
                    p_shift += 1;
                    for c in &mut p1_r {
                        *c = ring.mul(*c, p_enc);
                    }
                    for c in &mut p1_q {
                        *c = ring.mul(*c, p_enc);
                    }
                    for slot in pole.iter_mut().take(s).skip(1) {
                        for c in slot.iter_mut() {
                            *c = ring.mul(*c, p_enc);
                        }
                    }
                    for c in &mut pos_poly {
                        *c = ring.mul(*c, p_enc);
                    }
                }
            }
            // Note: deg(two_du) <= 9 < 11, so `p1_r + two_du` has degree < 11 and `p1_q` is the carry to s - 2!
            if s > 1 {
                for k in 0..11 {
                    let add_v = if k < 10 {
                        ring.add(p1_r[k], two_du[k])
                    } else {
                        p1_r[k]
                    };
                    if !add_v.is_zero() {
                        pole[s - 1][k] = ring.add(pole[s - 1][k], add_v);
                    }
                }
                if !p1_q.iter().all(|c| c.is_zero()) {
                    if s > 2 {
                        for (k, &v) in p1_q.iter().enumerate() {
                            if !v.is_zero() {
                                pole[s - 2][k] = ring.add(pole[s - 2][k], v);
                            }
                        }
                    } else {
                        if pos_poly.len() < 11 {
                            pos_poly.resize(11, U192::ZERO);
                        }
                        for (k, &v) in p1_q.iter().enumerate() {
                            if !v.is_zero() {
                                pos_poly[k] = ring.add(pos_poly[k], v);
                            }
                        }
                    }
                }
            } else {
                // s == 1: add `p1_q * f + (p1_r + two_du)` into `pos_poly`.
                let p1_q_f = zp_poly_mul(&p1_q, &f_zp, &ring);
                let need_len = p1_q_f.len().max(11);
                if pos_poly.len() < need_len {
                    pos_poly.resize(need_len, U192::ZERO);
                }
                for (k, &v) in p1_q_f.iter().enumerate() {
                    pos_poly[k] = ring.add(pos_poly[k], v);
                }
                for k in 0..11 {
                    let add_v = if k < 10 {
                        ring.add(p1_r[k], two_du[k])
                    } else {
                        p1_r[k]
                    };
                    pos_poly[k] = ring.add(pos_poly[k], add_v);
                }
            }
        }

        // Horizontal reduction: reduce deg(pos_poly) down to < 2g = 10 using
        // d(x^m y) = (2m x^{m-1} f(x) + x^m f'(x)) dx/(2y) with leading term (2m + 11) x^{m + 10}.
        zp_poly_trim(&mut pos_poly);
        if pos_poly.len() > 2 * GENUS {
            for deg_top in (2 * GENUS..pos_poly.len()).rev() {
                let top = pos_poly[deg_top];
                if top.is_zero() {
                    continue;
                }
                let m = (deg_top - 2 * GENUS) as u64;
                let mut lead_c = 2 * m + 11;
                let mut v_p = 0u32;
                while lead_c.is_multiple_of(p) {
                    lead_c /= p;
                    v_p += 1;
                }
                let inv_u = ring.inv_unit(ring.from_u64(lead_c));
                let mut factor = ring.mul(top, inv_u);
                for _ in 0..v_p {
                    if let Some(q_f) = ring.exact_div_p(factor) {
                        factor = q_f;
                    } else {
                        p_shift += 1;
                        for c in pos_poly.iter_mut().take(deg_top) {
                            *c = ring.mul(*c, p_enc);
                        }
                    }
                }
                pos_poly[deg_top] = U192::ZERO;
                // Subtract factor * (2m x^{m-1} f(x) + x^m f'(x)) for degrees m-1 .. deg_top-1.
                let two_m = ring.from_u64(2 * m);
                // x^m f'(x): terms k = 0..=9 (deg m + k).
                for (k, &df_k) in df_zp.iter().enumerate().take(10) {
                    let idx = m as usize + k;
                    if !df_k.is_zero() {
                        let sub = ring.mul(factor, df_k);
                        pos_poly[idx] = ring.sub(pos_poly[idx], sub);
                    }
                }
                // 2m x^{m-1} f(x): terms k = 0..=10 (deg m - 1 + k) when m >= 1.
                if m >= 1 {
                    let factor_2m = ring.mul(factor, two_m);
                    for (k, &f_k) in f_zp.iter().enumerate().take(11) {
                        let idx = (m as usize - 1) + k;
                        if !f_k.is_zero() {
                            let sub = ring.mul(factor_2m, f_k);
                            pos_poly[idx] = ring.sub(pos_poly[idx], sub);
                        }
                    }
                }
            }
        }

        // Unscale by p^{p_shift} — integral Frobenius cohomology guarantees exact divisibility!
        for row in 0..(2 * GENUS) {
            let mut val = if row < pos_poly.len() {
                pos_poly[row]
            } else {
                U192::ZERO
            };
            for _ in 0..p_shift {
                val = ring.exact_div_p(val).ok_or_else(|| {
                    format!(
                        "Kedlaya non-integral cohomology entry at col {i}, row {row}, p_shift={p_shift}"
                    )
                })?;
            }
            frob_mat[row][i] = val;
        }
    }

    // Reduce Frobenius matrix entries modulo p^N (fits in u128 since p^5 <= 10^15).
    let mod_n: u128 = (p as u128).pow(n_prec);
    let mut m_mod = [[0u128; 2 * GENUS]; 2 * GENUS];
    for r in 0..(2 * GENUS) {
        for c in 0..(2 * GENUS) {
            let raw = ring.decode(frob_mat[r][c]);
            let big = raw.to_biguint();
            let (_, rem) = big.div_rem(&BigUint::from_u128(mod_n));
            m_mod[r][c] = rem.to_u128().unwrap_or(0);
        }
    }

    // Compute L(T) = det(I - T * M) mod p^N via Newton's identities on Tr(M^k) for k = 1..=5!
    // (Note: k = 1..=5 are units mod p for all p >= 7, avoiding any matrix pivoting over Z/p^N Z!)
    let mut m_pow = [[0u128; 2 * GENUS]; 2 * GENUS];
    for (idx, row) in m_pow.iter_mut().enumerate() {
        row[idx] = 1;
    }
    let mut traces = [0u128; GENUS + 1];
    for tr_slot in traces.iter_mut().skip(1) {
        let mut next = [[0u128; 2 * GENUS]; 2 * GENUS];
        for r in 0..(2 * GENUS) {
            for c in 0..(2 * GENUS) {
                let mut acc = 0u128;
                for k in 0..(2 * GENUS) {
                    acc = (acc + crate::field::mod_r_mul(mod_n, m_pow[r][k], m_mod[k][c])) % mod_n;
                }
                next[r][c] = acc;
            }
        }
        m_pow = next;
        let mut tr = 0u128;
        for (idx, row) in m_pow.iter().enumerate() {
            tr = (tr + row[idx]) % mod_n;
        }
        *tr_slot = tr;
    }

    // Newton identities for det(I - T M) = 1 + a_1 T + a_2 T^2 + ... + a_5 T^5:
    // k * a_k + sum_{j=1}^k a_{k-j} * Tr(M^j) == 0 (mod p^N).
    let mut a_mod = [0u128; GENUS + 1];
    a_mod[0] = 1;
    for k in 1..=GENUS {
        let mut sum = 0u128;
        for j in 1..=k {
            sum = (sum + crate::field::mod_r_mul(mod_n, a_mod[k - j], traces[j])) % mod_n;
        }
        let neg_sum = if sum == 0 { 0 } else { mod_n - sum };
        let inv_k = crate::field::mod_r_inv(mod_n, k as u128)
            .ok_or_else(|| format!("k = {k} not invertible mod p^N"))?;
        a_mod[k] = crate::field::mod_r_mul(mod_n, neg_sum, inv_k);
    }

    // Centered lift of a_1..a_5 into (-p^N / 2, p^N / 2].
    let half_mod = mod_n / 2;
    let mut l_coeffs = [0i128; 2 * GENUS + 1];
    l_coeffs[0] = 1;
    for k in 1..=GENUS {
        let v = a_mod[k];
        l_coeffs[k] = if v > half_mod {
            -((mod_n - v) as i128)
        } else {
            v as i128
        };
    }
    // Functional equation: a_{10 - k} = p^{5 - k} * a_k for k = 0..4.
    let p_i128 = p as i128;
    let mut p_pow = p_i128;
    for k in (0..GENUS).rev() {
        l_coeffs[2 * GENUS - k] = l_coeffs[k] * p_pow;
        p_pow *= p_i128;
    }

    // Evaluate L(1) = #J(C_5)(F_p).
    let mut order_i128 = 0i128;
    for &c in &l_coeffs {
        order_i128 += c;
    }
    if order_i128 <= 0 {
        return Err(format!("Invalid non-positive Kedlaya order {order_i128}"));
    }
    let jacobian_order = order_i128 as u128;

    // Cross-check 1: exact N_1 = #C_5(F_p) must satisfy a_1 == N_1 - (p + 1).
    let n1_points = curve.count_points_fp();
    let expected_a1 = n1_points as i128 - (p as i128 + 1);
    if l_coeffs[1] != expected_a1 {
        return Err(format!(
            "Kedlaya a_1 mismatch at p={p}: got {}, expected N_1 - (p+1) = {expected_a1}",
            l_coeffs[1]
        ));
    }

    // Cross-check 2: (-a_1) mod p == trace(M_HW).
    let neg_a1_mod_p = ((-l_coeffs[1]).rem_euclid(p as i128)) as u64;
    let hw_trace_matches = neg_a1_mod_p == cert_pre.hasse_witt_trace;

    // Cross-check 3: annihilate 16 independent random divisors on Jac(C_5)(F_p).
    let annihilates = curve.certify_order_on_random_divisors(jacobian_order, 16, 0x5EED_CAFE);
    if !annihilates {
        return Err(format!(
            "Kedlaya order {jacobian_order} failed random-divisor annihilation at p={p}"
        ));
    }

    let largest_prime_r = largest_prime_factor_u128(jacobian_order);
    let cert =
        assert_ordinary_nonspecial_curve(curve, Some(jacobian_order), Some(largest_prime_r))?;

    Ok(KedlayaResult {
        p,
        l_coeffs,
        jacobian_order,
        largest_prime_r,
        n1_points,
        hw_trace_matches,
        annihilates_random_divisors: annihilates,
        cert,
    })
}

/// Deterministically find a strictly ordinary non-special genus-5 curve over `F_p` whose exact
/// Kedlaya Jacobian order has a large prime subgroup `r >= max(min_r, order / max_cofactor)`
/// passing all non-special, non-anomalous, and high-embedding-degree gates.
pub fn find_certified_ordinary_curve(
    p: u64,
    min_r: u128,
    max_cofactor: u128,
    seed: u64,
) -> Result<(HyperCurve5, KedlayaResult), String> {
    for attempt in 0..64u64 {
        let curve_seed = seed.wrapping_add(attempt.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let Ok((curve, _)) = crate::curve::sample_ordinary_nonspecial_curve(p, curve_seed) else {
            continue;
        };
        if let Ok(res) = kedlaya_jacobian_order_g5(&curve) {
            let r = res.largest_prime_r;
            if is_prime_u128(r)
                && r >= min_r
                && res.jacobian_order / r <= max_cofactor
                && res.hw_trace_matches
            {
                return Ok((curve, res));
            }
        }
    }
    Err(format!(
        "Failed to find certified ordinary non-special curve at p={p} with r>={min_r}"
    ))
}

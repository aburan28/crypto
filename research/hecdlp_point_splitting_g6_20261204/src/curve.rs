//! Genus-6 imaginary hyperelliptic curve `C_6 : y^2 = f_{13}(x)` and Mumford-Cantor Jacobian arithmetic.

use crate::field::{fp_inv, fp_mul, fp_pow, fp_sqrt, fp_sub, OpCounter, Rng64};
use crate::poly::Poly;

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Div6 {
    pub u: Poly,
    pub v: Poly,
}

#[derive(Clone, Debug)]
pub struct HypCurve6 {
    pub f: Poly,
    pub p: u64,
    pub a_cyclic: Option<u64>,
}

impl HypCurve6 {
    pub const GENUS: usize = 6;

    pub fn new(f: Poly) -> Option<Self> {
        let p = f.p;
        if p <= 3 || p.is_multiple_of(2) || f.deg() != 13 || f.lead() != 1 {
            return None;
        }
        let mut ops = OpCounter::new();
        if f.gcd(&f.deriv(&mut ops), &mut ops).deg() > 0 {
            return None;
        }
        Some(Self {
            f,
            p,
            a_cyclic: None,
        })
    }

    /// Construct smooth cyclic genus-6 curve `y^2 = x^{13} + a` over `F_p` (`p != 2, 13`, `a != 0`).
    pub fn cyclic_x13_plus_a(p: u64, a: u64) -> Option<Self> {
        let a = a % p;
        if p <= 3 || p.is_multiple_of(2) || p.is_multiple_of(13) || a == 0 {
            return None;
        }
        let mut coeffs = vec![0u64; 14];
        coeffs[0] = a;
        coeffs[13] = 1;
        let f = Poly::from_vec(coeffs, p);
        let mut curve = Self::new(f)?;
        curve.a_cyclic = Some(a);
        Some(curve)
    }

    #[inline]
    pub fn zero(&self) -> Div6 {
        Div6 {
            u: Poly::one(self.p),
            v: Poly::zero(self.p),
        }
    }

    #[inline]
    pub fn is_zero(&self, d: &Div6) -> bool {
        d.u.deg() == 0 && d.u.lead() == 1 && d.v.is_zero()
    }

    pub fn neg(&self, d: &Div6, ops: &mut OpCounter) -> Div6 {
        Div6 {
            u: d.u.clone(),
            v: d.v.neg(ops),
        }
    }

    /// Check reduced Mumford invariants: `u` monic, `deg u <= 6`, `deg v < deg u`, and `u | (f - v^2)`.
    pub fn is_valid_divisor(&self, d: &Div6, ops: &mut OpCounter) -> bool {
        if d.u.p != self.p || d.v.p != self.p {
            return false;
        }
        let du = d.u.deg();
        if !(0..=6).contains(&du) || d.u.lead() != 1 {
            return false;
        }
        if du == 0 {
            return d.v.is_zero();
        }
        if d.v.deg() >= du {
            return false;
        }
        let num = self.f.sub(&d.v.sqr(ops), ops);
        num.rem(&d.u, ops).is_zero()
    }

    /// Cantor addition on `Jac(C_6)(F_p)` with op counting.
    pub fn add(&self, d1: &Div6, d2: &Div6, ops: &mut OpCounter) -> Div6 {
        if self.is_zero(d1) {
            return d2.clone();
        }
        if self.is_zero(d2) {
            return d1.clone();
        }
        if d1 == d2 {
            return self.double(d1, ops);
        }
        ops.group_ops += 1;
        let (e1, s1, s2) = d1.u.xgcd(&d2.u, ops);
        let v_sum = d1.v.add(&d2.v, ops);
        let (e, c1, c2) = e1.xgcd(&v_sum, ops);
        let s1 = c1.mul(&s1, ops);
        let s2 = c1.mul(&s2, ops);
        let s3 = c2;
        let (u1_e, _) = d1.u.div_rem(&e, ops);
        let (u2_e, _) = d2.u.div_rem(&e, ops);
        let u_new = u1_e.mul(&u2_e, ops);
        let t1 = s1.mul(&d1.u, ops).mul(&d2.v, ops);
        let t2 = s2.mul(&d2.u, ops).mul(&d1.v, ops);
        let t3 = s3.mul(&d1.v.mul(&d2.v, ops).add(&self.f, ops), ops);
        let (v_div, rem) = t1.add(&t2, ops).add(&t3, ops).div_rem(&e, ops);
        debug_assert!(rem.is_zero());
        let mut u = u_new.monic(ops);
        let mut v = v_div.rem(&u, ops);
        while (u.deg() as usize) > Self::GENUS {
            let num = self.f.sub(&v.sqr(ops), ops);
            let (u_next, r_chk) = num.div_rem(&u, ops);
            debug_assert!(r_chk.is_zero());
            u = u_next.monic(ops);
            v = v.neg(ops).rem(&u, ops);
        }
        Div6 { u, v }
    }

    /// Cantor doubling on `Jac(C_6)(F_p)` saving one degree-6 `xgcd`.
    pub fn double(&self, d: &Div6, ops: &mut OpCounter) -> Div6 {
        if self.is_zero(d) {
            return d.clone();
        }
        ops.group_ops += 1;
        let two_v = d.v.add(&d.v, ops);
        let (e, c1, c2) = d.u.xgcd(&two_v, ops);
        let (u_e, _) = d.u.div_rem(&e, ops);
        let u_new = u_e.sqr(ops);
        let v2 = d.v.sqr(ops);
        let t12 = c1.mul(&d.u, ops).mul(&d.v, ops);
        let t3 = c2.mul(&v2.add(&self.f, ops), ops);
        let (v_div, rem) = t12.add(&t3, ops).div_rem(&e, ops);
        debug_assert!(rem.is_zero());
        let mut u = u_new.monic(ops);
        let mut v = v_div.rem(&u, ops);
        while (u.deg() as usize) > Self::GENUS {
            let num = self.f.sub(&v.sqr(ops), ops);
            let (u_next, r_chk) = num.div_rem(&u, ops);
            debug_assert!(r_chk.is_zero());
            u = u_next.monic(ops);
            v = v.neg(ops).rem(&u, ops);
        }
        Div6 { u, v }
    }

    /// Binary double-and-add scalar multiplication `[k] D` for `u128` scalars.
    pub fn scalar_mul(&self, mut k: u128, d: &Div6, ops: &mut OpCounter) -> Div6 {
        let mut acc = self.zero();
        let mut base = d.clone();
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(&acc, &base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(&base, ops);
            }
        }
        acc
    }

    pub fn point_divisor(&self, x: u64, y: u64, ops: &mut OpCounter) -> Div6 {
        let neg_x = fp_sub(0, x % self.p, self.p, ops);
        Div6 {
            u: Poly::from_vec(vec![neg_x, 1], self.p),
            v: Poly::constant(y % self.p, self.p),
        }
    }

    pub fn quad_divisor(&self, q0: u64, q1: u64, v0: u64, v1: u64) -> Div6 {
        Div6 {
            u: Poly::from_vec(vec![q0 % self.p, q1 % self.p, 1], self.p),
            v: Poly::from_vec(vec![v0 % self.p, v1 % self.p], self.p),
        }
    }

    pub fn random_deg1(&self, rng: &mut Rng64, ops: &mut OpCounter) -> Div6 {
        loop {
            let x = rng.range_u64(self.p);
            let fx = self.f.eval(x, ops);
            if let Some(y) = fp_sqrt(fx, self.p, ops) {
                let y_signed = if y != 0 && (rng.next_u64() & 1 == 1) {
                    self.p - y
                } else {
                    y
                };
                return self.point_divisor(x, y_signed, ops);
            }
        }
    }

    pub fn random_divisor(&self, rng: &mut Rng64, ops: &mut OpCounter) -> Div6 {
        let mut acc = self.zero();
        // Add 10 (> g = 6) random degree-1 points so Cantor reduction mixes into generic S_6 splitting types.
        for _ in 0..(Self::GENUS + 4) {
            let pt = self.random_deg1(rng, ops);
            acc = self.add(&acc, &pt, ops);
        }
        acc
    }

    /// Enumerate canonical affine non-Weierstrass `F_p`-points `(x, y_canon)` with `1 <= y_canon <= (p-1)/2`.
    pub fn enumerate_factor_base(&self, ops: &mut OpCounter) -> Vec<(u64, u64)> {
        let mut fb = Vec::new();
        for x in 0..self.p {
            let fx = self.f.eval(x, ops);
            if fx == 0 {
                continue; // 2-torsion Weierstrass point has log 0 mod odd prime r
            }
            if let Some(y_can) = fp_sqrt(fx, self.p, ops) {
                if y_can != 0 {
                    fb.push((x, y_can));
                }
            }
        }
        fb
    }

    /// Find a primitive 13th root of unity `zeta` in `F_p^*` when `p == 1 mod 26`.
    pub fn primitive_zeta13(&self, ops: &mut OpCounter) -> Option<u64> {
        if !(self.p - 1).is_multiple_of(13) {
            return None;
        }
        let exp = (self.p - 1) / 13;
        for g in 2..self.p {
            let z = fp_pow(g, exp, self.p, ops);
            if z != 1 {
                return Some(z);
            }
        }
        None
    }

    /// Apply `(x, y) -> (zeta * x, y)` to a Mumford divisor on `y^2 = x^{13} + a`.
    pub fn apply_zeta13(&self, zeta: u64, d: &Div6, ops: &mut OpCounter) -> Div6 {
        if self.is_zero(d) {
            return d.clone();
        }
        let m = d.u.deg() as usize;
        let p = self.p;
        let zeta_inv = fp_inv(zeta, p, ops);
        // u'(x) = sum_{j=0}^m u_j * zeta^{m - j} * x^j
        let mut z_pows = vec![1u64; m + 1];
        for i in 1..=m {
            z_pows[i] = fp_mul(z_pows[i - 1], zeta, p, ops);
        }
        let mut u_c = vec![0u64; m + 1];
        for (j, slot) in u_c.iter_mut().enumerate() {
            *slot = fp_mul(d.u.coeff(j), z_pows[m - j], p, ops);
        }
        // v'(x) = sum_{j=0}^{m-1} v_j * zeta^{-j} * x^j
        let mut zi_pows = vec![1u64; m];
        for i in 1..m {
            zi_pows[i] = fp_mul(zi_pows[i - 1], zeta_inv, p, ops);
        }
        let mut v_c = vec![0u64; m];
        for (j, slot) in v_c.iter_mut().enumerate() {
            *slot = fp_mul(d.v.coeff(j), zi_pows[j], p, ops);
        }
        Div6 {
            u: Poly::from_vec(u_c, p),
            v: Poly::from_vec(v_c, p),
        }
    }

    /// Precompute all 13 powers `zeta^0 .. zeta^{12}` and `zeta^{-0} .. zeta^{-12}` so
    /// automorphism canonicalization inside `Baseline-Rho` requires zero `finv` per step.
    pub fn zeta13_tables(&self, zeta: u64, ops: &mut OpCounter) -> ([u64; 13], [u64; 13]) {
        let p = self.p;
        let z_inv = fp_inv(zeta, p, ops);
        let mut zp = [1u64; 13];
        let mut zip = [1u64; 13];
        for i in 1..13 {
            zp[i] = fp_mul(zp[i - 1], zeta, p, ops);
            zip[i] = fp_mul(zip[i - 1], z_inv, p, ops);
        }
        (zp, zip)
    }

    /// Fast table-driven `(x, y) -> (zeta^k * x, y)` using precomputed powers.
    pub fn apply_zeta13_power(
        &self,
        k: usize,
        zp: &[u64; 13],
        zip: &[u64; 13],
        d: &Div6,
        ops: &mut OpCounter,
    ) -> Div6 {
        let k = k % 13;
        if k == 0 || self.is_zero(d) {
            return d.clone();
        }
        let m = d.u.deg() as usize;
        let p = self.p;
        let mut u_c = vec![0u64; m + 1];
        for (j, slot) in u_c.iter_mut().enumerate() {
            let idx = (k * (m - j)) % 13;
            *slot = fp_mul(d.u.coeff(j), zp[idx], p, ops);
        }
        let mut v_c = vec![0u64; m];
        for (j, slot) in v_c.iter_mut().enumerate() {
            let idx = (k * j) % 13;
            *slot = fp_mul(d.v.coeff(j), zip[idx], p, ops);
        }
        Div6 {
            u: Poly::from_vec(u_c, p),
            v: Poly::from_vec(v_c, p),
        }
    }
}

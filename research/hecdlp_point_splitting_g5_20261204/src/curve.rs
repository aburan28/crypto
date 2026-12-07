//! Genus-5 (`g = 5`) imaginary hyperelliptic curve `C_5 : y^2 = f_{11}(x)` over `F_p` and
//! exact operation-counted Mumford / Cantor Jacobian arithmetic (`Jac(C_5)`), including
//! single-step degree-6 Cantor reduction (Lead G5-L3) and `zeta_11` automorphism action.

use crate::field::{
    fp_add, fp_mul, fp_neg, is_prime_u64, pow_mod_u64_uncounted, sqrt_mod_uncounted, OpCounter,
    SplitMix64,
};
use crate::poly::Poly;

pub const GENUS: usize = 5;

/// Reduced Mumford divisor `[u(x), v(x)]` on `Jac(C_5)(F_p)`:
/// - `u(x) = x^{deg} + u[deg-1] x^{deg-1} + ... + u[0]` monic of degree `deg <= 5`
/// - `v(x) = v[deg-1] x^{deg-1} + ... + v[0]` of degree `< deg`
/// - Unused slots `deg..5` are strictly zeroed so structural equality `==` and `Hash` are canonical.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub struct Div5 {
    pub deg: u8,
    pub u: [u64; GENUS],
    pub v: [u64; GENUS],
}

impl Div5 {
    pub const IDENTITY: Div5 = Div5 {
        deg: 0,
        u: [0; GENUS],
        v: [0; GENUS],
    };

    #[inline]
    pub const fn is_identity(&self) -> bool {
        self.deg == 0
    }

    pub fn from_polys(u: &Poly, v: &Poly) -> Self {
        let d = u.deg();
        debug_assert!(d <= GENUS && (d == 0 || u.lead() == 1));
        debug_assert!(v.is_zero() || v.deg() < d);
        if d == 0 {
            return Self::IDENTITY;
        }
        let mut out = Self {
            deg: d as u8,
            u: [0; GENUS],
            v: [0; GENUS],
        };
        out.u[..d].copy_from_slice(&u.c[..d]);
        let vn = v.n.min(d);
        out.v[..vn].copy_from_slice(&v.c[..vn]);
        out
    }

    pub fn to_polys(&self) -> (Poly, Poly) {
        let d = self.deg as usize;
        if d == 0 {
            return (
                Poly {
                    c: {
                        let mut c = [0u64; crate::poly::POLY_CAP];
                        c[0] = 1;
                        c
                    },
                    n: 1,
                },
                Poly::ZERO,
            );
        }
        let mut u = Poly::ZERO;
        u.c[..d].copy_from_slice(&self.u[..d]);
        u.c[d] = 1;
        u.n = d + 1;

        let mut v = Poly::ZERO;
        v.c[..d].copy_from_slice(&self.v[..d]);
        v.n = d;
        v.trim();
        (u, v)
    }
}

/// Genus-5 imaginary hyperelliptic curve `y^2 = f_{11}(x)` (`f_{11}` monic squarefree of degree 11).
#[derive(Clone, Debug)]
pub struct HyperCurve5 {
    pub p: u64,
    pub f: Poly,
    /// Present when `f(x) = x^{11} + a` and `p == 1 (mod 22)`: primitive 11-th root of unity `omega`
    /// and its inverse `omega^{-1}` in `F_p^*`.
    pub zeta11: Option<(u64, u64)>,
}

impl HyperCurve5 {
    pub fn new(p: u64, coeffs: &[u64]) -> Result<Self, String> {
        if !(5..(1 << 31)).contains(&p) || !is_prime_u64(p) {
            return Err(format!("p = {p} must be an odd prime in [5, 2^31)"));
        }
        if coeffs.len() != 2 * GENUS + 2 || coeffs[2 * GENUS + 1] != 1 {
            return Err("f_{11}(x) must be monic of exact degree 11 (12 coefficients)".into());
        }
        if coeffs.iter().any(|&c| c >= p) {
            return Err("f_{11}(x) has unreduced coefficients >= p".into());
        }
        let f = Poly::from_slice(coeffs, p);
        let mut check_ops = OpCounter::default();
        let df = f.deriv(p, &mut check_ops);
        if df.is_zero() || f.gcd_monic(&df, p, &mut check_ops).deg() != 0 {
            return Err("f_{11}(x) is singular (not squarefree)".into());
        }
        let is_cm_11 = coeffs[1..11].iter().all(|&c| c == 0) && coeffs[0] != 0;
        let zeta11 = if is_cm_11 && (p - 1).is_multiple_of(22) {
            find_zeta11(p)
        } else {
            None
        };
        Ok(Self { p, f, zeta11 })
    }

    /// Construct the CM / Jacobi-sum curve `y^2 = x^{11} + a` over `F_p`.
    pub fn new_x11_plus_a(p: u64, a: u64) -> Result<Self, String> {
        let a = a % p;
        if a == 0 || p == 11 {
            return Err("x^{11} + a requires p != 11 and a != 0 mod p".into());
        }
        let mut coeffs = [0u64; 12];
        coeffs[0] = a;
        coeffs[11] = 1;
        Self::new(p, &coeffs)
    }

    pub fn is_valid_divisor(&self, d: &Div5) -> bool {
        let deg = d.deg as usize;
        if deg > GENUS {
            return false;
        }
        if d.u.iter().chain(d.v.iter()).any(|&c| c >= self.p) {
            return false;
        }
        if d.u[deg..].iter().chain(d.v[deg..].iter()).any(|&c| c != 0) {
            return false;
        }
        if deg == 0 {
            return true;
        }
        let (u, v) = d.to_polys();
        let mut ops = OpCounter::default();
        let v2 = v.sqr(self.p, &mut ops);
        let diff = self.f.sub(&v2, self.p, &mut ops);
        diff.rem(&u, self.p, &mut ops).is_zero()
    }

    pub fn affine_point(&self, x: u64, y: u64) -> Option<Div5> {
        let p = self.p;
        if x >= p || y >= p {
            return None;
        }
        let mut ops = OpCounter::default();
        if (y * y) % p != self.f.eval(x, p, &mut ops) {
            return None;
        }
        let mut d = Div5::IDENTITY;
        d.deg = 1;
        d.u[0] = if x == 0 { 0 } else { p - x };
        d.v[0] = y;
        Some(d)
    }

    #[inline]
    pub fn neg(&self, d: &Div5, ops: &mut OpCounter) -> Div5 {
        let mut out = *d;
        for i in 0..(d.deg as usize) {
            out.v[i] = fp_neg(self.p, d.v[i], ops);
        }
        out
    }

    #[inline]
    pub fn neg_uncounted(&self, d: &Div5) -> Div5 {
        let mut ops = OpCounter::default();
        self.neg(d, &mut ops)
    }

    /// Cantor addition of two reduced divisors on `Jac(C_5)(F_p)` with full field-operation counting.
    pub fn add(&self, a: &Div5, b: &Div5, ops: &mut OpCounter) -> Div5 {
        if a.is_identity() {
            return *b;
        }
        if b.is_identity() {
            return *a;
        }
        if a == b {
            return self.double(a, ops);
        }
        let p = self.p;
        let (u1, v1) = a.to_polys();
        let (u2, v2) = b.to_polys();
        let (d1, e1, e2) = u1.xgcd(&u2, p, ops);
        let (u, v) = if d1.deg() == 0 {
            // Generic coprime composition: u = u1*u2, v = (v1 + e1*u1*(v2 - v1)) mod u
            let u = u1.mul(&u2, p, ops);
            let dv = v2.sub(&v1, p, ops);
            let e1_dv = e1.mul(&dv, p, ops).rem(&u2, p, ops);
            let v = v1.add(&u1.mul(&e1_dv, p, ops), p, ops);
            (u, v)
        } else {
            let v_sum = v1.add(&v2, p, ops);
            let (d, c1, c2) = d1.xgcd(&v_sum, p, ops);
            let s1 = c1.mul(&e1, p, ops);
            let s2 = c1.mul(&e2, p, ops);
            let u1_d = u1.div_exact_monic(&d, p, ops);
            let u2_d = u2.div_exact_monic(&d, p, ops);
            let u = u1_d.mul(&u2_d, p, ops);
            let t1 = s1.mul(&u1, p, ops).mul(&v2, p, ops);
            let t2 = s2.mul(&u2, p, ops).mul(&v1, p, ops);
            let t3 = c2.mul(&v1.mul(&v2, p, ops).add(&self.f, p, ops), p, ops);
            let num = t1.add(&t2, p, ops).add(&t3, p, ops);
            let v_div = num.div_exact_monic(&d, p, ops);
            let v = v_div.rem(&u, p, ops);
            (u, v)
        };
        self.reduce_polys(u, v, ops)
    }

    /// Cantor doubling `[2]a` using `u1 == u2` (`d1 = u1`, saving the first degree-5 `xgcd`).
    pub fn double(&self, a: &Div5, ops: &mut OpCounter) -> Div5 {
        if a.is_identity() {
            return Div5::IDENTITY;
        }
        let p = self.p;
        let (u1, v1) = a.to_polys();
        let two_v1 = v1.add(&v1, p, ops);
        if two_v1.is_zero() {
            return Div5::IDENTITY;
        }
        let (d, h1, h3) = u1.xgcd(&two_v1, p, ops);
        let (u, v) = if d.deg() == 0 {
            // Generic coprime doubling: h3 == (2*v1)^{-1} mod u1
            let u = u1.sqr(p, ops);
            let f_minus_v2 = self.f.sub(&v1.sqr(p, ops), p, ops);
            let q = f_minus_v2.div_exact_monic(&u1, p, ops);
            let k = h3.mul(&q, p, ops).rem(&u1, p, ops);
            let v = v1.add(&u1.mul(&k, p, ops), p, ops);
            (u, v)
        } else {
            let u1_d = u1.div_exact_monic(&d, p, ops);
            let u = u1_d.sqr(p, ops);
            let t1 = h1.mul(&u1, p, ops).mul(&v1, p, ops);
            let t3 = h3.mul(&v1.sqr(p, ops).add(&self.f, p, ops), p, ops);
            let num = t1.add(&t3, p, ops);
            let v_div = num.div_exact_monic(&d, p, ops);
            let v = v_div.rem(&u, p, ops);
            (u, v)
        };
        self.reduce_polys(u, v, ops)
    }

    fn reduce_polys(&self, mut u: Poly, mut v: Poly, ops: &mut OpCounter) -> Div5 {
        let p = self.p;
        while u.deg() > GENUS {
            let v2 = v.sqr(p, ops);
            let diff = self.f.sub(&v2, p, ops);
            let q = diff.div_exact_monic(&u, p, ops);
            let u_next = q.monic(p, ops);
            v = v.neg(p, ops).rem(&u_next, p, ops);
            u = u_next;
        }
        let u = u.monic(p, ops);
        Div5::from_polys(&u, &v)
    }

    /// Lead G5-L3: Exact single-step Cantor reduction for a monic degree-6 divisor `[U_6, V_6]`
    /// (`deg U_6 == 6`, `deg V_6 <= 5`, `V_6^2 == f_{11} mod U_6`):
    /// - Because `f_{11}` is monic of degree 11 and `deg(V_6^2) <= 10 < 11`,
    ///   `u'(x) = (f_{11}(x) - V_6(x)^2) / U_6(x)` is ALREADY MONIC of degree `<= 5` (`5` generically)
    ///   in ONE exact division with ZERO field inversions!
    /// - Because `deg V_6 <= 5`, `v'(x) = -V_6(x) mod u'(x)` is computed in 5 multiplications!
    pub fn single_step_reduce_deg6(&self, u6: &Poly, v6: &Poly, ops: &mut OpCounter) -> Div5 {
        debug_assert_eq!(u6.deg(), 6);
        debug_assert_eq!(u6.lead(), 1);
        debug_assert!(v6.is_zero() || v6.deg() <= 5);
        let p = self.p;
        let v6_sq = v6.sqr(p, ops);
        let num = self.f.sub(&v6_sq, p, ops);
        let u_prime = num.div_exact_monic(u6, p, ops);
        debug_assert!(u_prime.deg() <= GENUS && (u_prime.is_zero() || u_prime.lead() == 1));
        if u_prime.deg() == 0 {
            return Div5::IDENTITY;
        }
        // Fast reduction of -V_6 mod u_prime (when deg u_prime == 5, just subtract V_6[5]*u_prime!)
        let v_prime = if u_prime.deg() == 5 {
            let top = v6.c[5];
            let mut vp = Poly::ZERO;
            for j in 0..5 {
                let neg_vj = fp_neg(p, v6.c[j], ops);
                if top != 0 {
                    let corr = fp_mul(p, top, u_prime.c[j], ops);
                    vp.c[j] = fp_add(p, neg_vj, corr, ops);
                } else {
                    vp.c[j] = neg_vj;
                }
            }
            vp.n = 5;
            vp.trim();
            vp
        } else {
            let u_monic = u_prime.monic(p, ops);
            let vp = v6.neg(p, ops).rem(&u_monic, p, ops);
            return Div5::from_polys(&u_monic, &vp);
        };
        Div5::from_polys(&u_prime, &v_prime)
    }

    /// Counted binary scalar multiplication `[k]d` (`k: u128`).
    pub fn scalar_mul(&self, d: &Div5, mut k: u128, ops: &mut OpCounter) -> Div5 {
        let mut acc = Div5::IDENTITY;
        let mut base = *d;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(&acc, &base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(&base, ops);
            }
        }
        acc
    }

    pub fn scalar_mul_uncounted(&self, d: &Div5, k: u128) -> Div5 {
        let mut ops = OpCounter::default();
        self.scalar_mul(d, k, &mut ops)
    }

    /// Sample a random divisor by adding `g + 2 = 7` random affine points (forcing genuine Cantor
    /// degree reduction so all Frobenius splitting types in `S_5` occur with uniform Haar measure).
    pub fn random_divisor_uncounted(&self, rng: &mut SplitMix64) -> Div5 {
        let p = self.p;
        let mut acc = Div5::IDENTITY;
        let mut ops = OpCounter::default();
        let mut placed = 0usize;
        while placed < GENUS + 2 {
            let x = rng.gen_range_u64(p);
            let y2 = self.f.eval(x, p, &mut ops);
            let Some(y0) = sqrt_mod_uncounted(y2, p) else {
                continue;
            };
            let y = if y0 != 0 && rng.gen_bool() {
                p - y0
            } else {
                y0
            };
            if let Some(pt) = self.affine_point(x, y) {
                acc = self.add(&acc, &pt, &mut ops);
                placed += 1;
            }
        }
        acc
    }

    /// Apply the order-11 automorphism `(x, y) -> (omega * x, y)` on `y^2 = x^{11} + a`:
    /// `[u(x), v(x)] |-> [omega^deg * u(omega^{-1} x), v(omega^{-1} x)]`.
    pub fn apply_zeta11(&self, d: &Div5, ops: &mut OpCounter) -> Option<Div5> {
        let (omega, omega_inv) = self.zeta11?;
        if d.is_identity() {
            return Some(Div5::IDENTITY);
        }
        let p = self.p;
        let deg = d.deg as usize;
        // Compute powers omega^k and omega^{-k} for k = 0..=deg
        let mut pow_w = [1u64; GENUS + 1];
        let mut pow_wi = [1u64; GENUS + 1];
        for k in 1..=deg {
            pow_w[k] = fp_mul(p, pow_w[k - 1], omega, ops);
            pow_wi[k] = fp_mul(p, pow_wi[k - 1], omega_inv, ops);
        }
        let mut out = Div5::IDENTITY;
        out.deg = d.deg;
        for i in 0..deg {
            // coeff of x^i in omega^deg * u(omega^{-1} x) is u[i] * omega^{deg - i}
            out.u[i] = fp_mul(p, d.u[i], pow_w[deg - i], ops);
            // coeff of x^i in v(omega^{-1} x) is v[i] * omega^{-i}
            out.v[i] = if i == 0 {
                d.v[0]
            } else {
                fp_mul(p, d.v[i], pow_wi[i], ops)
            };
        }
        Some(out)
    }

    /// Enumerate all degree-1 factor-base points `(x, y_canon)` with `1 <= y_canon <= (p - 1)/2`.
    pub fn degree1_places(&self) -> Vec<(u64, u64)> {
        let p = self.p;
        let mut ops = OpCounter::default();
        let mut out = Vec::with_capacity((p / 2) as usize);
        for x in 0..p {
            let y2 = self.f.eval(x, p, &mut ops);
            if y2 == 0 {
                continue; // Weierstrass 2-torsion point: log == 0 mod odd prime r
            }
            if let Some(y) = sqrt_mod_uncounted(y2, p) {
                out.push((x, y));
            }
        }
        out
    }
}

fn find_zeta11(p: u64) -> Option<(u64, u64)> {
    let exp = (p - 1) / 11;
    for g in 2..p {
        let w = pow_mod_u64_uncounted(g, exp, p);
        if w != 1 && pow_mod_u64_uncounted(w, 11, p) == 1 {
            let w_inv = pow_mod_u64_uncounted(w, 10, p);
            return Some((w, w_inv));
        }
    }
    None
}

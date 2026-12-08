//! Genus-9 imaginary hyperelliptic curve `C_9 : y^2 = f_{19}(x)` over `F_p`
//! and exact op-counted Mumford/Cantor Jacobian arithmetic on `Jac(C_9)(F_p)`.

use crate::field::{Fp, OpCounter};
use crate::poly::Poly;
use crate::u256::{Rng64, U256};

pub const GENUS: usize = 9;
pub const DEG_F: usize = 2 * GENUS + 1; // 19

/// Reduced Mumford divisor `[u(x), v(x)]` on `Jac(C_9)(F_p)`:
/// `u` monic, `deg(v) < deg(u) <= 9`, and `u | (f - v^2)`.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Div9 {
    pub u: Poly,
    pub v: Poly,
}

#[derive(Clone, Debug)]
pub struct HypCurve9 {
    pub fp: Fp,
    pub f: Poly,
    pub zeta19: Option<u64>,
    pub a_const: Option<u64>,
}

impl HypCurve9 {
    /// Construct a smooth genus-9 imaginary hyperelliptic curve `y^2 = f_{19}(x)`.
    /// Programmatically asserts `deg(f) == 19`, `lead(f) == 1`, and `gcd(f, f') == 1` (`Delta(f) != 0`).
    pub fn new(p: u64, f: Poly) -> Self {
        let fp = Fp::new(p);
        assert_eq!(f.p, p);
        assert_eq!(
            f.deg(),
            DEG_F as isize,
            "HypCurve9 requires deg(f) == 19, got {}",
            f.deg()
        );
        assert_eq!(f.lead(), 1, "HypCurve9 requires monic f_19(x)");
        let mut init_ops = OpCounter::default();
        let df = f.deriv(&fp, &mut init_ops);
        let g = f.gcd(&df, &fp, &mut init_ops);
        assert_eq!(
            g.deg(),
            0,
            "HypCurve9 requires smooth squarefree f_19(x) (Delta != 0 mod p)"
        );

        let is_x19_plus_a = (1..DEG_F).all(|i| f.coeff(i) == 0) && f.coeff(0) != 0;
        let (zeta19, a_const) = if is_x19_plus_a && (p - 1).is_multiple_of(38) {
            let g_root = fp.primitive_root();
            let z = crate::field::pow_raw(g_root, (p - 1) / 19, p);
            debug_assert_ne!(z, 1);
            debug_assert_eq!(crate::field::pow_raw(z, 19, p), 1);
            (Some(z), Some(f.coeff(0)))
        } else {
            (
                None,
                if is_x19_plus_a {
                    Some(f.coeff(0))
                } else {
                    None
                },
            )
        };

        Self {
            fp,
            f,
            zeta19,
            a_const,
        }
    }

    /// Construct cyclic CM curve `y^2 = x^{19} + a` over `p = 1 mod 38`.
    pub fn new_jacobi_x19(p: u64, a: u64) -> Self {
        assert_eq!(
            (p - 1) % 38,
            0,
            "Jacobi-sum x^19 + a curve requires p == 1 mod 38"
        );
        assert_ne!(a % p, 0);
        let mut c = vec![0u64; DEG_F + 1];
        c[0] = a % p;
        c[DEG_F] = 1;
        Self::new(p, Poly::from_vec(c, p))
    }

    /// Deterministic smooth general monic degree-19 curve `y^2 = f_{19}(x)` from `(p, seed)`.
    pub fn deterministic_general(p: u64, seed: u64) -> Self {
        let fp = Fp::new(p);
        let mut rng = Rng64::new(seed ^ (p.wrapping_mul(0x9E37_79B9_7F4A_7C15)));
        loop {
            let mut c = vec![0u64; DEG_F + 1];
            for item in c.iter_mut().take(DEG_F) {
                *item = rng.next_bounded(p);
            }
            c[DEG_F] = 1;
            let f = Poly::from_vec(c, p);
            let mut ops = OpCounter::default();
            let df = f.deriv(&fp, &mut ops);
            if !df.is_zero() && f.gcd(&df, &fp, &mut ops).deg() == 0 {
                return Self::new(p, f);
            }
        }
    }

    #[inline]
    pub fn zero(&self) -> Div9 {
        Div9 {
            u: Poly::one(self.fp.p),
            v: Poly::zero(self.fp.p),
        }
    }

    #[inline]
    pub fn is_zero(&self, d: &Div9) -> bool {
        d.u.deg() == 0 && d.u.coeff(0) == 1 && d.v.is_zero()
    }

    /// Full Mumford divisor membership check on `Jac(C_9)(F_p)`.
    pub fn is_valid_divisor(&self, d: &Div9, ops: &mut OpCounter) -> bool {
        if d.u.p != self.fp.p || d.v.p != self.fp.p {
            return false;
        }
        let du = d.u.deg();
        if du < 0 || (du as usize) > GENUS || d.u.lead() != 1 {
            return false;
        }
        if d.v.deg() >= du && !(du == 0 && d.v.is_zero()) {
            return false;
        }
        let v2 = d.v.sqr(&self.fp, ops);
        let diff = self.f.sub(&v2, &self.fp, ops);
        diff.rem(&d.u, &self.fp, ops).is_zero()
    }

    #[inline]
    pub fn neg(&self, d: &Div9, ops: &mut OpCounter) -> Div9 {
        Div9 {
            u: d.u.clone(),
            v: d.v.neg(&self.fp, ops),
        }
    }

    /// Cantor composition + reduction on `Jac(C_9)(F_p)` with exact op counting.
    pub fn add(&self, d1: &Div9, d2: &Div9, ops: &mut OpCounter) -> Div9 {
        if self.is_zero(d1) {
            return d2.clone();
        }
        if self.is_zero(d2) {
            return d1.clone();
        }
        ops.jacobian_ops += 1;
        let fp = &self.fp;
        let (e1, s1_raw, s2_raw) = d1.u.xgcd(&d2.u, fp, ops);
        let disjoint = e1.deg() == 0;
        let v_sum = d1.v.add(&d2.v, fp, ops);
        let (e, s1, s2, s3) = if disjoint {
            (e1, s1_raw, s2_raw, Poly::zero(fp.p))
        } else {
            let (e_full, c1, c2) = e1.xgcd(&v_sum, fp, ops);
            (
                e_full,
                c1.mul(&s1_raw, fp, ops),
                c1.mul(&s2_raw, fp, ops),
                c2,
            )
        };

        let u1_e = if e.deg() == 0 {
            d1.u.clone()
        } else {
            d1.u.div_rem(&e, fp, ops).0
        };
        let u2_e = if e.deg() == 0 {
            d2.u.clone()
        } else {
            d2.u.div_rem(&e, fp, ops).0
        };
        let mut u = u1_e.mul(&u2_e, fp, ops).monic(fp, ops);

        let v_new = if disjoint {
            // Fast disjoint-support path (`gcd(u1, u2) == 1`, so `e == 1` and `s3 == 0`):
            // `v = v1 + u1 * (s1 * (v2 - v1) mod u2)`.
            let v_diff = d2.v.sub(&d1.v, fp, ops);
            let k = s1.mul(&v_diff, fp, ops).rem(&d2.u, fp, ops);
            d1.v.add(&d1.u.mul(&k, fp, ops), fp, ops)
        } else {
            let t1 = s1.mul(&d1.u, fp, ops).mul(&d2.v, fp, ops);
            let t2 = s2.mul(&d2.u, fp, ops).mul(&d1.v, fp, ops);
            let t3 = s3.mul(&d1.v.mul(&d2.v, fp, ops).add(&self.f, fp, ops), fp, ops);
            let sum_t = t1.add(&t2, fp, ops).add(&t3, fp, ops);
            sum_t.div_rem(&e, fp, ops).0
        };
        let mut v = v_new.rem(&u, fp, ops);

        while (u.deg() as usize) > GENUS {
            let v2 = v.sqr(fp, ops);
            let num = self.f.sub(&v2, fp, ops);
            let (u_next, rem) = num.div_rem(&u, fp, ops);
            debug_assert!(rem.is_zero(), "Cantor reduction remainder must be zero");
            u = u_next.monic(fp, ops);
            v = v.neg(fp, ops).rem(&u, fp, ops);
        }
        Div9 { u, v }
    }

    pub fn double(&self, d: &Div9, ops: &mut OpCounter) -> Div9 {
        if self.is_zero(d) {
            return d.clone();
        }
        ops.jacobian_ops += 1;
        let fp = &self.fp;
        let two_v = d.v.add(&d.v, fp, ops);
        let (e, s1, s3) = d.u.xgcd(&two_v, fp, ops);
        if e.deg() == 0 {
            let u_sq = d.u.sqr(fp, ops);
            let num = self.f.sub(&d.v.sqr(fp, ops), fp, ops);
            let q = num.div_rem(&d.u, fp, ops).0;
            let k = s3.mul(&q, fp, ops).rem(&d.u, fp, ops);
            let mut u = u_sq;
            let mut v = d.v.add(&d.u.mul(&k, fp, ops), fp, ops).rem(&u, fp, ops);
            while (u.deg() as usize) > GENUS {
                let v2 = v.sqr(fp, ops);
                let u_next = self.f.sub(&v2, fp, ops).div_rem(&u, fp, ops).0;
                u = u_next.monic(fp, ops);
                v = v.neg(fp, ops).rem(&u, fp, ops);
            }
            let _ = s1;
            Div9 { u, v }
        } else {
            // Fallback when gcd(u, 2v) != 1 (rare Weierstrass overlap).
            ops.jacobian_ops -= 1;
            self.add(d, d, ops)
        }
    }

    pub fn scalar_mul(&self, k: &U256, d: &Div9, ops: &mut OpCounter) -> Div9 {
        if k.is_zero() || self.is_zero(d) {
            return self.zero();
        }
        let mut acc = self.zero();
        for bit_idx in (0..k.bits()).rev() {
            if !self.is_zero(&acc) {
                acc = self.double(&acc, ops);
            }
            if k.bit(bit_idx) {
                acc = self.add(&acc, d, ops);
            }
        }
        acc
    }

    /// Construct degree-1 divisor `[x - x0, y0]`.
    pub fn deg1_divisor(&self, x0: u64, y0: u64, ops: &mut OpCounter) -> Div9 {
        Div9 {
            u: Poly::from_vec(vec![self.fp.neg(x0 % self.fp.p, ops), 1], self.fp.p),
            v: Poly::constant(y0 % self.fp.p, self.fp.p),
        }
    }

    /// Enumerate canonical degree-1 factor base `{(x, y) : x in F_p, y^2 = f(x), 0 <= y <= (p-1)/2}`.
    /// Note: non-Weierstrass points (`y != 0`) generate non-2-torsion elements; Weierstrass points
    /// (`y == 0`) have order 2 (`0 mod r` for odd prime `r`) and are excluded from odd-order columns.
    pub fn factor_base_deg1(&self, ops: &mut OpCounter) -> Vec<(u64, u64)> {
        let mut fb = Vec::new();
        for x in 0..self.fp.p {
            let fx = self.f.eval(x, &self.fp, ops);
            if fx == 0 {
                continue;
            }
            if let Some(y) = self.fp.sqrt(fx, ops) {
                let y_canon = y.min(self.fp.p - y);
                fb.push((x, y_canon));
            }
        }
        fb
    }

    /// Sample a deterministic random reduced divisor on `Jac(C_9)(F_p)` by adding 10 random places.
    pub fn random_divisor(&self, rng: &mut Rng64, ops: &mut OpCounter) -> Div9 {
        let mut acc = self.zero();
        let mut added = 0usize;
        while added < GENUS + 2 {
            let x = rng.next_bounded(self.fp.p);
            let fx = self.f.eval(x, &self.fp, ops);
            if let Some(mut y) = self.fp.sqrt(fx, ops) {
                if (rng.next_u64() & 1) == 1 && y != 0 {
                    y = self.fp.neg(y, ops);
                }
                let pt = self.deg1_divisor(x, y, ops);
                acc = self.add(&acc, &pt, ops);
                added += 1;
            } else {
                // Use an irreducible quadratic place `(x - x0)^2 - nr` if no degree-1 hit, ensuring progress even at tiny p.
                let b1 = rng.next_bounded(self.fp.p);
                let b0 = rng.next_bounded(self.fp.p);
                let disc = self.fp.sub(
                    self.fp.sqr(b1, ops),
                    self.fp.mul(4 % self.fp.p, b0, ops),
                    ops,
                );
                if self.fp.legendre(disc, ops) == -1 {
                    let q2 = Poly::from_vec(vec![b0, b1, 1], self.fp.p);
                    if let Some(vq) = self.sqrt_mod_quad(&q2, ops) {
                        acc = self.add(&acc, &Div9 { u: q2, v: vq }, ops);
                        added += 2;
                    }
                }
            }
        }
        acc
    }

    /// Square root of `f(x) mod q2(x)` in `F_{p^2} = F_p[x]/(q2(x))` when `q2` is irreducible quadratic.
    pub fn sqrt_mod_quad(&self, q2: &Poly, ops: &mut OpCounter) -> Option<Poly> {
        debug_assert_eq!(q2.deg(), 2);
        let r = self.f.rem(q2, &self.fp, ops);
        if r.is_zero() {
            return Some(Poly::zero(self.fp.p));
        }
        // In F_{p^2}, r is a square iff r^{(p^2-1)/2} == 1 mod q2.
        let p2_minus_1_half = ((self.fp.p as u128 * self.fp.p as u128) - 1) / 2;
        if poly_pow_u128(&r, p2_minus_1_half, q2, &self.fp, ops) != Poly::one(self.fp.p) {
            return None;
        }
        // Cipolla / Tonelli-Shanks in F_{p^2}.
        let mut q = (self.fp.p as u128 * self.fp.p as u128) - 1;
        let mut s = 0u32;
        while (q & 1) == 0 {
            q >>= 1;
            s += 1;
        }
        if s == 1 {
            let root = poly_pow_u128(&r, q.div_ceil(2), q2, &self.fp, ops);
            return Some(root);
        }
        // Find a non-square z in F_{p^2}.
        let mut z_cand = Poly::x(self.fp.p);
        let mut step = 1u64;
        while poly_pow_u128(&z_cand, p2_minus_1_half, q2, &self.fp, ops) == Poly::one(self.fp.p) {
            z_cand = Poly::from_vec(vec![step % self.fp.p, 1], self.fp.p);
            step += 1;
        }
        let mut m = s;
        let mut c = poly_pow_u128(&z_cand, q, q2, &self.fp, ops);
        let mut t = poly_pow_u128(&r, q, q2, &self.fp, ops);
        let mut root = poly_pow_u128(&r, q.div_ceil(2), q2, &self.fp, ops);
        while t != Poly::one(self.fp.p) {
            let mut i = 1u32;
            let mut tmp = t.sqr(&self.fp, ops).rem(q2, &self.fp, ops);
            while tmp != Poly::one(self.fp.p) {
                tmp = tmp.sqr(&self.fp, ops).rem(q2, &self.fp, ops);
                i += 1;
                if i >= m {
                    return None;
                }
            }
            let mut b = c.clone();
            for _ in 0..(m - i - 1) {
                b = b.sqr(&self.fp, ops).rem(q2, &self.fp, ops);
            }
            m = i;
            c = b.sqr(&self.fp, ops).rem(q2, &self.fp, ops);
            t = t.mul(&c, &self.fp, ops).rem(q2, &self.fp, ops);
            root = root.mul(&b, &self.fp, ops).rem(q2, &self.fp, ops);
        }
        Some(root)
    }

    /// Apply `phi_zeta^k : (x, y) -> (zeta^k x, y)` on `y^2 = x^{19} + a`.
    pub fn apply_zeta(&self, d: &Div9, k: usize, ops: &mut OpCounter) -> Div9 {
        let zeta = self
            .zeta19
            .expect("apply_zeta requires y^2 = x^{19} + a with p == 1 mod 38");
        let k_mod = k % 19;
        if k_mod == 0 || self.is_zero(d) {
            return d.clone();
        }
        let zk = self.fp.pow(zeta, k_mod as u64, ops);
        let zk_inv = self.fp.pow(zeta, (19 - k_mod) as u64, ops);
        let deg_u = d.u.deg() as usize;
        let mut u_c = vec![0u64; deg_u + 1];
        let mut pow_zk = 1u64;
        for m in (0..=deg_u).rev() {
            u_c[m] = if d.u.coeff(m) == 0 {
                0
            } else {
                self.fp.mul(d.u.coeff(m), pow_zk, ops)
            };
            if m > 0 {
                pow_zk = self.fp.mul(pow_zk, zk, ops);
            }
        }
        let mut v_c = vec![0u64; d.v.c.len()];
        let mut pow_zkinv = 1u64;
        for (m, slot) in v_c.iter_mut().enumerate() {
            *slot = if d.v.coeff(m) == 0 {
                0
            } else {
                self.fp.mul(d.v.coeff(m), pow_zkinv, ops)
            };
            if m + 1 < d.v.c.len() {
                pow_zkinv = self.fp.mul(pow_zkinv, zk_inv, ops);
            }
        }
        Div9 {
            u: Poly::from_vec(u_c, self.fp.p),
            v: Poly::from_vec(v_c, self.fp.p),
        }
    }
}

fn poly_pow_u128(base: &Poly, mut exp: u128, modulus: &Poly, fp: &Fp, ops: &mut OpCounter) -> Poly {
    let mut b = base.rem(modulus, fp, ops);
    let mut acc = Poly::one(fp.p);
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = acc.mul(&b, fp, ops).rem(modulus, fp, ops);
        }
        exp >>= 1;
        if exp > 0 {
            b = b.sqr(fp, ops).rem(modulus, fp, ops);
        }
    }
    acc
}

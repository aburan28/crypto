//! Genus-8 hyperelliptic curve `C_8: y^2 = f_{17}(x)` over `F_p` and counted
//! Mumford-Cantor Jacobian arithmetic on `Jac(C_8)(F_p)`.

use crate::bigint::{is_prime_u64, Prng, U256};
use crate::field::{
    inv_mod_u64_uncounted, pow_mod_u64_uncounted, sqrt_mod_u64_uncounted, Fp, OpCounter, Poly,
};

pub const GENUS: usize = 8;
pub const DEG_F: usize = 2 * GENUS + 1; // 17

/// Reduced Mumford divisor `[u(x), v(x)]` on `Jac(C_8)(F_p)`:
/// `u(x) = x^{deg} + sum_{i=0}^{deg-1} u[i] x^i` monic of degree `deg <= 8`,
/// `v(x) = sum_{i=0}^{deg-1} v[i] x^i` of degree `< deg`, with `u | (f - v^2)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Div8 {
    pub deg: u8,
    pub u: [u32; GENUS],
    pub v: [u32; GENUS],
}

impl Default for Div8 {
    fn default() -> Self {
        Self::IDENTITY
    }
}

impl Div8 {
    pub const IDENTITY: Self = Self {
        deg: 0,
        u: [0; GENUS],
        v: [0; GENUS],
    };

    #[inline]
    pub const fn is_identity(&self) -> bool {
        self.deg == 0
    }
}

/// Genus-8 imaginary hyperelliptic curve `y^2 = f_{17}(x)` over `F_p`.
#[derive(Clone, Debug)]
pub struct Curve8 {
    pub k: Fp,
    pub f: Poly,
    pub cyclic_a: Option<u64>,
    pub zeta17_pows: Option<[u64; 17]>,
}

impl Curve8 {
    /// Construct a general monic squarefree degree-17 curve `y^2 = f(x)` over `F_p`.
    pub fn new_general(p: u64, f_coeffs: &[u64]) -> Result<Self, String> {
        if !(3..(1 << 31)).contains(&p) || !is_prime_u64(p) {
            return Err(format!("p={p} must be an odd prime < 2^31"));
        }
        if f_coeffs.len() != DEG_F + 1 || f_coeffs[DEG_F] != 1 {
            return Err(format!("f(x) must be monic of exact degree {DEG_F}"));
        }
        if f_coeffs.iter().any(|&c| c >= p) {
            return Err("f(x) has unreduced coefficients >= p".into());
        }
        let k = Fp::new(p);
        let f = Poly::from_slice(f_coeffs);
        let df = k.poly_deriv(&f);
        if df.is_zero() || k.poly_gcd(&f, &df).n != 1 {
            return Err("f(x) is not squarefree over F_p".into());
        }
        k.reset_ops();
        Ok(Self {
            k,
            f,
            cyclic_a: None,
            zeta17_pows: None,
        })
    }

    /// Construct cyclic curve `C_8: y^2 = x^{17} + a` over `p = 1 (mod 34)`.
    pub fn new_cyclic_x17_plus_a(p: u64, a: u64) -> Result<Self, String> {
        if !(35..(1 << 31)).contains(&p) || !is_prime_u64(p) || p % 34 != 1 {
            return Err(format!("p={p} must be a prime congruent to 1 mod 34"));
        }
        if a == 0 || a >= p {
            return Err(format!("a={a} must be in 1..{p}"));
        }
        let mut coeffs = [0u64; DEG_F + 1];
        coeffs[0] = a;
        coeffs[DEG_F] = 1;

        let zeta = find_primitive_17th_root(p)?;
        let mut pows = [1u64; 17];
        for i in 1..17 {
            pows[i] = ((u128::from(pows[i - 1]) * u128::from(zeta)) % u128::from(p)) as u64;
        }

        let mut curve = Self::new_general(p, &coeffs)?;
        curve.cyclic_a = Some(a);
        curve.zeta17_pows = Some(pows);
        Ok(curve)
    }

    /// Deterministically sample a squarefree general monic degree-17 curve over `F_p`
    /// with at least 4 nonzero middle coefficients so generic curves have trivial `Aut`
    /// beyond the hyperelliptic involution.
    pub fn sample_general(p: u64, seed: u64) -> Self {
        let mut rng = Prng::new(seed ^ (p.wrapping_mul(0x517C_C1B7_2722_0A95)));
        loop {
            let mut coeffs = [0u64; DEG_F + 1];
            let mut nz = 0usize;
            for c in coeffs.iter_mut().take(DEG_F) {
                let v = rng.next_u64() % p;
                if v != 0 {
                    nz += 1;
                }
                *c = v;
            }
            coeffs[DEG_F] = 1;
            if nz < 4 {
                continue;
            }
            if let Ok(curve) = Self::new_general(p, &coeffs) {
                return curve;
            }
        }
    }

    #[inline]
    pub fn p(&self) -> u64 {
        self.k.p
    }

    #[inline]
    pub fn ops(&self) -> OpCounter {
        self.k.ops()
    }

    #[inline]
    pub fn reset_ops(&self) {
        self.k.reset_ops();
    }

    pub fn unpack(&self, d: &Div8) -> (Poly, Poly) {
        let deg = d.deg as usize;
        let mut u = Poly::ZERO;
        let mut v = Poly::ZERO;
        for i in 0..deg {
            u.c[i] = u64::from(d.u[i]);
            v.c[i] = u64::from(d.v[i]);
        }
        u.c[deg] = 1;
        u.n = deg + 1;
        v.n = deg;
        v.trim();
        (u, v)
    }

    pub fn pack(&self, u: &Poly, v: &Poly) -> Div8 {
        if u.n <= 1 {
            return Div8::IDENTITY;
        }
        let deg = u.deg();
        debug_assert!(u.lead() == 1 && deg <= GENUS);
        debug_assert!(v.is_zero() || v.deg() < deg);
        let mut out = Div8 {
            deg: deg as u8,
            u: [0; GENUS],
            v: [0; GENUS],
        };
        for i in 0..deg {
            out.u[i] = u.c[i] as u32;
        }
        for i in 0..v.n {
            out.v[i] = v.c[i] as u32;
        }
        out
    }

    /// Counted validation that `d` is a well-formed reduced Mumford divisor on `C_8`.
    pub fn is_valid(&self, d: &Div8) -> bool {
        let deg = d.deg as usize;
        if deg > GENUS {
            return false;
        }
        let p = self.k.p;
        if d.u.iter().chain(d.v.iter()).any(|&c| u64::from(c) >= p) {
            return false;
        }
        if d.u[deg..].iter().chain(d.v[deg..].iter()).any(|&c| c != 0) {
            return false;
        }
        if deg == 0 {
            return true;
        }
        let (u, v) = self.unpack(d);
        let v2 = self.k.poly_sqr(&v);
        let diff = self.k.poly_sub(&self.f, &v2);
        self.k.poly_rem(&diff, &u).is_zero()
    }

    /// Uncounted validation helper for tests and invariants.
    pub fn is_valid_uncounted(&self, d: &Div8) -> bool {
        let saved = self.ops();
        let ok = self.is_valid(d);
        self.k.reset_ops();
        self.k.charge(saved);
        ok
    }

    /// Degree-1 Mumford divisor `[(x, y) - inf]` if `(x, y)` lies on `C_8(F_p)`.
    pub fn point(&self, x: u64, y: u64) -> Option<Div8> {
        let p = self.k.p;
        if x >= p || y >= p {
            return None;
        }
        let rhs = self.k.poly_eval(&self.f, x);
        if self.k.sqr(y) != rhs {
            return None;
        }
        let mut d = Div8::IDENTITY;
        d.deg = 1;
        d.u[0] = self.k.neg(x) as u32;
        d.v[0] = y as u32;
        Some(d)
    }

    /// Degree-2 Mumford divisor `[x^2 + q1*x + q0, v1*x + v0]`.
    pub fn quad_divisor(&self, q0: u64, q1: u64, v0: u64, v1: u64) -> Option<Div8> {
        let p = self.k.p;
        if q0 >= p || q1 >= p || v0 >= p || v1 >= p {
            return None;
        }
        let mut d = Div8::IDENTITY;
        d.deg = 2;
        d.u[0] = q0 as u32;
        d.u[1] = q1 as u32;
        d.v[0] = v0 as u32;
        d.v[1] = v1 as u32;
        if self.is_valid(&d) {
            Some(d)
        } else {
            None
        }
    }

    #[inline]
    pub fn neg(&self, mut d: Div8) -> Div8 {
        for i in 0..(d.deg as usize) {
            d.v[i] = self.k.neg(u64::from(d.v[i])) as u32;
        }
        d
    }

    /// Cantor composition and reduction `a + b` on `Jac(C_8)(F_p)`.
    pub fn add(&self, a: Div8, b: Div8) -> Div8 {
        if a.is_identity() {
            return b;
        }
        if b.is_identity() {
            return a;
        }
        let k = &self.k;
        let (u1, v1) = self.unpack(&a);
        if a == b {
            // Dedicated Cantor doubling path (`u1 == u2`, `v1 == v2`).
            let two_v1 = k.poly_add(&v1, &v1);
            let (d, _c1, c2) = k.poly_xgcd(&u1, &two_v1);
            if d.n == 1 {
                let u = k.poly_sqr(&u1);
                let v1_sq = k.poly_sqr(&v1);
                let f_sub_v1sq = k.poly_sub(&self.f, &v1_sq);
                let (h_quo, rem_zero) = k.poly_divrem(&f_sub_v1sq, &u1);
                debug_assert!(rem_zero.is_zero(), "(f - v1^2)/u1 exact in Cantor double");
                let c2_h = k.poly_rem(&k.poly_mul(&c2, &h_quo), &u1);
                let v = k.poly_add(&v1, &k.poly_mul(&u1, &c2_h));
                return self.reduce(u, k.poly_rem(&v, &u));
            }
            let (u1_div_d, r_chk) = k.poly_divrem(&u1, &d);
            debug_assert!(r_chk.is_zero());
            let u = k.poly_sqr(&u1_div_d);
            let v1_sq = k.poly_sqr(&v1);
            let (v_num, vr) = k.poly_divrem(
                &k.poly_add(
                    &k.poly_mul(&c2, &k.poly_add(&v1_sq, &self.f)),
                    &k.poly_mul(&_c1, &k.poly_mul(&u1, &v1)),
                ),
                &d,
            );
            debug_assert!(vr.is_zero());
            return self.reduce(u, k.poly_rem(&v_num, &u));
        }

        let (u2, v2) = self.unpack(&b);
        let (d1, e1, e2) = k.poly_xgcd(&u1, &u2);
        let (u, v) = if d1.n == 1 {
            let u = k.poly_mul(&u1, &u2);
            let v_diff = k.poly_sub(&v2, &v1);
            let h = k.poly_rem(&k.poly_mul(&e1, &v_diff), &u2);
            let v = k.poly_add(&v1, &k.poly_mul(&u1, &h));
            (u, k.poly_rem(&v, &u))
        } else {
            let v_sum = k.poly_add(&v1, &v2);
            let (d, c1, c2) = k.poly_xgcd(&d1, &v_sum);
            let (u1_d, r1) = k.poly_divrem(&u1, &d);
            let (u2_d, r2) = k.poly_divrem(&u2, &d);
            debug_assert!(r1.is_zero() && r2.is_zero());
            let u = k.poly_mul(&u1_d, &u2_d);
            let s1 = k.poly_rem(&k.poly_mul(&c1, &e1), &u2_d);
            let s2 = k.poly_rem(&k.poly_mul(&c1, &e2), &u1_d);
            let t1 = k.poly_mul(&k.poly_mul(&s1, &u1), &v2);
            let t2 = k.poly_mul(&k.poly_mul(&s2, &u2), &v1);
            let t3 = k.poly_mul(&c2, &k.poly_add(&k.poly_mul(&v1, &v2), &self.f));
            let sum_num = k.poly_add(&k.poly_add(&t1, &t2), &t3);
            let (vq, vr) = k.poly_divrem(&sum_num, &d);
            debug_assert!(vr.is_zero(), "Cantor numerator divisible by d");
            (u, k.poly_rem(&vq, &u))
        };
        self.reduce(u, v)
    }

    #[inline]
    pub fn sub(&self, a: Div8, b: Div8) -> Div8 {
        let nb = self.neg(b);
        self.add(a, nb)
    }

    /// Cantor reduction loop reducing `(u, v)` with `u | (f - v^2)` until `deg u <= 8`.
    pub fn reduce(&self, mut u: Poly, mut v: Poly) -> Div8 {
        let k = &self.k;
        while u.deg() > GENUS {
            let v2 = k.poly_sqr(&v);
            let num = k.poly_sub(&self.f, &v2);
            let (q, r) = k.poly_divrem(&num, &u);
            debug_assert!(r.is_zero(), "(f - v^2)/u exact in Cantor reduction");
            let u_next = k.poly_monic(&q);
            let neg_v = k.poly_neg(&v);
            v = k.poly_rem(&neg_v, &u_next);
            u = u_next;
        }
        let u_mon = k.poly_monic(&u);
        let v_red = k.poly_rem(&v, &u_mon);
        self.pack(&u_mon, &v_red)
    }

    /// Left-to-right binary scalar multiplication `[scalar] d`.
    pub fn mul_u256(&self, d: Div8, scalar: U256) -> Div8 {
        if scalar.is_zero() || d.is_identity() {
            return Div8::IDENTITY;
        }
        let bits = scalar.bits();
        let mut acc = Div8::IDENTITY;
        for i in (0..bits).rev() {
            acc = self.add(acc, acc);
            if scalar.bit(i) {
                acc = self.add(acc, d);
            }
        }
        acc
    }

    /// Independent right-to-left scalar multiplication `[scalar] d` used for verification.
    pub fn mul_u256_rtl(&self, d: Div8, mut scalar: U256) -> Div8 {
        if scalar.is_zero() || d.is_identity() {
            return Div8::IDENTITY;
        }
        let mut acc = Div8::IDENTITY;
        let mut base = d;
        while !scalar.is_zero() {
            if !scalar.is_even() {
                acc = self.add(acc, base);
            }
            scalar = scalar.shr1();
            if !scalar.is_zero() {
                base = self.add(base, base);
            }
        }
        acc
    }

    #[inline]
    pub fn mul_u64(&self, d: Div8, scalar: u64) -> Div8 {
        self.mul_u256(d, U256::from_u64(scalar))
    }

    /// Action of the order-17 automorphism `phi_{omega^power}: (x, y) -> (omega^power * x, y)`
    /// on a reduced Mumford divisor `[u(x), v(x)]` for `C_8: y^2 = x^{17} + a`:
    /// `u_tilde[j] = u[j] * omega^{power * (deg - j)}`,
    /// `v_tilde[j] = v[j] * omega^{-power * j}`.
    pub fn apply_zeta17(&self, d: Div8, power: usize) -> Div8 {
        let pows = self
            .zeta17_pows
            .expect("apply_zeta17 requires cyclic x^{17}+a curve");
        let power = power % 17;
        if power == 0 || d.is_identity() {
            return d;
        }
        let deg = d.deg as usize;
        let mut out = Div8::IDENTITY;
        out.deg = d.deg;
        for j in 0..deg {
            let exp_u = (power * (deg - j)) % 17;
            let exp_v = (17 - ((power * j) % 17)) % 17;
            out.u[j] = self.k.mul(u64::from(d.u[j]), pows[exp_u]) as u32;
            out.v[j] = self.k.mul(u64::from(d.v[j]), pows[exp_v]) as u32;
        }
        out
    }

    /// Sample a non-identity reduced divisor as the sum of `g = 8` random affine points
    /// (uncounted helper for curve/challenge generation; counted walks use `sample_counted`).
    pub fn random_divisor_uncounted(&self, rng: &mut Prng) -> Div8 {
        let saved = self.ops();
        let d = self.random_divisor_counted(rng);
        self.k.reset_ops();
        self.k.charge(saved);
        d
    }

    pub fn random_divisor_counted(&self, rng: &mut Prng) -> Div8 {
        let p = self.k.p;
        let mut acc = Div8::IDENTITY;
        let mut placed = 0usize;
        // Sum `g + 4 = 12` random points so Cantor reduction always mixes into a generic reduced divisor.
        while placed < GENUS + 4 {
            let x = rng.next_u64() % p;
            let rhs = self.k.poly_eval(&self.f, x);
            if let Some(s) = sqrt_mod_u64_uncounted(rhs, p) {
                let y = if (rng.next_u64() & 1) == 1 {
                    (p - s) % p
                } else {
                    s
                };
                if let Some(pt) = self.point(x, y) {
                    acc = self.add(acc, pt);
                    placed += 1;
                }
            }
        }
        acc
    }

    /// Deterministic 64-bit hash of `Div8` for distinguished-point selection.
    #[inline]
    pub fn fingerprint(&self, d: &Div8) -> u64 {
        let mut h = 0x243F_6A88_85A3_08D3u64 ^ u64::from(d.deg);
        for i in 0..(d.deg as usize) {
            let pair = (u64::from(d.u[i]) << 32) | u64::from(d.v[i]);
            h ^= pair;
            h = (h ^ (h >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            h = (h ^ (h >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            h ^= h >> 31;
        }
        h
    }
}

pub fn find_primitive_root_mod_p(p: u64) -> u64 {
    let phi = p - 1;
    let mut n = phi;
    let mut primes = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            primes.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        primes.push(n);
    }
    'cand: for g in 2..p {
        for &q in &primes {
            if pow_mod_u64_uncounted(g, phi / q, p) == 1 {
                continue 'cand;
            }
        }
        return g;
    }
    unreachable!("every prime p >= 3 has a primitive root");
}

pub fn find_primitive_17th_root(p: u64) -> Result<u64, String> {
    if p % 17 != 1 {
        return Err(format!("p={p} is not 1 mod 17"));
    }
    let g = find_primitive_root_mod_p(p);
    let omega = pow_mod_u64_uncounted(g, (p - 1) / 17, p);
    debug_assert_ne!(omega, 1);
    debug_assert_eq!(pow_mod_u64_uncounted(omega, 17, p), 1);
    let _ = inv_mod_u64_uncounted(omega, p);
    Ok(omega)
}

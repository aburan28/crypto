//! Genus-7 imaginary hyperelliptic curve `C_7 : y^2 = f_{15}(x)` over `F_p`,
//! Cantor Jacobian arithmetic on `Jac(C_7)(F_p)`, and exact Jacobi-sum / Zeta point counting.

use crate::field::{
    factor_u128, find_primitive_root, fp_add, fp_mul, fp_pow, gcd_u128, is_prime_u128, OpCounter,
    Rng64, U256,
};
use crate::poly::Poly;

pub const GENUS: usize = 7;
pub const CURVE_DEG: usize = 2 * GENUS + 1; // 15

/// Genus-7 imaginary hyperelliptic curve `y^2 = f(x)` with `f` monic squarefree of degree 15 over `F_p`.
#[derive(Clone, Debug)]
pub struct Curve7 {
    pub p: u64,
    pub f: Poly,
    /// Present (`Some(a)`) iff `f(x) == x^{15} + a` with `p == 1 (mod 30)` so the `zeta_15` automorphism applies.
    pub kummer_a: Option<u64>,
}

impl Curve7 {
    /// Constructs `C_{7,a} : y^2 = x^{15} + a` over `F_p` (`p >= 3` odd prime, `a != 0 mod p`).
    pub fn kummer_x15_plus_a(p: u64, a: u64) -> Self {
        let ar = a % p;
        assert!(p >= 3 && ar != 0, "invalid Kummer parameters");
        assert!(
            !p.is_multiple_of(3) && !p.is_multiple_of(5),
            "x^15 + a is inseparable in char 3 or 5"
        );
        let mut coeffs = [0u64; 16];
        coeffs[0] = ar;
        coeffs[15] = 1;
        let f = Poly::from_slice(&coeffs, p);
        let mut dummy = OpCounter::new();
        assert!(f.is_squarefree(p, &mut dummy), "curve f(x) not squarefree");
        let kummer_a = if (p - 1).is_multiple_of(30) {
            Some(ar)
        } else {
            None
        };
        Self { p, f, kummer_a }
    }

    /// Constructs a general monic degree-15 curve `y^2 = sum_{i=0}^{15} coeffs[i] x^i` (`coeffs[15] == 1`).
    /// Returns `None` if `f` is not monic of degree 15 or is singular (`gcd(f, f') != 1`).
    pub fn from_coeffs(p: u64, coeffs: &[u64; 16]) -> Option<Self> {
        if coeffs[15] % p != 1 {
            return None;
        }
        let f = Poly::from_slice(coeffs, p);
        let mut dummy = OpCounter::new();
        if !f.is_squarefree(p, &mut dummy) {
            return None;
        }
        let is_pure_kummer =
            (1..15).all(|i| f.c[i] == 0) && f.c[0] != 0 && (p - 1).is_multiple_of(30);
        let kummer_a = if is_pure_kummer { Some(f.c[0]) } else { None };
        Some(Self { p, f, kummer_a })
    }

    /// Builds a dense general degree-15 curve `y^2 = (x + shift)^{15} + a` (`shift != 0 mod p`),
    /// isomorphic over `F_p` to `y^2 = x^{15} + a` (preserving `#J(C_7)(F_p)`) while populating
    /// all 16 polynomial coefficients and disabling diagonal `kummer_a` shortcuts.
    pub fn dense_shifted_kummer(p: u64, a: u64, shift: u64) -> Self {
        let s = shift % p;
        assert!(s != 0, "shift must be non-zero for dense curve");
        let mut ops = OpCounter::new();
        let mut lin = Poly::ZERO;
        lin.c[0] = s;
        lin.c[1] = 1;
        lin.len = 2;
        let mut f = Poly::constant(1, p);
        for _ in 0..15 {
            f = f.mul(&lin, p, &mut ops);
        }
        f.c[0] = fp_add(p, f.c[0], a % p, &mut ops);
        f.normalize();
        assert!(f.is_squarefree(p, &mut ops));
        Self {
            p,
            f,
            kummer_a: None,
        }
    }
}

/// Reduced Mumford divisor `D = [u(x), v(x)]` on `Jac(C_7)(F_p)`:
/// `u` monic with `deg(u) <= 7`, `deg(v) < deg(u)`, and `u | (f - v^2)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Divisor7 {
    pub u: Poly,
    pub v: Poly,
}

impl Divisor7 {
    #[inline]
    pub fn identity(p: u64) -> Self {
        Self {
            u: Poly::constant(1, p),
            v: Poly::ZERO,
        }
    }

    #[inline]
    pub const fn is_identity(&self) -> bool {
        self.u.len == 1 && self.v.len == 0
    }

    pub fn from_affine_point(x: u64, y: u64, p: u64, ops: &mut OpCounter) -> Self {
        let mut u = Poly::ZERO;
        u.c[0] = if x.is_multiple_of(p) { 0 } else { p - (x % p) };
        if u.c[0] != 0 {
            ops.fadd += 1;
        }
        u.c[1] = 1;
        u.len = 2;
        let v = Poly::constant(y % p, p);
        Self { u, v }
    }

    /// Structural and algebraic validity check `u | (f - v^2)` on `Jac(C_7)`.
    pub fn is_valid(&self, curve: &Curve7, ops: &mut OpCounter) -> bool {
        if !self.u.is_monic() {
            return false;
        }
        let du = self.u.deg();
        if du < 0 || du > GENUS as isize {
            return false;
        }
        if self.v.deg() >= du {
            return false;
        }
        let v2 = self.v.sqr(curve.p, ops);
        let diff = curve.f.sub(&v2, curve.p, ops);
        let rem = diff.rem(&self.u, curve.p, ops);
        rem.is_zero()
    }

    #[inline]
    pub fn neg(&self, p: u64, ops: &mut OpCounter) -> Self {
        Self {
            u: self.u,
            v: self.v.neg(p, ops),
        }
    }

    /// Complete Cantor addition `self + rhs` in `Jac(C_7)(F_p)`.
    pub fn add(&self, rhs: &Self, curve: &Curve7, ops: &mut OpCounter) -> Self {
        if self.is_identity() {
            return *rhs;
        }
        if rhs.is_identity() {
            return *self;
        }
        if self == rhs {
            return self.double(curve, ops);
        }
        ops.cantor_adds += 1;
        let p = curve.p;

        let (d1, e1, e2) = self.u.xgcd(&rhs.u, p, ops);
        let (mut u, mut v) = if d1.len == 1 {
            // Generic coprime support: d = 1, s_1 = e_1, v = v_1 + u_1 * ((v_2 - v_1) * e_1 mod u_2).
            let u_prod = self.u.mul(&rhs.u, p, ops);
            let dv = rhs.v.sub(&self.v, p, ops);
            let h = dv.mul(&e1, p, ops).rem(&rhs.u, p, ops);
            let u1h = self.u.mul(&h, p, ops);
            let v_comp = self.v.add(&u1h, p, ops);
            (u_prod, v_comp)
        } else {
            let v_sum = self.v.add(&rhs.v, p, ops);
            let (d, c1, c2) = d1.xgcd(&v_sum, p, ops);
            let s1 = c1.mul(&e1, p, ops);
            let s2 = c1.mul(&e2, p, ops);
            let s3 = c2;

            let u1_div_d = self.u.div_exact(&d, p, ops);
            let u2_div_d = rhs.u.div_exact(&d, p, ops);
            let u_comp = u1_div_d.mul(&u2_div_d, p, ops);

            let t1 = s1.mul(&u1_div_d, p, ops).mul(&rhs.v, p, ops);
            let t2 = s2.mul(&u2_div_d, p, ops).mul(&self.v, p, ops);
            let mut v_num = t1.add(&t2, p, ops);
            if !s3.is_zero() {
                let v1v2_f = self.v.mul(&rhs.v, p, ops).add(&curve.f, p, ops);
                let v1v2_f_div_d = v1v2_f.div_exact(&d, p, ops);
                let t3 = s3.mul(&v1v2_f_div_d, p, ops);
                v_num = v_num.add(&t3, p, ops);
            }
            let v_comp = v_num.rem(&u_comp, p, ops);
            (u_comp, v_comp)
        };

        while u.deg() > GENUS as isize {
            let v2 = v.sqr(p, ops);
            let num = curve.f.sub(&v2, p, ops);
            let u_next = num.div_exact(&u, p, ops).make_monic(p, ops);
            let v_next = v.neg(p, ops).rem(&u_next, p, ops);
            u = u_next;
            v = v_next;
        }
        Self { u, v }
    }

    /// Complete Cantor doubling `2 * self` in `Jac(C_7)(F_p)`.
    pub fn double(&self, curve: &Curve7, ops: &mut OpCounter) -> Self {
        if self.is_identity() {
            return *self;
        }
        ops.cantor_dbls += 1;
        let p = curve.p;
        let two_v = self.v.add(&self.v, p, ops);
        let (d, _s1, s3) = self.u.xgcd(&two_v, p, ops);
        let (mut u, mut v) = if d.len == 1 {
            // Generic non-Weierstrass doubling: d = 1, h = ((f - v^2)/u) * s_3 mod u.
            let u_sq = self.u.sqr(p, ops);
            let v2 = self.v.sqr(p, ops);
            let q = curve.f.sub(&v2, p, ops).div_exact(&self.u, p, ops);
            let h = q.mul(&s3, p, ops).rem(&self.u, p, ops);
            let uh = self.u.mul(&h, p, ops);
            let v_comp = self.v.add(&uh, p, ops);
            (u_sq, v_comp)
        } else {
            let u_div_d = self.u.div_exact(&d, p, ops);
            let u_comp = u_div_d.sqr(p, ops);
            let v2_plus_f = self.v.sqr(p, ops).add(&curve.f, p, ops);
            // Note: s_1 * u + s_3 * (2 v) = d => 2 s_1 u v + s_3 (v^2 + f) = 2 d v - s_3 (3 v^2 - f)?
            // Better: use exact general formula `(2 s_1 u v + s_3 (v^2 + f)) / d`:
            // Wait: we have `_s1`, so `s_1 * (u/d) * v`? No, in doubling `u_1 = u_2 = u`, `e_1 = 1, e_2 = 0`,
            // so `s_1 = _s1, s_2 = 0`, and `s_1 * (u/d) * v + s_3 * ((v^2 + f)/d)` is exact!
            let t1 = _s1.mul(&u_div_d, p, ops).mul(&self.v, p, ops);
            let t3 = s3.mul(&v2_plus_f.div_exact(&d, p, ops), p, ops);
            let v_comp = t1.add(&t3, p, ops).rem(&u_comp, p, ops);
            (u_comp, v_comp)
        };

        while u.deg() > GENUS as isize {
            let v2 = v.sqr(p, ops);
            let num = curve.f.sub(&v2, p, ops);
            let u_next = num.div_exact(&u, p, ops).make_monic(p, ops);
            let v_next = v.neg(p, ops).rem(&u_next, p, ops);
            u = u_next;
            v = v_next;
        }
        Self { u, v }
    }

    pub fn scalar_mul_u128(&self, mut scalar: u128, curve: &Curve7, ops: &mut OpCounter) -> Self {
        if scalar == 0 || self.is_identity() {
            return Self::identity(curve.p);
        }
        let mut acc = Self::identity(curve.p);
        let mut base = *self;
        while scalar > 0 {
            if scalar & 1 == 1 {
                acc = acc.add(&base, curve, ops);
            }
            scalar >>= 1;
            if scalar > 0 {
                base = base.double(curve, ops);
            }
        }
        acc
    }

    pub fn scalar_mul_u256(&self, scalar: &U256, curve: &Curve7, ops: &mut OpCounter) -> Self {
        let bits = scalar.bit_len();
        if bits == 0 || self.is_identity() {
            return Self::identity(curve.p);
        }
        let mut acc = Self::identity(curve.p);
        for bit in (0..bits).rev() {
            if !acc.is_identity() {
                acc = acc.double(curve, ops);
            }
            if scalar.bit(bit) {
                acc = acc.add(self, curve, ops);
            }
        }
        acc
    }

    /// Applies the order-15 Kummer automorphism `sigma^k(x, y) = (zeta^k x, y)` on `y^2 = x^{15} + a`.
    pub fn apply_zeta15(
        &self,
        power_k: usize,
        zeta_pows: &[u64; 15],
        zeta_inv_pows: &[u64; 15],
        p: u64,
        ops: &mut OpCounter,
    ) -> Self {
        let k = power_k % 15;
        if k == 0 || self.is_identity() {
            return *self;
        }
        let d = self.u.len - 1;
        let mut u_out = Poly::ZERO;
        u_out.len = self.u.len;
        for i in 0..=d {
            let ui = self.u.c[i];
            if ui != 0 {
                let exp = (k * (d - i)) % 15;
                u_out.c[i] = if exp == 0 || ui == 1 {
                    if ui == 1 {
                        zeta_pows[exp]
                    } else {
                        ui
                    }
                } else {
                    fp_mul(p, ui, zeta_pows[exp], ops)
                };
            }
        }
        let mut v_out = Poly::ZERO;
        v_out.len = self.v.len;
        for i in 0..self.v.len {
            let vi = self.v.c[i];
            if vi != 0 {
                let exp = (k * i) % 15;
                v_out.c[i] = if exp == 0 {
                    vi
                } else {
                    fp_mul(p, vi, zeta_inv_pows[exp], ops)
                };
            }
        }
        v_out.normalize();
        Self { u: u_out, v: v_out }
    }
}

/// Samples a deterministic random non-identity divisor on `Jac(C_7)(F_p)` by summing random affine points.
pub fn sample_random_divisor(curve: &Curve7, rng: &mut Rng64, ops: &mut OpCounter) -> Divisor7 {
    let p = curve.p;
    let mut acc = Divisor7::identity(p);
    let mut added = 0usize;
    let mut tries = 0usize;
    while added < GENUS && tries < 256 {
        tries += 1;
        let x = rng.gen_range_u64(p);
        let fx = curve.f.eval(x, p, ops);
        let y_opt = if fx == 0 {
            Some(0)
        } else if fp_pow(p, fx, (p - 1) / 2, ops) == 1 {
            Some(tonelli_shanks(p, fx, ops))
        } else {
            None
        };
        if let Some(mut y) = y_opt {
            if y != 0 && (rng.next_u64() & 1) == 1 {
                y = p - y;
            }
            let pt = Divisor7::from_affine_point(x, y, p, ops);
            acc = acc.add(&pt, curve, ops);
            added += 1;
        }
    }
    acc
}

pub fn tonelli_shanks(p: u64, n: u64, ops: &mut OpCounter) -> u64 {
    let nr = n % p;
    if nr == 0 {
        return 0;
    }
    if p % 4 == 3 {
        return fp_pow(p, nr, (p + 1) / 4, ops);
    }
    let mut q = p - 1;
    let s = q.trailing_zeros();
    q >>= s;
    let mut z = 2u64;
    while fp_pow(p, z, (p - 1) / 2, ops) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(p, z, q, ops);
    let mut t = fp_pow(p, nr, q, ops);
    let mut r = fp_pow(p, nr, q.div_ceil(2), ops);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = fp_mul(p, t, t, ops);
        while tmp != 1 {
            tmp = fp_mul(p, tmp, tmp, ops);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = fp_mul(p, b, b, ops);
        }
        m = i;
        c = fp_mul(p, b, b, ops);
        t = fp_mul(p, t, c, ops);
        r = fp_mul(p, r, b, ops);
    }
    r
}

// ── Exact Z[zeta_15] Jacobi-Sum Group Order Counter for y^2 = x^{15} + a ─

/// Exact Weil/Jacobi-sum decomposition `#J(C_{7,a})(F_p) = l3 * l5 * l15` for `p == 1 (mod 30)`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct JacobiOrder7 {
    pub p: u64,
    pub a: u64,
    /// Elliptic subcover factor `L_3(1) = #E(y^2 = x^3 + a)(F_p)`.
    pub l3: u128,
    /// Genus-2 subcover factor `L_5(1) = #J(y^2 = x^5 + a)(F_p)`.
    pub l5: u128,
    /// Primitive 4-dimensional `Z[zeta_15]` Prym factor `L_{15}(1)`.
    pub l15: u128,
    /// Full genus-7 Jacobian cardinality `#J(C_{7,a})(F_p)` in `u128`.
    pub jac_order_u128: u128,
    /// Full genus-7 Jacobian cardinality `#J(C_{7,a})(F_p)` in `U256`.
    pub jac_order_u256: U256,
    /// Exact affine + infinity point count `#C_{7,a}(F_p) = p + 1 - sum alpha_j`.
    pub curve_points_fp: u64,
}

/// Element of `Z[Z] / (Phi_15(Z))` where `Phi_15(Z) = Z^8 - Z^7 + Z^5 - Z^4 + Z^3 - Z + 1`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Cyc15([i128; 8]);

impl Cyc15 {
    const ONE: Self = Self([1, 0, 0, 0, 0, 0, 0, 0]);

    fn reduce15(mut raw: [i128; 15]) -> Self {
        // Phi_15(Z) = 1 - Z + Z^3 - Z^4 + Z^5 - Z^7 + Z^8
        const PHI15: [i128; 9] = [1, -1, 0, 1, -1, 1, 0, -1, 1];
        for d in (8..15).rev() {
            let q = raw[d];
            if q != 0 {
                let shift = d - 8;
                for k in 0..=8 {
                    raw[shift + k] -= q * PHI15[k];
                }
            }
        }
        let mut out = [0i128; 8];
        out.copy_from_slice(&raw[..8]);
        Self(out)
    }

    fn mul(&self, rhs: &Self) -> Self {
        let mut raw = [0i128; 15];
        for i in 0..8 {
            if self.0[i] == 0 {
                continue;
            }
            for j in 0..8 {
                raw[i + j] += self.0[i] * rhs.0[j];
            }
        }
        Self::reduce15(raw)
    }

    fn expect_integer(&self) -> u128 {
        for (k, &val) in self.0.iter().enumerate().skip(1) {
            assert_eq!(val, 0, "Galois-invariant product not in Z at Z^{k}");
        }
        assert!(self.0[0] > 0, "non-positive Jacobian factor");
        self.0[0] as u128
    }
}

/// Computes the exact Jacobian cardinality `#J(C_{7,a})(F_p)` of `y^2 = x^{15} + a`
/// over any prime `p == 1 (mod 30)` in `O(p)` operations using exact `Z[zeta_15]` Jacobi sums.
pub fn jacobi_sum_order_x15_plus_a(p: u64, a: u64) -> JacobiOrder7 {
    assert!(
        p >= 31 && (p - 1).is_multiple_of(30) && is_prime_u128(p as u128),
        "p must be a prime congruent to 1 mod 30"
    );
    let ar = a % p;
    assert!(ar != 0, "a must be non-zero mod p");
    let mut dummy = OpCounter::new();
    let g = find_primitive_root(p, &mut dummy);

    let n = p as usize;
    let mut dlog15 = vec![0usize; n];
    let mut chi2 = vec![0i128; n];
    let mut cur = 1u64;
    for k in 0..(p - 1) {
        dlog15[cur as usize] = (k % 15) as usize;
        chi2[cur as usize] = if k % 2 == 0 { 1 } else { -1 };
        cur = ((cur as u128 * g as u128) % (p as u128)) as u64;
    }

    // Histogram c_r = sum_{u in F_p^*, dlog15(u) == r} chi2(1 - u).
    let mut hist = [0i128; 15];
    for u in 1..p {
        let one_minus_u = if u == 1 { 0 } else { p + 1 - u };
        hist[dlog15[u as usize]] += chi2[one_minus_u as usize];
    }

    let chi2_a = chi2[ar as usize];
    let neg_a = p - ar;
    let dlog_neg_a = dlog15[neg_a as usize];

    // Frobenius eigenvalues: alpha_j = -chi2(a) * chi15^j(-a) * J(chi15^j, chi2) for j = 1..=14.
    let mut one_minus_alpha = [Cyc15::ONE; 15];
    let mut trace_sum_raw = [0i128; 15];
    for (j, slot) in one_minus_alpha.iter_mut().enumerate().skip(1) {
        let mut raw_alpha = [0i128; 15];
        let shift_a = (j * dlog_neg_a) % 15;
        for (r, &hr) in hist.iter().enumerate() {
            let exp = (shift_a + j * r) % 15;
            raw_alpha[exp] += -chi2_a * hr;
        }
        for e in 0..15 {
            trace_sum_raw[e] += raw_alpha[e];
        }
        let mut raw_factor = [0i128; 15];
        raw_factor[0] = 1;
        for e in 0..15 {
            raw_factor[e] -= raw_alpha[e];
        }
        *slot = Cyc15::reduce15(raw_factor);
    }

    let trace_cyc = Cyc15::reduce15(trace_sum_raw);
    for &val in trace_cyc.0.iter().skip(1) {
        assert_eq!(val, 0, "Frobenius trace must lie in Z");
    }
    let curve_pts = (p as i128 + 1 - trace_cyc.0[0]) as u64;

    let mut prod3 = Cyc15::ONE;
    for &j in &[5usize, 10] {
        prod3 = prod3.mul(&one_minus_alpha[j]);
    }
    let l3 = prod3.expect_integer();

    let mut prod5 = Cyc15::ONE;
    for &j in &[3usize, 6, 9, 12] {
        prod5 = prod5.mul(&one_minus_alpha[j]);
    }
    let l5 = prod5.expect_integer();

    let mut prod15 = Cyc15::ONE;
    for &j in &[1usize, 2, 4, 7, 8, 11, 13, 14] {
        prod15 = prod15.mul(&one_minus_alpha[j]);
    }
    let l15 = prod15.expect_integer();

    let jac_order_u128 = l3
        .checked_mul(l5)
        .and_then(|v| v.checked_mul(l15))
        .expect("u128 overflow in #J(C_7)");
    let jac_order_u256 = U256::from_u128(l3).mul_u128(l5).mul_u128(l15);

    JacobiOrder7 {
        p,
        a: ar,
        l3,
        l5,
        l15,
        jac_order_u128,
        jac_order_u256,
        curve_points_fp: curve_pts,
    }
}

/// Certified curve & subgroup fixture for a rung prime `p == 1 (mod 30)`.
#[derive(Clone, Debug)]
pub struct RungFixture7 {
    pub p: u64,
    pub a: u64,
    pub curve: Curve7,
    pub order: JacobiOrder7,
    /// Prime subgroup order `r | L_{15}(1)` with `gcd(r, #J / r) == 1`.
    pub r: u128,
    /// Number of affine `F_p`-rational abscissae `x` with `f(x)` a square in `F_p`.
    pub fb1_size: usize,
}

/// Deterministically selects a canonical Kummer curve `y^2 = x^{15} + a` over `p == 1 (mod 30)`
/// with a rich degree-1 factor base (`fb1_size >= max(15, (p - 1) / 2)`) and a large cyclic prime
/// subgroup `r | L_{15}(1)` satisfying `gcd(r, #J / r) == 1`.
pub fn select_canonical_rung(p: u64) -> RungFixture7 {
    let min_fb = 15usize.max(((p - 1) / 2) as usize);
    let mut best: Option<RungFixture7> = None;

    for a in 1..p {
        let ord = jacobi_sum_order_x15_plus_a(p, a);
        // Count distinct rational abscissae x in F_p where x^15 + a is a square in F_p:
        // Note #C_aff(F_p) = curve_points_fp - 1 = 2 * (#non_weierstrass_x) + (#weierstrass_x).
        // Even simpler: compute exact fb1_size from curve_points_fp and whether -a is a 15th power!
        let mut dummy = OpCounter::new();
        let neg_a = p - a;
        let has_weierstrass = fp_pow(p, neg_a, (p - 1) / 15, &mut dummy) == 1;
        let weierstrass_cnt = if has_weierstrass { 15usize } else { 0usize };
        let aff_pts = (ord.curve_points_fp - 1) as usize;
        let fb1_size = (aff_pts - weierstrass_cnt) / 2 + weierstrass_cnt;
        if fb1_size < min_fb {
            continue;
        }

        let factors = factor_u128(ord.l15);
        for &r in factors.iter().rev() {
            if r <= (2 * p) as u128 {
                continue;
            }
            let cofactor = ord.jac_order_u128 / r;
            if gcd_u128(r, cofactor) != 1 {
                continue;
            }
            let cand = RungFixture7 {
                p,
                a,
                curve: Curve7::kummer_x15_plus_a(p, a),
                order: ord.clone(),
                r,
                fb1_size,
            };
            // Prefer the first `a` that achieves a non-trivial prime subgroup `r > 10 * p`,
            // or keep the largest `r` seen if none exceeds `10 * p`.
            if r > (50 * p) as u128 {
                return cand;
            }
            if best.as_ref().is_none_or(|b| r > b.r) {
                best = Some(cand);
            }
            break;
        }
    }
    best.expect("no valid canonical rung curve found for prime p")
}

/// Deterministically generates a non-identity generator `D_1` of the unique order-`r` subgroup
/// of `Jac(C_7)(F_p)` purely from public curve parameters and `jac_order`.
pub fn generate_subgroup_basis(curve: &Curve7, jac_order: u128, r: u128, seed: u64) -> Divisor7 {
    assert_eq!(jac_order % r, 0);
    let cofactor = jac_order / r;
    assert_eq!(gcd_u128(cofactor, r), 1);
    let mut rng = Rng64::new(seed);
    let mut ops = OpCounter::new();
    for _ in 0..256 {
        let raw = sample_random_divisor(curve, &mut rng, &mut ops);
        let proj = raw.scalar_mul_u128(cofactor, curve, &mut ops);
        if !proj.is_identity() {
            let check = proj.scalar_mul_u128(r, curve, &mut ops);
            assert!(check.is_identity(), "[r] D_1 != 0");
            return proj;
        }
    }
    panic!("failed to sample generator of order r");
}

// ── Exact Zeta-Function Point Counter for General Curves over Small p ────

/// Computes the exact `#J(C_7)(F_p)` of ANY general monic squarefree curve `y^2 = f_{15}(x)`
/// over small odd prime `p <= 7` via Newton-Girard identities on `#C_7(F_{p^k})` (`k = 1..=7`).
pub fn general_curve_order_small_p(curve: &Curve7) -> u128 {
    let p = curve.p;
    assert!(
        (3..=7).contains(&p),
        "extension-field trace enumeration intended for small p <= 7"
    );
    let mut dummy = OpCounter::new();

    // Find a monic irreducible polynomial `mod_poly` of degree `k` over `F_p` for each `k = 1..=7`.
    let mut traces = [0i128; 8]; // t_k = p^k + 1 - #C(F_{p^k}) = sum_{j=1}^{14} alpha_j^k
    for (k, trace_slot) in traces.iter_mut().enumerate().skip(1) {
        let irr = find_irreducible_poly(p, k);
        let pk = p.pow(k as u32);
        let half_exp = (pk - 1) / 2;
        let mut chi_sum: i128 = 0;
        for idx in 0..pk {
            // Decode `idx` in base `p` into an element `elem(T)` of `F_p[T]/(irr(T))`.
            let mut elem = Poly::ZERO;
            let mut tmp = idx;
            for coeff_slot in elem.c.iter_mut().take(k) {
                *coeff_slot = tmp % p;
                tmp /= p;
            }
            elem.len = k;
            elem.normalize();

            // Evaluate f(elem) in F_{p^k} = F_p[T]/(irr(T)) via Horner!
            let mut f_val = Poly::constant(1, p);
            for deg_i in (0..15).rev() {
                f_val = f_val.mul(&elem, p, &mut dummy).rem(&irr, p, &mut dummy);
                let ci = curve.f.coeff(deg_i);
                if ci != 0 {
                    f_val.c[0] = fp_add(p, f_val.c[0], ci, &mut dummy);
                    if f_val.len == 0 && f_val.c[0] != 0 {
                        f_val.len = 1;
                    }
                    f_val.normalize();
                }
            }
            if !f_val.is_zero() {
                let leg = f_val.pow_mod(half_exp as u128, &irr, p, &mut dummy);
                if leg.len == 1 && leg.c[0] == 1 {
                    chi_sum += 1;
                } else {
                    chi_sum -= 1;
                }
            }
        }
        // #C(F_{p^k}) = p^k + 1 + chi_sum, so t_k = (p^k + 1) - #C(F_{p^k}) = -chi_sum.
        *trace_slot = -chi_sum;
    }

    // L(T) = 1 + a_1 T + ... + a_7 T^7 + p a_6 T^8 + ... + p^7 T^{14}, where:
    // L(T) = prod_{j=1}^{14} (1 - alpha_j T).
    // Elementary symmetric polynomials e_k of (alpha_1, ..., alpha_{14}): a_k = (-1)^k e_k,
    // and Newton's identity: k * e_k = sum_{i=1}^k (-1)^{i-1} e_{k-i} * t_i!
    let mut e = [0i128; 8];
    e[0] = 1;
    for k in 1..=7 {
        let mut s = 0i128;
        for i in 1..=k {
            let sign = if (i - 1) % 2 == 0 { 1 } else { -1 };
            s += sign * e[k - i] * traces[i];
        }
        assert_eq!(s % (k as i128), 0, "Newton division not integral at k={k}");
        e[k] = s / (k as i128);
    }

    // L(1) = 1 + sum_{k=1}^6 ((-1)^k e_k) * (1 + p^{7-k}) + (-1)^7 e_7 * 1 + p^7.
    let p_i128 = p as i128;
    let mut l_at_1 = 1i128 + p_i128.pow(7);
    for (k, &ek) in e.iter().enumerate().take(7).skip(1) {
        let ak = if k % 2 == 0 { ek } else { -ek };
        l_at_1 += ak * (1 + p_i128.pow((7 - k) as u32));
    }
    l_at_1 += -e[7]; // (-1)^7 * e_7
    assert!(l_at_1 > 0, "non-positive L(1)");
    l_at_1 as u128
}

fn find_irreducible_poly(p: u64, deg: usize) -> Poly {
    if deg == 1 {
        return Poly::x_poly();
    }
    let mut dummy = OpCounter::new();
    let total = p.pow(deg as u32);
    'search: for mask in 1..total {
        let mut poly = Poly::ZERO;
        let mut tmp = mask;
        for slot in poly.c.iter_mut().take(deg) {
            *slot = tmp % p;
            tmp /= p;
        }
        poly.c[deg] = 1;
        poly.len = deg + 1;
        if poly.c[0] == 0 {
            continue;
        }
        if !poly.is_squarefree(p, &mut dummy) {
            continue;
        }
        let mut h = Poly::x_poly();
        for step in 1..=(deg / 2) {
            // h <- h^p mod poly via compose_mod with x^p mod poly
            let xp = poly.x_pow_p_mod(p, &mut dummy);
            h = if step == 1 {
                xp
            } else {
                Poly::compose_mod(&h, &xp, &poly, p, &mut dummy)
            };
            let g = poly.gcd(&h.sub(&Poly::x_poly(), p, &mut dummy), p, &mut dummy);
            if g.len > 1 {
                continue 'search;
            }
        }
        return poly;
    }
    unreachable!("irreducible polynomial always exists over F_p")
}

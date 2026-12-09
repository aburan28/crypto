//! Genus-2 hyperelliptic curves `C_2: y^2 = f_5(x)` over `F_p`, reduced Mumford
//! divisors, generic Cantor arithmetic, explicit Harley chord-and-tangent
//! addition/doubling with `W`-lane Montgomery batch inversion, `zeta_5`
//! automorphisms, and certified Weil `L`-polynomial Jacobian order computation.

use crate::field::{
    batch_inv, fadd, fdbl, finv, fmul, fneg, fsqr, fsub, gcd_u64, is_prime_u64, pow_uncounted,
    prime_factors_desc, sqrt_uncounted, OpCount, Rng64,
};

/// Stack polynomial of degree `< 12` over `F_p`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Poly {
    c: [u64; 12],
    len: usize,
}

impl Poly {
    const ZERO: Self = Self { c: [0; 12], len: 0 };

    #[inline]
    fn constant(v: u64) -> Self {
        if v == 0 {
            Self::ZERO
        } else {
            let mut p = Self::ZERO;
            p.c[0] = v;
            p.len = 1;
            p
        }
    }

    #[inline]
    fn from_slice(s: &[u64]) -> Self {
        let mut p = Self::ZERO;
        p.c[..s.len()].copy_from_slice(s);
        p.len = s.len();
        p.trim();
        p
    }

    #[inline]
    fn trim(&mut self) {
        while self.len > 0 && self.c[self.len - 1] == 0 {
            self.len -= 1;
        }
    }

    #[inline]
    fn is_zero(&self) -> bool {
        self.len == 0
    }

    #[inline]
    fn deg(&self) -> usize {
        self.len.saturating_sub(1)
    }

    #[inline]
    fn lead(&self) -> u64 {
        if self.len == 0 {
            0
        } else {
            self.c[self.len - 1]
        }
    }
}

fn poly_add(p: u64, a: &Poly, b: &Poly, ops: &mut OpCount) -> Poly {
    let mut out = Poly::ZERO;
    let n = a.len.max(b.len);
    for i in 0..n {
        out.c[i] = fadd(p, a.c[i], b.c[i], ops);
    }
    out.len = n;
    out.trim();
    out
}

fn poly_sub(p: u64, a: &Poly, b: &Poly, ops: &mut OpCount) -> Poly {
    let mut out = Poly::ZERO;
    let n = a.len.max(b.len);
    for i in 0..n {
        out.c[i] = fsub(p, a.c[i], b.c[i], ops);
    }
    out.len = n;
    out.trim();
    out
}

fn poly_neg(p: u64, a: &Poly, ops: &mut OpCount) -> Poly {
    let mut out = *a;
    for i in 0..a.len {
        out.c[i] = fneg(p, a.c[i], ops);
    }
    out
}

fn poly_scale(p: u64, a: &Poly, s: u64, ops: &mut OpCount) -> Poly {
    if a.is_zero() || s == 0 {
        return Poly::ZERO;
    }
    let mut out = Poly::ZERO;
    for i in 0..a.len {
        out.c[i] = fmul(p, a.c[i], s, ops);
    }
    out.len = a.len;
    out.trim();
    out
}

fn poly_mul(p: u64, a: &Poly, b: &Poly, ops: &mut OpCount) -> Poly {
    if a.is_zero() || b.is_zero() {
        return Poly::ZERO;
    }
    let mut out = Poly::ZERO;
    out.len = a.len + b.len - 1;
    for i in 0..a.len {
        for j in 0..b.len {
            let prod = fmul(p, a.c[i], b.c[j], ops);
            out.c[i + j] = fadd(p, out.c[i + j], prod, ops);
        }
    }
    out.trim();
    out
}

fn poly_sqr(p: u64, a: &Poly, ops: &mut OpCount) -> Poly {
    if a.is_zero() {
        return Poly::ZERO;
    }
    let mut out = Poly::ZERO;
    out.len = 2 * a.len - 1;
    for i in 0..a.len {
        let sq = fsqr(p, a.c[i], ops);
        out.c[2 * i] = fadd(p, out.c[2 * i], sq, ops);
        for j in (i + 1)..a.len {
            let cross = fdbl(p, fmul(p, a.c[i], a.c[j], ops), ops);
            out.c[i + j] = fadd(p, out.c[i + j], cross, ops);
        }
    }
    out.trim();
    out
}

fn poly_divrem(p: u64, a: &Poly, b: &Poly, ops: &mut OpCount) -> (Poly, Poly) {
    assert!(!b.is_zero(), "division by zero polynomial");
    let mut r = *a;
    let mut q = Poly::ZERO;
    if a.len < b.len {
        return (q, r);
    }
    let db = b.deg();
    let monic = b.lead() == 1;
    let inv_lead = if monic { 1 } else { finv(p, b.lead(), ops) };
    q.len = a.len - b.len + 1;
    while r.len >= b.len && !r.is_zero() {
        let shift = r.deg() - db;
        let coef = if monic {
            r.lead()
        } else {
            fmul(p, r.lead(), inv_lead, ops)
        };
        q.c[shift] = coef;
        for j in 0..db {
            let t = fmul(p, coef, b.c[j], ops);
            r.c[shift + j] = fsub(p, r.c[shift + j], t, ops);
        }
        r.c[shift + db] = 0;
        r.trim();
    }
    q.trim();
    (q, r)
}

fn poly_monic(p: u64, a: &Poly, ops: &mut OpCount) -> Poly {
    if a.is_zero() || a.lead() == 1 {
        *a
    } else {
        let inv_l = finv(p, a.lead(), ops);
        poly_scale(p, a, inv_l, ops)
    }
}

/// Extended GCD `(g, s, t)` with `g` monic and `s*a + t*b = g`.
fn poly_xgcd(p: u64, a: &Poly, b: &Poly, ops: &mut OpCount) -> (Poly, Poly, Poly) {
    let mut r0 = *a;
    let mut r1 = *b;
    let mut s0 = Poly::constant(1);
    let mut s1 = Poly::ZERO;
    let mut t0 = Poly::ZERO;
    let mut t1 = Poly::constant(1);
    while !r1.is_zero() {
        let (q, r) = poly_divrem(p, &r0, &r1, ops);
        r0 = r1;
        r1 = r;
        let ns = poly_sub(p, &s0, &poly_mul(p, &q, &s1, ops), ops);
        s0 = s1;
        s1 = ns;
        let nt = poly_sub(p, &t0, &poly_mul(p, &q, &t1, ops), ops);
        t0 = t1;
        t1 = nt;
    }
    if r0.is_zero() || r0.lead() == 1 {
        return (r0, s0, t0);
    }
    let inv_l = finv(p, r0.lead(), ops);
    (
        poly_scale(p, &r0, inv_l, ops),
        poly_scale(p, &s0, inv_l, ops),
        poly_scale(p, &t0, inv_l, ops),
    )
}

/// Reduced Mumford divisor `[u(x), v(x)]` on `Jac(C_2)(F_p)`.
///
/// - `deg = 0`: `u(x) = 1`, `v(x) = 0` (identity).
/// - `deg = 1`: `u(x) = x + u[0]`, `v(x) = v[0]`.
/// - `deg = 2`: `u(x) = x^2 + u[1]*x + u[0]`, `v(x) = v[1]*x + v[0]`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct DivisorG2 {
    pub deg: u8,
    pub u: [u64; 2],
    pub v: [u64; 2],
}

impl DivisorG2 {
    pub const IDENTITY: Self = Self {
        deg: 0,
        u: [0, 0],
        v: [0, 0],
    };

    #[inline]
    pub const fn is_identity(&self) -> bool {
        self.deg == 0
    }
}

/// Smooth imaginary genus-2 hyperelliptic curve `C_2: y^2 = f_5(x)` over `F_p`,
/// where `f_5(x) = x^5 + f[4]*x^4 + f[3]*x^3 + f[2]*x^2 + f[1]*x + f[0]`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CurveG2 {
    pub p: u64,
    pub f: [u64; 6],
    /// Primitive 5th root of unity `omega^k mod p` when `f(x) = x^5 + a` and `p == 1 mod 5`.
    pub zeta5_powers: Option<[u64; 5]>,
}

impl CurveG2 {
    pub fn new(p: u64, f: [u64; 6]) -> Result<Self, String> {
        if p < 5 || !is_prime_u64(p) {
            return Err(format!("p={p} must be a prime >= 5"));
        }
        if f[5] != 1 {
            return Err("f_5(x) must be monic (f[5] == 1)".into());
        }
        if f.iter().any(|&c| c >= p) {
            return Err("curve coefficients must be reduced modulo p".into());
        }
        // Check squarefreeness gcd(f, f') == 1 so discriminant != 0 mod p.
        let mut ops = OpCount::ZERO;
        let fp = Poly::from_slice(&f);
        let mut df = Poly::ZERO;
        for i in 1..6 {
            df.c[i - 1] = ((i as u64 % p) * f[i]) % p;
        }
        df.len = 5;
        df.trim();
        let (g, _, _) = poly_xgcd(p, &fp, &df, &mut ops);
        if g.len != 1 {
            return Err("quintic f_5(x) is singular (disc(f_5) == 0 mod p)".into());
        }

        let is_cyclic = f[0] != 0 && f[1] == 0 && f[2] == 0 && f[3] == 0 && f[4] == 0;
        let zeta5_powers = if is_cyclic && p % 5 == 1 {
            let exp = (p - 1) / 5;
            let mut omega = 0u64;
            for g_cand in 2..p {
                let w = pow_uncounted(p, g_cand, exp);
                if w != 1 {
                    omega = w;
                    break;
                }
            }
            let w2 = (omega * omega) % p;
            let w3 = (w2 * omega) % p;
            let w4 = (w3 * omega) % p;
            Some([1, omega, w2, w3, w4])
        } else {
            None
        };

        Ok(Self { p, f, zeta5_powers })
    }

    pub fn cyclic_quintic(p: u64, a: u64) -> Result<Self, String> {
        if p % 5 != 1 {
            return Err(format!(
                "cyclic zeta_5 family requires p == 1 mod 5, got {p}"
            ));
        }
        Self::new(p, [a % p, 0, 0, 0, 0, 1])
    }

    #[inline]
    pub fn eval_f(&self, x: u64, ops: &mut OpCount) -> u64 {
        let p = self.p;
        let mut acc = 1u64; // f[5] == 1
        for i in (0..5).rev() {
            acc = fmul(p, acc, x, ops);
            if self.f[i] != 0 {
                acc = fadd(p, acc, self.f[i], ops);
            }
        }
        acc
    }

    #[inline]
    pub fn eval_f_uncounted(&self, x: u64) -> u64 {
        let p = self.p;
        let mut acc = 1u64;
        for i in (0..5).rev() {
            acc = ((acc as u128 * x as u128 + self.f[i] as u128) % (p as u128)) as u64;
        }
        acc
    }

    pub fn point_divisor(&self, x: u64, y: u64, ops: &mut OpCount) -> Option<DivisorG2> {
        let p = self.p;
        if x >= p || y >= p {
            return None;
        }
        let lhs = fsqr(p, y, ops);
        let rhs = self.eval_f(x, ops);
        if lhs != rhs {
            return None;
        }
        Some(DivisorG2 {
            deg: 1,
            u: [fneg(p, x, ops), 0],
            v: [y, 0],
        })
    }

    /// Counted validation that `d` is a well-formed reduced Mumford divisor on `Jac(C_2)(F_p)`.
    pub fn is_valid_divisor(&self, d: &DivisorG2, ops: &mut OpCount) -> bool {
        let p = self.p;
        match d.deg {
            0 => d.u == [0, 0] && d.v == [0, 0],
            1 => {
                if d.u[1] != 0 || d.v[1] != 0 || d.u[0] >= p || d.v[0] >= p {
                    return false;
                }
                let x = fneg(p, d.u[0], ops);
                let y2 = fsqr(p, d.v[0], ops);
                y2 == self.eval_f(x, ops)
            }
            2 => {
                if d.u[0] >= p || d.u[1] >= p || d.v[0] >= p || d.v[1] >= p {
                    return false;
                }
                let (u, v) = self.unpack_polys(d);
                let fp = Poly::from_slice(&self.f);
                let v2 = poly_sqr(p, &v, ops);
                let diff = poly_sub(p, &fp, &v2, ops);
                let (_, rem) = poly_divrem(p, &diff, &u, ops);
                rem.is_zero()
            }
            _ => false,
        }
    }

    #[inline]
    pub fn negate(&self, d: &DivisorG2, ops: &mut OpCount) -> DivisorG2 {
        let p = self.p;
        match d.deg {
            0 => DivisorG2::IDENTITY,
            1 => DivisorG2 {
                deg: 1,
                u: d.u,
                v: [fneg(p, d.v[0], ops), 0],
            },
            2 => DivisorG2 {
                deg: 2,
                u: d.u,
                v: [fneg(p, d.v[0], ops), fneg(p, d.v[1], ops)],
            },
            _ => unreachable!(),
        }
    }

    /// Apply `[zeta_5^k]: (x, y) -> (omega^k x, y)` on `y^2 = x^5 + a`.
    #[inline]
    pub fn apply_zeta5(&self, d: &DivisorG2, k: usize, ops: &mut OpCount) -> DivisorG2 {
        let k = k % 5;
        if k == 0 || d.is_identity() {
            return *d;
        }
        let w = self
            .zeta5_powers
            .expect("apply_zeta5 requires cyclic quintic over p == 1 mod 5");
        let p = self.p;
        match d.deg {
            1 => DivisorG2 {
                deg: 1,
                u: [fmul(p, d.u[0], w[k], ops), 0],
                v: d.v,
            },
            2 => {
                let w_k = w[k];
                let w_2k = w[(2 * k) % 5];
                let w_inv_k = w[5 - k];
                DivisorG2 {
                    deg: 2,
                    u: [fmul(p, d.u[0], w_2k, ops), fmul(p, d.u[1], w_k, ops)],
                    v: [d.v[0], fmul(p, d.v[1], w_inv_k, ops)],
                }
            }
            _ => DivisorG2::IDENTITY,
        }
    }

    fn unpack_polys(&self, d: &DivisorG2) -> (Poly, Poly) {
        match d.deg {
            0 => (Poly::constant(1), Poly::ZERO),
            1 => (Poly::from_slice(&[d.u[0], 1]), Poly::from_slice(&[d.v[0]])),
            2 => (
                Poly::from_slice(&[d.u[0], d.u[1], 1]),
                Poly::from_slice(&[d.v[0], d.v[1]]),
            ),
            _ => unreachable!(),
        }
    }

    fn pack_polys(&self, u: &Poly, v: &Poly) -> DivisorG2 {
        debug_assert!(u.lead() == 1 && u.deg() <= 2);
        debug_assert!(v.is_zero() || v.deg() < u.deg());
        let deg = u.deg() as u8;
        let mut out = DivisorG2 {
            deg,
            ..DivisorG2::IDENTITY
        };
        for i in 0..(deg as usize) {
            out.u[i] = u.c[i];
        }
        for i in 0..v.len {
            out.v[i] = v.c[i];
        }
        out
    }

    /// Generic Cantor composition and reduction on `Jac(C_2)(F_p)`.
    pub fn cantor_add(&self, d1: &DivisorG2, d2: &DivisorG2, ops: &mut OpCount) -> DivisorG2 {
        if d1.is_identity() {
            return *d2;
        }
        if d2.is_identity() {
            return *d1;
        }
        let p = self.p;
        let (u1, v1) = self.unpack_polys(d1);
        let (u2, v2) = self.unpack_polys(d2);
        let fp = Poly::from_slice(&self.f);

        let (g1, e1, e2) = poly_xgcd(p, &u1, &u2, ops);
        let (mut u, mut v) = if g1.len == 1 {
            let u = poly_mul(p, &u1, &u2, ops);
            let dv = poly_sub(p, &v2, &v1, ops);
            let e1_u1 = poly_mul(p, &e1, &u1, ops);
            let t = poly_mul(p, &e1_u1, &dv, ops);
            let v_sum = poly_add(p, &v1, &t, ops);
            let (_, v_rem) = poly_divrem(p, &v_sum, &u, ops);
            (u, v_rem)
        } else {
            let v_sum12 = poly_add(p, &v1, &v2, ops);
            let (d, c1, c2) = poly_xgcd(p, &g1, &v_sum12, ops);
            let s1 = poly_mul(p, &c1, &e1, ops);
            let s2 = poly_mul(p, &c1, &e2, ops);
            let u12 = poly_mul(p, &u1, &u2, ops);
            let d2_poly = poly_sqr(p, &d, ops);
            let (u_q, u_r) = poly_divrem(p, &u12, &d2_poly, ops);
            debug_assert!(u_r.is_zero());
            let t1 = poly_mul(p, &poly_mul(p, &s1, &u1, ops), &v2, ops);
            let t2 = poly_mul(p, &poly_mul(p, &s2, &u2, ops), &v1, ops);
            let v1v2_f = poly_add(p, &poly_mul(p, &v1, &v2, ops), &fp, ops);
            let t3 = poly_mul(p, &c2, &v1v2_f, ops);
            let num = poly_add(p, &poly_add(p, &t1, &t2, ops), &t3, ops);
            let (v_q, v_r) = poly_divrem(p, &num, &d, ops);
            debug_assert!(v_r.is_zero());
            let (_, v_rem) = poly_divrem(p, &v_q, &u_q, ops);
            (u_q, v_rem)
        };

        while u.deg() > 2 {
            let v2 = poly_sqr(p, &v, ops);
            let num = poly_sub(p, &fp, &v2, ops);
            let (u_next, rem) = poly_divrem(p, &num, &u, ops);
            debug_assert!(rem.is_zero());
            let u_monic = poly_monic(p, &u_next, ops);
            let neg_v = poly_neg(p, &v, ops);
            let (_, v_next) = poly_divrem(p, &neg_v, &u_monic, ops);
            u = u_monic;
            v = v_next;
        }
        self.pack_polys(&u, &v)
    }

    pub fn cantor_scalar_mul(&self, base: &DivisorG2, mut k: u64, ops: &mut OpCount) -> DivisorG2 {
        if k == 0 || base.is_identity() {
            return DivisorG2::IDENTITY;
        }
        let mut acc = DivisorG2::IDENTITY;
        let mut cur = *base;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.cantor_add(&acc, &cur, ops);
            }
            k >>= 1;
            if k > 0 {
                cur = self.cantor_add(&cur, &cur, ops);
            }
        }
        acc
    }

    /// Lead G2-L2: Explicit affine Harley chord-and-tangent genus-2 addition.
    ///
    /// Uses a single combined field inversion `(r * s'_1)^{-1}` in the generic
    /// degree-2 + degree-2 case (`~97-99%` of random pairs), with exact fallback
    /// to Cantor on non-generic edge cases (`deg < 2`, `gcd(u1, u2) != 1`, or `s'_1 == 0`).
    pub fn harley_add(&self, d1: &DivisorG2, d2: &DivisorG2, ops: &mut OpCount) -> DivisorG2 {
        if d1.deg != 2 || d2.deg != 2 {
            return self.cantor_add(d1, d2, ops);
        }
        if d1 == d2 {
            return self.harley_double(d1, ops);
        }
        let p = self.p;
        let (u10, u11) = (d1.u[0], d1.u[1]);
        let (v10, v11) = (d1.v[0], d1.v[1]);
        let (u20, u21) = (d2.u[0], d2.u[1]);
        let (v20, v21) = (d2.v[0], d2.v[1]);

        let i1 = fsub(p, u21, u11, ops);
        let z0 = fsub(p, u10, u20, ops);
        let i0 = fadd(p, z0, fmul(p, i1, u21, ops), ops);
        let i1_sq = fsqr(p, i1, ops);
        let r = fadd(p, fmul(p, i0, z0, ops), fmul(p, i1_sq, u20, ops), ops);
        if r == 0 {
            return self.cantor_add(d1, d2, ops);
        }

        let w1 = fsub(p, v21, v11, ops);
        let w0 = fsub(p, v20, v10, ops);
        let p0 = fmul(p, i0, w0, ops);
        let p1 = fmul(p, i1, w1, ops);
        let p01 = fsub(
            p,
            fsub(
                p,
                fmul(p, fadd(p, i0, i1, ops), fadd(p, w0, w1, ops), ops),
                p0,
                ops,
            ),
            p1,
            ops,
        );
        let s1p = fsub(p, p01, fmul(p, p1, u21, ops), ops);
        let s0p = fsub(p, p0, fmul(p, p1, u20, ops), ops);
        if s1p == 0 {
            return self.cantor_add(d1, d2, ops);
        }

        let den = fmul(p, r, s1p, ops);
        let inv_den = finv(p, den, ops);
        self.harley_finish_add(d1, d2, r, s1p, s0p, inv_den, ops)
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn harley_finish_add(
        &self,
        d1: &DivisorG2,
        d2: &DivisorG2,
        r: u64,
        s1p: u64,
        s0p: u64,
        inv_den: u64,
        ops: &mut OpCount,
    ) -> DivisorG2 {
        let p = self.p;
        let (u10, u11) = (d1.u[0], d1.u[1]);
        let (v10, v11) = (d1.v[0], d1.v[1]);
        let (u20, u21) = (d2.u[0], d2.u[1]);

        let inv_r = fmul(p, inv_den, s1p, ops);
        let inv_s1p = fmul(p, inv_den, r, ops);
        let s1 = fmul(p, s1p, inv_r, ops);
        let c = fmul(p, r, inv_s1p, ops);
        let m0 = fmul(p, s0p, inv_s1p, ops);

        let c2 = fsqr(p, c, ops);
        let two_m0 = fdbl(p, m0, ops);
        let u31 = fsub(p, fsub(p, fadd(p, two_m0, u11, ops), u21, ops), c2, ops);

        let k2 = fadd(p, m0, u11, ops);
        let k2_sq = fsqr(p, k2, ops);
        let m0_u11 = fmul(p, m0, u11, ops);
        let c_v11 = fmul(p, c, v11, ops);
        let mid = fdbl(p, fadd(p, fadd(p, m0_u11, u10, ops), c_v11, ops), ops);
        let f4 = self.f[4];
        let p4 = if f4 == 0 {
            fadd(p, k2_sq, mid, ops)
        } else {
            fsub(p, fadd(p, k2_sq, mid, ops), fmul(p, c2, f4, ops), ops)
        };
        let u_sum1 = fadd(p, u11, u21, ops);
        let u11_u21 = fmul(p, u11, u21, ops);
        let u_prod2 = fadd(p, fadd(p, u10, u20, ops), u11_u21, ops);
        let u30 = fsub(p, fsub(p, p4, fmul(p, u_sum1, u31, ops), ops), u_prod2, ops);

        let k1 = fadd(p, m0_u11, u10, ops);
        let k0 = fmul(p, m0, u10, ops);
        let q1 = fsub(p, k2, u31, ops);
        let rem1 = fsub(p, fsub(p, k1, u30, ops), fmul(p, q1, u31, ops), ops);
        let rem0 = fsub(p, k0, fmul(p, q1, u30, ops), ops);
        let v31 = fneg(p, fadd(p, fmul(p, s1, rem1, ops), v11, ops), ops);
        let v30 = fneg(p, fadd(p, fmul(p, s1, rem0, ops), v10, ops), ops);

        DivisorG2 {
            deg: 2,
            u: [u30, u31],
            v: [v30, v31],
        }
    }

    /// Lead G2-L2: Explicit affine Harley tangent genus-2 doubling (`2 * d1`).
    pub fn harley_double(&self, d1: &DivisorG2, ops: &mut OpCount) -> DivisorG2 {
        if d1.deg != 2 {
            return self.cantor_add(d1, d1, ops);
        }
        let p = self.p;
        let (u10, u11) = (d1.u[0], d1.u[1]);
        let (v10, v11) = (d1.v[0], d1.v[1]);

        let tv1 = fdbl(p, v11, ops);
        let tv0 = fdbl(p, v10, ops);
        let i1 = fneg(p, tv1, ops);
        let i0 = fadd(p, tv0, fmul(p, i1, u11, ops), ops);
        let i1_sq = fsqr(p, i1, ops);
        let r = fadd(p, fmul(p, i0, tv0, ops), fmul(p, i1_sq, u10, ops), ops);
        if r == 0 {
            return self.cantor_add(d1, d1, ops);
        }

        // Exact quotient q(x) = (f_5 - v1^2) / u1 reduced modulo u1:
        let q2 = fsub(p, self.f[4], u11, ops);
        let q1 = fsub(p, fsub(p, self.f[3], u10, ops), fmul(p, u11, q2, ops), ops);
        let f2_m_v11sq = fsub(p, self.f[2], fsqr(p, v11, ops), ops);
        let q0 = fsub(
            p,
            fsub(p, f2_m_v11sq, fmul(p, u10, q2, ops), ops),
            fmul(p, u11, q1, ops),
            ops,
        );
        let t = fsub(p, q2, u11, ops);
        let k1 = fsub(p, fsub(p, q1, u10, ops), fmul(p, t, u11, ops), ops);
        let k0 = fsub(p, q0, fmul(p, t, u10, ops), ops);

        let p0 = fmul(p, i0, k0, ops);
        let p1 = fmul(p, i1, k1, ops);
        let p01 = fsub(
            p,
            fsub(
                p,
                fmul(p, fadd(p, i0, i1, ops), fadd(p, k0, k1, ops), ops),
                p0,
                ops,
            ),
            p1,
            ops,
        );
        let s1p = fsub(p, p01, fmul(p, p1, u11, ops), ops);
        let s0p = fsub(p, p0, fmul(p, p1, u10, ops), ops);
        if s1p == 0 {
            return self.cantor_add(d1, d1, ops);
        }

        let den = fmul(p, r, s1p, ops);
        let inv_den = finv(p, den, ops);
        self.harley_finish_add(d1, d1, r, s1p, s0p, inv_den, ops)
    }

    pub fn harley_scalar_mul(&self, base: &DivisorG2, mut k: u64, ops: &mut OpCount) -> DivisorG2 {
        if k == 0 || base.is_identity() {
            return DivisorG2::IDENTITY;
        }
        let mut acc = DivisorG2::IDENTITY;
        let mut cur = *base;
        while k > 0 {
            if (k & 1) == 1 {
                acc = if acc.is_identity() {
                    cur
                } else {
                    self.harley_add(&acc, &cur, ops)
                };
            }
            k >>= 1;
            if k > 0 {
                cur = self.harley_double(&cur, ops);
            }
        }
        acc
    }

    /// Lead G2-L2: `W`-lane parallel Harley addition batch-inverting `W` denominators
    /// in `1 finv + 3*(W - 1) fmul` via Montgomery's trick.
    pub fn harley_batch_add_inplace(
        &self,
        states: &mut [DivisorG2],
        jumps: &[DivisorG2],
        ops: &mut OpCount,
    ) {
        assert_eq!(states.len(), jumps.len());
        let w = states.len();
        if w == 0 {
            return;
        }
        let p = self.p;
        let mut rs = vec![0u64; w];
        let mut s1ps = vec![0u64; w];
        let mut s0ps = vec![0u64; w];
        let mut dens = vec![0u64; w];
        let mut inv_dens = vec![0u64; w];

        for lane in 0..w {
            let d1 = &states[lane];
            let d2 = &jumps[lane];
            if d1.deg != 2 || d2.deg != 2 || d1 == d2 {
                continue;
            }
            let (u10, u11) = (d1.u[0], d1.u[1]);
            let (v10, v11) = (d1.v[0], d1.v[1]);
            let (u20, u21) = (d2.u[0], d2.u[1]);
            let (v20, v21) = (d2.v[0], d2.v[1]);

            let i1 = fsub(p, u21, u11, ops);
            let z0 = fsub(p, u10, u20, ops);
            let i0 = fadd(p, z0, fmul(p, i1, u21, ops), ops);
            let i1_sq = fsqr(p, i1, ops);
            let r = fadd(p, fmul(p, i0, z0, ops), fmul(p, i1_sq, u20, ops), ops);
            if r == 0 {
                continue;
            }

            let w1 = fsub(p, v21, v11, ops);
            let w0 = fsub(p, v20, v10, ops);
            let p0 = fmul(p, i0, w0, ops);
            let p1 = fmul(p, i1, w1, ops);
            let p01 = fsub(
                p,
                fsub(
                    p,
                    fmul(p, fadd(p, i0, i1, ops), fadd(p, w0, w1, ops), ops),
                    p0,
                    ops,
                ),
                p1,
                ops,
            );
            let s1p = fsub(p, p01, fmul(p, p1, u21, ops), ops);
            let s0p = fsub(p, p0, fmul(p, p1, u20, ops), ops);
            if s1p == 0 {
                continue;
            }

            rs[lane] = r;
            s1ps[lane] = s1p;
            s0ps[lane] = s0p;
            dens[lane] = fmul(p, r, s1p, ops);
        }

        batch_inv(p, &dens, &mut inv_dens, ops);

        for lane in 0..w {
            if dens[lane] != 0 {
                let d1 = states[lane];
                let d2 = &jumps[lane];
                states[lane] = self.harley_finish_add(
                    &d1,
                    d2,
                    rs[lane],
                    s1ps[lane],
                    s0ps[lane],
                    inv_dens[lane],
                    ops,
                );
            } else {
                let d1 = states[lane];
                let d2 = &jumps[lane];
                states[lane] = if &d1 == d2 {
                    self.harley_double(&d1, ops)
                } else {
                    self.cantor_add(&d1, d2, ops)
                };
            }
        }
    }

    /// Sample a deterministic random reduced divisor on `Jac(C_2)(F_p)` by summing 2 random affine points.
    pub fn random_divisor_uncounted(&self, rng: &mut Rng64) -> DivisorG2 {
        let p = self.p;
        let mut ops = OpCount::ZERO;
        let mut d = DivisorG2::IDENTITY;
        let mut placed = 0;
        while placed < 2 {
            let x = rng.gen_range(p);
            let y2 = self.eval_f_uncounted(x);
            let Some(s) = sqrt_uncounted(p, y2) else {
                continue;
            };
            let y = if (rng.next_u64() & 1) == 1 && s != 0 {
                p - s
            } else {
                s
            };
            let pt = self.point_divisor(x, y, &mut ops).expect("valid point");
            d = self.cantor_add(&d, &pt, &mut ops);
            placed += 1;
        }
        d
    }

    /// Exact point count `N_1 = #C_2(F_p)` (including the single point at infinity).
    pub fn count_points_fp(&self) -> u64 {
        let p = self.p;
        let mut is_sq = vec![false; p as usize];
        for y in 1..=((p - 1) / 2) {
            is_sq[((y * y) % p) as usize] = true;
        }
        let mut n1 = 1u64;
        for x in 0..p {
            let y2 = self.eval_f_uncounted(x);
            if y2 == 0 {
                n1 += 1;
            } else if is_sq[y2 as usize] {
                n1 += 2;
            }
        }
        n1
    }

    /// Exact point count `N_2 = #C_2(F_{p^2})` via `F_p[sqrt(nu)]` enumeration.
    pub fn count_points_fp2(&self) -> u64 {
        let p = self.p;
        let mut is_sq = vec![false; p as usize];
        for y in 1..=((p - 1) / 2) {
            is_sq[((y * y) % p) as usize] = true;
        }
        let nu = (2..p)
            .find(|&a| !is_sq[a as usize])
            .expect("quadratic non-residue exists");
        let half = (p - 1) / 2;
        let nu_b: Vec<u64> = (0..=half).map(|b| (nu * b) % p).collect();

        let mut n2 = 1u64;
        for a in 0..p {
            for b in 0..=half {
                let mut ra = 1u64;
                let mut rb = 0u64;
                let nb_val = nu_b[b as usize];
                for i in (0..5).rev() {
                    let na = (ra * a + rb * nb_val + self.f[i]) % p;
                    let nb = (ra * b + rb * a) % p;
                    ra = na;
                    rb = nb;
                }
                let weight = if b == 0 { 1 } else { 2 };
                if ra == 0 && rb == 0 {
                    n2 += weight;
                } else {
                    let norm = (ra * ra + p - (nu * ((rb * rb) % p)) % p) % p;
                    if is_sq[norm as usize] {
                        n2 += 2 * weight;
                    }
                }
            }
        }
        n2
    }

    /// Certified exact Jacobian order `#J(C_2)(F_p)` from `(N_1, N_2)` via Weil's
    /// `L`-polynomial `L(1) = 1 + p^2 + (p + 1)*a_1 + a_2 = (N_1^2 + N_2)/2 - p`,
    /// verified against 16 random divisors `[#J] D == 0`.
    pub fn certified_jacobian_order(&self) -> Result<(u64, u64, u64), String> {
        let p = self.p as i128;
        let n1 = self.count_points_fp() as i128;
        let n2 = self.count_points_fp2() as i128;

        let a1 = n1 - (p + 1);
        let num_a2 = a1 * a1 + n2 - (p * p + 1);
        if num_a2 % 2 != 0 {
            return Err("Newton integrality check failed on L-polynomial".into());
        }
        let a2 = num_a2 / 2;
        let order_weil = 1 + p * p + (p + 1) * a1 + a2;
        let order_closed = (n1 * n1 + n2) / 2 - p;
        if order_weil != order_closed || order_weil <= 0 {
            return Err("inconsistent Jacobian order formula".into());
        }
        let order = order_weil as u64;

        // Annihilation certificate on 16 deterministic random divisors.
        let mut rng = Rng64::new(self.p ^ 0x517C_C1B7_2722_0A95);
        let mut ops = OpCount::ZERO;
        for _ in 0..16 {
            let d = self.random_divisor_uncounted(&mut rng);
            if !self.cantor_scalar_mul(&d, order, &mut ops).is_identity() {
                return Err(format!("divisor failed [#J] D == 0 check for #J = {order}"));
            }
        }
        Ok((order, n1 as u64, n2 as u64))
    }
}

/// Find a general quintic `y^2 = f_5(x)` over `F_p` with certified prime subgroup `r | #J`
/// (`#J = h * r`, `h <= max_cofactor`, `gcd(h, r) == 1`, `r > 5`).
pub fn find_general_curve_with_prime_subgroup(
    p: u64,
    seed: u64,
    max_cofactor: u64,
) -> Result<(CurveG2, u64, u64, u64), String> {
    let mut rng = Rng64::new(seed ^ p.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    for _ in 0..512 {
        let f = [
            rng.gen_range(p),
            rng.gen_range(p),
            rng.gen_range(p),
            rng.gen_range(p),
            rng.gen_range(p),
            1,
        ];
        let Ok(curve) = CurveG2::new(p, f) else {
            continue;
        };
        let Ok((order, _, _)) = curve.certified_jacobian_order() else {
            continue;
        };
        for r in prime_factors_desc(order) {
            let h = order / r;
            if r > 5 && h <= max_cofactor && gcd_u64(h, r) == 1 {
                return Ok((curve, order, h, r));
            }
        }
    }
    Err(format!(
        "no general quintic found at p={p} with cofactor <= {max_cofactor}"
    ))
}

/// Find a cyclic quintic `y^2 = x^5 + a` over `F_p` (`p == 1 mod 5`) with certified
/// prime subgroup `r | #J` (`r > 5`, `r == 1 mod 5`, `gcd(h, r) == 1`).
pub fn find_cyclic_quintic_with_prime_subgroup(
    p: u64,
    seed: u64,
) -> Result<(CurveG2, u64, u64, u64), String> {
    if p % 5 != 1 {
        return Err(format!("p={p} is not 1 mod 5"));
    }
    let start = (seed % (p - 1)) + 1;
    let mut best: Option<(CurveG2, u64, u64, u64)> = None;
    for offset in 0..(p - 1) {
        let a = ((start - 1 + offset) % (p - 1)) + 1;
        let Ok(curve) = CurveG2::cyclic_quintic(p, a) else {
            continue;
        };
        let Ok((order, _, _)) = curve.certified_jacobian_order() else {
            continue;
        };
        for r in prime_factors_desc(order) {
            let h = order / r;
            if r > 5 && r % 5 == 1 && gcd_u64(h, r) == 1 {
                if h <= 5 {
                    return Ok((curve, order, h, r));
                }
                if best.as_ref().is_none_or(|b| r > b.3) {
                    best = Some((curve.clone(), order, h, r));
                }
            }
        }
    }
    best.ok_or_else(|| format!("no cyclic quintic subgroup found at p={p}"))
}

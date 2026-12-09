//! Prime-field `F_p` arithmetic, exact operation counters (`fmul`, `fsqr`,
//! `fadd`, `finv`, `FPM = fmul + fsqr + 10*finv`), Montgomery batch inversion,
//! and stack-allocated polynomial algebra for Genus-8 Mumford arithmetic.

use core::cell::Cell;

/// Maximum polynomial capacity on the stack (`deg <= 35`; Genus-8 Cantor
/// composition produces intermediates of degree at most `4g - 2 = 30`).
pub const POLY_CAP: usize = 36;

/// Exact field-operation ledger.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub fmul: u64,
    pub fsqr: u64,
    pub fadd: u64,
    pub finv: u64,
}

impl OpCounter {
    #[inline]
    pub const fn fpm(&self) -> u64 {
        self.fmul + self.fsqr + 10 * self.finv
    }

    #[inline]
    pub fn add_assign(&mut self, rhs: Self) {
        self.fmul += rhs.fmul;
        self.fsqr += rhs.fsqr;
        self.fadd += rhs.fadd;
        self.finv += rhs.finv;
    }

    #[inline]
    pub fn delta_since(self, earlier: Self) -> Self {
        Self {
            fmul: self.fmul.saturating_sub(earlier.fmul),
            fsqr: self.fsqr.saturating_sub(earlier.fsqr),
            fadd: self.fadd.saturating_sub(earlier.fadd),
            finv: self.finv.saturating_sub(earlier.finv),
        }
    }
}

/// Prime field `F_p` (`3 <= p < 2^31`) with interior-mutable operation counter.
#[derive(Clone, Debug)]
pub struct Fp {
    pub p: u64,
    ops: Cell<OpCounter>,
}

impl Fp {
    pub const fn new(p: u64) -> Self {
        Self {
            p,
            ops: Cell::new(OpCounter {
                fmul: 0,
                fsqr: 0,
                fadd: 0,
                finv: 0,
            }),
        }
    }

    #[inline]
    pub fn ops(&self) -> OpCounter {
        self.ops.get()
    }

    #[inline]
    pub fn reset_ops(&self) {
        self.ops.set(OpCounter::default());
    }

    #[inline]
    pub fn charge(&self, extra: OpCounter) {
        let mut c = self.ops.get();
        c.add_assign(extra);
        self.ops.set(c);
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let mut c = self.ops.get();
        c.fadd += 1;
        self.ops.set(c);
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        let mut c = self.ops.get();
        c.fadd += 1;
        self.ops.set(c);
        if a >= b {
            a - b
        } else {
            self.p + a - b
        }
    }

    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            let mut c = self.ops.get();
            c.fadd += 1;
            self.ops.set(c);
            self.p - a
        }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        let mut c = self.ops.get();
        c.fmul += 1;
        self.ops.set(c);
        ((u128::from(a) * u128::from(b)) % u128::from(self.p)) as u64
    }

    #[inline]
    pub fn sqr(&self, a: u64) -> u64 {
        let mut c = self.ops.get();
        c.fsqr += 1;
        self.ops.set(c);
        ((u128::from(a) * u128::from(a)) % u128::from(self.p)) as u64
    }

    #[inline]
    pub fn inv(&self, a: u64) -> u64 {
        assert!(a != 0, "Fp::inv(0)");
        let mut c = self.ops.get();
        c.finv += 1;
        self.ops.set(c);
        inv_mod_u64_uncounted(a, self.p)
    }

    pub fn pow(&self, mut base: u64, mut exp: u64) -> u64 {
        let mut acc = 1u64;
        base %= self.p;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base);
            }
        }
        acc
    }

    /// Counted Legendre symbol in `{-1, 0, 1}`.
    pub fn legendre(&self, a: u64) -> i8 {
        let r = a % self.p;
        if r == 0 {
            return 0;
        }
        let e = self.pow(r, (self.p - 1) / 2);
        if e == 1 {
            1
        } else {
            -1
        }
    }

    /// Counted Tonelli-Shanks square root in `F_p`.
    pub fn sqrt(&self, a: u64) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        if self.legendre(a) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.pow(a, self.p.div_ceil(4)));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while pow_mod_u64_uncounted(z, (self.p - 1) / 2, self.p) != self.p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, q.div_ceil(2));
        while t != 1 {
            let mut i = 0u32;
            let mut tt = t;
            while tt != 1 {
                tt = self.sqr(tt);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b);
            }
            m = i;
            c = self.sqr(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }

    /// Montgomery batch inversion: inverts every non-zero entry of `vals`
    /// in `1 finv + 3*(k - 1) fmul` (zeros map to `0`).
    pub fn batch_inv(&self, vals: &[u64], out: &mut [u64]) {
        assert_eq!(vals.len(), out.len());
        let mut prefix = 1u64;
        let mut nz_count = 0usize;
        for (i, &v) in vals.iter().enumerate() {
            if v == 0 {
                out[i] = 0;
            } else {
                out[i] = prefix;
                prefix = if nz_count == 0 {
                    v
                } else {
                    self.mul(prefix, v)
                };
                nz_count += 1;
            }
        }
        if nz_count == 0 {
            return;
        }
        let mut inv_acc = self.inv(prefix);
        let mut seen = 0usize;
        for i in (0..vals.len()).rev() {
            let v = vals[i];
            if v != 0 {
                seen += 1;
                if seen == nz_count {
                    out[i] = inv_acc;
                } else {
                    let prev_pref = out[i];
                    out[i] = self.mul(inv_acc, prev_pref);
                    inv_acc = self.mul(inv_acc, v);
                }
            }
        }
    }
}

#[inline]
pub fn pow_mod_u64_uncounted(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    a %= p;
    while e > 0 {
        if (e & 1) == 1 {
            r = ((u128::from(r) * u128::from(a)) % u128::from(p)) as u64;
        }
        e >>= 1;
        if e > 0 {
            a = ((u128::from(a) * u128::from(a)) % u128::from(p)) as u64;
        }
    }
    r
}

#[inline]
pub fn inv_mod_u64_uncounted(a: u64, p: u64) -> u64 {
    let mut r0 = p as i128;
    let mut r1 = (a % p) as i128;
    let mut t0 = 0i128;
    let mut t1 = 1i128;
    while r1 != 0 {
        let q = r0 / r1;
        let r2 = r0 - q * r1;
        r0 = r1;
        r1 = r2;
        let t2 = t0 - q * t1;
        t0 = t1;
        t1 = t2;
    }
    debug_assert_eq!(r0, 1, "inv_mod_u64_uncounted: gcd != 1");
    t0.rem_euclid(p as i128) as u64
}

pub fn sqrt_mod_u64_uncounted(a: u64, p: u64) -> Option<u64> {
    let f = Fp::new(p);
    f.sqrt(a)
}

/// Stack polynomial over `F_p` (`c[i]` is coefficient of `x^i`, `n` active length).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Poly {
    pub c: [u64; POLY_CAP],
    pub n: usize,
}

impl Default for Poly {
    fn default() -> Self {
        Self::ZERO
    }
}

impl Poly {
    pub const ZERO: Self = Self {
        c: [0; POLY_CAP],
        n: 0,
    };

    #[inline]
    pub fn constant(v: u64) -> Self {
        if v == 0 {
            Self::ZERO
        } else {
            let mut p = Self::ZERO;
            p.c[0] = v;
            p.n = 1;
            p
        }
    }

    #[inline]
    pub fn x_poly() -> Self {
        let mut p = Self::ZERO;
        p.c[1] = 1;
        p.n = 2;
        p
    }

    #[inline]
    pub fn monic_linear(p_mod: u64, root: u64) -> Self {
        let mut q = Self::ZERO;
        q.c[0] = if root == 0 { 0 } else { p_mod - (root % p_mod) };
        q.c[1] = 1;
        q.n = 2;
        q
    }

    #[inline]
    pub fn monic_quadratic(q0: u64, q1: u64) -> Self {
        let mut q = Self::ZERO;
        q.c[0] = q0;
        q.c[1] = q1;
        q.c[2] = 1;
        q.n = 3;
        q
    }

    pub fn from_slice(s: &[u64]) -> Self {
        assert!(s.len() <= POLY_CAP, "Poly::from_slice exceeds POLY_CAP");
        let mut q = Self::ZERO;
        q.c[..s.len()].copy_from_slice(s);
        q.n = s.len();
        q.trim();
        q
    }

    #[inline]
    pub fn trim(&mut self) {
        while self.n > 0 && self.c[self.n - 1] == 0 {
            self.n -= 1;
        }
    }

    #[inline]
    pub const fn is_zero(&self) -> bool {
        self.n == 0
    }

    #[inline]
    pub const fn deg(&self) -> usize {
        self.n.saturating_sub(1)
    }

    #[inline]
    pub const fn lead(&self) -> u64 {
        if self.n == 0 {
            0
        } else {
            self.c[self.n - 1]
        }
    }
}

impl Fp {
    pub fn poly_add(&self, a: &Poly, b: &Poly) -> Poly {
        let len = a.n.max(b.n);
        let mut out = Poly::ZERO;
        out.n = len;
        for i in 0..len {
            let av = if i < a.n { a.c[i] } else { 0 };
            let bv = if i < b.n { b.c[i] } else { 0 };
            out.c[i] = self.add(av, bv);
        }
        out.trim();
        out
    }

    pub fn poly_sub(&self, a: &Poly, b: &Poly) -> Poly {
        let len = a.n.max(b.n);
        let mut out = Poly::ZERO;
        out.n = len;
        for i in 0..len {
            let av = if i < a.n { a.c[i] } else { 0 };
            let bv = if i < b.n { b.c[i] } else { 0 };
            out.c[i] = self.sub(av, bv);
        }
        out.trim();
        out
    }

    pub fn poly_neg(&self, a: &Poly) -> Poly {
        let mut out = Poly::ZERO;
        out.n = a.n;
        for i in 0..a.n {
            out.c[i] = self.neg(a.c[i]);
        }
        out.trim();
        out
    }

    pub fn poly_scale(&self, a: &Poly, s: u64) -> Poly {
        if a.is_zero() || s == 0 {
            return Poly::ZERO;
        }
        if s == 1 {
            return *a;
        }
        let mut out = Poly::ZERO;
        out.n = a.n;
        for i in 0..a.n {
            out.c[i] = self.mul(a.c[i], s);
        }
        out.trim();
        out
    }

    pub fn poly_mul(&self, a: &Poly, b: &Poly) -> Poly {
        if a.is_zero() || b.is_zero() {
            return Poly::ZERO;
        }
        let len = a.n + b.n - 1;
        assert!(len <= POLY_CAP, "poly_mul overflow: len={len}");
        let mut out = Poly::ZERO;
        out.n = len;
        for i in 0..a.n {
            let ai = a.c[i];
            if ai == 0 {
                continue;
            }
            for j in 0..b.n {
                let prod = self.mul(ai, b.c[j]);
                out.c[i + j] = self.add(out.c[i + j], prod);
            }
        }
        out.trim();
        out
    }

    pub fn poly_sqr(&self, a: &Poly) -> Poly {
        if a.is_zero() {
            return Poly::ZERO;
        }
        let len = 2 * a.n - 1;
        assert!(len <= POLY_CAP, "poly_sqr overflow: len={len}");
        let mut out = Poly::ZERO;
        out.n = len;
        for i in 0..a.n {
            let sq = self.sqr(a.c[i]);
            out.c[2 * i] = self.add(out.c[2 * i], sq);
            for j in (i + 1)..a.n {
                let cross = self.mul(a.c[i], a.c[j]);
                let two_cross = self.add(cross, cross);
                out.c[i + j] = self.add(out.c[i + j], two_cross);
            }
        }
        out.trim();
        out
    }

    pub fn poly_divrem(&self, a: &Poly, b: &Poly) -> (Poly, Poly) {
        assert!(!b.is_zero(), "poly_divrem by zero");
        if a.n < b.n {
            return (Poly::ZERO, *a);
        }
        let mut r = *a;
        let mut q = Poly::ZERO;
        q.n = a.n - b.n + 1;
        let b_deg = b.deg();
        let inv_lead = if b.lead() == 1 { 1 } else { self.inv(b.lead()) };
        while !r.is_zero() && r.n >= b.n {
            let shift = r.deg() - b_deg;
            let coef = if inv_lead == 1 {
                r.lead()
            } else {
                self.mul(r.lead(), inv_lead)
            };
            q.c[shift] = coef;
            r.c[shift + b_deg] = 0;
            for i in 0..b_deg {
                if b.c[i] != 0 {
                    let sub_v = self.mul(coef, b.c[i]);
                    r.c[shift + i] = self.sub(r.c[shift + i], sub_v);
                }
            }
            r.trim();
        }
        q.trim();
        (q, r)
    }

    #[inline]
    pub fn poly_rem(&self, a: &Poly, b: &Poly) -> Poly {
        self.poly_divrem(a, b).1
    }

    pub fn poly_monic(&self, a: &Poly) -> Poly {
        if a.is_zero() || a.lead() == 1 {
            return *a;
        }
        let inv_l = self.inv(a.lead());
        self.poly_scale(a, inv_l)
    }

    pub fn poly_deriv(&self, a: &Poly) -> Poly {
        if a.n <= 1 {
            return Poly::ZERO;
        }
        let mut out = Poly::ZERO;
        out.n = a.n - 1;
        for i in 1..a.n {
            out.c[i - 1] = self.mul(a.c[i], (i as u64) % self.p);
        }
        out.trim();
        out
    }

    #[inline]
    pub fn poly_eval(&self, a: &Poly, x: u64) -> u64 {
        if a.is_zero() {
            return 0;
        }
        let mut acc = a.c[a.n - 1];
        for i in (0..(a.n - 1)).rev() {
            acc = self.mul(acc, x);
            acc = self.add(acc, a.c[i]);
        }
        acc
    }

    pub fn poly_gcd(&self, a: &Poly, b: &Poly) -> Poly {
        let mut r0 = *a;
        let mut r1 = *b;
        while !r1.is_zero() {
            let rem = self.poly_rem(&r0, &r1);
            r0 = r1;
            r1 = rem;
        }
        self.poly_monic(&r0)
    }

    /// Extended polynomial GCD `(g, s, t)` with `g` monic and `s*a + t*b = g`.
    pub fn poly_xgcd(&self, a: &Poly, b: &Poly) -> (Poly, Poly, Poly) {
        let mut r0 = *a;
        let mut r1 = *b;
        let mut s0 = Poly::constant(1);
        let mut s1 = Poly::ZERO;
        let mut t0 = Poly::ZERO;
        let mut t1 = Poly::constant(1);
        while !r1.is_zero() {
            let (q, r2) = self.poly_divrem(&r0, &r1);
            r0 = r1;
            r1 = r2;
            let qs1 = self.poly_mul(&q, &s1);
            let s2 = self.poly_sub(&s0, &qs1);
            s0 = s1;
            s1 = s2;
            let qt1 = self.poly_mul(&q, &t1);
            let t2 = self.poly_sub(&t0, &qt1);
            t0 = t1;
            t1 = t2;
        }
        if r0.is_zero() || r0.lead() == 1 {
            return (r0, s0, t0);
        }
        let inv_l = self.inv(r0.lead());
        (
            self.poly_scale(&r0, inv_l),
            self.poly_scale(&s0, inv_l),
            self.poly_scale(&t0, inv_l),
        )
    }

    /// Modular exponentiation `base(x)^exp mod modulus(x)`.
    pub fn poly_pow_mod(&self, base: &Poly, mut exp: u64, modulus: &Poly) -> Poly {
        let mut acc = Poly::constant(1);
        let mut cur = self.poly_rem(base, modulus);
        while exp > 0 {
            if (exp & 1) == 1 {
                let prod = self.poly_mul(&acc, &cur);
                acc = self.poly_rem(&prod, modulus);
            }
            exp >>= 1;
            if exp > 0 {
                let sq = self.poly_sqr(&cur);
                cur = self.poly_rem(&sq, modulus);
            }
        }
        acc
    }

    /// Fast `x^exp mod modulus(x)` using left-to-right squaring and `x`-shifts.
    pub fn poly_pow_x_mod(&self, exp: u64, modulus: &Poly) -> Poly {
        if modulus.n <= 1 {
            return Poly::ZERO;
        }
        if exp == 0 {
            return Poly::constant(1);
        }
        let top = 63 - exp.leading_zeros();
        let mut acc = Poly::x_poly();
        acc = self.poly_rem(&acc, modulus);
        for bit in (0..top).rev() {
            let sq = self.poly_sqr(&acc);
            acc = self.poly_rem(&sq, modulus);
            if ((exp >> bit) & 1) == 1 {
                // Multiply by x and reduce single top term if needed.
                let mut shifted = Poly::ZERO;
                shifted.n = acc.n + 1;
                shifted.c[1..(acc.n + 1)].copy_from_slice(&acc.c[..acc.n]);
                shifted.trim();
                acc = self.poly_rem(&shifted, modulus);
            }
        }
        acc
    }

    /// Modular composition `f(g(x)) mod m(x)` via Horner's rule.
    pub fn poly_compose_mod(&self, f: &Poly, g: &Poly, m: &Poly) -> Poly {
        if f.is_zero() {
            return Poly::ZERO;
        }
        let g_red = self.poly_rem(g, m);
        let mut acc = Poly::constant(f.c[f.n - 1]);
        for i in (0..(f.n - 1)).rev() {
            let prod = self.poly_mul(&acc, &g_red);
            acc = self.poly_rem(&prod, m);
            if f.c[i] != 0 {
                acc.c[0] = self.add(acc.c[0], f.c[i]);
                if acc.n == 0 {
                    acc.n = 1;
                }
                acc.trim();
            }
        }
        acc
    }

    /// Pellet-Stickelberger discriminant Legendre symbol `chi_2(disc(u))` in `{-1, 0, 1}`
    /// for monic `u`, computed via pseudo-remainder / Euclidean resultant without
    /// root extraction: `disc(u) = (-1)^{d(d-1)/2} Res(u, u')`.
    /// By Stickelberger's parity theorem, a squarefree degree-`d` polynomial with
    /// `k` irreducible factors satisfies `chi_2(disc(u)) = (-1)^{d - k}`.
    pub fn pellet_disc_legendre(&self, u: &Poly) -> i8 {
        let d = u.deg();
        if d <= 1 {
            return 1;
        }
        let mut a = *u;
        let mut b = self.poly_deriv(u);
        if b.is_zero() {
            return 0;
        }
        let mut sign_neg = ((d * (d - 1)) / 2) % 2 == 1;
        let mut scale = 1u64;
        while !b.is_zero() {
            let na = a.deg();
            let nb = b.deg();
            if nb == 0 {
                let p_pow = self.pow(b.c[0], na as u64);
                scale = self.mul(scale, p_pow);
                let res = if sign_neg { self.neg(scale) } else { scale };
                return self.legendre(res);
            }
            if (na * nb) % 2 == 1 {
                sign_neg = !sign_neg;
            }
            let lead_b = b.lead();
            let rem = self.poly_rem(&a, &b);
            if rem.is_zero() {
                return 0;
            }
            let nr = rem.deg();
            let p_pow = self.pow(lead_b, (na - nr) as u64);
            scale = self.mul(scale, p_pow);
            a = b;
            b = rem;
        }
        0
    }
}

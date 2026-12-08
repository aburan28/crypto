//! Genus-3 hyperelliptic curve `C_3: y^2 = f_7(x)` and reduced Mumford Jacobian `Jac(C_3)(F_p)`,
//! including standard Cantor arithmetic, Lead G3-L2 unrolled degree-3 projective addition with
//! `W`-lane Montgomery batch inversion, exact Hasse-Witt L-polynomial order computation, and
//! exact `Z[zeta_7]` Jacobi-sum group order for `y^2 = x^7 + a` (`p = 1 mod 14`).

use crate::field::{
    inv_mod_u64_raw, is_prime_u128, mix64, pow_mod_u64_raw, sqrt_mod_raw, Fp, OpCount, Rng64,
};

/// Reduced Mumford divisor `[u(x), v(x)]` on `Jac(C_3)(F_p)`:
/// - `u(x) = x^deg + sum_{i=0}^{deg-1} u[i] x^i` (`0 <= deg <= 3`, monic),
/// - `v(x) = sum_{i=0}^{deg-1} v[i] x^i` (`deg v < deg`),
/// - `u(x) | (f_7(x) - v(x)^2)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct MumfordDiv3 {
    pub deg: u8,
    pub u: [u64; 3],
    pub v: [u64; 3],
}

impl MumfordDiv3 {
    pub const IDENTITY: Self = Self {
        deg: 0,
        u: [0; 3],
        v: [0; 3],
    };

    #[inline]
    pub fn is_identity(&self) -> bool {
        self.deg == 0
    }

    /// Negation `-[u(x), v(x)] = [u(x), -v(x) mod p]`.
    #[inline]
    pub fn negate(&self, p: u64) -> Self {
        let mut out = *self;
        for v in out.v.iter_mut().take(self.deg as usize) {
            if *v != 0 {
                *v = p - *v;
            }
        }
        out
    }

    /// Canonical representative of the `{D, -D}` negation equivalence class.
    #[inline]
    pub fn canon_neg(&self, p: u64) -> (Self, bool) {
        let neg = self.negate(p);
        for i in (0..(self.deg as usize)).rev() {
            if self.v[i] < neg.v[i] {
                return (*self, false);
            }
            if self.v[i] > neg.v[i] {
                return (neg, true);
            }
        }
        (*self, false)
    }

    /// Deterministic 64-bit hash key of Mumford coordinates.
    #[inline]
    pub fn key(&self) -> u64 {
        let mut h = mix64(self.deg as u64 ^ 0xD1B5_4A32_D192_ED03);
        for i in 0..(self.deg as usize) {
            h = mix64(h ^ self.u[i].wrapping_mul(0x9E37_79B9_7F4A_7C15));
            h = mix64(h ^ self.v[i].wrapping_mul(0xBF58_476D_1CE4_E5B9));
        }
        h
    }
}

// ── Stack polynomial helper for exact Cantor composition/reduction ──────────

const PCAP: usize = 16;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Poly {
    c: [u64; PCAP],
    len: usize,
}

impl Poly {
    const ZERO: Self = Self {
        c: [0; PCAP],
        len: 0,
    };

    #[inline]
    fn constant(v: u64) -> Self {
        let mut p = Self::ZERO;
        if v != 0 {
            p.c[0] = v;
            p.len = 1;
        }
        p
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

fn poly_add(fp: Fp, a: &Poly, b: &Poly, ops: &mut OpCount) -> Poly {
    let mut out = Poly::ZERO;
    let n = a.len.max(b.len);
    for i in 0..n {
        out.c[i] = fp.add(a.c[i], b.c[i], ops);
    }
    out.len = n;
    out.trim();
    out
}

fn poly_sub(fp: Fp, a: &Poly, b: &Poly, ops: &mut OpCount) -> Poly {
    let mut out = Poly::ZERO;
    let n = a.len.max(b.len);
    for i in 0..n {
        out.c[i] = fp.sub(a.c[i], b.c[i], ops);
    }
    out.len = n;
    out.trim();
    out
}

fn poly_neg(fp: Fp, a: &Poly, ops: &mut OpCount) -> Poly {
    let mut out = *a;
    for i in 0..a.len {
        out.c[i] = fp.neg(a.c[i], ops);
    }
    out
}

fn poly_scale(fp: Fp, a: &Poly, s: u64, ops: &mut OpCount) -> Poly {
    if a.is_zero() || s == 0 {
        return Poly::ZERO;
    }
    let mut out = Poly::ZERO;
    for i in 0..a.len {
        out.c[i] = fp.mul(a.c[i], s, ops);
    }
    out.len = a.len;
    out.trim();
    out
}

fn poly_mul(fp: Fp, a: &Poly, b: &Poly, ops: &mut OpCount) -> Poly {
    if a.is_zero() || b.is_zero() {
        return Poly::ZERO;
    }
    let n = a.len + b.len - 1;
    let mut out = Poly::ZERO;
    for i in 0..a.len {
        for j in 0..b.len {
            let prod = fp.mul(a.c[i], b.c[j], ops);
            out.c[i + j] = fp.add(out.c[i + j], prod, ops);
        }
    }
    out.len = n;
    out.trim();
    out
}

fn poly_sqr(fp: Fp, a: &Poly, ops: &mut OpCount) -> Poly {
    if a.is_zero() {
        return Poly::ZERO;
    }
    let n = 2 * a.len - 1;
    let mut out = Poly::ZERO;
    for i in 0..a.len {
        let diag = fp.sqr(a.c[i], ops);
        out.c[2 * i] = fp.add(out.c[2 * i], diag, ops);
        for j in (i + 1)..a.len {
            let cross = fp.mul(a.c[i], a.c[j], ops);
            let two_cross = fp.dbl(cross, ops);
            out.c[i + j] = fp.add(out.c[i + j], two_cross, ops);
        }
    }
    out.len = n;
    out.trim();
    out
}

fn poly_divrem(fp: Fp, a: &Poly, b: &Poly, ops: &mut OpCount) -> (Poly, Poly) {
    assert!(!b.is_zero(), "division by zero polynomial");
    let mut r = *a;
    let mut q = Poly::ZERO;
    if a.len < b.len {
        return (q, r);
    }
    let monic = b.lead() == 1;
    let lead_inv = if monic { 1 } else { fp.inv(b.lead(), ops) };
    let db = b.deg();
    while r.len >= b.len && !r.is_zero() {
        let shift = r.deg() - db;
        let coef = if monic {
            r.lead()
        } else {
            fp.mul(r.lead(), lead_inv, ops)
        };
        q.c[shift] = coef;
        for j in 0..db {
            let prod = fp.mul(coef, b.c[j], ops);
            r.c[shift + j] = fp.sub(r.c[shift + j], prod, ops);
        }
        r.c[shift + db] = 0;
        r.trim();
    }
    q.len = a.len - b.len + 1;
    q.trim();
    (q, r)
}

fn poly_xgcd(fp: Fp, a: &Poly, b: &Poly, ops: &mut OpCount) -> (Poly, Poly, Poly) {
    let (mut r0, mut r1) = (*a, *b);
    let (mut s0, mut s1) = (Poly::constant(1), Poly::ZERO);
    let (mut t0, mut t1) = (Poly::ZERO, Poly::constant(1));
    while !r1.is_zero() {
        let (q, r) = poly_divrem(fp, &r0, &r1, ops);
        r0 = r1;
        r1 = r;
        let qs1 = poly_mul(fp, &q, &s1, ops);
        let ns = poly_sub(fp, &s0, &qs1, ops);
        s0 = s1;
        s1 = ns;
        let qt1 = poly_mul(fp, &q, &t1, ops);
        let nt = poly_sub(fp, &t0, &qt1, ops);
        t0 = t1;
        t1 = nt;
    }
    if r0.is_zero() || r0.lead() == 1 {
        (r0, s0, t0)
    } else {
        let li = fp.inv(r0.lead(), ops);
        (
            poly_scale(fp, &r0, li, ops),
            poly_scale(fp, &s0, li, ops),
            poly_scale(fp, &t0, li, ops),
        )
    }
}

// ── Genus-3 Imaginary Hyperelliptic Curve y^2 = f_7(x) ──────────────────────

/// Smooth genus-3 imaginary hyperelliptic curve `C_3: y^2 = f_7(x)` over `F_p`,
/// with `f_7(x) = x^7 + f[6] x^6 + ... + f[0]` monic and squarefree.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Genus3Curve {
    pub p: u64,
    pub f: [u64; 8],
}

/// Intermediate Stage-1 state for Lead G3-L2 `W`-lane batched Montgomery addition.
#[derive(Clone, Copy)]
enum FastStage1 {
    Fallback(MumfordDiv3, MumfordDiv3),
    Projective {
        a: MumfordDiv3,
        b: MumfordDiv3,
        det: u64,
        s0_t: u64,
        s1_t: u64,
        s2_t: u64,
        den: u64,
    },
}

impl Genus3Curve {
    /// Construct and validate `C_3: y^2 = f_7(x)` over odd prime `p >= 5`.
    pub fn new(p: u64, f: [u64; 8]) -> Result<Self, String> {
        if !(5..(1u64 << 31)).contains(&p) || !is_prime_u128(p as u128) {
            return Err(format!("p={p} must be an odd prime in [5, 2^31)"));
        }
        if f[7] != 1 {
            return Err("f_7(x) must be monic (f[7] == 1)".into());
        }
        if f.iter().any(|&c| c >= p) {
            return Err("curve coefficient not reduced mod p".into());
        }
        let fp = Fp::new(p);
        let mut dummy = OpCount::ZERO;
        let f_poly = Poly::from_slice(&f);
        let mut df = Poly::ZERO;
        for i in 1..8 {
            df.c[i - 1] = ((i as u64) * f[i]) % p;
        }
        df.len = 7;
        df.trim();
        let (g, _, _) = poly_xgcd(fp, &f_poly, &df, &mut dummy);
        if g.len != 1 {
            return Err("f_7(x) is not squarefree over F_p".into());
        }
        Ok(Self { p, f })
    }

    /// Construct the cyclic CM septic `C_{3,a}: y^2 = x^7 + a` over `F_p` (`p != 7`, `a != 0`).
    pub fn new_cyclic(p: u64, a: u64) -> Result<Self, String> {
        if p == 7 {
            return Err("x^7 + a is singular in characteristic 7".into());
        }
        let a = a % p;
        if a == 0 {
            return Err("a must be nonzero mod p".into());
        }
        Self::new(p, [a, 0, 0, 0, 0, 0, 0, 1])
    }

    /// Returns `Some(a)` if this curve has the cyclic form `y^2 = x^7 + a`.
    #[inline]
    pub fn cyclic_constant(&self) -> Option<u64> {
        if self.f[1] == 0
            && self.f[2] == 0
            && self.f[3] == 0
            && self.f[4] == 0
            && self.f[5] == 0
            && self.f[6] == 0
        {
            Some(self.f[0])
        } else {
            None
        }
    }

    /// Evaluate `f_7(x) mod p` (counted).
    #[inline]
    pub fn eval_f(&self, x: u64, ops: &mut OpCount) -> u64 {
        let fp = Fp::new(self.p);
        let mut acc = 1u64;
        for i in (0..7).rev() {
            acc = fp.mul(acc, x, ops);
            acc = fp.add(acc, self.f[i], ops);
        }
        acc
    }

    /// Evaluate `f_7(x) mod p` (uncounted, setup/point-counting only).
    #[inline]
    pub fn eval_f_raw(&self, x: u64) -> u64 {
        let p = self.p;
        let mut acc = 1u64;
        for i in (0..7).rev() {
            acc = (acc * x + self.f[i]) % p;
        }
        acc
    }

    /// Construct degree-1 reduced divisor `[(x - x0), y0]` if `(x0, y0)` lies on `C_3(F_p)`.
    pub fn point_divisor(&self, x0: u64, y0: u64) -> Option<MumfordDiv3> {
        if x0 >= self.p || y0 >= self.p {
            return None;
        }
        if (y0 * y0) % self.p != self.eval_f_raw(x0) {
            return None;
        }
        let mut d = MumfordDiv3::IDENTITY;
        d.deg = 1;
        d.u[0] = if x0 == 0 { 0 } else { self.p - x0 };
        d.v[0] = y0;
        Some(d)
    }

    /// Validate that `d` is a well-formed reduced Mumford divisor on `Jac(C_3)(F_p)` (counted).
    pub fn is_valid_divisor(&self, d: &MumfordDiv3, ops: &mut OpCount) -> bool {
        let deg = d.deg as usize;
        if deg > 3 {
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
        let fp = Fp::new(self.p);
        let (u, v) = self.unpack(d);
        let f_poly = Poly::from_slice(&self.f);
        let v2 = poly_sqr(fp, &v, ops);
        let diff = poly_sub(fp, &f_poly, &v2, ops);
        let (_, rem) = poly_divrem(fp, &diff, &u, ops);
        rem.is_zero()
    }

    #[inline]
    fn unpack(&self, d: &MumfordDiv3) -> (Poly, Poly) {
        let deg = d.deg as usize;
        let mut u = Poly::ZERO;
        let mut v = Poly::ZERO;
        for i in 0..deg {
            u.c[i] = d.u[i];
            v.c[i] = d.v[i];
        }
        u.c[deg] = 1;
        u.len = deg + 1;
        v.len = deg;
        v.trim();
        (u, v)
    }

    #[inline]
    fn pack(&self, u: &Poly, v: &Poly) -> MumfordDiv3 {
        debug_assert!(u.lead() == 1 && u.deg() <= 3);
        debug_assert!(v.is_zero() || v.deg() < u.deg());
        let deg = u.deg();
        let mut out = MumfordDiv3::IDENTITY;
        out.deg = deg as u8;
        for i in 0..deg {
            out.u[i] = u.c[i];
        }
        for i in 0..v.len {
            out.v[i] = v.c[i];
        }
        out
    }

    /// Standard Cantor composition and reduction on `Jac(C_3)(F_p)` (fully op-counted).
    pub fn cantor_add(&self, a: &MumfordDiv3, b: &MumfordDiv3, ops: &mut OpCount) -> MumfordDiv3 {
        if a.is_identity() {
            return *b;
        }
        if b.is_identity() {
            return *a;
        }
        let fp = Fp::new(self.p);
        let f_poly = Poly::from_slice(&self.f);
        let (u1, v1) = self.unpack(a);
        let (u2, v2) = self.unpack(b);
        let (d1, e1, e2) = poly_xgcd(fp, &u1, &u2, ops);
        let (mut u, mut v) = if d1.len == 1 {
            let u = poly_mul(fp, &u1, &u2, ops);
            let dv = poly_sub(fp, &v2, &v1, ops);
            let e1u1 = poly_mul(fp, &e1, &u1, ops);
            let prod = poly_mul(fp, &e1u1, &dv, ops);
            let v_sum = poly_add(fp, &v1, &prod, ops);
            let (_, v_rem) = poly_divrem(fp, &v_sum, &u, ops);
            (u, v_rem)
        } else {
            let v_sum12 = poly_add(fp, &v1, &v2, ops);
            let (d, c1, c2) = poly_xgcd(fp, &d1, &v_sum12, ops);
            let s1 = poly_mul(fp, &c1, &e1, ops);
            let s2 = poly_mul(fp, &c1, &e2, ops);
            let u1u2 = poly_mul(fp, &u1, &u2, ops);
            let d2 = poly_sqr(fp, &d, ops);
            let (u, _) = poly_divrem(fp, &u1u2, &d2, ops);
            let s1u1 = poly_mul(fp, &s1, &u1, ops);
            let t1 = poly_mul(fp, &s1u1, &v2, ops);
            let s2u2 = poly_mul(fp, &s2, &u2, ops);
            let t2 = poly_mul(fp, &s2u2, &v1, ops);
            let v1v2 = poly_mul(fp, &v1, &v2, ops);
            let v1v2_f = poly_add(fp, &v1v2, &f_poly, ops);
            let t3 = poly_mul(fp, &c2, &v1v2_f, ops);
            let t12 = poly_add(fp, &t1, &t2, ops);
            let num = poly_add(fp, &t12, &t3, ops);
            let (vq, _) = poly_divrem(fp, &num, &d, ops);
            let (_, v_rem) = poly_divrem(fp, &vq, &u, ops);
            (u, v_rem)
        };
        while u.deg() > 3 {
            let v2 = poly_sqr(fp, &v, ops);
            let diff = poly_sub(fp, &f_poly, &v2, ops);
            let (u_next_raw, _) = poly_divrem(fp, &diff, &u, ops);
            let u_next = if u_next_raw.lead() == 1 {
                u_next_raw
            } else {
                let li = fp.inv(u_next_raw.lead(), ops);
                poly_scale(fp, &u_next_raw, li, ops)
            };
            let neg_v = poly_neg(fp, &v, ops);
            let (_, v_next) = poly_divrem(fp, &neg_v, &u_next, ops);
            u = u_next;
            v = v_next;
        }
        if u.is_zero() {
            return MumfordDiv3::IDENTITY;
        }
        if u.lead() != 1 {
            let li = fp.inv(u.lead(), ops);
            u = poly_scale(fp, &u, li, ops);
        }
        self.pack(&u, &v)
    }

    /// Scalar multiplication `[k] d` via binary double-and-add using Cantor arithmetic.
    pub fn scalar_mul(&self, d: &MumfordDiv3, mut k: u128, ops: &mut OpCount) -> MumfordDiv3 {
        if k == 0 || d.is_identity() {
            return MumfordDiv3::IDENTITY;
        }
        let mut acc = MumfordDiv3::IDENTITY;
        let mut base = *d;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.cantor_add(&acc, &base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.cantor_add(&base, &base, ops);
            }
        }
        acc
    }

    // ── Lead G3-L2: Unrolled Degree-3 Fast Addition + W-Lane Batch Inversion ──

    #[inline]
    fn fast_stage1(&self, a: &MumfordDiv3, b: &MumfordDiv3, ops: &mut OpCount) -> FastStage1 {
        if a.deg != 3 || b.deg != 3 || a.u == b.u {
            return FastStage1::Fallback(*a, *b);
        }
        let fp = Fp::new(self.p);
        let (u10, u11, u12) = (a.u[0], a.u[1], a.u[2]);
        let (u20, u21, u22) = (b.u[0], b.u[1], b.u[2]);

        // z(x) = u1(x) - u2(x)
        let c00 = fp.sub(u10, u20, ops);
        let c01 = fp.sub(u11, u21, ops);
        let c02 = fp.sub(u12, u22, ops);

        // c1 = x * z mod u2
        let z2_u20 = fp.mul(c02, u20, ops);
        let c10 = fp.neg(z2_u20, ops);
        let z2_u21 = fp.mul(c02, u21, ops);
        let c11 = fp.sub(c00, z2_u21, ops);
        let z2_u22 = fp.mul(c02, u22, ops);
        let c12 = fp.sub(c01, z2_u22, ops);

        // c2 = x * c1 mod u2
        let c12_u20 = fp.mul(c12, u20, ops);
        let c20 = fp.neg(c12_u20, ops);
        let c12_u21 = fp.mul(c12, u21, ops);
        let c21 = fp.sub(c10, c12_u21, ops);
        let c12_u22 = fp.mul(c12, u22, ops);
        let c22 = fp.sub(c11, c12_u22, ops);

        // w = v2 - v1
        let w0 = fp.sub(b.v[0], a.v[0], ops);
        let w1 = fp.sub(b.v[1], a.v[1], ops);
        let w2 = fp.sub(b.v[2], a.v[2], ops);

        // 2x2 minors of (c0, c1)
        let p1 = fp.mul(c00, c11, ops);
        let p2 = fp.mul(c01, c10, ops);
        let m01 = fp.sub(p1, p2, ops);

        let p3 = fp.mul(c00, c12, ops);
        let p4 = fp.mul(c02, c10, ops);
        let m02 = fp.sub(p3, p4, ops);

        let p5 = fp.mul(c01, c12, ops);
        let p6 = fp.mul(c02, c11, ops);
        let m12 = fp.sub(p5, p6, ops);

        // det(C) = c20 * m12 - c21 * m02 + c22 * m01
        let d_a = fp.mul(c20, m12, ops);
        let d_b = fp.mul(c21, m02, ops);
        let d_c = fp.mul(c22, m01, ops);
        let d_ab = fp.sub(d_a, d_b, ops);
        let det = fp.add(d_ab, d_c, ops);
        if det == 0 {
            return FastStage1::Fallback(*a, *b);
        }

        // s2_tilde = w0 * m12 - w1 * m02 + w2 * m01
        let s2_a = fp.mul(w0, m12, ops);
        let s2_b = fp.mul(w1, m02, ops);
        let s2_c = fp.mul(w2, m01, ops);
        let s2_ab = fp.sub(s2_a, s2_b, ops);
        let s2_t = fp.add(s2_ab, s2_c, ops);
        if s2_t == 0 {
            return FastStage1::Fallback(*a, *b);
        }

        // 2x2 minors of (w, c2)
        let q1 = fp.mul(w0, c21, ops);
        let q2 = fp.mul(w1, c20, ops);
        let n01 = fp.sub(q1, q2, ops);

        let q3 = fp.mul(w0, c22, ops);
        let q4 = fp.mul(w2, c20, ops);
        let n02 = fp.sub(q3, q4, ops);

        let q5 = fp.mul(w1, c22, ops);
        let q6 = fp.mul(w2, c21, ops);
        let n12 = fp.sub(q5, q6, ops);

        // s0_tilde = -c10 * n12 + c11 * n02 - c12 * n01
        let t0_a = fp.mul(c11, n02, ops);
        let t0_b = fp.mul(c10, n12, ops);
        let t0_c = fp.mul(c12, n01, ops);
        let t0_ab = fp.sub(t0_a, t0_b, ops);
        let s0_t = fp.sub(t0_ab, t0_c, ops);

        // s1_tilde = c00 * n12 - c01 * n02 + c02 * n01
        let t1_a = fp.mul(c00, n12, ops);
        let t1_b = fp.mul(c01, n02, ops);
        let t1_c = fp.mul(c02, n01, ops);
        let t1_ab = fp.sub(t1_a, t1_b, ops);
        let s1_t = fp.add(t1_ab, t1_c, ops);

        let den = fp.mul(det, s2_t, ops);
        FastStage1::Projective {
            a: *a,
            b: *b,
            det,
            s0_t,
            s1_t,
            s2_t,
            den,
        }
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn fast_stage2(
        &self,
        a: &MumfordDiv3,
        b: &MumfordDiv3,
        det: u64,
        s0_t: u64,
        s1_t: u64,
        s2_t: u64,
        inv_den: u64,
        ops: &mut OpCount,
    ) -> MumfordDiv3 {
        let fp = Fp::new(self.p);
        let (u10, u11, u12) = (a.u[0], a.u[1], a.u[2]);
        let (v10, v11, v12) = (a.v[0], a.v[1], a.v[2]);
        let (u20, u21, u22) = (b.u[0], b.u[1], b.u[2]);

        let det_inv = fp.mul(inv_den, s2_t, ops);
        let s2_t_inv = fp.mul(inv_den, det, ops);
        let s2 = fp.mul(s2_t, det_inv, ops);
        let sig_inv = fp.mul(det, s2_t_inv, ops);
        let sig_inv2 = fp.sqr(sig_inv, ops);

        // Monic s_hat(x) = x^2 + sh1 * x + sh0
        let sh0 = fp.mul(s0_t, s2_t_inv, ops);
        let sh1 = fp.mul(s1_t, s2_t_inv, ops);

        // Monic l_hat(x) = s_hat(x) * u1(x) = x^5 + l4 x^4 + l3 x^3 + l2 x^2 + l1 x + l0
        let l0 = fp.mul(sh0, u10, ops);
        let l1_a = fp.mul(sh0, u11, ops);
        let l1_b = fp.mul(sh1, u10, ops);
        let l1 = fp.add(l1_a, l1_b, ops);

        let l2_a = fp.mul(sh0, u12, ops);
        let l2_b = fp.mul(sh1, u11, ops);
        let l2_ab = fp.add(l2_a, l2_b, ops);
        let l2 = fp.add(l2_ab, u10, ops);

        let l3_a = fp.mul(sh1, u12, ops);
        let l3_ab = fp.add(sh0, l3_a, ops);
        let l3 = fp.add(l3_ab, u11, ops);

        let l4 = fp.add(sh1, u12, ops);

        // Top coefficients A6, A5, A4, A3 of s_hat * l_hat + 2*sig_inv * s_hat * v1 - sig_inv2 * k1
        let tau = fp.dbl(sig_inv, ops);
        let a6 = fp.add(l4, sh1, ops);

        let sh1_l4 = fp.mul(sh1, l4, ops);
        let a5_tmp = fp.add(l3, sh1_l4, ops);
        let a5 = fp.add(a5_tmp, sh0, ops);

        let sh1_l3 = fp.mul(sh1, l3, ops);
        let sh0_l4 = fp.mul(sh0, l4, ops);
        let tau_v12 = fp.mul(tau, v12, ops);
        let a4_1 = fp.add(l2, sh1_l3, ops);
        let a4_2 = fp.add(a4_1, sh0_l4, ops);
        let a4_3 = fp.add(a4_2, tau_v12, ops);
        let a4 = fp.sub(a4_3, sig_inv2, ops);

        let sh1_l2 = fp.mul(sh1, l2, ops);
        let sh0_l3 = fp.mul(sh0, l3, ops);
        let sh1_v12 = fp.mul(sh1, v12, ops);
        let v11_sh1v12 = fp.add(v11, sh1_v12, ops);
        let tau_term = fp.mul(tau, v11_sh1v12, ops);
        let k13 = fp.sub(self.f[6], u12, ops);
        let k_term = fp.mul(sig_inv2, k13, ops);
        let a3_1 = fp.add(l1, sh1_l2, ops);
        let a3_2 = fp.add(a3_1, sh0_l3, ops);
        let a3_3 = fp.add(a3_2, tau_term, ops);
        let a3 = fp.sub(a3_3, k_term, ops);

        // Exact division u'(x) = A(x) / u2(x) = x^4 + q3 x^3 + q2 x^2 + q1 x + q0
        let q3 = fp.sub(a6, u22, ops);

        let q3_u22 = fp.mul(q3, u22, ops);
        let q2_1 = fp.sub(a5, q3_u22, ops);
        let q2 = fp.sub(q2_1, u21, ops);

        let q2_u22 = fp.mul(q2, u22, ops);
        let q3_u21 = fp.mul(q3, u21, ops);
        let q1_1 = fp.sub(a4, q2_u22, ops);
        let q1_2 = fp.sub(q1_1, q3_u21, ops);
        let q1 = fp.sub(q1_2, u20, ops);

        let q1_u22 = fp.mul(q1, u22, ops);
        let q2_u21 = fp.mul(q2, u21, ops);
        let q3_u20 = fp.mul(q3, u20, ops);
        let q0_1 = fp.sub(a3, q1_u22, ops);
        let q0_2 = fp.sub(q0_1, q2_u21, ops);
        let q0 = fp.sub(q0_2, q3_u20, ops);

        // V(x) = v1(x) + s2 * l_hat(x), then v'(x) = -V(x) mod u'(x)
        let v_3 = fp.mul(s2, l3, ops);
        let s2_l2 = fp.mul(s2, l2, ops);
        let v_2 = fp.add(v12, s2_l2, ops);
        let s2_l1 = fp.mul(s2, l1, ops);
        let v_1 = fp.add(v11, s2_l1, ops);
        let s2_l0 = fp.mul(s2, l0, ops);
        let v_0 = fp.add(v10, s2_l0, ops);

        let c5 = s2;
        let l4_minus_q3 = fp.sub(l4, q3, ops);
        let c4 = fp.mul(s2, l4_minus_q3, ops);

        let c5_q2 = fp.mul(c5, q2, ops);
        let c4_q3 = fp.mul(c4, q3, ops);
        let r3_1 = fp.sub(v_3, c5_q2, ops);
        let r3 = fp.sub(r3_1, c4_q3, ops);
        let vp3 = fp.neg(r3, ops);

        let c5_q1 = fp.mul(c5, q1, ops);
        let c4_q2 = fp.mul(c4, q2, ops);
        let r2_1 = fp.sub(v_2, c5_q1, ops);
        let r2 = fp.sub(r2_1, c4_q2, ops);
        let vp2 = fp.neg(r2, ops);

        let c5_q0 = fp.mul(c5, q0, ops);
        let c4_q1 = fp.mul(c4, q1, ops);
        let r1_1 = fp.sub(v_1, c5_q0, ops);
        let r1 = fp.sub(r1_1, c4_q1, ops);
        let vp1 = fp.neg(r1, ops);

        let c4_q0 = fp.mul(c4, q0, ops);
        let r0 = fp.sub(v_0, c4_q0, ops);
        let vp0 = fp.neg(r0, ops);

        // Second reduction step: u''(x) = (f_7(x) - v'(x)^2) / u'(x), guaranteed monic of deg 3!
        let vp3_sq = fp.sqr(vp3, ops);
        let b6 = fp.sub(self.f[6], vp3_sq, ops);

        let vp3_vp2 = fp.mul(vp3, vp2, ops);
        let two_vp3_vp2 = fp.dbl(vp3_vp2, ops);
        let b5 = fp.sub(self.f[5], two_vp3_vp2, ops);

        let vp3_vp1 = fp.mul(vp3, vp1, ops);
        let two_vp3_vp1 = fp.dbl(vp3_vp1, ops);
        let vp2_sq = fp.sqr(vp2, ops);
        let b4_sub = fp.add(two_vp3_vp1, vp2_sq, ops);
        let b4 = fp.sub(self.f[4], b4_sub, ops);

        let u_out2 = fp.sub(b6, q3, ops);

        let u2_q3 = fp.mul(u_out2, q3, ops);
        let u1_1 = fp.sub(b5, u2_q3, ops);
        let u_out1 = fp.sub(u1_1, q2, ops);

        let u1_q3 = fp.mul(u_out1, q3, ops);
        let u2_q2 = fp.mul(u_out2, q2, ops);
        let u0_1 = fp.sub(b4, u1_q3, ops);
        let u0_2 = fp.sub(u0_1, u2_q2, ops);
        let u_out0 = fp.sub(u0_2, q1, ops);

        // v''(x) = -v'(x) mod u''(x)
        let vp3_u2 = fp.mul(vp3, u_out2, ops);
        let v_out2 = fp.sub(vp3_u2, vp2, ops);

        let vp3_u1 = fp.mul(vp3, u_out1, ops);
        let v_out1 = fp.sub(vp3_u1, vp1, ops);

        let vp3_u0 = fp.mul(vp3, u_out0, ops);
        let v_out0 = fp.sub(vp3_u0, vp0, ops);

        MumfordDiv3 {
            deg: 3,
            u: [u_out0, u_out1, u_out2],
            v: [v_out0, v_out1, v_out2],
        }
    }

    /// Single-lane unrolled degree-3 addition (`1 finv` on generic path).
    pub fn fast_add_single(
        &self,
        a: &MumfordDiv3,
        b: &MumfordDiv3,
        ops: &mut OpCount,
    ) -> MumfordDiv3 {
        match self.fast_stage1(a, b, ops) {
            FastStage1::Fallback(x, y) => self.cantor_add(&x, &y, ops),
            FastStage1::Projective {
                a,
                b,
                det,
                s0_t,
                s1_t,
                s2_t,
                den,
            } => {
                let inv_den = Fp::new(self.p).inv(den, ops);
                self.fast_stage2(&a, &b, det, s0_t, s1_t, s2_t, inv_den, ops)
            }
        }
    }

    /// Lead G3-L2 `W`-lane simultaneous Jacobian addition sharing ONE field inversion
    /// across all generic degree-3 lanes via Montgomery batch inversion.
    pub fn fast_add_batch(
        &self,
        lhs: &[MumfordDiv3],
        rhs: &[MumfordDiv3],
        out: &mut [MumfordDiv3],
        ops: &mut OpCount,
    ) {
        let w = lhs.len();
        assert_eq!(w, rhs.len());
        assert_eq!(w, out.len());
        let mut stages = Vec::with_capacity(w);
        let mut dens = Vec::with_capacity(w);
        let mut lane_idx = Vec::with_capacity(w);
        for i in 0..w {
            let st = self.fast_stage1(&lhs[i], &rhs[i], ops);
            if let FastStage1::Projective { den, .. } = st {
                dens.push(den);
                lane_idx.push(i);
            }
            stages.push(st);
        }
        let mut inv_dens = vec![0u64; dens.len()];
        if !dens.is_empty() {
            Fp::new(self.p).batch_inv(&dens, &mut inv_dens, ops);
        }
        let mut ptr = 0usize;
        for i in 0..w {
            match stages[i] {
                FastStage1::Fallback(a, b) => {
                    out[i] = self.cantor_add(&a, &b, ops);
                }
                FastStage1::Projective {
                    a,
                    b,
                    det,
                    s0_t,
                    s1_t,
                    s2_t,
                    ..
                } => {
                    debug_assert_eq!(lane_idx[ptr], i);
                    out[i] = self.fast_stage2(&a, &b, det, s0_t, s1_t, s2_t, inv_dens[ptr], ops);
                    ptr += 1;
                }
            }
        }
    }

    // ── Certified Jacobian Order Computation (Jacobi Sums & Hasse-Witt L-Poly) ──

    /// Exact integer order `#J(C_3)(F_p)` in `u128` via `Z[zeta_7]` Jacobi sums
    /// for cyclic curves `y^2 = x^7 + a` over `p = 1 mod 14` (`O(p)` exact integer ops).
    pub fn jacobi_sum_order(&self) -> Result<u128, String> {
        let a = self
            .cyclic_constant()
            .ok_or_else(|| "curve is not of the cyclic form y^2 = x^7 + a".to_string())?;
        let p = self.p;
        if !(p - 1).is_multiple_of(14) {
            return Err(format!("p={p} is not 1 mod 14"));
        }
        let g_prim = primitive_root_mod_p(p);
        let mut dlog7 = vec![0u8; p as usize];
        let mut chi2 = vec![0i8; p as usize];
        let mut cur = 1u64;
        for e in 0..(p - 1) {
            dlog7[cur as usize] = (e % 7) as u8;
            chi2[cur as usize] = if e % 2 == 0 { 1 } else { -1 };
            cur = (cur * g_prim) % p;
        }
        // J(chi_2, chi_7) = sum_{w=2}^{p-1} chi_2(1 - w) * zeta_7^{dlog7[w]}
        let mut j_sum = [0i128; 7];
        for w in 2..p {
            let one_minus_w = p + 1 - w;
            let c2 = chi2[one_minus_w as usize] as i128;
            j_sum[dlog7[w as usize] as usize] += c2;
        }
        // alpha_1 = -chi_2(a) * zeta_7^{dlog7[a]} * J(chi_2, chi_7)
        let sign = -(chi2[a as usize] as i128);
        let shift = dlog7[a as usize] as usize;
        let mut alpha1 = [0i128; 7];
        for i in 0..7 {
            alpha1[(i + shift) % 7] = sign * j_sum[i];
        }
        alpha1 = reduce_phi7(alpha1);

        // Built-in algebraic self-check: -Tr_{Q(zeta_7)/Q}(alpha_1) == N_1 - (p + 1)
        let trace_alpha =
            6 * alpha1[0] - (alpha1[1] + alpha1[2] + alpha1[3] + alpha1[4] + alpha1[5]);
        let n1 = self.count_affine_points_fp() + 1;
        let s1 = (n1 as i128) - (p as i128) - 1;
        assert_eq!(
            -trace_alpha, s1,
            "Jacobi-sum Frobenius trace mismatch against N_1"
        );

        // #J(C_3)(F_p) = prod_{k=1}^6 (1 - sigma_k(alpha_1)) in Z[zeta_7]
        let mut prod = [0i128; 7];
        prod[0] = 1;
        for k in 1..=6usize {
            let mut factor = [0i128; 7];
            factor[0] = 1;
            for i in 0..6 {
                factor[(i * k) % 7] -= alpha1[i];
            }
            factor = reduce_phi7(factor);
            prod = mul_phi7(prod, factor);
        }
        assert!(
            prod[1..6].iter().all(|&c| c == 0) && prod[0] > 0,
            "Jacobi-sum norm did not land in Z_>0"
        );
        Ok(prod[0] as u128)
    }

    /// Count affine `F_p`-rational points on `y^2 = f_7(x)`.
    pub fn count_affine_points_fp(&self) -> u64 {
        let p = self.p;
        let mut chi = vec![-1i8; p as usize];
        chi[0] = 0;
        for y in 1..=(p - 1) / 2 {
            chi[((y * y) % p) as usize] = 1;
        }
        let mut total = 0u64;
        for x in 0..p {
            let fx = self.eval_f_raw(x);
            total += (1 + chi[fx as usize]) as u64;
        }
        total
    }

    /// Compute the 3x3 Cartier-Manin / Hasse-Witt matrix `W_{i,j} = [x^{p*i - j}] f_7(x)^{(p-1)/2} mod p`
    /// (`1 <= i, j <= 3`) and return `(c1_mod_p, c2_mod_p, c3_mod_p)` of `det(I_3 - T W) mod p`.
    pub fn hasse_witt_lpoly_mod_p(&self) -> (u64, u64, u64) {
        let p = self.p;
        let cap = (3 * p) as usize;
        let exp = (p - 1) / 2;
        let pow_f = poly_pow_trunc(&self.f, exp, p, cap);
        let coeff = |idx: usize| -> u64 {
            if idx < pow_f.len() {
                pow_f[idx]
            } else {
                0
            }
        };
        let mut w = [[0u64; 3]; 3];
        for i in 1..=3usize {
            for j in 1..=3usize {
                w[i - 1][j - 1] = coeff(i * (p as usize) - j);
            }
        }
        // det(I - T W) = 1 - tr(W) T + ((tr(W)^2 - tr(W^2))/2) T^2 - det(W) T^3 (mod p)
        let tr = (w[0][0] + w[1][1] + w[2][2]) % p;
        let c1 = (p - tr) % p;

        let mut tr_w2 = 0u64;
        for i in 0..3 {
            for k in 0..3 {
                tr_w2 = (tr_w2 + w[i][k] * w[k][i]) % p;
            }
        }
        let inv2 = p.div_ceil(2);
        let c2 = (((tr * tr) % p + p - tr_w2) % p * inv2) % p;

        let m0 = (w[1][1] * w[2][2] % p + p - w[1][2] * w[2][1] % p) % p;
        let m1 = (w[1][0] * w[2][2] % p + p - w[1][2] * w[2][0] % p) % p;
        let m2 = (w[1][0] * w[2][1] % p + p - w[1][1] * w[2][0] % p) % p;
        let det = (w[0][0] * m0 % p + p - w[0][1] * m1 % p + w[0][2] * m2 % p) % p;
        let c3 = (p - det) % p;
        (c1, c2, c3)
    }

    /// Certified exact `#J(C_3)(F_p)` in `u128` for any smooth monic septic (`p <= 8192`, or any
    /// `p = 1 mod 14` for cyclic `y^2 = x^7 + a`), using Jacobi sums when cyclic and
    /// Hasse-Witt `det(I - T W) mod p` + Weil-interval arithmetic lift + 24-divisor annihilation check.
    pub fn certified_jacobian_order(&self, seed: u64) -> Result<u128, String> {
        if self.cyclic_constant().is_some() && (self.p - 1).is_multiple_of(14) {
            let n = self.jacobi_sum_order()?;
            let mut rng = Rng64::new(seed ^ 0x7711_2233);
            let mut ops = OpCount::ZERO;
            for _ in 0..8 {
                let d = self.random_divisor(&mut rng, &mut ops);
                if !self.scalar_mul(&d, n, &mut ops).is_identity() {
                    return Err("Jacobi-sum order failed divisor annihilation check".into());
                }
            }
            return Ok(n);
        }

        let p_i = self.p as i128;
        let n1 = (self.count_affine_points_fp() + 1) as i128;
        let c1 = n1 - p_i - 1;
        let (c1_hw, c2_hw, c3_hw) = self.hasse_witt_lpoly_mod_p();
        assert_eq!(
            c1.rem_euclid(p_i) as u64,
            c1_hw,
            "Hasse-Witt c1 mod p disagreed with exact F_p point count"
        );

        let c2_bound = 15 * p_i;
        let c3_bound = (20.0 * (self.p as f64).powf(1.5)).ceil() as i128 + 2;

        // Enumerate all c2 === c2_hw (mod p) in [-15p, 15p] (at most 31 values)
        // and all c3 === c3_hw (mod p) in [-20 p^{3/2}, 20 p^{3/2}] (at most 40*sqrt(p)+1 values).
        let c2_first = {
            let mut v = -c2_bound;
            let rem = (c2_hw as i128 - v).rem_euclid(p_i);
            v += rem;
            v
        };
        let c3_first = {
            let mut v = -c3_bound;
            let rem = (c3_hw as i128 - v).rem_euclid(p_i);
            v += rem;
            v
        };

        let sp = (self.p as f64).sqrt();
        let weil_lo = (((sp - 1.0).powi(6)) * (1.0 - 1e-9)).floor().max(1.0) as i128;
        let weil_hi = (((sp + 1.0).powi(6)) * (1.0 + 1e-9)).ceil() as i128;

        let mut rng = Rng64::new(seed ^ 0xCAFE_BABE_1234_5678);
        let mut ops = OpCount::ZERO;
        let probes: Vec<MumfordDiv3> = (0..24)
            .map(|_| self.random_divisor(&mut rng, &mut ops))
            .collect();

        // Pick a probe divisor not of tiny order to step through the Hasse-Witt lattice.
        let d0 = probes[0];
        let p_div = self.scalar_mul(&d0, self.p as u128, &mut ops);
        let p_p1_div = self.scalar_mul(&p_div, (self.p + 1) as u128, &mut ops);

        let base_const = (p_i * p_i * p_i + 1) + c1 * (p_i * p_i + 1);
        let mut candidates: Vec<u128> = Vec::new();

        let mut c2 = c2_first;
        let mut row_start_n = base_const + c2 * (p_i + 1) + c3_first;
        // Adjust if initial row_start_n <= 0 (only possible at tiny p <= 7)
        let mut row_div = if row_start_n >= 0 {
            self.scalar_mul(&d0, row_start_n as u128, &mut ops)
        } else {
            self.scalar_mul(&d0, (-row_start_n) as u128, &mut ops)
                .negate(self.p)
        };

        while c2 <= c2_bound {
            let mut cur_n = row_start_n;
            let mut cur_div = row_div;
            let mut c3 = c3_first;
            while c3 <= c3_bound {
                if cur_n >= weil_lo && cur_n <= weil_hi && cur_div.is_identity() {
                    candidates.push(cur_n as u128);
                }
                c3 += p_i;
                cur_n += p_i;
                if c3 <= c3_bound {
                    cur_div = self.cantor_add(&cur_div, &p_div, &mut ops);
                }
            }
            c2 += p_i;
            row_start_n += p_i * (p_i + 1);
            if c2 <= c2_bound {
                row_div = self.cantor_add(&row_div, &p_p1_div, &mut ops);
            }
        }

        candidates.sort_unstable();
        candidates.dedup();
        candidates.retain(|&n| {
            probes
                .iter()
                .all(|d| self.scalar_mul(d, n, &mut ops).is_identity())
        });

        match candidates.as_slice() {
            [unique] => Ok(*unique),
            [] => Err("no Jacobian order candidate survived 24-probe verification".into()),
            many => {
                // Disambiguate with additional probes if a small torsion factor caused multiples.
                let extra: Vec<MumfordDiv3> = (0..40)
                    .map(|_| self.random_divisor(&mut rng, &mut ops))
                    .collect();
                let surv: Vec<u128> = many
                    .iter()
                    .copied()
                    .filter(|&n| {
                        extra
                            .iter()
                            .all(|d| self.scalar_mul(d, n, &mut ops).is_identity())
                    })
                    .collect();
                if surv.len() == 1 {
                    Ok(surv[0])
                } else {
                    Err(format!("ambiguous Jacobian order candidates: {surv:?}"))
                }
            }
        }
    }

    /// Sample a uniform-like degree-3 divisor by summing 3 random affine curve points.
    pub fn random_divisor(&self, rng: &mut Rng64, ops: &mut OpCount) -> MumfordDiv3 {
        let mut acc = MumfordDiv3::IDENTITY;
        let mut placed = 0;
        while placed < 3 {
            let h = rng.next_u64();
            let x = h % self.p;
            let fx = self.eval_f_raw(x);
            let Some(y0) = sqrt_mod_raw(fx, self.p) else {
                continue;
            };
            let y = if (h >> 63) & 1 == 1 && y0 != 0 {
                self.p - y0
            } else {
                y0
            };
            let pt = self.point_divisor(x, y).expect("valid affine point");
            acc = self.cantor_add(&acc, &pt, ops);
            placed += 1;
        }
        acc
    }
}

fn primitive_root_mod_p(p: u64) -> u64 {
    let mut n = p - 1;
    let mut primes = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            primes.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        primes.push(n);
    }
    for g in 2..p {
        if primes
            .iter()
            .all(|&q| pow_mod_u64_raw(g, (p - 1) / q, p) != 1)
        {
            return g;
        }
    }
    unreachable!("every prime field has a primitive root")
}

#[inline]
fn reduce_phi7(mut a: [i128; 7]) -> [i128; 7] {
    let top = a[6];
    for c in &mut a {
        *c -= top;
    }
    a
}

#[inline]
fn mul_phi7(a: [i128; 7], b: [i128; 7]) -> [i128; 7] {
    let mut out = [0i128; 7];
    for i in 0..6 {
        if a[i] == 0 {
            continue;
        }
        for j in 0..6 {
            out[(i + j) % 7] += a[i] * b[j];
        }
    }
    reduce_phi7(out)
}

fn poly_mul_trunc(a: &[u64], b: &[u64], p: u64, cap: usize) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let out_len = (a.len() + b.len() - 1).min(cap);
    let mut acc = vec![0u128; out_len];
    for (i, &ai) in a.iter().enumerate() {
        if i >= out_len || ai == 0 {
            continue;
        }
        let ai128 = ai as u128;
        let j_max = (out_len - i).min(b.len());
        for j in 0..j_max {
            acc[i + j] += ai128 * (b[j] as u128);
        }
    }
    let p128 = p as u128;
    let mut out: Vec<u64> = acc.into_iter().map(|v| (v % p128) as u64).collect();
    while out.last() == Some(&0) {
        out.pop();
    }
    out
}

fn poly_pow_trunc(base_f: &[u64; 8], mut exp: u64, p: u64, cap: usize) -> Vec<u64> {
    let mut res = vec![1u64];
    let mut base = base_f.to_vec();
    while exp > 0 {
        if exp & 1 == 1 {
            res = poly_mul_trunc(&res, &base, p, cap);
        }
        exp >>= 1;
        if exp > 0 {
            base = poly_mul_trunc(&base, &base, p, cap);
        }
    }
    res
}

/// Factor `order = h * r` with `r` prime, `r > max_h`, `h <= max_h` (choosing largest prime `r`).
pub fn split_subgroup_order(order: u128, max_h: u128) -> Option<(u128, u128)> {
    for h in 1..=max_h {
        if order.is_multiple_of(h) {
            let r = order / h;
            if r > max_h && !order.is_multiple_of(r * r) && is_prime_u128(r) {
                return Some((h, r));
            }
        }
    }
    None
}

/// Public HECDLP challenge generator (used ONLY by test/campaign harnesses; `solve` never receives
/// `ChallengeInstance`, only `(curve, d1, d2, r, seed)`).
#[derive(Clone, Debug)]
pub struct ChallengeInstance {
    pub curve: Genus3Curve,
    pub order: u128,
    pub cofactor: u128,
    pub r: u128,
    pub d1: MumfordDiv3,
    pub d2: MumfordDiv3,
    pub planted_scalar_for_harness_assert_only: u128,
}

impl ChallengeInstance {
    /// Deterministically sample a general monic septic over `F_p` admitting `#J = h * r`
    /// with prime `r` and `h <= max_h`, together with `(d1, d2 = [d] d1)`.
    pub fn generate_general(p: u64, rung_seed: u64, max_h: u128) -> Result<Self, String> {
        let mut rng = Rng64::new(rung_seed ^ (p << 17) ^ 0x3333_7777);
        for _ in 0..512 {
            let f = [
                rng.gen_range_u64(p),
                rng.gen_range_u64(p),
                rng.gen_range_u64(p),
                rng.gen_range_u64(p),
                rng.gen_range_u64(p),
                rng.gen_range_u64(p),
                rng.gen_range_u64(p),
                1,
            ];
            let Ok(curve) = Genus3Curve::new(p, f) else {
                continue;
            };
            let Ok(order) = curve.certified_jacobian_order(rng.next_u64()) else {
                continue;
            };
            let Some((h, r)) = split_subgroup_order(order, max_h) else {
                continue;
            };
            if let Some(inst) = Self::from_curve_and_order(curve, order, h, r, &mut rng) {
                return Ok(inst);
            }
        }
        Err(format!(
            "no admissible general septic found at p={p} within 512 trials"
        ))
    }

    /// Deterministically sample a cyclic septic `y^2 = x^7 + a` over `p = 1 mod 14`
    /// with Jacobi-sum certified `#J = h * r` (`r` prime).
    pub fn generate_cyclic(p: u64, rung_seed: u64, max_h: u128) -> Result<Self, String> {
        let mut rng = Rng64::new(rung_seed ^ (p << 21) ^ 0x7140_7140);
        let start_a = 1 + rng.gen_range_u64(p - 1);
        for step in 0..(p - 1) {
            let a = 1 + ((start_a - 1 + step) % (p - 1));
            let curve = Genus3Curve::new_cyclic(p, a)?;
            let order = curve.jacobi_sum_order()?;
            let Some((h, r)) = split_subgroup_order(order, max_h) else {
                continue;
            };
            if let Some(inst) = Self::from_curve_and_order(curve, order, h, r, &mut rng) {
                return Ok(inst);
            }
        }
        // Fallback: factor full Jacobi-sum order completely and extract its largest prime factor r
        for step in 0..(p - 1) {
            let a = 1 + ((start_a - 1 + step) % (p - 1));
            let curve = Genus3Curve::new_cyclic(p, a)?;
            let order = curve.jacobi_sum_order()?;
            if let Some((h, r)) = largest_prime_subgroup(order) {
                if r >= 29 {
                    if let Some(inst) = Self::from_curve_and_order(curve, order, h, r, &mut rng) {
                        return Ok(inst);
                    }
                }
            }
        }
        Err(format!("no admissible cyclic septic found at p={p}"))
    }

    fn from_curve_and_order(
        curve: Genus3Curve,
        order: u128,
        cofactor: u128,
        r: u128,
        rng: &mut Rng64,
    ) -> Option<Self> {
        let mut ops = OpCount::ZERO;
        let mut d1 = MumfordDiv3::IDENTITY;
        for _ in 0..64 {
            let raw = curve.random_divisor(rng, &mut ops);
            let cand = curve.scalar_mul(&raw, cofactor, &mut ops);
            if !cand.is_identity() && curve.scalar_mul(&cand, r, &mut ops).is_identity() {
                d1 = cand;
                break;
            }
        }
        if d1.is_identity() {
            return None;
        }
        let secret = rng.gen_nonzero_u128(r);
        let d2 = curve.scalar_mul(&d1, secret, &mut ops);
        let _ = inv_mod_u64_raw(1, curve.p);
        Some(Self {
            curve,
            order,
            cofactor,
            r,
            d1,
            d2,
            planted_scalar_for_harness_assert_only: secret,
        })
    }
}

/// Extract `(h, r)` where `r` is the largest multiplicity-1 prime factor of `order`.
pub fn largest_prime_subgroup(order: u128) -> Option<(u128, u128)> {
    let mut rem = order;
    let mut best_r = 0u128;
    let mut d = 2u128;
    while d * d <= rem && d <= 1_000_000 {
        if rem.is_multiple_of(d) {
            let mut mult = 0u32;
            while rem.is_multiple_of(d) {
                rem /= d;
                mult += 1;
            }
            if mult == 1 && d > best_r {
                best_r = d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if rem > 1 && is_prime_u128(rem) && !order.is_multiple_of(rem * rem) && rem > best_r {
        best_r = rem;
    }
    if best_r >= 5 {
        Some((order / best_r, best_r))
    } else {
        None
    }
}

//! Strictly general ordinary non-special Genus-3 hyperelliptic curves `C_3: y^2 = f_7(x)`,
//! reduced Mumford Jacobian `Jac(C_3)(F_p)`, pure-algebraic Cartier-Manin / Hasse-Witt
//! `L`-polynomial order certification, and Lead R2-L1 Balanced Split Even-Model
//! (`Y^2 = F_8(X)`, `infty_+, infty_- in C(F_p)`) with Half-GCD / Pade degree-3 residual norms.

use crate::field::{
    inv_mod_u64_raw, is_prime_u128, mix64, mul_mod_u128, pow_mod_u64_raw, sqrt_mod_raw, Fp,
    OpCount, Rng64,
};

/// Programmatic non-special elliptic-curve guard (`Delta != 0`, `j != 0, 1728`, ordinary,
/// non-anomalous, high embedding degree) for cover/quotient validation and eligibility tests.
pub fn validate_elliptic_non_special(
    p: u64,
    a: u64,
    b: u64,
    order_opt: Option<u64>,
) -> Result<u64, String> {
    if p < 5 || !is_prime_u128(p as u128) {
        return Err(format!("elliptic prime p={p} invalid"));
    }
    let a = a % p;
    let b = b % p;
    let a3 = ((a as u128 * a as u128 % p as u128) * a as u128) % p as u128;
    let b2 = (b as u128 * b as u128) % p as u128;
    let disc_core = (4 * a3 + 27 * b2) % p as u128;
    if disc_core == 0 {
        return Err("singular elliptic curve (Delta == 0 mod p)".into());
    }
    if a == 0 {
        return Err("excluded special curve j(E) == 0 mod p (a == 0)".into());
    }
    if b == 0 {
        return Err("excluded special curve j(E) == 1728 mod p (b == 0)".into());
    }
    let inv_core = inv_mod_u64_raw(disc_core as u64, p) as u128;
    let j = (1728u128 * ((4 * a3) % p as u128) % p as u128 * inv_core) % p as u128;
    if j == 0 || j == (1728 % p as u128) {
        return Err(format!("excluded special j-invariant j={j} mod {p}"));
    }
    if let Some(n) = order_opt {
        if n == p {
            return Err("excluded anomalous elliptic curve (#E == p)".into());
        }
        let trace_mod_p = ((p as i128 + 1 - n as i128).rem_euclid(p as i128)) as u64;
        if trace_mod_p == 0 {
            return Err("excluded supersingular elliptic curve (t == 0 mod p)".into());
        }
        if is_prime_u128(n as u128) {
            let mut pk = 1u128;
            for k in 1..=12 {
                pk = mul_mod_u128(pk, p as u128, n as u128);
                if pk == 1 {
                    return Err(format!("excluded low embedding degree k={k}"));
                }
            }
        }
    }
    Ok(j as u64)
}

/// Reduced Mumford divisor `[u(x), v(x)]` on `Jac(C_3)(F_p)`.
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

// ── Strictly General Ordinary Non-Special Genus-3 Curve y^2 = f_7(x) ────────

/// Smooth general ordinary non-special genus-3 curve `C_3: y^2 = f_7(x)` over `F_p`.
/// Enforces: `gcd(f, f') = 1`, non-isotrivial asymmetry (`Aut(C_3) = {+-1}`), and full
/// ordinary Cartier-Manin / Hasse-Witt rank `= 3` (`det(W) != 0 mod p`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Genus3Curve {
    pub p: u64,
    pub f: [u64; 8],
    pub hw_det_mod_p: u64,
}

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

/// Shift `f_7(x)` to depressed form `g(t) = f_7(t - f[6]/7)` (`g[6] == 0`) for `p > 7`.
fn depressed_septic_coeffs(p: u64, f: &[u64; 8]) -> [u64; 8] {
    if p == 7 {
        return *f;
    }
    let inv7 = inv_mod_u64_raw(7 % p, p);
    let shift = ((p - f[6]) * inv7) % p;
    // Expand f(t + shift) via synthetic Taylor shifts:
    let mut g = *f;
    for i in 0..8 {
        for j in (i..7).rev() {
            g[j] = (g[j] + g[j + 1] * shift) % p;
        }
    }
    g
}

impl Genus3Curve {
    /// Construct and rigorously validate a general ordinary non-special genus-3 curve.
    pub fn new_general_ordinary(p: u64, f: [u64; 8]) -> Result<Self, String> {
        if !(11..(1u64 << 31)).contains(&p) || !is_prime_u128(p as u128) {
            return Err(format!("p={p} must be an odd prime in [11, 2^31)"));
        }
        if f[7] != 1 {
            return Err("f_7(x) must be monic (f[7] == 1)".into());
        }
        if f.iter().any(|&c| c >= p) {
            return Err("curve coefficient not reduced mod p".into());
        }

        // 1. Non-isotrivial / asymmetric guard (reject y^2 = x^7 + a, x^7 + a*x, bielliptic/involution):
        let dep = depressed_septic_coeffs(p, &f);
        let nz_interior = (0..6).filter(|&i| dep[i] != 0).count();
        let has_even_deg = dep[0] != 0 || dep[2] != 0 || dep[4] != 0;
        let has_odd_deg = dep[1] != 0 || dep[3] != 0 || dep[5] != 0;
        if nz_interior < 4 || !has_even_deg || !has_odd_deg {
            return Err(
                "excluded isotrivial or extra-automorphism curve (requires general asymmetric septic)"
                    .into(),
            );
        }

        // 2. Smoothness guard: Delta(f_7) != 0 mod p (squarefree check):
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
            return Err("singular septic (f_7 not squarefree mod p)".into());
        }

        // 3. Ordinary Cartier-Manin / Hasse-Witt rank == 3 guard (`det(W) != 0 mod p`):
        let (_, _, c3_mod_p) = compute_hasse_witt_lpoly_mod_p(p, &f);
        let hw_det = (p - c3_mod_p) % p;
        if hw_det == 0 {
            return Err("excluded non-ordinary / supersingular curve (Hasse-Witt rank < 3)".into());
        }

        Ok(Self {
            p,
            f,
            hw_det_mod_p: hw_det,
        })
    }

    /// Validate that `#J(C_3)(F_p)` and prime subgroup order `r` are non-anomalous and
    /// high-embedding-degree (`p^k != 1 mod r` for `1 <= k <= 12`).
    pub fn validate_subgroup_order(&self, order: u128, r: u128) -> Result<(), String> {
        let p = self.p as u128;
        if order == p * p * p {
            return Err("excluded anomalous Jacobian (#J == p^3)".into());
        }
        if r == p {
            return Err("excluded anomalous prime subgroup (r == p)".into());
        }
        if r < 5 || !is_prime_u128(r) || !order.is_multiple_of(r) || order.is_multiple_of(r * r) {
            return Err(format!("invalid prime subgroup order r={r} for #J={order}"));
        }
        let mut pk = 1u128;
        for k in 1..=12 {
            pk = mul_mod_u128(pk, p, r);
            if pk == 1 {
                return Err(format!("excluded low embedding degree k={k} (r={r})"));
            }
        }
        Ok(())
    }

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

    #[inline]
    pub fn eval_f_raw(&self, x: u64) -> u64 {
        let p = self.p;
        let mut acc = 1u64;
        for i in (0..7).rev() {
            acc = (acc * x + self.f[i]) % p;
        }
        acc
    }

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

    #[inline]
    fn fast_stage1(&self, a: &MumfordDiv3, b: &MumfordDiv3, ops: &mut OpCount) -> FastStage1 {
        if a.deg != 3 || b.deg != 3 || a.u == b.u {
            return FastStage1::Fallback(*a, *b);
        }
        let fp = Fp::new(self.p);
        let (u10, u11, u12) = (a.u[0], a.u[1], a.u[2]);
        let (u20, u21, u22) = (b.u[0], b.u[1], b.u[2]);

        let c00 = fp.sub(u10, u20, ops);
        let c01 = fp.sub(u11, u21, ops);
        let c02 = fp.sub(u12, u22, ops);

        let c10 = fp.neg(fp.mul(c02, u20, ops), ops);
        let c11 = fp.sub(c00, fp.mul(c02, u21, ops), ops);
        let c12 = fp.sub(c01, fp.mul(c02, u22, ops), ops);

        let c20 = fp.neg(fp.mul(c12, u20, ops), ops);
        let c21 = fp.sub(c10, fp.mul(c12, u21, ops), ops);
        let c22 = fp.sub(c11, fp.mul(c12, u22, ops), ops);

        let w0 = fp.sub(b.v[0], a.v[0], ops);
        let w1 = fp.sub(b.v[1], a.v[1], ops);
        let w2 = fp.sub(b.v[2], a.v[2], ops);

        let m01 = fp.sub(fp.mul(c00, c11, ops), fp.mul(c01, c10, ops), ops);
        let m02 = fp.sub(fp.mul(c00, c12, ops), fp.mul(c02, c10, ops), ops);
        let m12 = fp.sub(fp.mul(c01, c12, ops), fp.mul(c02, c11, ops), ops);

        let det = fp.add(
            fp.sub(fp.mul(c20, m12, ops), fp.mul(c21, m02, ops), ops),
            fp.mul(c22, m01, ops),
            ops,
        );
        if det == 0 {
            return FastStage1::Fallback(*a, *b);
        }

        let s2_t = fp.add(
            fp.sub(fp.mul(w0, m12, ops), fp.mul(w1, m02, ops), ops),
            fp.mul(w2, m01, ops),
            ops,
        );
        if s2_t == 0 {
            return FastStage1::Fallback(*a, *b);
        }

        let n01 = fp.sub(fp.mul(w0, c21, ops), fp.mul(w1, c20, ops), ops);
        let n02 = fp.sub(fp.mul(w0, c22, ops), fp.mul(w2, c20, ops), ops);
        let n12 = fp.sub(fp.mul(w1, c22, ops), fp.mul(w2, c21, ops), ops);

        let s0_t = fp.sub(
            fp.sub(fp.mul(c11, n02, ops), fp.mul(c10, n12, ops), ops),
            fp.mul(c12, n01, ops),
            ops,
        );
        let s1_t = fp.add(
            fp.sub(fp.mul(c00, n12, ops), fp.mul(c01, n02, ops), ops),
            fp.mul(c02, n01, ops),
            ops,
        );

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

        let sh0 = fp.mul(s0_t, s2_t_inv, ops);
        let sh1 = fp.mul(s1_t, s2_t_inv, ops);

        let l0 = fp.mul(sh0, u10, ops);
        let l1 = fp.add(fp.mul(sh0, u11, ops), fp.mul(sh1, u10, ops), ops);
        let l2 = fp.add(
            fp.add(fp.mul(sh0, u12, ops), fp.mul(sh1, u11, ops), ops),
            u10,
            ops,
        );
        let l3 = fp.add(fp.add(sh0, fp.mul(sh1, u12, ops), ops), u11, ops);
        let l4 = fp.add(sh1, u12, ops);

        let tau = fp.dbl(sig_inv, ops);
        let a6 = fp.add(l4, sh1, ops);
        let a5 = fp.add(fp.add(l3, fp.mul(sh1, l4, ops), ops), sh0, ops);
        let a4 = fp.sub(
            fp.add(
                fp.add(
                    fp.add(l2, fp.mul(sh1, l3, ops), ops),
                    fp.mul(sh0, l4, ops),
                    ops,
                ),
                fp.mul(tau, v12, ops),
                ops,
            ),
            sig_inv2,
            ops,
        );
        let v11_sh1v12 = fp.add(v11, fp.mul(sh1, v12, ops), ops);
        let k13 = fp.sub(self.f[6], u12, ops);
        let a3 = fp.sub(
            fp.add(
                fp.add(
                    fp.add(l1, fp.mul(sh1, l2, ops), ops),
                    fp.mul(sh0, l3, ops),
                    ops,
                ),
                fp.mul(tau, v11_sh1v12, ops),
                ops,
            ),
            fp.mul(sig_inv2, k13, ops),
            ops,
        );

        let q3 = fp.sub(a6, u22, ops);
        let q2 = fp.sub(fp.sub(a5, fp.mul(q3, u22, ops), ops), u21, ops);
        let q1 = fp.sub(
            fp.sub(
                fp.sub(a4, fp.mul(q2, u22, ops), ops),
                fp.mul(q3, u21, ops),
                ops,
            ),
            u20,
            ops,
        );
        let q0 = fp.sub(
            fp.sub(
                fp.sub(a3, fp.mul(q1, u22, ops), ops),
                fp.mul(q2, u21, ops),
                ops,
            ),
            fp.mul(q3, u20, ops),
            ops,
        );

        let v_3 = fp.mul(s2, l3, ops);
        let v_2 = fp.add(v12, fp.mul(s2, l2, ops), ops);
        let v_1 = fp.add(v11, fp.mul(s2, l1, ops), ops);
        let v_0 = fp.add(v10, fp.mul(s2, l0, ops), ops);

        let c5 = s2;
        let c4 = fp.mul(s2, fp.sub(l4, q3, ops), ops);

        let vp3 = fp.neg(
            fp.sub(
                fp.sub(v_3, fp.mul(c5, q2, ops), ops),
                fp.mul(c4, q3, ops),
                ops,
            ),
            ops,
        );
        let vp2 = fp.neg(
            fp.sub(
                fp.sub(v_2, fp.mul(c5, q1, ops), ops),
                fp.mul(c4, q2, ops),
                ops,
            ),
            ops,
        );
        let vp1 = fp.neg(
            fp.sub(
                fp.sub(v_1, fp.mul(c5, q0, ops), ops),
                fp.mul(c4, q1, ops),
                ops,
            ),
            ops,
        );
        let vp0 = fp.neg(fp.sub(v_0, fp.mul(c4, q0, ops), ops), ops);

        let b6 = fp.sub(self.f[6], fp.sqr(vp3, ops), ops);
        let b5 = fp.sub(self.f[5], fp.dbl(fp.mul(vp3, vp2, ops), ops), ops);
        let b4 = fp.sub(
            self.f[4],
            fp.add(fp.dbl(fp.mul(vp3, vp1, ops), ops), fp.sqr(vp2, ops), ops),
            ops,
        );

        let u_out2 = fp.sub(b6, q3, ops);
        let u_out1 = fp.sub(fp.sub(b5, fp.mul(u_out2, q3, ops), ops), q2, ops);
        let u_out0 = fp.sub(
            fp.sub(
                fp.sub(b4, fp.mul(u_out1, q3, ops), ops),
                fp.mul(u_out2, q2, ops),
                ops,
            ),
            q1,
            ops,
        );

        let v_out2 = fp.sub(fp.mul(vp3, u_out2, ops), vp2, ops);
        let v_out1 = fp.sub(fp.mul(vp3, u_out1, ops), vp1, ops);
        let v_out0 = fp.sub(fp.mul(vp3, u_out0, ops), vp0, ops);

        MumfordDiv3 {
            deg: 3,
            u: [u_out0, u_out1, u_out2],
            v: [v_out0, v_out1, v_out2],
        }
    }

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
        for i in 0..w {
            let st = self.fast_stage1(&lhs[i], &rhs[i], ops);
            if let FastStage1::Projective { den, .. } = st {
                dens.push(den);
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
                    out[i] = self.fast_stage2(&a, &b, det, s0_t, s1_t, s2_t, inv_dens[ptr], ops);
                    ptr += 1;
                }
            }
        }
    }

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

    /// Purely algebraic exact `#J(C_3)(F_p)` via Cartier-Manin / Hasse-Witt `det(I_3 - T W) mod p`
    /// + exact `F_p` point count `N_1` + Hasse-Weil congruence lift + 24-divisor annihilation check.
    pub fn certified_jacobian_order(&self, seed: u64) -> Result<u128, String> {
        let p_i = self.p as i128;
        let n1 = (self.count_affine_points_fp() + 1) as i128;
        let c1 = n1 - p_i - 1;
        let (c1_hw, c2_hw, c3_hw) = compute_hasse_witt_lpoly_mod_p(self.p, &self.f);
        assert_eq!(c1.rem_euclid(p_i) as u64, c1_hw);

        let c2_bound = 15 * p_i;
        let c3_bound = (20.0 * (self.p as f64).powf(1.5)).ceil() as i128 + 2;
        let c2_first = -c2_bound + (c2_hw as i128 + c2_bound).rem_euclid(p_i);
        let c3_first = -c3_bound + (c3_hw as i128 + c3_bound).rem_euclid(p_i);

        let sp = (self.p as f64).sqrt();
        let weil_lo = (((sp - 1.0).powi(6)) * (1.0 - 1e-9)).floor().max(1.0) as i128;
        let weil_hi = (((sp + 1.0).powi(6)) * (1.0 + 1e-9)).ceil() as i128;

        let mut rng = Rng64::new(seed ^ 0xCAFE_BABE_1234_5678);
        let mut ops = OpCount::ZERO;
        let probes: Vec<MumfordDiv3> = (0..24)
            .map(|_| self.random_divisor(&mut rng, &mut ops))
            .collect();

        let d0 = probes[0];
        let p_div = self.scalar_mul(&d0, self.p as u128, &mut ops);
        let p_p1_div = self.scalar_mul(&p_div, (self.p + 1) as u128, &mut ops);
        let base_const = (p_i * p_i * p_i + 1) + c1 * (p_i * p_i + 1);
        let mut candidates: Vec<u128> = Vec::new();

        let mut c2 = c2_first;
        let mut row_start_n = base_const + c2 * (p_i + 1) + c3_first;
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
            [] => Err("no Jacobian order candidate survived verification".into()),
            many => {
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
                    Err(format!("ambiguous Jacobian orders: {surv:?}"))
                }
            }
        }
    }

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

pub fn compute_hasse_witt_lpoly_mod_p(p: u64, f: &[u64; 8]) -> (u64, u64, u64) {
    let cap = (3 * p) as usize;
    let pow_f = poly_pow_trunc(f, (p - 1) / 2, p, cap);
    let coeff = |idx: usize| -> u64 { *pow_f.get(idx).unwrap_or(&0) };
    let mut w = [[0u64; 3]; 3];
    for i in 1..=3usize {
        for j in 1..=3usize {
            w[i - 1][j - 1] = coeff(i * (p as usize) - j);
        }
    }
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

fn poly_mul_trunc(a: &[u64], b: &[u64], p: u64, cap: usize) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let out_len = (a.len() + b.len() - 1).min(cap);
    if a.len() >= 160 && b.len() >= 160 {
        let mut dummy = OpCount::ZERO;
        let mut prod = crate::ntt::poly_mul_ntt(Fp::new(p), a, b, &mut dummy);
        if prod.len() > cap {
            prod.truncate(cap);
        }
        while prod.last() == Some(&0) {
            prod.pop();
        }
        return prod;
    }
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

// ── Lead R2-L1: Balanced Split Even-Model Y^2 = F_8(X) & Half-GCD Pade Norm ──

/// Monic split even-degree model `Y^2 = F_8(X)` birationally isomorphic to `y^2 = f_7(x)`
/// via `X = 1 / (x - x_0)`, `Y = y / (y_0 (x - x_0)^4)` for rational `P_0 = (x_0, y_0)` (`y_0 != 0`),
/// with truncated series `Y_inf(X) = X^4 + c_3 X^3 + c_2 X^2 + c_1 X + c_0` (`deg(F_8 - Y_inf^2) <= 3`).
#[derive(Clone, Debug)]
pub struct SplitEvenModel {
    pub p: u64,
    pub x0: u64,
    pub y0: u64,
    pub y0_inv: u64,
    /// `F_8(X) = sum_{i=0}^8 f8[i] X^i`, monic (`f8[8] == 1`, `f8[0] == 0`).
    pub f8: [u64; 9],
    /// `Y_inf(X) = X^4 + y_inf[3] X^3 + y_inf[2] X^2 + y_inf[1] X + y_inf[0]`.
    pub y_inf: [u64; 5],
    /// `delta_f(X) = F_8(X) - Y_inf(X)^2` (`deg <= 3`).
    pub delta_f: [u64; 4],
}

/// Output of Half-GCD / Pade degree-3 residual norm on `Y^2 = F_8(X)`.
#[derive(Clone, Debug)]
pub struct PadeDeg3Residual {
    /// Denominator `B(X) = b1 * X + b0` (`b1 in {0, 1}`).
    pub b0: u64,
    pub b1: u64,
    /// Remainder `r(X) = r1 * X + r0`.
    pub r0: u64,
    pub r1: u64,
    /// Monic residual polynomial `R_pade(X)` (`deg <= 3`), lowest degree first.
    pub res_deg: u8,
    pub res_u: [u64; 3],
    /// Exact integer coefficient of `[P_0 - infty_odd]` in the pullback principal-divisor identity
    /// `D_odd + sum_{j=1}^{res_deg} [P_{Q_j} - infty_odd] + p0_mult * [P_0 - infty_odd] == 0`.
    pub p0_mult: i8,
}

impl SplitEvenModel {
    /// Construct the split even-degree model from `curve` and the first rational non-Weierstrass
    /// point `(x_0, y_0)` (`y_0 != 0`), charging every field op to `ops`.
    pub fn from_odd_curve(curve: &Genus3Curve, ops: &mut OpCount) -> Result<Self, String> {
        let p = curve.p;
        let mut chosen = None;
        for x in 0..p {
            let fx = curve.eval_f(x, ops);
            if fx != 0 {
                if let Some(y) = sqrt_mod_raw(fx, p) {
                    if y != 0 {
                        chosen = Some((x, y));
                        break;
                    }
                }
            }
        }
        let (x0, y0) =
            chosen.ok_or_else(|| "no non-Weierstrass rational point found".to_string())?;
        Self::from_odd_point(curve, x0, y0, ops)
    }

    pub fn from_odd_point(
        curve: &Genus3Curve,
        x0: u64,
        y0: u64,
        ops: &mut OpCount,
    ) -> Result<Self, String> {
        let p = curve.p;
        let fp = Fp::new(p);
        if y0 == 0 || fp.sqr(y0, ops) != curve.eval_f(x0, ops) {
            return Err("base point P_0 must satisfy y_0^2 = f_7(x_0) != 0".into());
        }
        let y0_inv = fp.inv(y0, ops);
        let y0_inv2 = fp.sqr(y0_inv, ops);

        // Shift f_7(x0 + t) = sum_{k=0}^7 ft[k] t^k:
        let mut ft = curve.f;
        for i in 0..8 {
            for j in (i..7).rev() {
                let prod = fp.mul(ft[j + 1], x0, ops);
                ft[j] = fp.add(ft[j], prod, ops);
            }
        }
        // F_8(X) = X^8 + sum_{k=1}^7 (ft[k] / y0^2) X^{8 - k}
        let mut f8 = [0u64; 9];
        f8[8] = 1;
        for k in 1..=7 {
            f8[8 - k] = fp.mul(ft[k], y0_inv2, ops);
        }

        // Truncated square-root series Y_inf(X) = X^4 + c3 X^3 + c2 X^2 + c1 X + c0:
        let inv2 = p.div_ceil(2);
        let c3 = fp.mul(f8[7], inv2, ops);
        let c2 = fp.mul(fp.sub(f8[6], fp.sqr(c3, ops), ops), inv2, ops);
        let c1 = fp.mul(
            fp.sub(f8[5], fp.dbl(fp.mul(c3, c2, ops), ops), ops),
            inv2,
            ops,
        );
        let c0 = fp.mul(
            fp.sub(
                fp.sub(f8[4], fp.dbl(fp.mul(c3, c1, ops), ops), ops),
                fp.sqr(c2, ops),
                ops,
            ),
            inv2,
            ops,
        );
        let y_inf = [c0, c1, c2, c3, 1];

        // Compute delta_f(X) = F_8(X) - Y_inf(X)^2 (deg <= 3):
        let d3 = fp.sub(
            f8[3],
            fp.add(
                fp.dbl(fp.mul(c3, c0, ops), ops),
                fp.dbl(fp.mul(c2, c1, ops), ops),
                ops,
            ),
            ops,
        );
        let d2 = fp.sub(
            f8[2],
            fp.add(fp.dbl(fp.mul(c2, c0, ops), ops), fp.sqr(c1, ops), ops),
            ops,
        );
        let d1 = fp.sub(f8[1], fp.dbl(fp.mul(c1, c0, ops), ops), ops);
        let d0 = fp.sub(f8[0], fp.sqr(c0, ops), ops);

        Ok(Self {
            p,
            x0,
            y0,
            y0_inv,
            f8,
            y_inf,
            delta_f: [d0, d1, d2, d3],
        })
    }

    #[inline]
    pub fn eval_y_inf(&self, big_x: u64, ops: &mut OpCount) -> u64 {
        let fp = Fp::new(self.p);
        let mut acc = 1u64;
        for i in (0..4).rev() {
            acc = fp.mul(acc, big_x, ops);
            acc = fp.add(acc, self.y_inf[i], ops);
        }
        acc
    }

    /// Map affine odd-model point `(x, y)` (`x != x0`) to split even-model `(X, Y)`.
    #[inline]
    pub fn odd_to_even_point(&self, x: u64, y: u64, ops: &mut OpCount) -> Option<(u64, u64)> {
        if x == self.x0 {
            return None;
        }
        let fp = Fp::new(self.p);
        let dx = fp.sub(x, self.x0, ops);
        let big_x = fp.inv(dx, ops);
        let x2 = fp.sqr(big_x, ops);
        let x4 = fp.sqr(x2, ops);
        let big_y = fp.mul(fp.mul(y, self.y0_inv, ops), x4, ops);
        Some((big_x, big_y))
    }

    /// Map affine split even-model point `(X, Y)` (`X != 0`) back to odd-model `(x, y)`.
    #[inline]
    pub fn even_to_odd_point(
        &self,
        big_x: u64,
        big_y: u64,
        ops: &mut OpCount,
    ) -> Option<(u64, u64)> {
        if big_x == 0 {
            return None; // maps to odd-model point at infinity (zero contribution to [P - infty])
        }
        let fp = Fp::new(self.p);
        let x_inv = fp.inv(big_x, ops);
        let x = fp.add(self.x0, x_inv, ops);
        let xi2 = fp.sqr(x_inv, ops);
        let xi4 = fp.sqr(xi2, ops);
        let y = fp.mul(fp.mul(self.y0, big_y, ops), xi4, ops);
        Some((x, y))
    }

    /// Map a reduced degree-3 odd-model Mumford divisor `div = [u(x), v(x)]` (`u(x0) != 0`)
    /// to its equivalent degree-3 Mumford pair `(U(X), V(X))` on `Y^2 = F_8(X)`.
    pub fn map_odd_div_to_even(
        &self,
        div: &MumfordDiv3,
        ops: &mut OpCount,
    ) -> Option<([u64; 3], [u64; 3])> {
        if div.deg != 3 {
            return None;
        }
        let fp = Fp::new(self.p);
        // Shift u(x0 + t) = t^3 + tu2 t^2 + tu1 t + tu0
        let mut tu = [div.u[0], div.u[1], div.u[2], 1];
        for i in 0..4 {
            for j in (i..3).rev() {
                tu[j] = fp.add(tu[j], fp.mul(tu[j + 1], self.x0, ops), ops);
            }
        }
        if tu[0] == 0 {
            return None;
        }
        let tu0_inv = fp.inv(tu[0], ops);
        let big_u = [
            tu0_inv,
            fp.mul(tu[2], tu0_inv, ops),
            fp.mul(tu[1], tu0_inv, ops),
        ];

        // Shift v(x0 + t) = tv2 t^2 + tv1 t + tv0; Y = (X^2 / y0) * (tv0 X^2 + tv1 X + tv2) mod U(X)
        let mut tv = [div.v[0], div.v[1], div.v[2]];
        for i in 0..3 {
            for j in (i..2).rev() {
                tv[j] = fp.add(tv[j], fp.mul(tv[j + 1], self.x0, ops), ops);
            }
        }
        // Poly P(X) = (tv0/y0) X^4 + (tv1/y0) X^3 + (tv2/y0) X^2, reduce mod monic X^3 + U2 X^2 + U1 X + U0
        let c4 = fp.mul(tv[0], self.y0_inv, ops);
        let c3 = fp.mul(tv[1], self.y0_inv, ops);
        let c2 = fp.mul(tv[2], self.y0_inv, ops);

        let r3 = fp.sub(c3, fp.mul(c4, big_u[2], ops), ops);
        let r2 = fp.sub(c2, fp.mul(c4, big_u[1], ops), ops);
        let r1 = fp.neg(fp.mul(c4, big_u[0], ops), ops);

        let v2 = fp.sub(r2, fp.mul(r3, big_u[2], ops), ops);
        let v1 = fp.sub(r1, fp.mul(r3, big_u[1], ops), ops);
        let v0 = fp.neg(fp.mul(r3, big_u[0], ops), ops);

        Some((big_u, [v0, v1, v2]))
    }

    /// Lead R2-L1 Half-GCD / Pade Degree-3 Residual Norm:
    /// Given `(U(X), V(X))` (`deg U = 3`, `deg V <= 2`) on `Y^2 = F_8(X)`, finds
    /// `B(X) (V(X) - Y_inf(X)) === r(X) (mod U(X))` with `deg B <= 1, deg r <= 1`,
    /// and returns the monic residual `R_pade(X) = (B^2 F_8 - (B Y_inf + r)^2) / U` (`deg <= 3`)!
    pub fn pade_deg3_residual(
        &self,
        big_u: &[u64; 3],
        big_v: &[u64; 3],
        ops: &mut OpCount,
    ) -> Option<PadeDeg3Residual> {
        let fp = Fp::new(self.p);

        // Compute w(X) = (V(X) - Y_inf(X)) mod U(X):
        // Reduce Y_inf(X) = X^4 + c3 X^3 + c2 X^2 + c1 X + c0 mod (X^3 + u2 X^2 + u1 X + u0):
        let a3 = fp.sub(self.y_inf[3], big_u[2], ops);
        let a2 = fp.sub(self.y_inf[2], big_u[1], ops);
        let a1 = fp.sub(self.y_inf[1], big_u[0], ops);
        let yi2 = fp.sub(a2, fp.mul(a3, big_u[2], ops), ops);
        let yi1 = fp.sub(a1, fp.mul(a3, big_u[1], ops), ops);
        let yi0 = fp.sub(self.y_inf[0], fp.mul(a3, big_u[0], ops), ops);

        let w0 = fp.sub(big_v[0], yi0, ops);
        let w1 = fp.sub(big_v[1], yi1, ops);
        let w2 = fp.sub(big_v[2], yi2, ops);

        // Half-GCD / Pade step: find B(X) (deg <= 1) so deg(B * w mod U) <= 1:
        let (b0, b1, r0, r1, c_minus) = if w2 == 0 {
            (1u64, 0u64, w0, w1, 4i8)
        } else {
            let w2_inv = fp.inv(w2, ops);
            let b0 = fp.sub(big_u[2], fp.mul(w1, w2_inv, ops), ops);
            // r(X) = (X + b0) * w(X) mod U(X), guaranteed deg <= 1:
            let xw0 = fp.neg(fp.mul(w2, big_u[0], ops), ops);
            let xw1 = fp.sub(w0, fp.mul(w2, big_u[1], ops), ops);
            let r0 = fp.add(xw0, fp.mul(b0, w0, ops), ops);
            let r1 = fp.add(xw1, fp.mul(b0, w1, ops), ops);
            (b0, 1u64, r0, r1, 5i8)
        };

        // Compute norm N(X) = B(X)^2 * delta_f(X) - 2 * B(X) * Y_inf(X) * r(X) - r(X)^2 (deg <= 6):
        let b_poly = if b1 == 1 {
            Poly::from_slice(&[b0, 1])
        } else {
            Poly::constant(b0)
        };
        let r_poly = Poly::from_slice(&[r0, r1]);
        let df_poly = Poly::from_slice(&self.delta_f);
        let yi_poly = Poly::from_slice(&self.y_inf);

        let b2 = poly_sqr(fp, &b_poly, ops);
        let term1 = poly_mul(fp, &b2, &df_poly, ops);
        let b_yi = poly_mul(fp, &b_poly, &yi_poly, ops);
        let b_yi_r = poly_mul(fp, &b_yi, &r_poly, ops);
        let two_b_yi_r = poly_add(fp, &b_yi_r, &b_yi_r, ops);
        let r2 = poly_sqr(fp, &r_poly, ops);
        let sub_part = poly_add(fp, &two_b_yi_r, &r2, ops);
        let norm = poly_sub(fp, &term1, &sub_part, ops);

        let u_poly = Poly::from_slice(&[big_u[0], big_u[1], big_u[2], 1]);
        let (q_raw, rem) = poly_divrem(fp, &norm, &u_poly, ops);
        if !rem.is_zero() || q_raw.is_zero() || q_raw.deg() > 3 {
            return None;
        }
        let q_monic = if q_raw.lead() == 1 {
            q_raw
        } else {
            let li = fp.inv(q_raw.lead(), ops);
            poly_scale(fp, &q_raw, li, ops)
        };
        let res_deg = q_monic.deg() as u8;
        let mut res_u = [0u64; 3];
        res_u[..(res_deg as usize)].copy_from_slice(&q_monic.c[..(res_deg as usize)]);
        let p0_mult = 2 * c_minus - 3 - (res_deg as i8);
        Some(PadeDeg3Residual {
            b0,
            b1,
            r0,
            r1,
            res_deg,
            res_u,
            p0_mult,
        })
    }

    /// Evaluate the Pade function's `Y`-coordinate `Y(X) = Y_inf(X) + r(X) / B(X)` at root `X`
    /// of `R_pade(X)` and pull back to odd-model affine `(x, y)` (returns `Ok(None)` if `X == 0`,
    /// which maps to `infty_odd`, or `Err(())` if `B(X) == 0`).
    #[allow(clippy::result_unit_err)]
    pub fn pade_root_to_odd_point(
        &self,
        pade: &PadeDeg3Residual,
        big_x: u64,
        ops: &mut OpCount,
    ) -> Result<Option<(u64, u64)>, ()> {
        if big_x == 0 {
            return Ok(None);
        }
        let fp = Fp::new(self.p);
        let bx = if pade.b1 == 1 {
            fp.add(big_x, pade.b0, ops)
        } else {
            pade.b0
        };
        if bx == 0 {
            return Err(());
        }
        let rx = fp.add(fp.mul(pade.r1, big_x, ops), pade.r0, ops);
        let yi = self.eval_y_inf(big_x, ops);
        let big_y = fp.add(yi, fp.mul(rx, fp.inv(bx, ops), ops), ops);
        Ok(self.even_to_odd_point(big_x, big_y, ops))
    }
}

// ── General Ordinary Non-Special Challenge Instance Generator ───────────────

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

/// Public benchmark instance (the harness holds `planted_scalar_for_assert_only`;
/// solvers NEVER receive `ChallengeInstance`, only `(curve, d1, d2, r_or_none, seed)`).
#[derive(Clone, Debug)]
pub struct ChallengeInstance {
    pub curve: Genus3Curve,
    pub order: u128,
    pub cofactor: u128,
    pub r: u128,
    pub d1: MumfordDiv3,
    pub d2: MumfordDiv3,
    pub planted_scalar_for_assert_only: u128,
}

impl ChallengeInstance {
    pub fn generate_general_ordinary(p: u64, rung_seed: u64, max_h: u128) -> Result<Self, String> {
        let mut rng = Rng64::new(rung_seed ^ (p << 17) ^ 0x2026_1208);
        for _ in 0..1024 {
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
            let Ok(curve) = Genus3Curve::new_general_ordinary(p, f) else {
                continue;
            };
            let Ok(order) = curve.certified_jacobian_order(rng.next_u64()) else {
                continue;
            };
            let Some((h, r)) = split_subgroup_order(order, max_h) else {
                continue;
            };
            if curve.validate_subgroup_order(order, r).is_err() {
                continue;
            }
            let mut ops = OpCount::ZERO;
            let mut d1 = MumfordDiv3::IDENTITY;
            for _ in 0..64 {
                let raw = curve.random_divisor(&mut rng, &mut ops);
                let cand = curve.scalar_mul(&raw, h, &mut ops);
                if !cand.is_identity() && curve.scalar_mul(&cand, r, &mut ops).is_identity() {
                    d1 = cand;
                    break;
                }
            }
            if d1.is_identity() {
                continue;
            }
            let secret = rng.gen_nonzero_u128(r);
            let d2 = curve.scalar_mul(&d1, secret, &mut ops);
            return Ok(Self {
                curve,
                order,
                cofactor: h,
                r,
                d1,
                d2,
                planted_scalar_for_assert_only: secret,
            });
        }
        Err(format!("no admissible general ordinary septic at p={p}"))
    }
}

/// Quick helper used by curve tests (`pow_mod` visibility).
pub fn is_quadratic_residue_raw(a: u64, p: u64) -> bool {
    let a = a % p;
    a != 0 && pow_mod_u64_raw(a, (p - 1) / 2, p) == 1
}

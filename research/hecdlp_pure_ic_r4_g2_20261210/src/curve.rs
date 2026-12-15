//! Smooth general ordinary non-special genus-2 hyperelliptic curves `C_2: y^2 = f_5(x)`
//! over `F_p`, reduced Mumford divisors, generic Cantor composition/reduction, and
//! explicit affine Harley chord-and-tangent addition/doubling with `W`-lane batch inversion.

use crate::field::{
    batch_inv, fadd, fdbl, finv, fmul, fneg, fsqr, fsub, prime_factors_desc, sqrt_uncounted,
    OpCount, Rng64,
};
use crate::invariants::{
    certify_general_ordinary_g2_candidates, validate_subgroup_security_invariants,
    CertifiedG2Invariants, CurveRejectReason,
};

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
    assert!(!b.is_zero());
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

/// Smooth, strictly ordinary, general non-special genus-2 curve `C_2: y^2 = f_5(x)` over `F_p`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CurveG2 {
    pub p: u64,
    pub f: [u64; 6],
    pub invariants: CertifiedG2Invariants,
}

impl CurveG2 {
    pub fn new_general_ordinary(p: u64, f: [u64; 6]) -> Result<Self, CurveRejectReason> {
        if f[5] != 1 || f.iter().any(|&c| c >= p) {
            return Err(CurveRejectReason::NonMonicOrUnreduced);
        }
        let mut ops = OpCount::ZERO;
        let fp = Poly::from_slice(&f);
        let mut df = Poly::ZERO;
        for i in 1..6 {
            df.c[i - 1] = ((i as u64 % p) * f[i]) % p;
        }
        df.len = 5;
        df.trim();
        let squarefree = !df.is_zero() && poly_xgcd(p, &fp, &df, &mut ops).0.len == 1;
        let mut cands = certify_general_ordinary_g2_candidates(p, &f, squarefree)?;
        if cands.len() == 1 {
            return Ok(Self {
                p,
                f,
                invariants: cands[0],
            });
        }

        // Disambiguate Weil+Cartier-Manin `a_2` candidates via 12 independent random divisors:
        let tmp_curve = Self {
            p,
            f,
            invariants: cands[0],
        };
        let mut rng = Rng64::new(
            p ^ f[0]
                .wrapping_mul(0x9E37_79B9_7F4A_7C15)
                .wrapping_add(f[1].rotate_left(17))
                .wrapping_add(f[2].rotate_left(33)),
        );
        for _ in 0..12 {
            let d = tmp_curve.random_divisor_uncounted(&mut rng);
            if d.is_identity() {
                continue;
            }
            cands.retain(|inv| {
                tmp_curve
                    .harley_scalar_mul(&d, inv.jacobian_order, &mut ops)
                    .is_identity()
            });
            if cands.len() <= 1 {
                break;
            }
        }
        if cands.len() != 1 {
            return Err(CurveRejectReason::CartierManinMismatch);
        }
        let chosen = cands[0];
        // Confirm chosen order on 4 additional divisors:
        for _ in 0..4 {
            let d = tmp_curve.random_divisor_uncounted(&mut rng);
            if !tmp_curve
                .harley_scalar_mul(&d, chosen.jacobian_order, &mut ops)
                .is_identity()
            {
                return Err(CurveRejectReason::CartierManinMismatch);
            }
        }
        Ok(Self {
            p,
            f,
            invariants: chosen,
        })
    }

    #[inline]
    pub fn eval_f(&self, x: u64, ops: &mut OpCount) -> u64 {
        let p = self.p;
        let mut acc = 1u64;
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
        if fsqr(p, y, ops) != self.eval_f(x, ops) {
            return None;
        }
        Some(DivisorG2 {
            deg: 1,
            u: [fneg(p, x, ops), 0],
            v: [y, 0],
        })
    }

    pub fn is_valid_divisor(&self, d: &DivisorG2, ops: &mut OpCount) -> bool {
        let p = self.p;
        match d.deg {
            0 => d.u == [0, 0] && d.v == [0, 0],
            1 => {
                if d.u[1] != 0 || d.v[1] != 0 || d.u[0] >= p || d.v[0] >= p {
                    return false;
                }
                let x = fneg(p, d.u[0], ops);
                fsqr(p, d.v[0], ops) == self.eval_f(x, ops)
            }
            2 => {
                if d.u[0] >= p || d.u[1] >= p || d.v[0] >= p || d.v[1] >= p {
                    return false;
                }
                let (u, v) = self.unpack_polys(d);
                let fp = Poly::from_slice(&self.f);
                let v2 = poly_sqr(p, &v, ops);
                let diff = poly_sub(p, &fp, &v2, ops);
                poly_divrem(p, &diff, &u, ops).1.is_zero()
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

    pub fn harley_batch_add_inplace(
        &self,
        states: &mut [DivisorG2],
        deltas: &[DivisorG2],
        ops: &mut OpCount,
    ) {
        assert_eq!(states.len(), deltas.len());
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
            let d2 = &deltas[lane];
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
            let d1 = states[lane];
            let d2 = &deltas[lane];
            if dens[lane] != 0 {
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
                states[lane] = if &d1 == d2 {
                    self.harley_double(&d1, ops)
                } else {
                    self.cantor_add(&d1, d2, ops)
                };
            }
        }
    }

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
}

pub fn find_general_ordinary_g2_with_prime_subgroup(
    p: u64,
    seed: u64,
    max_cofactor: u64,
) -> Result<(CurveG2, u64, u64, u64), String> {
    let mut rng = Rng64::new(seed ^ p.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let mut dummy_ops = OpCount::ZERO;
    for _ in 0..1024 {
        let f = [
            1 + rng.gen_range(p - 1),
            1 + rng.gen_range(p - 1),
            1 + rng.gen_range(p - 1),
            1 + rng.gen_range(p - 1),
            1 + rng.gen_range(p - 1),
            1,
        ];
        let Ok(curve) = CurveG2::new_general_ordinary(p, f) else {
            continue;
        };
        let order = curve.invariants.jacobian_order;
        for r in prime_factors_desc(order) {
            let h = order / r;
            if h <= max_cofactor && validate_subgroup_security_invariants(p, order, r).is_ok() {
                let mut ok = true;
                let mut saw_nontrivial_r_torsion = false;
                for _ in 0..8 {
                    let d = curve.random_divisor_uncounted(&mut rng);
                    let hd = curve.harley_scalar_mul(&d, h, &mut dummy_ops);
                    if !hd.is_identity() {
                        saw_nontrivial_r_torsion = true;
                    }
                    if !curve
                        .harley_scalar_mul(&hd, r, &mut dummy_ops)
                        .is_identity()
                    {
                        ok = false;
                        break;
                    }
                }
                if ok && saw_nontrivial_r_torsion {
                    return Ok((curve, order, h, r));
                }
            }
        }
    }
    Err(format!(
        "no general ordinary non-special genus-2 curve found at p={p} with cofactor <= {max_cofactor}"
    ))
}

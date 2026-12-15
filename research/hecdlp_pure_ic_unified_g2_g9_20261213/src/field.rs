//! Prime-field `F_p` arithmetic, exact operation counters (`fmul`, `fsqr`,
//! `fadd`, `finv`, `FPM = fmul + fsqr + finv`, weighted `fpm_10x_inv = fmul + fsqr + 10*finv`),
//! Montgomery batch inversion, stack-allocated `Poly` (`deg <= 47`) for unified
//! multi-genus (`g = 2..=9`) Mumford & Padé arithmetic, and dynamic `DPoly` with
//! Karatsuba multiplication for cyclic NTT remainder trees.

use core::cell::Cell;

/// Stack polynomial capacity (`deg <= 47`; covers Genus-9 Cantor intermediates
/// up to `4g - 2 = 34` and split-even Padé norms up to `2*(2g+2) = 40`).
pub const POLY_CAP: usize = 48;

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
        self.fmul + self.fsqr + self.finv
    }

    #[inline]
    pub const fn fpm_10x_inv(&self) -> u64 {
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
        assert!(a != 0 && a < self.p, "Fp::inv of zero or unreduced {a}");
        let mut c = self.ops.get();
        c.finv += 1;
        self.ops.set(c);
        inv_mod_u64_uncounted(a, self.p)
    }

    #[inline]
    pub fn inv_checked(&self, a: u64) -> Option<u64> {
        if a == 0 {
            None
        } else {
            Some(self.inv(a))
        }
    }

    pub fn pow(&self, mut base: u64, mut exp: u64) -> u64 {
        let mut acc = 1u64;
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

    /// Legendre symbol `chi_2(a) in {-1, 0, 1}` over `F_p` (`p` odd).
    pub fn legendre(&self, a: u64) -> i8 {
        if a == 0 {
            return 0;
        }
        let r = self.pow(a, (self.p - 1) >> 1);
        if r == 1 {
            1
        } else {
            -1
        }
    }

    /// Tonelli-Shanks square root in `F_p`, returning `Some(y)` with `y <= p - y`.
    pub fn sqrt(&self, a: u64) -> Option<u64> {
        if a == 0 {
            return Some(0);
        }
        if self.legendre(a) != 1 {
            return None;
        }
        let p = self.p;
        if p % 4 == 3 {
            let y = self.pow(a, (p + 1) >> 2);
            return Some(y.min(p - y));
        }
        let mut q = p - 1;
        let mut s = 0u32;
        while (q & 1) == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre(z) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, (q + 1) >> 1);
        while t != 1 {
            let mut i = 1u32;
            let mut tmp = self.sqr(t);
            while tmp != 1 {
                tmp = self.sqr(tmp);
                i += 1;
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            m = i;
            c = self.sqr(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r.min(p - r))
    }

    /// Montgomery batch inversion: inverts all non-zero elements of `vals` using
    /// at most `1 finv` and `3(k - 1) fmul`. Zero entries map to `0`.
    pub fn batch_inv(&self, vals: &[u64]) -> Vec<u64> {
        let mut out = vec![0u64; vals.len()];
        let mut idx = Vec::with_capacity(vals.len());
        let mut prefix = Vec::with_capacity(vals.len());
        let mut prod = 1u64;
        for (i, &v) in vals.iter().enumerate() {
            if v != 0 {
                idx.push(i);
                prefix.push(prod);
                prod = if idx.len() == 1 { v } else { self.mul(prod, v) };
            }
        }
        if idx.is_empty() {
            return out;
        }
        let mut inv_all = self.inv(prod);
        for k in (0..idx.len()).rev() {
            let pos = idx[k];
            let v = vals[pos];
            out[pos] = if k == 0 {
                inv_all
            } else {
                let res = self.mul(inv_all, prefix[k]);
                inv_all = self.mul(inv_all, v);
                res
            };
        }
        out
    }

    // -----------------------------------------------------------------------
    // Stack-allocated `Poly` arithmetic (deg <= 39)
    // -----------------------------------------------------------------------

    pub fn poly_add(&self, a: &Poly, b: &Poly) -> Poly {
        let n = a.n.max(b.n);
        let mut out = Poly::ZERO;
        for (i, slot) in out.c.iter_mut().enumerate().take(n) {
            *slot = self.add(a.coeff(i), b.coeff(i));
        }
        out.n = n;
        out.trim();
        out
    }

    pub fn poly_sub(&self, a: &Poly, b: &Poly) -> Poly {
        let n = a.n.max(b.n);
        let mut out = Poly::ZERO;
        for (i, slot) in out.c.iter_mut().enumerate().take(n) {
            *slot = self.sub(a.coeff(i), b.coeff(i));
        }
        out.n = n;
        out.trim();
        out
    }

    pub fn poly_neg(&self, a: &Poly) -> Poly {
        let mut out = Poly::ZERO;
        for i in 0..a.n {
            out.c[i] = self.neg(a.c[i]);
        }
        out.n = a.n;
        out
    }

    pub fn poly_scale(&self, a: &Poly, s: u64) -> Poly {
        if s == 0 || a.is_zero() {
            return Poly::ZERO;
        }
        if s == 1 {
            return *a;
        }
        let mut out = Poly::ZERO;
        for i in 0..a.n {
            out.c[i] = self.mul(a.c[i], s);
        }
        out.n = a.n;
        out.trim();
        out
    }

    pub fn poly_make_monic(&self, a: &Poly) -> Poly {
        if a.is_zero() {
            return Poly::ZERO;
        }
        let lc = a.c[a.n - 1];
        if lc == 1 {
            return *a;
        }
        let inv_lc = self.inv(lc);
        let mut out = self.poly_scale(a, inv_lc);
        if out.n > 0 {
            out.c[out.n - 1] = 1;
        }
        out
    }

    pub fn poly_mul(&self, a: &Poly, b: &Poly) -> Poly {
        if a.is_zero() || b.is_zero() {
            return Poly::ZERO;
        }
        let out_n = a.n + b.n - 1;
        debug_assert!(
            out_n <= POLY_CAP,
            "Poly::mul overflow: {out_n} > {POLY_CAP}"
        );
        let mut out = Poly::ZERO;
        for i in 0..a.n {
            let ai = a.c[i];
            if ai == 0 {
                continue;
            }
            for j in 0..b.n {
                let bj = b.c[j];
                if bj == 0 {
                    continue;
                }
                let prod = self.mul(ai, bj);
                out.c[i + j] = self.add(out.c[i + j], prod);
            }
        }
        out.n = out_n;
        out.trim();
        out
    }

    pub fn poly_sqr(&self, a: &Poly) -> Poly {
        if a.is_zero() {
            return Poly::ZERO;
        }
        let out_n = 2 * a.n - 1;
        debug_assert!(
            out_n <= POLY_CAP,
            "Poly::sqr overflow: {out_n} > {POLY_CAP}"
        );
        let mut out = Poly::ZERO;
        for i in 0..a.n {
            let ai = a.c[i];
            if ai == 0 {
                continue;
            }
            let sq = self.sqr(ai);
            out.c[2 * i] = self.add(out.c[2 * i], sq);
            for j in (i + 1)..a.n {
                let aj = a.c[j];
                if aj == 0 {
                    continue;
                }
                let prod = self.mul(ai, aj);
                let dbl = self.add(prod, prod);
                out.c[i + j] = self.add(out.c[i + j], dbl);
            }
        }
        out.n = out_n;
        out.trim();
        out
    }

    pub fn poly_div_rem(&self, a: &Poly, b: &Poly) -> (Poly, Poly) {
        assert!(!b.is_zero(), "Poly division by zero");
        if a.n < b.n {
            return (Poly::ZERO, *a);
        }
        let mut r = *a;
        let db = b.n - 1;
        let q_len = a.n - db;
        let mut q = Poly::ZERO;
        let lc_b = b.c[db];
        let inv_lc_b = if lc_b == 1 { 1 } else { self.inv(lc_b) };
        for i in (0..q_len).rev() {
            let lead = r.c[i + db];
            if lead == 0 {
                continue;
            }
            let factor = if lc_b == 1 {
                lead
            } else {
                self.mul(lead, inv_lc_b)
            };
            q.c[i] = factor;
            r.c[i + db] = 0;
            for j in 0..db {
                let bj = b.c[j];
                if bj != 0 {
                    let sub_v = self.mul(factor, bj);
                    r.c[i + j] = self.sub(r.c[i + j], sub_v);
                }
            }
        }
        q.n = q_len;
        q.trim();
        r.n = db;
        r.trim();
        (q, r)
    }

    #[inline]
    pub fn poly_rem(&self, a: &Poly, b: &Poly) -> Poly {
        self.poly_div_rem(a, b).1
    }

    pub fn poly_mul_mod(&self, a: &Poly, b: &Poly, m: &Poly) -> Poly {
        let prod = self.poly_mul(a, b);
        self.poly_rem(&prod, m)
    }

    pub fn poly_sqr_mod(&self, a: &Poly, m: &Poly) -> Poly {
        let sq = self.poly_sqr(a);
        self.poly_rem(&sq, m)
    }

    pub fn poly_pow_mod(&self, mut base: Poly, mut exp: u64, m: &Poly) -> Poly {
        base = self.poly_rem(&base, m);
        let mut acc = Poly::ONE;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.poly_mul_mod(&acc, &base, m);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.poly_sqr_mod(&base, m);
            }
        }
        acc
    }

    pub fn poly_pow_mod_u128(&self, mut base: Poly, mut exp: u128, m: &Poly) -> Poly {
        base = self.poly_rem(&base, m);
        let mut acc = Poly::ONE;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.poly_mul_mod(&acc, &base, m);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.poly_sqr_mod(&base, m);
            }
        }
        acc
    }

    pub fn poly_deriv(&self, a: &Poly) -> Poly {
        if a.n <= 1 {
            return Poly::ZERO;
        }
        let mut out = Poly::ZERO;
        for i in 1..a.n {
            let k = (i as u64) % self.p;
            out.c[i - 1] = if k == 0 { 0 } else { self.mul(a.c[i], k) };
        }
        out.n = a.n - 1;
        out.trim();
        out
    }

    pub fn poly_gcd(&self, a: &Poly, b: &Poly) -> Poly {
        let mut pa = *a;
        let mut pb = *b;
        while !pb.is_zero() {
            let r = self.poly_rem(&pa, &pb);
            pa = pb;
            pb = r;
        }
        self.poly_make_monic(&pa)
    }

    /// Extended Euclidean algorithm: returns `(g, s, t)` with `g` monic and `s*a + t*b = g`.
    pub fn poly_xgcd(&self, a: &Poly, b: &Poly) -> (Poly, Poly, Poly) {
        let mut r0 = *a;
        let mut r1 = *b;
        let mut s0 = Poly::ONE;
        let mut s1 = Poly::ZERO;
        let mut t0 = Poly::ZERO;
        let mut t1 = Poly::ONE;
        while !r1.is_zero() {
            let (q, r) = self.poly_div_rem(&r0, &r1);
            let q_s1 = self.poly_mul(&q, &s1);
            let next_s = self.poly_sub(&s0, &q_s1);
            let q_t1 = self.poly_mul(&q, &t1);
            let next_t = self.poly_sub(&t0, &q_t1);
            r0 = r1;
            r1 = r;
            s0 = s1;
            s1 = next_s;
            t0 = t1;
            t1 = next_t;
        }
        if r0.is_zero() {
            return (Poly::ZERO, Poly::ZERO, Poly::ZERO);
        }
        let lc = r0.c[r0.n - 1];
        if lc == 1 {
            (r0, s0, t0)
        } else {
            let inv_lc = self.inv(lc);
            let mut g = self.poly_scale(&r0, inv_lc);
            g.c[g.n - 1] = 1;
            (
                g,
                self.poly_scale(&s0, inv_lc),
                self.poly_scale(&t0, inv_lc),
            )
        }
    }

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

    /// Horner modular composition `f(g(x)) mod m(x)`.
    pub fn poly_compose_mod(&self, f: &Poly, g: &Poly, m: &Poly) -> Poly {
        if f.is_zero() {
            return Poly::ZERO;
        }
        let mut acc = Poly::from_const(f.c[f.n - 1]);
        for i in (0..(f.n - 1)).rev() {
            acc = self.poly_mul_mod(&acc, g, m);
            let ci = f.c[i];
            if ci != 0 {
                acc.c[0] = self.add(acc.coeff(0), ci);
                if acc.n == 0 {
                    acc.n = 1;
                }
                acc.trim();
            }
        }
        acc
    }

    /// Exact resultant `Res(a, b) in F_p` via Euclidean subresultant recursion.
    pub fn poly_resultant(&self, a: &Poly, b: &Poly) -> u64 {
        if a.is_zero() || b.is_zero() {
            return 0;
        }
        let mut pa = *a;
        let mut pb = *b;
        let mut res = 1u64;
        while pb.n > 1 {
            let da = pa.deg();
            let db = pb.deg();
            let r = self.poly_rem(&pa, &pb);
            if r.is_zero() {
                return 0;
            }
            let dr = r.deg();
            if (da * db) % 2 == 1 {
                res = self.neg(res);
            }
            let lc_b = pb.c[db];
            let p_pow = self.pow(lc_b, (da - dr) as u64);
            res = self.mul(res, p_pow);
            pa = pb;
            pb = r;
        }
        let c = pb.c[0];
        let da = pa.deg();
        let c_pow = self.pow(c, da as u64);
        self.mul(res, c_pow)
    }

    /// Discriminant Legendre symbol `chi_2(disc(u))` via `Res(u, u')`.
    /// By Pellet's theorem, for squarefree degree-`d` polynomial `u`,
    /// `chi_2(disc(u)) == (-1)^{d - r}` where `r` is the number of irreducible factors.
    pub fn pellet_disc_legendre(&self, u: &Poly) -> i8 {
        if u.n <= 2 {
            return 1;
        }
        let du = self.poly_deriv(u);
        let res = self.poly_resultant(u, &du);
        if res == 0 {
            return 0;
        }
        let d = u.deg();
        let sign_neg = (d * (d - 1) / 2) % 2 == 1;
        let disc = if sign_neg { self.neg(res) } else { res };
        self.legendre(disc)
    }

    /// Shift-linear polynomial `u(x + shift)`.
    pub fn poly_shift_x(&self, u: &Poly, shift: u64) -> Poly {
        if shift == 0 || u.n <= 1 {
            return *u;
        }
        let xp = Poly::from_slice(&[shift, 1]);
        let mut acc = Poly::from_const(u.c[u.n - 1]);
        for i in (0..(u.n - 1)).rev() {
            acc = self.poly_mul(&acc, &xp);
            let ci = u.c[i];
            if ci != 0 {
                acc.c[0] = self.add(acc.coeff(0), ci);
                if acc.n == 0 {
                    acc.n = 1;
                }
                acc.trim();
            }
        }
        acc
    }

    // -----------------------------------------------------------------------
    // Dynamic `DPoly` arithmetic (Karatsuba mul + fast rem) for Bernstein trees
    // -----------------------------------------------------------------------

    pub fn dpoly_add(&self, a: &DPoly, b: &DPoly) -> DPoly {
        let n = a.c.len().max(b.c.len());
        let mut out = vec![0u64; n];
        for (i, o) in out.iter_mut().enumerate() {
            let av = *a.c.get(i).unwrap_or(&0);
            let bv = *b.c.get(i).unwrap_or(&0);
            *o = self.add(av, bv);
        }
        DPoly::from_vec(out)
    }

    pub fn dpoly_sub(&self, a: &DPoly, b: &DPoly) -> DPoly {
        let n = a.c.len().max(b.c.len());
        let mut out = vec![0u64; n];
        for (i, o) in out.iter_mut().enumerate() {
            let av = *a.c.get(i).unwrap_or(&0);
            let bv = *b.c.get(i).unwrap_or(&0);
            *o = self.sub(av, bv);
        }
        DPoly::from_vec(out)
    }

    fn dpoly_mul_schoolbook(&self, a: &[u64], b: &[u64]) -> Vec<u64> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![0u64; a.len() + b.len() - 1];
        for (i, &ai) in a.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in b.iter().enumerate() {
                if bj == 0 {
                    continue;
                }
                let prod = self.mul(ai, bj);
                out[i + j] = self.add(out[i + j], prod);
            }
        }
        while matches!(out.last(), Some(&0)) {
            out.pop();
        }
        out
    }

    fn dpoly_mul_karatsuba_slice(&self, a: &[u64], b: &[u64]) -> Vec<u64> {
        let na = a.len();
        let nb = b.len();
        if na == 0 || nb == 0 {
            return Vec::new();
        }
        if na.min(nb) < 16 {
            return self.dpoly_mul_schoolbook(a, b);
        }
        let m = na.max(nb) / 2;
        let a_lo = &a[..m.min(na)];
        let a_hi = if na > m { &a[m..] } else { &[] };
        let b_lo = &b[..m.min(nb)];
        let b_hi = if nb > m { &b[m..] } else { &[] };

        let z0 = self.dpoly_mul_karatsuba_slice(a_lo, b_lo);
        let z2 = self.dpoly_mul_karatsuba_slice(a_hi, b_hi);

        let len_a = a_lo.len().max(a_hi.len());
        let mut a_sum = vec![0u64; len_a];
        for (i, slot) in a_sum.iter_mut().enumerate() {
            let lo = *a_lo.get(i).unwrap_or(&0);
            let hi = *a_hi.get(i).unwrap_or(&0);
            *slot = self.add(lo, hi);
        }
        while matches!(a_sum.last(), Some(&0)) {
            a_sum.pop();
        }
        let len_b = b_lo.len().max(b_hi.len());
        let mut b_sum = vec![0u64; len_b];
        for (i, slot) in b_sum.iter_mut().enumerate() {
            let lo = *b_lo.get(i).unwrap_or(&0);
            let hi = *b_hi.get(i).unwrap_or(&0);
            *slot = self.add(lo, hi);
        }
        while matches!(b_sum.last(), Some(&0)) {
            b_sum.pop();
        }

        let z1_raw = self.dpoly_mul_karatsuba_slice(&a_sum, &b_sum);
        let out_len = (na + nb - 1).max(z2.len() + 2 * m).max(z1_raw.len() + m);
        let mut out = vec![0u64; out_len];
        for (i, &v) in z0.iter().enumerate() {
            out[i] = v;
        }
        for (i, &v) in z2.iter().enumerate() {
            out[i + 2 * m] = self.add(out[i + 2 * m], v);
        }
        let mid_len = z1_raw.len().max(z0.len()).max(z2.len());
        for i in 0..mid_len {
            let v1 = *z1_raw.get(i).unwrap_or(&0);
            let v0 = *z0.get(i).unwrap_or(&0);
            let v2 = *z2.get(i).unwrap_or(&0);
            let s02 = self.add(v0, v2);
            let mid = self.sub(v1, s02);
            if mid != 0 {
                if i + m >= out.len() {
                    out.resize(i + m + 1, 0);
                }
                out[i + m] = self.add(out[i + m], mid);
            }
        }
        while matches!(out.last(), Some(&0)) {
            out.pop();
        }
        out
    }

    pub fn dpoly_mul(&self, a: &DPoly, b: &DPoly) -> DPoly {
        DPoly::from_vec(self.dpoly_mul_karatsuba_slice(&a.c, &b.c))
    }

    /// Truncated multiplication `(a * b) mod x^k`.
    fn dpoly_mul_trunc(&self, a: &DPoly, b: &DPoly, k: usize) -> DPoly {
        if k == 0 || a.is_zero() || b.is_zero() {
            return DPoly::zero();
        }
        let a_slice = &a.c[..a.c.len().min(k)];
        let b_slice = &b.c[..b.c.len().min(k)];
        let mut prod = self.dpoly_mul_karatsuba_slice(a_slice, b_slice);
        if prod.len() > k {
            prod.truncate(k);
        }
        DPoly::from_vec(prod)
    }

    /// Power-series reciprocal `inv(f) mod x^k` for `f(0) = 1` via Newton iteration.
    fn dpoly_inv_mod_xk(&self, f: &DPoly, k: usize) -> DPoly {
        assert!(!f.is_zero() && f.c[0] == 1, "Newton inv requires f(0) == 1");
        let mut g = DPoly::from_vec(vec![1]);
        let mut cur = 1usize;
        while cur < k {
            let next = (cur * 2).min(k);
            let fg = self.dpoly_mul_trunc(f, &g, next);
            // 2 - fg
            let mut two_minus = vec![0u64; fg.c.len().max(1)];
            two_minus[0] = self.sub(2 % self.p, *fg.c.first().unwrap_or(&0));
            for i in 1..fg.c.len() {
                two_minus[i] = self.neg(fg.c[i]);
            }
            let two_minus = DPoly::from_vec(two_minus);
            g = self.dpoly_mul_trunc(&g, &two_minus, next);
            cur = next;
        }
        g
    }

    /// Exact polynomial remainder `a mod b` for monic `b` (uses schoolbook for small
    /// quotients and Newton-inversion fast division for large degree drops).
    pub fn dpoly_rem_monic(&self, a: &DPoly, b: &DPoly) -> DPoly {
        assert!(!b.is_zero() && *b.c.last().unwrap() == 1, "b must be monic");
        if a.c.len() < b.c.len() {
            return a.clone();
        }
        let da = a.deg();
        let db = b.deg();
        let q_deg = da - db;
        if db < 24 || q_deg < 24 {
            // Schoolbook monic remainder
            let mut r = a.c.clone();
            for i in (0..=q_deg).rev() {
                let lead = r[i + db];
                if lead == 0 {
                    continue;
                }
                r[i + db] = 0;
                for j in 0..db {
                    let bj = b.c[j];
                    if bj != 0 {
                        let prod = self.mul(lead, bj);
                        r[i + j] = self.sub(r[i + j], prod);
                    }
                }
            }
            r.truncate(db);
            return DPoly::from_vec(r);
        }
        // Fast Newton division: rev(q) = rev(a) * inv(rev(b)) mod x^{q_deg + 1}
        let k = q_deg + 1;
        let rev_a = a.reverse(da);
        let rev_b = b.reverse(db);
        let inv_rev_b = self.dpoly_inv_mod_xk(&rev_b, k);
        let rev_q = self.dpoly_mul_trunc(&rev_a, &inv_rev_b, k);
        let q = rev_q.reverse(q_deg);
        let qb = self.dpoly_mul(&q, b);
        self.dpoly_sub(a, &qb)
    }

    /// Exact polynomial remainder `a mod b` returning a stack `Poly` (for `deg b <= 38`).
    pub fn dpoly_rem_to_stack(&self, a: &DPoly, b: &Poly) -> Poly {
        let db = DPoly::from_poly(b);
        let rem = self.dpoly_rem_monic(a, &db);
        rem.to_poly()
    }
}

/// Fixed-capacity stack polynomial over `F_p`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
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

    pub const ONE: Self = {
        let mut c = [0; POLY_CAP];
        c[0] = 1;
        Self { c, n: 1 }
    };

    pub const X: Self = {
        let mut c = [0; POLY_CAP];
        c[1] = 1;
        Self { c, n: 2 }
    };

    pub fn from_const(v: u64) -> Self {
        if v == 0 {
            Self::ZERO
        } else {
            let mut p = Self::ZERO;
            p.c[0] = v;
            p.n = 1;
            p
        }
    }

    pub fn from_slice(s: &[u64]) -> Self {
        assert!(s.len() <= POLY_CAP, "Poly::from_slice exceeds POLY_CAP");
        let mut p = Self::ZERO;
        p.c[..s.len()].copy_from_slice(s);
        p.n = s.len();
        p.trim();
        p
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.n == 0
    }

    #[inline]
    pub fn deg(&self) -> usize {
        self.n.saturating_sub(1)
    }

    #[inline]
    pub fn coeff(&self, i: usize) -> u64 {
        if i < self.n {
            self.c[i]
        } else {
            0
        }
    }

    #[inline]
    pub fn trim(&mut self) {
        while self.n > 0 && self.c[self.n - 1] == 0 {
            self.n -= 1;
        }
    }
}

/// Dynamic polynomial over `F_p` for Bernstein subproduct & remainder trees.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct DPoly {
    pub c: Vec<u64>,
}

impl DPoly {
    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    pub fn one() -> Self {
        Self { c: vec![1] }
    }

    pub fn from_vec(mut v: Vec<u64>) -> Self {
        while matches!(v.last(), Some(&0)) {
            v.pop();
        }
        Self { c: v }
    }

    pub fn from_poly(p: &Poly) -> Self {
        Self::from_vec(p.c[..p.n].to_vec())
    }

    pub fn to_poly(&self) -> Poly {
        Poly::from_slice(&self.c)
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    #[inline]
    pub fn deg(&self) -> usize {
        self.c.len().saturating_sub(1)
    }

    pub fn reverse(&self, deg: usize) -> Self {
        let mut out = vec![0u64; deg + 1];
        for (i, o) in out.iter_mut().enumerate() {
            let src = deg - i;
            *o = *self.c.get(src).unwrap_or(&0);
        }
        Self::from_vec(out)
    }
}

// ---------------------------------------------------------------------------
// Uncounted setup helpers (only for deterministic curve setup / tests)
// ---------------------------------------------------------------------------

#[inline]
pub fn inv_mod_u64_uncounted(a: u64, p: u64) -> u64 {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(p);
    let mut new_r: i128 = i128::from(a % p);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "element {a} not invertible mod {p}");
    if t < 0 {
        (t + i128::from(p)) as u64
    } else {
        t as u64
    }
}

#[inline]
pub fn pow_mod_u64_uncounted(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = ((u128::from(acc) * u128::from(base)) % u128::from(p)) as u64;
        }
        exp >>= 1;
        if exp > 0 {
            base = ((u128::from(base) * u128::from(base)) % u128::from(p)) as u64;
        }
    }
    acc
}

pub fn sqrt_mod_u64_uncounted(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return Some(0);
    }
    if pow_mod_u64_uncounted(a, (p - 1) >> 1, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let y = pow_mod_u64_uncounted(a, (p + 1) >> 2, p);
        return Some(y.min(p - y));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod_u64_uncounted(z, (p - 1) >> 1, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod_u64_uncounted(z, q, p);
    let mut t = pow_mod_u64_uncounted(a, q, p);
    let mut r = pow_mod_u64_uncounted(a, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = ((u128::from(t) * u128::from(t)) % u128::from(p)) as u64;
        while tmp != 1 {
            tmp = ((u128::from(tmp) * u128::from(tmp)) % u128::from(p)) as u64;
            i += 1;
        }
        let b = pow_mod_u64_uncounted(c, 1u64 << (m - i - 1), p);
        m = i;
        c = ((u128::from(b) * u128::from(b)) % u128::from(p)) as u64;
        t = ((u128::from(t) * u128::from(c)) % u128::from(p)) as u64;
        r = ((u128::from(r) * u128::from(b)) % u128::from(p)) as u64;
    }
    Some(r.min(p - r))
}

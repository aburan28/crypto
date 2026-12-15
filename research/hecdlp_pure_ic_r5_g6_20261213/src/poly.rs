//! Op-counted univariate polynomials over `F_p`, Karatsuba multiplication, Bernstein
//! subproduct & remainder trees (`P_FB(x) mod T_U`), Stickelberger/Pellet discriminant
//! parity, Berlekamp `ker(F - I_d)` quadratic-LP splitting, and exact `F_p` linear algebra.

use crate::field::{
    fp_add, fp_inv, fp_mul, fp_neg, fp_pow, fp_sqr, fp_sqrt, fp_sub, OpCounter, Rng64,
};

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Poly {
    pub p: u64,
    pub c: Vec<u64>,
}

impl Poly {
    pub fn zero(p: u64) -> Self {
        Self { p, c: Vec::new() }
    }

    pub fn one(p: u64) -> Self {
        Self { p, c: vec![1 % p] }
    }

    pub fn x_var(p: u64) -> Self {
        Self {
            p,
            c: vec![0, 1 % p],
        }
    }

    pub fn from_vec(mut c: Vec<u64>, p: u64) -> Self {
        for v in &mut c {
            *v %= p;
        }
        let mut poly = Self { p, c };
        poly.trim();
        poly
    }

    #[inline]
    pub fn trim(&mut self) {
        while self.c.last() == Some(&0) {
            self.c.pop();
        }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    #[inline]
    pub fn deg(&self) -> isize {
        self.c.len() as isize - 1
    }

    #[inline]
    pub fn coeff(&self, i: usize) -> u64 {
        *self.c.get(i).unwrap_or(&0)
    }

    #[inline]
    pub fn lc(&self) -> u64 {
        *self.c.last().unwrap_or(&0)
    }

    pub fn eval(&self, x: u64, ops: &mut OpCounter) -> u64 {
        let mut acc = 0u64;
        for &coeff in self.c.iter().rev() {
            acc = fp_add(fp_mul(acc, x, self.p, ops), coeff, self.p, ops);
        }
        acc
    }

    pub fn add(&self, other: &Self, ops: &mut OpCounter) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeff(i);
            let b = other.coeff(i);
            *slot = if a == 0 {
                b
            } else if b == 0 {
                a
            } else {
                fp_add(a, b, self.p, ops)
            };
        }
        let mut res = Self { p: self.p, c: out };
        res.trim();
        res
    }

    pub fn sub(&self, other: &Self, ops: &mut OpCounter) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeff(i);
            let b = other.coeff(i);
            *slot = if b == 0 {
                a
            } else if a == 0 {
                fp_neg(b, self.p, ops)
            } else {
                fp_sub(a, b, self.p, ops)
            };
        }
        let mut res = Self { p: self.p, c: out };
        res.trim();
        res
    }

    pub fn neg(&self, ops: &mut OpCounter) -> Self {
        let c = self
            .c
            .iter()
            .map(|&v| if v == 0 { 0 } else { fp_neg(v, self.p, ops) })
            .collect();
        Self { p: self.p, c }
    }

    pub fn scale(&self, s: u64, ops: &mut OpCounter) -> Self {
        let s = s % self.p;
        if s == 0 || self.is_zero() {
            return Self::zero(self.p);
        }
        if s == 1 {
            return self.clone();
        }
        let c = self
            .c
            .iter()
            .map(|&v| if v == 0 { 0 } else { fp_mul(v, s, self.p, ops) })
            .collect();
        let mut res = Self { p: self.p, c };
        res.trim();
        res
    }

    pub fn monic(&self, ops: &mut OpCounter) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let lc = self.lc();
        if lc == 1 {
            return self.clone();
        }
        let inv = fp_inv(lc, self.p, ops);
        self.scale(inv, ops)
    }

    /// Schoolbook multiplication for small degrees; switches to Karatsuba at `min(len) >= 24`.
    pub fn mul(&self, other: &Self, ops: &mut OpCounter) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero(self.p);
        }
        if self.c.len().min(other.c.len()) >= 24 {
            return self.mul_karatsuba(other, ops);
        }
        let mut out = vec![0u64; self.c.len() + other.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.c.iter().enumerate() {
                if b != 0 {
                    let prod = fp_mul(a, b, self.p, ops);
                    out[i + j] = fp_add(out[i + j], prod, self.p, ops);
                }
            }
        }
        let mut res = Self { p: self.p, c: out };
        res.trim();
        res
    }

    fn mul_karatsuba(&self, other: &Self, ops: &mut OpCounter) -> Self {
        let n = self.c.len().max(other.c.len());
        let m = n / 2;
        let a0 = Self::from_vec(self.c[..m.min(self.c.len())].to_vec(), self.p);
        let a1 = if self.c.len() > m {
            Self::from_vec(self.c[m..].to_vec(), self.p)
        } else {
            Self::zero(self.p)
        };
        let b0 = Self::from_vec(other.c[..m.min(other.c.len())].to_vec(), self.p);
        let b1 = if other.c.len() > m {
            Self::from_vec(other.c[m..].to_vec(), self.p)
        } else {
            Self::zero(self.p)
        };
        let z0 = a0.mul(&b0, ops);
        let z2 = a1.mul(&b1, ops);
        let s_a = a0.add(&a1, ops);
        let s_b = b0.add(&b1, ops);
        let z1 = s_a.mul(&s_b, ops).sub(&z0, ops).sub(&z2, ops);

        let out_len = (self.c.len() + other.c.len()).saturating_sub(1);
        let mut out = vec![0u64; out_len];
        for (i, &v) in z0.c.iter().enumerate() {
            out[i] = fp_add(out[i], v, self.p, ops);
        }
        for (i, &v) in z1.c.iter().enumerate() {
            if i + m < out.len() {
                out[i + m] = fp_add(out[i + m], v, self.p, ops);
            }
        }
        for (i, &v) in z2.c.iter().enumerate() {
            if i + 2 * m < out.len() {
                out[i + 2 * m] = fp_add(out[i + 2 * m], v, self.p, ops);
            }
        }
        let mut res = Self { p: self.p, c: out };
        res.trim();
        res
    }

    pub fn sqr(&self, ops: &mut OpCounter) -> Self {
        if self.is_zero() {
            return Self::zero(self.p);
        }
        if self.c.len() >= 24 {
            return self.mul_karatsuba(self, ops);
        }
        let mut out = vec![0u64; 2 * self.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            if a == 0 {
                continue;
            }
            let sq = fp_sqr(a, self.p, ops);
            out[2 * i] = fp_add(out[2 * i], sq, self.p, ops);
            let two_a = fp_add(a, a, self.p, ops);
            for (j, &b) in self.c.iter().enumerate().skip(i + 1) {
                if b != 0 {
                    let prod = fp_mul(two_a, b, self.p, ops);
                    out[i + j] = fp_add(out[i + j], prod, self.p, ops);
                }
            }
        }
        let mut res = Self { p: self.p, c: out };
        res.trim();
        res
    }

    pub fn div_rem(&self, d: &Self, ops: &mut OpCounter) -> (Self, Self) {
        assert!(!d.is_zero(), "polynomial division by zero");
        let mut r = self.clone();
        let dd = d.deg();
        if r.deg() < dd {
            return (Self::zero(self.p), r);
        }
        let dd_u = dd as usize;
        let q_len = (r.deg() - dd + 1) as usize;
        let mut q = vec![0u64; q_len];
        let lc_d = d.lc();
        let inv_lc = if lc_d == 1 {
            1
        } else {
            fp_inv(lc_d, self.p, ops)
        };
        while !r.is_zero() && r.deg() >= dd {
            let shift = (r.deg() - dd) as usize;
            let coef = if inv_lc == 1 {
                r.lc()
            } else {
                fp_mul(r.lc(), inv_lc, self.p, ops)
            };
            q[shift] = coef;
            for i in 0..=dd_u {
                let di = d.c[i];
                if di != 0 {
                    let sub = fp_mul(coef, di, self.p, ops);
                    r.c[shift + i] = fp_sub(r.c[shift + i], sub, self.p, ops);
                }
            }
            r.trim();
        }
        let mut qp = Self { p: self.p, c: q };
        qp.trim();
        (qp, r)
    }

    /// Reverse polynomial `rev_n(f) = x^n f(1/x)` for Newton-inversion division.
    fn rev(&self, n: usize) -> Self {
        let mut out = vec![0u64; n + 1];
        for (i, slot) in out.iter_mut().enumerate().take(n + 1) {
            *slot = self.coeff(n - i);
        }
        let mut res = Self { p: self.p, c: out };
        res.trim();
        res
    }

    fn trunc(&self, k: usize) -> Self {
        if self.c.len() <= k {
            return self.clone();
        }
        let mut res = Self {
            p: self.p,
            c: self.c[..k].to_vec(),
        };
        res.trim();
        res
    }

    /// Newton power-series inverse `g` of monic `f` (with `f(0) = 1`) mod `x^k`.
    fn inv_mod_xk(&self, k: usize, ops: &mut OpCounter) -> Self {
        let mut g = Self::one(self.p);
        let mut cur = 1usize;
        while cur < k {
            let next = (cur * 2).min(k);
            let f_tr = self.trunc(next);
            let fg = f_tr.mul(&g, ops).trunc(next);
            let two_minus_fg = Self::from_vec(vec![2 % self.p], self.p).sub(&fg, ops);
            g = g.mul(&two_minus_fg, ops).trunc(next);
            cur = next;
        }
        g
    }

    /// Fast remainder `self mod d` using Newton-inversion Barrett division for high degrees
    /// (`deg(d) >= 32` and `deg(self) >= deg(d) + 16`), falling back to exact `div_rem` otherwise.
    pub fn rem_fast(&self, d: &Self, ops: &mut OpCounter) -> Self {
        let dd = d.deg();
        let da = self.deg();
        if da < dd {
            return self.clone();
        }
        if dd < 32 || (da - dd) < 16 {
            return self.div_rem(d, ops).1;
        }
        let dm = d.monic(ops);
        let n = da as usize;
        let m = dd as usize;
        let k = n - m + 1;
        let rev_d = dm.rev(m);
        let inv_rev_d = rev_d.inv_mod_xk(k, ops);
        let rev_a = self.rev(n).trunc(k);
        let rev_q = rev_a.mul(&inv_rev_d, ops).trunc(k);
        let q = rev_q.rev(k - 1);
        self.sub(&q.mul(&dm, ops), ops)
    }

    pub fn rem(&self, d: &Self, ops: &mut OpCounter) -> Self {
        self.div_rem(d, ops).1
    }

    pub fn gcd(&self, other: &Self, ops: &mut OpCounter) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let r = a.rem(&b, ops);
            a = b;
            b = r;
        }
        a.monic(ops)
    }

    /// Extended Euclidean algorithm returning `(g, s, t)` with `g` monic and `s*self + t*other == g`.
    pub fn xgcd(&self, other: &Self, ops: &mut OpCounter) -> (Self, Self, Self) {
        let mut r0 = self.clone();
        let mut r1 = other.clone();
        let mut s0 = Self::one(self.p);
        let mut s1 = Self::zero(self.p);
        let mut t0 = Self::zero(self.p);
        let mut t1 = Self::one(self.p);
        while !r1.is_zero() {
            let (q, r2) = r0.div_rem(&r1, ops);
            let s2 = s0.sub(&q.mul(&s1, ops), ops);
            let t2 = t0.sub(&q.mul(&t1, ops), ops);
            r0 = r1;
            r1 = r2;
            s0 = s1;
            s1 = s2;
            t0 = t1;
            t1 = t2;
        }
        if r0.is_zero() {
            return (r0, s0, t0);
        }
        let lc = r0.lc();
        if lc == 1 {
            (r0, s0, t0)
        } else {
            let inv = fp_inv(lc, self.p, ops);
            (r0.scale(inv, ops), s0.scale(inv, ops), t0.scale(inv, ops))
        }
    }

    pub fn deriv(&self, ops: &mut OpCounter) -> Self {
        if self.c.len() <= 1 {
            return Self::zero(self.p);
        }
        let mut out = Vec::with_capacity(self.c.len() - 1);
        for (i, &v) in self.c.iter().enumerate().skip(1) {
            out.push(fp_mul(v, (i as u64) % self.p, self.p, ops));
        }
        let mut res = Self { p: self.p, c: out };
        res.trim();
        res
    }

    pub fn compose(&self, inner: &Self, ops: &mut OpCounter) -> Self {
        let mut acc = Self::zero(self.p);
        for &coeff in self.c.iter().rev() {
            acc = acc.mul(inner, ops);
            if coeff != 0 {
                acc = acc.add(&Self::from_vec(vec![coeff], self.p), ops);
            }
        }
        acc
    }

    pub fn mul_by_x_mod_monic(&self, m: &Self, ops: &mut OpCounter) -> Self {
        let dm = m.deg() as usize;
        if self.is_zero() {
            return self.clone();
        }
        let mut out = vec![0u64; dm + 1];
        for (i, &v) in self.c.iter().enumerate() {
            if i < dm {
                out[i + 1] = v;
            }
        }
        let top = out[dm];
        if top != 0 {
            for (i, slot) in out.iter_mut().enumerate().take(dm) {
                let mi = m.coeff(i);
                if mi != 0 {
                    let sub = fp_mul(top, mi, self.p, ops);
                    *slot = fp_sub(*slot, sub, self.p, ops);
                }
            }
        }
        out.truncate(dm);
        let mut res = Self { p: self.p, c: out };
        res.trim();
        res
    }
}

/// Binary exponentiation `x^e mod m` (`m` monic).
pub fn poly_pow_x_mod(e: u64, m: &Poly, ops: &mut OpCounter) -> Poly {
    if e == 0 {
        return Poly::one(m.p);
    }
    let top_bit = 63 - e.leading_zeros();
    let mut res = Poly::x_var(m.p).rem(m, ops);
    for bit in (0..top_bit).rev() {
        res = res.sqr(ops).rem(m, ops);
        if (e >> bit) & 1 == 1 {
            res = res.mul_by_x_mod_monic(m, ops);
        }
    }
    res
}

pub fn poly_pow_mod(base: &Poly, mut e: u64, m: &Poly, ops: &mut OpCounter) -> Poly {
    let mut acc = Poly::one(m.p);
    let mut cur = base.rem(m, ops);
    while e > 0 {
        if e & 1 == 1 {
            acc = acc.mul(&cur, ops).rem(m, ops);
        }
        e >>= 1;
        if e > 0 {
            cur = cur.sqr(ops).rem(m, ops);
        }
    }
    acc
}

// ── Bernstein Product Tree & Subproduct / Remainder Tree (R2-L2) ───────

/// Build the balanced product polynomial `P_FB(x) = prod_{x_i in xs} (x - x_i)`.
pub fn build_factor_base_product(xs: &[u64], p: u64, ops: &mut OpCounter) -> Poly {
    if xs.is_empty() {
        return Poly::one(p);
    }
    let mut layer: Vec<Poly> = xs
        .iter()
        .map(|&x| Poly::from_vec(vec![fp_neg(x % p, p, ops), 1], p))
        .collect();
    while layer.len() > 1 {
        let mut next = Vec::with_capacity(layer.len().div_ceil(2));
        let mut i = 0usize;
        while i + 1 < layer.len() {
            next.push(layer[i].mul(&layer[i + 1], ops));
            i += 2;
        }
        if i < layer.len() {
            next.push(layer[i].clone());
        }
        layer = next;
    }
    layer.pop().unwrap()
}

/// Binary subproduct tree `T_U` over a batch of `M` candidate Mumford polynomials `u_1..u_M`.
#[derive(Clone, Debug)]
pub struct SubproductTree {
    pub levels: Vec<Vec<Poly>>,
}

impl SubproductTree {
    pub fn build(polys: &[Poly], ops: &mut OpCounter) -> Self {
        let mut levels: Vec<Vec<Poly>> = Vec::new();
        levels.push(polys.to_vec());
        while levels.last().unwrap().len() > 1 {
            let cur = levels.last().unwrap();
            let mut next = Vec::with_capacity(cur.len().div_ceil(2));
            let mut i = 0usize;
            while i + 1 < cur.len() {
                next.push(cur[i].mul(&cur[i + 1], ops));
                i += 2;
            }
            if i < cur.len() {
                next.push(cur[i].clone());
            }
            levels.push(next);
        }
        Self { levels }
    }

    /// Propagate `target` (`P_FB(x)`) down `T_U`, returning `[target mod u_0, ..., target mod u_{M-1}]`.
    pub fn remainders(&self, target: &Poly, ops: &mut OpCounter) -> Vec<Poly> {
        if self.levels.is_empty() || self.levels[0].is_empty() {
            return Vec::new();
        }
        let top = self.levels.len() - 1;
        let mut cur = vec![target.rem_fast(&self.levels[top][0], ops)];
        for lvl in (0..top).rev() {
            let nodes = &self.levels[lvl];
            let mut next = Vec::with_capacity(nodes.len());
            for (idx, rem_parent) in cur.iter().enumerate() {
                let left = 2 * idx;
                next.push(rem_parent.rem_fast(&nodes[left], ops));
                if left + 1 < nodes.len() {
                    next.push(rem_parent.rem_fast(&nodes[left + 1], ops));
                }
            }
            cur = next;
        }
        cur
    }
}

/// Remainder-tree smoothness classification for one candidate `u_j` given `r_j = P_FB mod u_j`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum BatchSplitClass {
    /// Complete FB-smooth splitting (`deg c_j == 0`): all roots in `FB`.
    ZeroLp(Vec<u64>),
    /// `deg c_j == 1`: FB-smooth roots + 1 degree-1 large prime outside `FB`.
    Deg1OneLp { fb_roots: Vec<u64>, lp_x: u64 },
    /// `deg c_j == 2, chi(Delta) == +1`: FB-smooth roots + 2 degree-1 large primes outside `FB`.
    Deg1TwoLp {
        fb_roots: Vec<u64>,
        lp_x1: u64,
        lp_x2: u64,
    },
    /// `deg c_j == 2, chi(Delta) == -1`: FB-smooth roots + 1 irreducible quadratic LP.
    QuadOneLp { fb_roots: Vec<u64>, q: Poly },
    /// `deg c_j == 4`: FB-smooth roots (`deg g_j == 2`) + 2 irreducible quadratic LPs.
    QuadTwoLp {
        fb_roots: Vec<u64>,
        q1: Poly,
        q2: Poly,
    },
    /// Does not split into accepted `0LP/1LP/2LP` shapes.
    Reject,
}

/// Classify a squarefree monic degree-6 candidate `u` from `rem = P_FB mod u`.
pub fn classify_remainder_leaf(
    u: &Poly,
    rem: &Poly,
    legendre: &[i8],
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> BatchSplitClass {
    let p = u.p;
    if u.deg() != 6 {
        return BatchSplitClass::Reject;
    }
    let g = u.gcd(rem, ops);
    let dg = g.deg();
    if dg < 2 {
        return BatchSplitClass::Reject;
    }
    let (cof, r_check) = u.div_rem(&g, ops);
    if !r_check.is_zero() {
        return BatchSplitClass::Reject;
    }
    let dc = cof.deg();
    let extract_roots = |poly: &Poly, rng: &mut Rng64, ops: &mut OpCounter| -> Option<Vec<u64>> {
        let mut roots = Vec::with_capacity(poly.deg() as usize);
        split_distinct_linear_cz(poly, rng, ops, &mut roots);
        if roots.len() == poly.deg() as usize {
            roots.sort_unstable();
            Some(roots)
        } else {
            None
        }
    };

    match dc {
        0 => {
            if let Some(fb_roots) = extract_roots(&g, rng, ops) {
                BatchSplitClass::ZeroLp(fb_roots)
            } else {
                BatchSplitClass::Reject
            }
        }
        1 => {
            let lp_x = fp_neg(cof.coeff(0), p, ops);
            if let Some(fb_roots) = extract_roots(&g, rng, ops) {
                BatchSplitClass::Deg1OneLp { fb_roots, lp_x }
            } else {
                BatchSplitClass::Reject
            }
        }
        2 => {
            let c1 = cof.coeff(1);
            let c0 = cof.coeff(0);
            let disc = fp_sub(fp_sqr(c1, p, ops), fp_mul(4, c0, p, ops), p, ops);
            let sym = legendre[disc as usize];
            if sym == 1 {
                let Some(sd) = fp_sqrt(disc, p, ops) else {
                    return BatchSplitClass::Reject;
                };
                let inv2 = p.div_ceil(2);
                let neg_c1 = fp_neg(c1, p, ops);
                let r1 = fp_mul(fp_add(neg_c1, sd, p, ops), inv2, p, ops);
                let r2 = fp_mul(fp_sub(neg_c1, sd, p, ops), inv2, p, ops);
                if let Some(fb_roots) = extract_roots(&g, rng, ops) {
                    BatchSplitClass::Deg1TwoLp {
                        fb_roots,
                        lp_x1: r1.min(r2),
                        lp_x2: r1.max(r2),
                    }
                } else {
                    BatchSplitClass::Reject
                }
            } else if sym == -1 {
                if let Some(fb_roots) = extract_roots(&g, rng, ops) {
                    BatchSplitClass::QuadOneLp { fb_roots, q: cof }
                } else {
                    BatchSplitClass::Reject
                }
            } else {
                BatchSplitClass::Reject
            }
        }
        4 => {
            // Check whether quartic cofactor `cof` splits as `q1 * q2` (two irreducible quadratics)
            // using Pellet parity (+1 for (2,2)) + Berlekamp `ker(F - I_4)` dim == 2.
            if pellet_disc_symbol(&cof, legendre, ops) != 1 {
                return BatchSplitClass::Reject;
            }
            let ker = berlekamp_kernel_basis(&cof, ops);
            if ker.len() != 2 {
                return BatchSplitClass::Reject;
            }
            let Some((q1, q2)) = split_two_quadratics_from_kernel(&cof, &ker, legendre, ops) else {
                return BatchSplitClass::Reject;
            };
            if let Some(fb_roots) = extract_roots(&g, rng, ops) {
                BatchSplitClass::QuadTwoLp { fb_roots, q1, q2 }
            } else {
                BatchSplitClass::Reject
            }
        }
        _ => BatchSplitClass::Reject,
    }
}

// ── Stickelberger / Pellet Discriminant Parity & CZ / Berlekamp ────────

/// Exact inversion-free Legendre symbol `chi_p(disc(u))` via pseudo-resultant.
pub fn pellet_disc_symbol(u: &Poly, legendre: &[i8], ops: &mut OpCounter) -> i8 {
    let d = u.deg();
    if d <= 0 {
        return 1;
    }
    let du = u.deriv(ops);
    if du.is_zero() {
        return 0;
    }
    let neg_one_sym = legendre[(u.p - 1) as usize];
    let mut a = u.clone();
    let mut b = du;
    let mut sign = if ((d * (d - 1)) / 2) % 2 == 1 {
        neg_one_sym
    } else {
        1i8
    };
    while b.deg() > 0 {
        let da = a.deg();
        let db = b.deg();
        let (_, r) = a.div_rem(&b, ops);
        if r.is_zero() {
            return 0;
        }
        let dr = r.deg();
        if (da * db) % 2 == 1 {
            sign *= neg_one_sym;
        }
        if (da - dr) % 2 == 1 {
            let sym_lb = legendre[b.lc() as usize];
            if sym_lb == 0 {
                return 0;
            }
            sign *= sym_lb;
        }
        a = b;
        b = r;
    }
    let da = a.deg();
    if da % 2 == 1 {
        let sym_b0 = legendre[b.lc() as usize];
        if sym_b0 == 0 {
            return 0;
        }
        sign *= sym_b0;
    }
    let sym_lc = legendre[u.lc() as usize];
    if sym_lc == 0 {
        return 0;
    }
    if (d - 1) % 2 == 1 {
        sign *= sym_lc;
    }
    sign
}

pub fn split_distinct_linear_cz(
    f: &Poly,
    rng: &mut Rng64,
    ops: &mut OpCounter,
    out: &mut Vec<u64>,
) {
    let p = f.p;
    let d = f.deg();
    if d <= 0 {
        return;
    }
    if d == 1 {
        let m = f.monic(ops);
        out.push(fp_neg(m.coeff(0), p, ops));
        return;
    }
    if d == 2 {
        let m = f.monic(ops);
        let b = m.coeff(1);
        let c = m.coeff(0);
        let disc = fp_sub(fp_sqr(b, p, ops), fp_mul(4, c, p, ops), p, ops);
        if let Some(sd) = fp_sqrt(disc, p, ops) {
            let inv2 = p.div_ceil(2);
            let neg_b = fp_neg(b, p, ops);
            out.push(fp_mul(fp_add(neg_b, sd, p, ops), inv2, p, ops));
            out.push(fp_mul(fp_sub(neg_b, sd, p, ops), inv2, p, ops));
        }
        return;
    }
    let exp = (p - 1) / 2;
    for _ in 0..64 {
        let a = rng.range_u64(p);
        let lin = Poly::from_vec(vec![a, 1], p);
        let pw = poly_pow_mod(&lin, exp, f, ops);
        let g = pw.sub(&Poly::one(p), ops).gcd(f, ops);
        if g.deg() > 0 && g.deg() < d {
            let (q, _) = f.div_rem(&g, ops);
            split_distinct_linear_cz(&g, rng, ops, out);
            split_distinct_linear_cz(&q, rng, ops, out);
            return;
        }
    }
}

/// Complete `(1^d)` root splitting via Pellet + `x^p mod u` + CZ.
pub fn split_completely_pellet_cz(
    u: &Poly,
    legendre: &[i8],
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<Vec<u64>> {
    let p = u.p;
    let d = u.deg();
    if d <= 0 {
        return Some(Vec::new());
    }
    if d == 1 {
        let m = u.monic(ops);
        return Some(vec![fp_neg(m.coeff(0), p, ops)]);
    }
    if pellet_disc_symbol(u, legendre, ops) != 1 {
        return None;
    }
    let xp = poly_pow_x_mod(p, u, ops);
    if xp != Poly::x_var(p) {
        return None;
    }
    if u.gcd(&u.deriv(ops), ops).deg() > 0 {
        return None;
    }
    let mut roots = Vec::with_capacity(d as usize);
    split_distinct_linear_cz(u, rng, ops, &mut roots);
    if roots.len() == d as usize {
        roots.sort_unstable();
        Some(roots)
    } else {
        None
    }
}

/// Build the `d x d` Frobenius matrix `F` (`F_{j,i} = [x^j] (x^{i p} mod u)`) and return
/// a basis of `ker(F - I_d)`.
pub fn berlekamp_kernel_basis(u: &Poly, ops: &mut OpCounter) -> Vec<Poly> {
    let p = u.p;
    let d = u.deg() as usize;
    if d == 0 {
        return Vec::new();
    }
    let xp = poly_pow_x_mod(p, u, ops);
    let mut mat = vec![vec![0u64; d]; d];
    let mut cur = Poly::one(p);
    for col in 0..d {
        for (row, slot) in mat.iter_mut().enumerate() {
            slot[col] = cur.coeff(row);
        }
        if col + 1 < d {
            cur = cur.mul(&xp, ops).rem(u, ops);
        }
    }
    for (i, row) in mat.iter_mut().enumerate() {
        row[i] = fp_sub(row[i], 1, p, ops);
    }
    let ns = nullspace_fp(mat, d, p, ops);
    ns.into_iter().map(|v| Poly::from_vec(v, p)).collect()
}

pub fn is_irreducible_monic_quad(q: &Poly, legendre: &[i8], ops: &mut OpCounter) -> bool {
    if q.deg() != 2 || q.lc() != 1 {
        return false;
    }
    let p = q.p;
    let b = q.coeff(1);
    let c = q.coeff(0);
    let disc = fp_sub(fp_sqr(b, p, ops), fp_mul(4, c, p, ops), p, ops);
    legendre[disc as usize] == -1
}

/// Split a quartic `cof = q1 * q2` (two irreducible quadratics) deterministically from its
/// 2-dimensional Berlekamp kernel `ker(F - I_4)`.
fn split_two_quadratics_from_kernel(
    cof: &Poly,
    ker: &[Poly],
    legendre: &[i8],
    ops: &mut OpCounter,
) -> Option<(Poly, Poly)> {
    let p = cof.p;
    let b = ker.iter().find(|v| v.deg() >= 1)?;
    let b2 = b.sqr(ops).rem(cof, ops);
    let mat = vec![
        vec![1, b.coeff(0), b2.coeff(0)],
        vec![0, b.coeff(1), b2.coeff(1)],
        vec![0, b.coeff(2), b2.coeff(2)],
        vec![0, b.coeff(3), b2.coeff(3)],
    ];
    let ns = nullspace_fp(mat, 3, p, ops);
    if ns.len() != 1 || ns[0][2] == 0 {
        return None;
    }
    let inv_c2 = fp_inv(ns[0][2], p, ops);
    let m1 = fp_mul(ns[0][1], inv_c2, p, ops);
    let m0 = fp_mul(ns[0][0], inv_c2, p, ops);
    let disc = fp_sub(fp_sqr(m1, p, ops), fp_mul(4, m0, p, ops), p, ops);
    let sd = fp_sqrt(disc, p, ops)?;
    let inv2 = p.div_ceil(2);
    let r1 = fp_mul(fp_sub(sd, m1, p, ops), inv2, p, ops);
    let q1 = b
        .sub(&Poly::from_vec(vec![r1], p), ops)
        .gcd(cof, ops)
        .monic(ops);
    if q1.deg() != 2 {
        return None;
    }
    let (q2_raw, rem) = cof.div_rem(&q1, ops);
    if !rem.is_zero() {
        return None;
    }
    let q2 = q2_raw.monic(ops);
    if is_irreducible_monic_quad(&q1, legendre, ops)
        && is_irreducible_monic_quad(&q2, legendre, ops)
    {
        Some((q1, q2))
    } else {
        None
    }
}

/// Classification of `(1^6)` / `(1^4, 2)` / `(1^2, 2, 2)` via Berlekamp `ker(F - I_6)` (Frozen-R1 Quad2LP).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum QuadLpSplit {
    FullLinear(Vec<u64>),
    Quad1Lp {
        linear_roots: Vec<u64>,
        quad: Poly,
    },
    Quad2Lp {
        linear_roots: Vec<u64>,
        quad1: Poly,
        quad2: Poly,
    },
    Reject,
}

pub fn berlekamp_quad_lp_split(
    u: &Poly,
    legendre: &[i8],
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> QuadLpSplit {
    let p = u.p;
    let d = u.deg();
    if d != 6 {
        return QuadLpSplit::Reject;
    }
    if u.gcd(&u.deriv(ops), ops).deg() > 0 {
        return QuadLpSplit::Reject;
    }
    let xp = poly_pow_x_mod(p, u, ops);
    let g_lin = xp.sub(&Poly::x_var(p), ops).gcd(u, ops);
    let d_lin = g_lin.deg();
    if d_lin == 6 {
        let mut roots = Vec::with_capacity(6);
        split_distinct_linear_cz(&g_lin, rng, ops, &mut roots);
        if roots.len() == 6 {
            roots.sort_unstable();
            return QuadLpSplit::FullLinear(roots);
        }
        return QuadLpSplit::Reject;
    }
    if d_lin == 4 {
        let (cof, rem) = u.div_rem(&g_lin, ops);
        if !rem.is_zero() {
            return QuadLpSplit::Reject;
        }
        let quad = cof.monic(ops);
        if !is_irreducible_monic_quad(&quad, legendre, ops) {
            return QuadLpSplit::Reject;
        }
        let mut roots = Vec::with_capacity(4);
        split_distinct_linear_cz(&g_lin, rng, ops, &mut roots);
        if roots.len() == 4 {
            roots.sort_unstable();
            return QuadLpSplit::Quad1Lp {
                linear_roots: roots,
                quad,
            };
        }
        return QuadLpSplit::Reject;
    }
    if d_lin == 2 {
        let (cof, rem) = u.div_rem(&g_lin, ops);
        if !rem.is_zero() || cof.deg() != 4 {
            return QuadLpSplit::Reject;
        }
        let cof = cof.monic(ops);
        if pellet_disc_symbol(&cof, legendre, ops) != 1 {
            return QuadLpSplit::Reject;
        }
        let ker = berlekamp_kernel_basis(&cof, ops);
        if ker.len() != 2 {
            return QuadLpSplit::Reject;
        }
        let Some((q1, q2)) = split_two_quadratics_from_kernel(&cof, &ker, legendre, ops) else {
            return QuadLpSplit::Reject;
        };
        let mut roots = Vec::with_capacity(2);
        split_distinct_linear_cz(&g_lin, rng, ops, &mut roots);
        if roots.len() == 2 {
            roots.sort_unstable();
            return QuadLpSplit::Quad2Lp {
                linear_roots: roots,
                quad1: q1,
                quad2: q2,
            };
        }
    }
    QuadLpSplit::Reject
}

/// Lagrange interpolation over `F_p` for distinct abscissae `xs`.
pub fn lagrange_interp(xs: &[u64], ys: &[u64], p: u64, ops: &mut OpCounter) -> Poly {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    let mut total = Poly::zero(p);
    let mut master = Poly::one(p);
    for &x in xs {
        master = master.mul(&Poly::from_vec(vec![fp_neg(x, p, ops), 1], p), ops);
    }
    for i in 0..n {
        if ys[i].is_multiple_of(p) {
            continue;
        }
        let lin = Poly::from_vec(vec![fp_neg(xs[i], p, ops), 1], p);
        let (num, _) = master.div_rem(&lin, ops);
        let mut den = 1u64;
        for (j, &xj) in xs.iter().enumerate() {
            if i != j {
                den = fp_mul(den, fp_sub(xs[i], xj, p, ops), p, ops);
            }
        }
        let weight = fp_mul(ys[i] % p, fp_inv(den, p, ops), p, ops);
        total = total.add(&num.scale(weight, ops), ops);
    }
    total
}

/// Characteristic polynomial `det(z*I - M_h)` of multiplication by `h(x)` modulo monic `w(x)`.
pub fn charpoly_mod(h: &Poly, w: &Poly, ops: &mut OpCounter) -> Poly {
    let p = w.p;
    let d = w.deg() as usize;
    let mut zs = Vec::with_capacity(d + 1);
    let mut dets = Vec::with_capacity(d + 1);
    let mut m_h = vec![vec![0u64; d]; d];
    let mut xj = Poly::one(p);
    for col in 0..d {
        let prod = h.mul(&xj, ops).rem(w, ops);
        for (row, slot) in m_h.iter_mut().enumerate() {
            slot[col] = prod.coeff(row);
        }
        xj = xj.mul_by_x_mod_monic(w, ops);
    }
    for z in 0..=(d as u64) {
        let mut mat = vec![vec![0u64; d]; d];
        for r in 0..d {
            for c in 0..d {
                let neg_m = fp_neg(m_h[r][c], p, ops);
                mat[r][c] = if r == c {
                    fp_add(z % p, neg_m, p, ops)
                } else {
                    neg_m
                };
            }
        }
        zs.push(z % p);
        dets.push(det_fp(mat, d, p, ops));
    }
    lagrange_interp(&zs, &dets, p, ops)
}

pub fn det_fp(mut m: Vec<Vec<u64>>, n: usize, p: u64, ops: &mut OpCounter) -> u64 {
    let mut det = 1u64;
    for col in 0..n {
        let Some(piv) = (col..n).find(|&r| m[r][col] != 0) else {
            return 0;
        };
        if piv != col {
            m.swap(col, piv);
            det = fp_neg(det, p, ops);
        }
        let pv = m[col][col];
        det = fp_mul(det, pv, p, ops);
        let inv = fp_inv(pv, p, ops);
        for r in (col + 1)..n {
            if m[r][col] != 0 {
                let factor = fp_mul(m[r][col], inv, p, ops);
                m[r][col] = 0;
                for c in (col + 1)..n {
                    let sub = fp_mul(factor, m[col][c], p, ops);
                    m[r][c] = fp_sub(m[r][c], sub, p, ops);
                }
            }
        }
    }
    det
}

/// Right-nullspace basis of an `m x cols` matrix over `F_p`.
pub fn nullspace_fp(
    mut m: Vec<Vec<u64>>,
    cols: usize,
    p: u64,
    ops: &mut OpCounter,
) -> Vec<Vec<u64>> {
    let rows = m.len();
    let mut piv_cols = Vec::new();
    let mut r_idx = 0usize;
    for c in 0..cols {
        let Some(pr) = (r_idx..rows).find(|&r| m[r][c] != 0) else {
            continue;
        };
        m.swap(r_idx, pr);
        let inv = fp_inv(m[r_idx][c], p, ops);
        for cell in m[r_idx].iter_mut().take(cols).skip(c) {
            *cell = fp_mul(*cell, inv, p, ops);
        }
        for rr in 0..rows {
            if rr != r_idx && m[rr][c] != 0 {
                let f = m[rr][c];
                for cc in c..cols {
                    let sub = fp_mul(f, m[r_idx][cc], p, ops);
                    m[rr][cc] = fp_sub(m[rr][cc], sub, p, ops);
                }
            }
        }
        piv_cols.push(c);
        r_idx += 1;
        if r_idx == rows {
            break;
        }
    }
    let mut is_piv = vec![false; cols];
    for &c in &piv_cols {
        is_piv[c] = true;
    }
    let mut basis = Vec::new();
    for free_c in 0..cols {
        if !is_piv[free_c] {
            let mut vec = vec![0u64; cols];
            vec[free_c] = 1;
            for (row_i, &pc) in piv_cols.iter().enumerate() {
                if m[row_i][free_c] != 0 {
                    vec[pc] = fp_neg(m[row_i][free_c], p, ops);
                }
            }
            basis.push(vec);
        }
    }
    basis
}

// ── R4-L1a: Pellet-Stickelberger Discriminant-Parity Early-Abort Oracle,
//    Symmetric Squaring, Addition-Chain Frobenius, & Karatsuba Tree ──────

/// Symmetric polynomial squaring modulo a monic polynomial `modulus`:
/// uses `d*(d+1)/2` muls/sqrs instead of `d^2` (42% fewer product muls at `deg = 6`).
pub fn poly_sqr_mod_monic(a: &Poly, modulus: &Poly, ops: &mut OpCounter) -> Poly {
    let p = a.p;
    if a.is_zero() {
        return Poly::zero(p);
    }
    let m = modulus.deg() as usize;
    let n = a.c.len();
    let mut prod = vec![0u64; 2 * n - 1];
    for i in 0..n {
        let ai = a.c[i];
        if ai == 0 {
            continue;
        }
        let sq = fp_sqr(ai, p, ops);
        prod[2 * i] = fp_add(prod[2 * i], sq, p, ops);
        let two_ai = fp_add(ai, ai, p, ops);
        for j in (i + 1)..n {
            let aj = a.c[j];
            if aj != 0 {
                let term = fp_mul(two_ai, aj, p, ops);
                prod[i + j] = fp_add(prod[i + j], term, p, ops);
            }
        }
    }
    // Monic reduction top-down (`lc(modulus) == 1`)
    for i in (m..prod.len()).rev() {
        let q = prod[i];
        if q != 0 {
            prod[i] = 0;
            for j in 0..m {
                let mj = modulus.c[j];
                if mj != 0 {
                    let sub = fp_mul(q, mj, p, ops);
                    prod[i - m + j] = fp_sub(prod[i - m + j], sub, p, ops);
                }
            }
        }
    }
    prod.truncate(m);
    Poly::from_vec(prod, p)
}

/// Exact division-free Pellet-Stickelberger discriminant parity `(disc(u) / p)` in `{-1, 0, +1}`
/// for any monic polynomial `u in F_p[x]` (`deg >= 2`), charging ZERO field inversions (`0 finv`)
/// and zero `fmul` inside the final integer Jacobi symbol!
///
/// By Pellet (1878) / Stickelberger (1897), for squarefree `u` of degree `d` splitting into `r`
/// irreducible factors over `F_p`, `(disc(u) / p) == (-1)^{d - r}`.
/// In particular:
/// - Complete splitting `(1^d)` ALWAYS has `(disc(u) / p) == +1`, so `(disc / p) != +1`
///   immediately aborts with ZERO Frobenius calls (`~50%` rejection rate!).
/// - For `deg = 2`, `(disc(u) / p) == +1` decides splitting outright (`0` Frobenius powers!).
/// - For `deg = 3`, `(disc(u) / p) == -1` certifies `(1, 2)` and `+1` certifies `(1,1,1)` or `(3)`.
pub fn poly_discriminant_jacobi(u: &Poly, ops: &mut OpCounter) -> i8 {
    let p = u.p;
    let d = u.deg();
    if d < 2 {
        return 1;
    }
    if d == 2 {
        // u = x^2 + b x + c (monic) => disc = b^2 - 4 c
        let b = u.coeff(1);
        let c = u.coeff(0);
        let b2 = fp_sqr(b, p, ops);
        let c2 = fp_add(c, c, p, ops);
        let c4 = fp_add(c2, c2, p, ops);
        let disc = fp_sub(b2, c4, p, ops);
        return crate::field::jacobi_u64(disc, p);
    }
    if d == 3 {
        // u = x^3 + a x^2 + b x + c (monic)
        // disc = a^2 b^2 - 4 b^3 - 4 a^3 c - 27 c^2 + 18 a b c
        let a = u.coeff(2);
        let b = u.coeff(1);
        let c = u.coeff(0);
        let a2 = fp_sqr(a, p, ops);
        let b2 = fp_sqr(b, p, ops);
        let c2 = fp_sqr(c, p, ops);
        let a3 = fp_mul(a2, a, p, ops);
        let b3 = fp_mul(b2, b, p, ops);
        let t1 = fp_mul(a2, b2, p, ops);
        let t2 = fp_mul(4 % p, b3, p, ops);
        let t3 = fp_mul(4 % p, fp_mul(a3, c, p, ops), p, ops);
        let t4 = fp_mul(27 % p, c2, p, ops);
        let t5 = fp_mul(18 % p, fp_mul(fp_mul(a, b, p, ops), c, p, ops), p, ops);
        let pos = fp_add(t1, t5, p, ops);
        let neg = fp_add(fp_add(t2, t3, p, ops), t4, p, ops);
        let disc = fp_sub(pos, neg, p, ops);
        return crate::field::jacobi_u64(disc, p);
    }

    // General degree d >= 4: division-free pseudo-remainder PRS for Res(u, u') up to squares!
    // Identity: for b = lc(B), delta = m - n + 1, b^delta * A = Q * B + R:
    //   Res(A, B) = (-1)^{n * deg R} * b^{(m - deg R) - delta * n} * Res(B, R).
    // Only the parity of the exponent of b affects the Jacobi symbol!
    let mut a_c = u.c.clone();
    let mut b_c = u.deriv(ops).c;
    if b_c.is_empty() {
        return 0;
    }
    let mut sign_neg = ((d * (d - 1)) / 2) & 1 == 1;
    let mut prod_odd = 1u64;

    loop {
        let m = a_c.len() - 1;
        let n = b_c.len() - 1;
        if n == 0 {
            let b0 = b_c[0];
            if b0 == 0 {
                return 0;
            }
            if (m & 1) == 1 {
                prod_odd = fp_mul(prod_odd, b0, p, ops);
            }
            break;
        }
        let lc_b = b_c[n];
        let delta = m - n + 1;
        // Division-free pseudo-remainder: track exact number of lc_b multiplications performed
        let mut r = a_c;
        let mut mul_count = 0usize;
        for step in (0..=m - n).rev() {
            let top_idx = step + n;
            let lead = if top_idx < r.len() { r[top_idx] } else { 0 };
            if lead == 0 {
                continue;
            }
            mul_count += 1;
            for coeff in r.iter_mut().take(top_idx) {
                if *coeff != 0 {
                    *coeff = fp_mul(*coeff, lc_b, p, ops);
                }
            }
            r[top_idx] = 0;
            for j in 0..n {
                let bj = b_c[j];
                if bj != 0 {
                    let sub = fp_mul(lead, bj, p, ops);
                    r[step + j] = fp_sub(r[step + j], sub, p, ops);
                }
            }
        }
        while r.last() == Some(&0) {
            r.pop();
        }
        if r.is_empty() {
            return 0;
        }
        let dr = r.len() - 1;
        // Actual relation: lc_b^{mul_count} * A = Q * B + R
        // => Res(A, B) = (-1)^{n * dr} * lc_b^{(m - dr) - mul_count * n} * Res(B, R)
        let _ = delta;
        if ((n * dr) & 1) == 1 {
            sign_neg = !sign_neg;
        }
        let exp_parity = ((m - dr) ^ (mul_count * n)) & 1;
        if exp_parity == 1 {
            prod_odd = fp_mul(prod_odd, lc_b, p, ops);
        }
        a_c = b_c;
        b_c = r;
    }
    let val = if sign_neg {
        fp_neg(prod_odd, p, ops)
    } else {
        prod_odd
    };
    crate::field::jacobi_u64(val, p)
}

/// Exact discriminant `disc(u) mod p` for verification tests (monic `u`, `deg >= 2`).
pub fn poly_discriminant_exact(u: &Poly, ops: &mut OpCounter) -> u64 {
    let p = u.p;
    let d = u.deg();
    if d < 2 {
        return 1 % p;
    }
    let mut a = u.clone();
    let mut b = u.deriv(ops);
    if b.is_zero() {
        return 0;
    }
    let mut sign_neg = ((d * (d - 1)) / 2) & 1 == 1;
    let mut res = 1u64;
    loop {
        let m = a.deg() as usize;
        let n = b.deg() as usize;
        if n == 0 {
            let b0 = b.coeff(0);
            res = fp_mul(res, fp_pow(b0, m as u64, p, ops), p, ops);
            break;
        }
        let lc_b = b.lc();
        let (_, r) = a.div_rem(&b, ops);
        if r.is_zero() {
            return 0;
        }
        let dr = r.deg() as usize;
        if ((n * dr) & 1) == 1 {
            sign_neg = !sign_neg;
        }
        res = fp_mul(res, fp_pow(lc_b, (m - dr) as u64, p, ops), p, ops);
        a = b;
        b = r;
    }
    if sign_neg {
        fp_neg(res, p, ops)
    } else {
        res
    }
}

/// Fixed-`p` addition-chain Frobenius evaluator (`x^p mod u`) using symmetric squaring
/// and 3-bit sliding-window shifts (`mul_by_x^k mod u`, avoiding `d^2` general poly muls).
#[derive(Clone, Debug)]
pub struct AdditionChainFrob {
    pub p: u64,
    /// Sequence of `(num_squarings, shift_k)` steps reconstructing exponent `p` from `x`.
    pub steps: Vec<(u32, usize)>,
}

impl AdditionChainFrob {
    pub fn new(p: u64) -> Self {
        let bits = 64 - p.leading_zeros();
        let mut steps = Vec::new();
        // Start from `1`, walk 3-bit sliding windows MSB-to-LSB
        let mut idx = bits as i32 - 1;
        while idx >= 0 {
            if ((p >> idx) & 1) == 0 {
                steps.push((1, 0));
                idx -= 1;
            } else {
                let mut win_len = 1i32;
                let mut win_val = 1usize;
                // Extend up to 3 bits if window ends on an odd bit
                let max_l = (idx + 1).min(3);
                for l in 2..=max_l {
                    let v = ((p >> (idx - l + 1)) & ((1u64 << l) - 1)) as usize;
                    if (v & 1) == 1 {
                        win_len = l;
                        win_val = v;
                    }
                }
                steps.push((win_len as u32, win_val));
                idx -= win_len;
            }
        }
        Self { p, steps }
    }

    /// Compute `x^p mod u` for monic `u` (`deg >= 2`) using symmetric squaring and shift-by-`k`.
    pub fn pow_x_mod(&self, u: &Poly, ops: &mut OpCounter) -> Poly {
        let p = self.p;
        let m = u.deg() as usize;
        if m <= 1 {
            return Poly::x_var(p).rem(u, ops);
        }
        let mut acc = Poly::one(p);
        let mut started = false;
        for &(sqrs, shift_k) in &self.steps {
            if !started {
                // First window produces `x^{shift_k} mod u` directly with zero squarings!
                let mut c = vec![0u64; shift_k + 1];
                c[shift_k] = 1;
                acc = Poly::from_vec(c, p).rem(u, ops);
                started = true;
                continue;
            }
            for _ in 0..sqrs {
                acc = poly_sqr_mod_monic(&acc, u, ops);
            }
            if shift_k > 0 {
                // Multiply `acc` by `x^{shift_k} mod u` via shift + `shift_k` monic reductions
                let mut buf = vec![0u64; acc.c.len() + shift_k];
                buf[shift_k..].copy_from_slice(&acc.c);
                for i in (m..buf.len()).rev() {
                    let q = buf[i];
                    if q != 0 {
                        buf[i] = 0;
                        for j in 0..m {
                            let uj = u.c[j];
                            if uj != 0 {
                                let sub = fp_mul(q, uj, p, ops);
                                buf[i - m + j] = fp_sub(buf[i - m + j], sub, p, ops);
                            }
                        }
                    }
                }
                buf.truncate(m);
                acc = Poly::from_vec(buf, p);
            }
        }
        acc
    }

    /// Pellet-Stickelberger fast degree-3 complete splitter (`0` Frobenius powers on 50% of cubics!).
    pub fn split_deg3_pellet_fast(
        &self,
        u: &Poly,
        rng: &mut Rng64,
        ops: &mut OpCounter,
    ) -> Option<[u64; 3]> {
        if u.deg() != 3 {
            return None;
        }
        // Zero-finv Pellet prefilter: rejects ALL (1,2) cubics (50%!) with 0 Frobenius powers!
        if poly_discriminant_jacobi(u, ops) != 1 {
            return None;
        }
        // Now u is either (1,1,1) or irreducible (3); check x^p == x (mod u)!
        let xp = self.pow_x_mod(u, ops);
        if xp != Poly::x_var(self.p) {
            return None;
        }
        let mut roots = Vec::with_capacity(3);
        split_distinct_linear_cz(u, rng, ops, &mut roots);
        if roots.len() == 3 {
            roots.sort_unstable();
            Some([roots[0], roots[1], roots[2]])
        } else {
            None
        }
    }

    /// Pure-splitting `(1^d)` Pellet-Stickelberger + Addition-Chain oracle for any `deg d in 2..=6`.
    /// Rejects `~50%` of non-splitting candidates with zero Frobenius powers (`0 finv`)!
    pub fn split_complete_pellet_addchain(
        &self,
        u: &Poly,
        rng: &mut Rng64,
        ops: &mut OpCounter,
    ) -> Option<Vec<u64>> {
        let d = u.deg();
        if d <= 0 {
            return None;
        }
        if d == 1 {
            return Some(vec![fp_neg(u.coeff(0), self.p, ops)]);
        }
        if poly_discriminant_jacobi(u, ops) != 1 {
            return None;
        }
        if d == 2 {
            // Discriminant is a nonzero square => direct quadratic formula (0 Frobenius powers!)
            let p = self.p;
            let b = u.coeff(1);
            let c = u.coeff(0);
            let b2 = fp_sqr(b, p, ops);
            let c4 = fp_mul(4 % p, c, p, ops);
            let disc = fp_sub(b2, c4, p, ops);
            let sr = crate::field::fp_sqrt(disc, p, ops)?;
            let inv2 = p.div_ceil(2);
            let r1 = fp_mul(fp_sub(sr, b, p, ops), inv2, p, ops);
            let r2 = fp_mul(fp_sub(fp_neg(b, p, ops), sr, p, ops), inv2, p, ops);
            let mut v = vec![r1, r2];
            v.sort_unstable();
            return Some(v);
        }
        let xp = self.pow_x_mod(u, ops);
        if xp != Poly::x_var(self.p) {
            return None;
        }
        let mut roots = Vec::with_capacity(d as usize);
        split_distinct_linear_cz(u, rng, ops, &mut roots);
        if roots.len() == d as usize {
            roots.sort_unstable();
            Some(roots)
        } else {
            None
        }
    }

    /// `R4-L1a` upgraded degree-6 `Quad-2LP` classifier using Addition-Chain symmetric-squaring
    /// Frobenius + Pellet discriminant early-exit on degree-2/4 cofactors (`100%` parity with
    /// `classify_remainder_leaf` / `berlekamp_quad_lp_split`).
    pub fn classify_deg6_quad2lp(
        &self,
        u: &Poly,
        fb_set: &std::collections::BTreeSet<u64>,
        legendre: &[i8],
        rng: &mut Rng64,
        ops: &mut OpCounter,
    ) -> BatchSplitClass {
        let p = self.p;
        if u.deg() != 6 {
            return BatchSplitClass::Reject;
        }
        let xp = self.pow_x_mod(u, ops);
        let g_all = u.gcd(&xp.sub(&Poly::x_var(p), ops), ops);
        let dg_all = g_all.deg();
        if dg_all < 2 {
            return BatchSplitClass::Reject;
        }
        let mut lin_roots = Vec::with_capacity(dg_all as usize);
        split_distinct_linear_cz(&g_all, rng, ops, &mut lin_roots);
        if lin_roots.len() != dg_all as usize {
            return BatchSplitClass::Reject;
        }
        let mut fb_roots = Vec::new();
        let mut lp_lin = Vec::new();
        for x in lin_roots {
            if fb_set.contains(&x) {
                fb_roots.push(x);
            } else {
                lp_lin.push(x);
            }
        }
        fb_roots.sort_unstable();
        lp_lin.sort_unstable();
        let rem_deg = 6 - dg_all;
        match rem_deg {
            0 => match lp_lin.len() {
                0 => BatchSplitClass::ZeroLp(fb_roots),
                1 => BatchSplitClass::Deg1OneLp {
                    fb_roots,
                    lp_x: lp_lin[0],
                },
                2 => BatchSplitClass::Deg1TwoLp {
                    fb_roots,
                    lp_x1: lp_lin[0],
                    lp_x2: lp_lin[1],
                },
                _ => BatchSplitClass::Reject,
            },
            2 => {
                if !lp_lin.is_empty() {
                    return BatchSplitClass::Reject;
                }
                let (q, rchk) = u.div_rem(&g_all, ops);
                if !rchk.is_zero() || q.deg() != 2 {
                    return BatchSplitClass::Reject;
                }
                if poly_discriminant_jacobi(&q, ops) != -1 {
                    return BatchSplitClass::Reject;
                }
                BatchSplitClass::QuadOneLp { fb_roots, q }
            }
            4 => {
                if !lp_lin.is_empty() {
                    return BatchSplitClass::Reject;
                }
                let (c4, rchk) = u.div_rem(&g_all, ops);
                if !rchk.is_zero() || c4.deg() != 4 {
                    return BatchSplitClass::Reject;
                }
                // Pellet-Stickelberger prefilter on deg-4 cofactor:
                // (2, 2) has d - r = 2 (even => jacobi == +1), aborting ALL irreducible (4) quartics
                // with ZERO Frobenius-squared powers!
                if poly_discriminant_jacobi(&c4, ops) != 1 {
                    return BatchSplitClass::Reject;
                }
                let ker = berlekamp_kernel_basis(&c4, ops);
                if ker.len() != 2 {
                    return BatchSplitClass::Reject;
                }
                if let Some((q1, q2)) = split_two_quadratics_from_kernel(&c4, &ker, legendre, ops) {
                    BatchSplitClass::QuadTwoLp { fb_roots, q1, q2 }
                } else {
                    BatchSplitClass::Reject
                }
            }
            _ => BatchSplitClass::Reject,
        }
    }
}

/// Karatsuba polynomial multiplication over `F_p[x]` (threshold `32`) for honest 4-way
/// `R4-L1` remainder-tree crossover comparison (`NTT` vs `Karatsuba` vs `Schoolbook` vs `Pellet-AddChain`).
pub fn poly_mul_karatsuba(a: &Poly, b: &Poly, ops: &mut OpCounter) -> Poly {
    let p = a.p;
    if a.is_zero() || b.is_zero() {
        return Poly::zero(p);
    }
    fn rec(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
        let na = a.len();
        let nb = b.len();
        if na == 0 || nb == 0 {
            return Vec::new();
        }
        if na.min(nb) <= 32 {
            let mut out = vec![0u64; na + nb - 1];
            for (i, &ai) in a.iter().enumerate() {
                if ai == 0 {
                    continue;
                }
                for (j, &bj) in b.iter().enumerate() {
                    if bj != 0 {
                        let prod = fp_mul(ai, bj, p, ops);
                        out[i + j] = fp_add(out[i + j], prod, p, ops);
                    }
                }
            }
            return out;
        }
        let m = na.max(nb) / 2;
        let (a0, a1) = if na > m {
            (&a[..m], &a[m..])
        } else {
            (a, &[][..])
        };
        let (b0, b1) = if nb > m {
            (&b[..m], &b[m..])
        } else {
            (b, &[][..])
        };
        let z0 = rec(a0, b0, p, ops);
        let z2 = rec(a1, b1, p, ops);
        let sa_len = a0.len().max(a1.len());
        let mut sa = vec![0u64; sa_len];
        for (i, &v) in a0.iter().enumerate() {
            sa[i] = v;
        }
        for (i, &v) in a1.iter().enumerate() {
            sa[i] = fp_add(sa[i], v, p, ops);
        }
        let sb_len = b0.len().max(b1.len());
        let mut sb = vec![0u64; sb_len];
        for (i, &v) in b0.iter().enumerate() {
            sb[i] = v;
        }
        for (i, &v) in b1.iter().enumerate() {
            sb[i] = fp_add(sb[i], v, p, ops);
        }
        let mut z1 = rec(&sa, &sb, p, ops);
        if z1.len() < z0.len() {
            z1.resize(z0.len(), 0);
        }
        for (i, &v) in z0.iter().enumerate() {
            z1[i] = fp_sub(z1[i], v, p, ops);
        }
        if z1.len() < z2.len() {
            z1.resize(z2.len(), 0);
        }
        for (i, &v) in z2.iter().enumerate() {
            z1[i] = fp_sub(z1[i], v, p, ops);
        }
        let mut out = vec![0u64; na + nb - 1];
        for (i, &v) in z0.iter().enumerate() {
            if i < out.len() {
                out[i] = fp_add(out[i], v, p, ops);
            }
        }
        for (i, &v) in z1.iter().enumerate() {
            if i + m < out.len() {
                out[i + m] = fp_add(out[i + m], v, p, ops);
            }
        }
        for (i, &v) in z2.iter().enumerate() {
            if i + 2 * m < out.len() {
                out[i + 2 * m] = fp_add(out[i + 2 * m], v, p, ops);
            }
        }
        out
    }
    Poly::from_vec(rec(&a.c, &b.c, p, ops), p)
}

/// Karatsuba Newton-reciprocal polynomial division remainder (`A mod B`).
pub fn poly_rem_karatsuba(a: &Poly, b: &Poly, ops: &mut OpCounter) -> Poly {
    let p = a.p;
    let da = a.deg();
    let db = b.deg();
    if da < db {
        return a.clone();
    }
    if db < 64 || (da - db) < 48 {
        return a.rem_fast(b, ops);
    }
    let k = (da - db + 1) as usize;
    let inv_lc = if b.lc() == 1 {
        1
    } else {
        fp_inv(b.lc(), p, ops)
    };
    let b_mon = if inv_lc == 1 {
        b.clone()
    } else {
        b.scale(inv_lc, ops)
    };
    let rev = |poly: &Poly, len: usize| -> Poly {
        let mut out = vec![0u64; len];
        let d = poly.deg() as usize;
        for (i, slot) in out.iter_mut().enumerate() {
            if i <= d {
                *slot = poly.coeff(d - i);
            }
        }
        Poly::from_vec(out, p)
    };
    let rev_b = rev(&b_mon, k);
    let mut g = Poly::one(p);
    let mut prec = 1usize;
    while prec < k {
        let next_prec = (prec * 2).min(k);
        let f_trunc = Poly::from_vec(rev_b.c[..rev_b.c.len().min(next_prec)].to_vec(), p);
        let fg = poly_mul_karatsuba(&f_trunc, &g, ops);
        let mut two_minus_fg = vec![0u64; next_prec];
        two_minus_fg[0] = 2 % p;
        for (i, slot) in two_minus_fg.iter_mut().enumerate() {
            let v = fg.coeff(i);
            if v != 0 {
                *slot = fp_sub(*slot, v, p, ops);
            }
        }
        let prod = poly_mul_karatsuba(&g, &Poly::from_vec(two_minus_fg, p), ops);
        g = Poly::from_vec(prod.c[..prod.c.len().min(next_prec)].to_vec(), p);
        prec = next_prec;
    }
    let rev_a = rev(a, k);
    let q_rev_full = poly_mul_karatsuba(&rev_a, &g, ops);
    let mut q_c = vec![0u64; k];
    for i in 0..k {
        q_c[k - 1 - i] = q_rev_full.coeff(i);
    }
    let q = Poly::from_vec(q_c, p);
    let qb = poly_mul_karatsuba(&q, &b_mon, ops);
    a.sub(&qb, ops)
}

/// Balanced Karatsuba subproduct/remainder tree for `R4-L1` 4-way crossover.
#[derive(Clone, Debug)]
pub struct SubproductTreeKaratsuba {
    pub levels: Vec<Vec<Poly>>,
}

impl SubproductTreeKaratsuba {
    pub fn build(polys: &[Poly], ops: &mut OpCounter) -> Self {
        let mut levels: Vec<Vec<Poly>> = Vec::new();
        levels.push(polys.to_vec());
        while levels.last().unwrap().len() > 1 {
            let cur = levels.last().unwrap();
            let mut next = Vec::with_capacity(cur.len().div_ceil(2));
            let mut i = 0usize;
            while i + 1 < cur.len() {
                next.push(poly_mul_karatsuba(&cur[i], &cur[i + 1], ops));
                i += 2;
            }
            if i < cur.len() {
                next.push(cur[i].clone());
            }
            levels.push(next);
        }
        Self { levels }
    }

    pub fn remainders(&self, target: &Poly, ops: &mut OpCounter) -> Vec<Poly> {
        if self.levels.is_empty() || self.levels[0].is_empty() {
            return Vec::new();
        }
        let top = self.levels.len() - 1;
        let mut cur = vec![poly_rem_karatsuba(target, &self.levels[top][0], ops)];
        for lvl in (0..top).rev() {
            let nodes = &self.levels[lvl];
            let mut next = Vec::with_capacity(nodes.len());
            for (idx, rem_parent) in cur.iter().enumerate() {
                let left = 2 * idx;
                next.push(poly_rem_karatsuba(rem_parent, &nodes[left], ops));
                if left + 1 < nodes.len() {
                    next.push(poly_rem_karatsuba(rem_parent, &nodes[left + 1], ops));
                }
            }
            cur = next;
        }
        cur
    }
}

/// Build `P_FB(x)` via balanced Karatsuba product tree.
pub fn build_factor_base_product_karatsuba(xs: &[u64], p: u64, ops: &mut OpCounter) -> Poly {
    if xs.is_empty() {
        return Poly::one(p);
    }
    let mut layer: Vec<Poly> = xs
        .iter()
        .map(|&x| Poly::from_vec(vec![fp_neg(x % p, p, ops), 1], p))
        .collect();
    while layer.len() > 1 {
        let mut next = Vec::with_capacity(layer.len().div_ceil(2));
        let mut i = 0usize;
        while i + 1 < layer.len() {
            next.push(poly_mul_karatsuba(&layer[i], &layer[i + 1], ops));
            i += 2;
        }
        if i < layer.len() {
            next.push(layer[i].clone());
        }
        layer = next;
    }
    layer.pop().unwrap()
}

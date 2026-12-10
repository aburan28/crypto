//! Dense univariate polynomials `F_p[x]` with exact op accounting, Frobenius `x^p mod u`,
//! modular composition `f(g(x)) mod m`, Pellet discriminant parity, Yun squarefree decomposition,
//! and Bernstein binary subproduct / remainder trees (`P_B(x) mod T_U`).

use crate::field::{Fp, OpCounter};

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Poly {
    pub c: Vec<u64>,
    pub p: u64,
}

impl Poly {
    pub fn zero(p: u64) -> Self {
        Self { c: Vec::new(), p }
    }

    pub fn one(p: u64) -> Self {
        Self { c: vec![1], p }
    }

    pub fn constant(v: u64, p: u64) -> Self {
        let vm = v % p;
        if vm == 0 {
            Self::zero(p)
        } else {
            Self { c: vec![vm], p }
        }
    }

    pub fn x(p: u64) -> Self {
        Self { c: vec![0, 1], p }
    }

    pub fn from_vec(mut c: Vec<u64>, p: u64) -> Self {
        for slot in &mut c {
            *slot %= p;
        }
        let mut out = Self { c, p };
        out.trim();
        out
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
        if self.c.is_empty() {
            -1
        } else {
            (self.c.len() - 1) as isize
        }
    }

    #[inline]
    pub fn lead(&self) -> u64 {
        self.c.last().copied().unwrap_or(0)
    }

    #[inline]
    pub fn coeff(&self, i: usize) -> u64 {
        self.c.get(i).copied().unwrap_or(0)
    }

    pub fn eval(&self, x: u64, fp: &Fp, ops: &mut OpCounter) -> u64 {
        if self.c.is_empty() {
            return 0;
        }
        let mut iter = self.c.iter().rev();
        let mut acc = *iter.next().unwrap();
        for &co in iter {
            acc = fp.mul(acc, x, ops);
            if co != 0 {
                acc = fp.add(acc, co, ops);
            }
        }
        acc
    }

    pub fn add(&self, rhs: &Self, fp: &Fp, ops: &mut OpCounter) -> Self {
        debug_assert_eq!(self.p, rhs.p);
        let len = self.c.len().max(rhs.c.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeff(i);
            let b = rhs.coeff(i);
            *slot = if a == 0 {
                b
            } else if b == 0 {
                a
            } else {
                fp.add(a, b, ops)
            };
        }
        let mut res = Self { c: out, p: self.p };
        res.trim();
        res
    }

    pub fn sub(&self, rhs: &Self, fp: &Fp, ops: &mut OpCounter) -> Self {
        debug_assert_eq!(self.p, rhs.p);
        let len = self.c.len().max(rhs.c.len());
        let mut out = vec![0u64; len];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.coeff(i);
            let b = rhs.coeff(i);
            *slot = if b == 0 {
                a
            } else if a == 0 {
                fp.neg(b, ops)
            } else {
                fp.sub(a, b, ops)
            };
        }
        let mut res = Self { c: out, p: self.p };
        res.trim();
        res
    }

    pub fn neg(&self, fp: &Fp, ops: &mut OpCounter) -> Self {
        let mut out = Vec::with_capacity(self.c.len());
        for &v in &self.c {
            out.push(fp.neg(v, ops));
        }
        Self { c: out, p: self.p }
    }

    pub fn scale(&self, s: u64, fp: &Fp, ops: &mut OpCounter) -> Self {
        let sm = s % self.p;
        if sm == 0 || self.is_zero() {
            return Self::zero(self.p);
        }
        if sm == 1 {
            return self.clone();
        }
        let mut out = Vec::with_capacity(self.c.len());
        for &v in &self.c {
            out.push(if v == 0 { 0 } else { fp.mul(v, sm, ops) });
        }
        let mut res = Self { c: out, p: self.p };
        res.trim();
        res
    }

    pub fn mul(&self, rhs: &Self, fp: &Fp, ops: &mut OpCounter) -> Self {
        debug_assert_eq!(self.p, rhs.p);
        if self.is_zero() || rhs.is_zero() {
            return Self::zero(self.p);
        }
        let mut out = vec![0u64; self.c.len() + rhs.c.len() - 1];
        for (i, &a) in self.c.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in rhs.c.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                let prod = fp.mul(a, b, ops);
                out[i + j] = if out[i + j] == 0 {
                    prod
                } else {
                    fp.add(out[i + j], prod, ops)
                };
            }
        }
        let mut res = Self { c: out, p: self.p };
        res.trim();
        res
    }

    pub fn sqr(&self, fp: &Fp, ops: &mut OpCounter) -> Self {
        if self.is_zero() {
            return Self::zero(self.p);
        }
        let n = self.c.len();
        let mut out = vec![0u64; 2 * n - 1];
        for i in 0..n {
            let ai = self.c[i];
            if ai == 0 {
                continue;
            }
            let diag = fp.sqr(ai, ops);
            out[2 * i] = if out[2 * i] == 0 {
                diag
            } else {
                fp.add(out[2 * i], diag, ops)
            };
            for j in (i + 1)..n {
                let aj = self.c[j];
                if aj == 0 {
                    continue;
                }
                let prod = fp.mul(ai, aj, ops);
                let twice = fp.add(prod, prod, ops);
                out[i + j] = if out[i + j] == 0 {
                    twice
                } else {
                    fp.add(out[i + j], twice, ops)
                };
            }
        }
        let mut res = Self { c: out, p: self.p };
        res.trim();
        res
    }

    pub fn monic(&self, fp: &Fp, ops: &mut OpCounter) -> Self {
        if self.is_zero() {
            return Self::zero(self.p);
        }
        let lc = self.lead();
        if lc == 1 {
            return self.clone();
        }
        let inv_lc = fp.inv(lc, ops);
        let mut out = Vec::with_capacity(self.c.len());
        for (i, &v) in self.c.iter().enumerate() {
            if i + 1 == self.c.len() {
                out.push(1);
            } else if v == 0 {
                out.push(0);
            } else {
                out.push(fp.mul(v, inv_lc, ops));
            }
        }
        Self { c: out, p: self.p }
    }

    pub fn div_rem(&self, den: &Self, fp: &Fp, ops: &mut OpCounter) -> (Self, Self) {
        assert!(!den.is_zero(), "Poly::div_rem division by zero");
        if self.deg() < den.deg() {
            return (Self::zero(self.p), self.clone());
        }
        let d_deg = den.c.len() - 1;
        let inv_lead = if den.lead() == 1 {
            1
        } else {
            fp.inv(den.lead(), ops)
        };
        let mut rem = self.c.clone();
        let q_len = rem.len() - d_deg;
        let mut quot = vec![0u64; q_len];
        for shift in (0..q_len).rev() {
            let top = rem[shift + d_deg];
            if top == 0 {
                continue;
            }
            let q = if inv_lead == 1 {
                top
            } else {
                fp.mul(top, inv_lead, ops)
            };
            quot[shift] = q;
            rem[shift + d_deg] = 0;
            for j in 0..d_deg {
                let dj = den.c[j];
                if dj != 0 {
                    let sub = fp.mul(q, dj, ops);
                    rem[shift + j] = fp.sub(rem[shift + j], sub, ops);
                }
            }
        }
        let mut q_poly = Self { c: quot, p: self.p };
        let mut r_poly = Self { c: rem, p: self.p };
        q_poly.trim();
        r_poly.trim();
        (q_poly, r_poly)
    }

    #[inline]
    pub fn rem(&self, den: &Self, fp: &Fp, ops: &mut OpCounter) -> Self {
        self.div_rem(den, fp, ops).1
    }

    pub fn div_rem_linear(&self, root: u64, fp: &Fp, ops: &mut OpCounter) -> (Self, u64) {
        if self.c.is_empty() {
            return (Self::zero(self.p), 0);
        }
        let n = self.c.len();
        if n == 1 {
            return (Self::zero(self.p), self.c[0]);
        }
        let mut q = vec![0u64; n - 1];
        let mut acc = self.c[n - 1];
        for k in (0..(n - 1)).rev() {
            q[k] = acc;
            let prod = fp.mul(acc, root, ops);
            acc = fp.add(self.c[k], prod, ops);
        }
        let mut qp = Self { c: q, p: self.p };
        qp.trim();
        (qp, acc)
    }

    pub fn deriv(&self, fp: &Fp, ops: &mut OpCounter) -> Self {
        if self.c.len() <= 1 {
            return Self::zero(self.p);
        }
        let mut out = Vec::with_capacity(self.c.len() - 1);
        for i in 1..self.c.len() {
            let co = self.c[i];
            if co == 0 || (i as u64).is_multiple_of(self.p) {
                out.push(0);
            } else {
                out.push(fp.mul(co, (i as u64) % self.p, ops));
            }
        }
        let mut res = Self { c: out, p: self.p };
        res.trim();
        res
    }

    pub fn gcd(&self, rhs: &Self, fp: &Fp, ops: &mut OpCounter) -> Self {
        let mut a = self.clone();
        let mut b = rhs.clone();
        while !b.is_zero() {
            let r = a.rem(&b, fp, ops);
            a = b;
            b = r;
        }
        a.monic(fp, ops)
    }

    pub fn xgcd(&self, rhs: &Self, fp: &Fp, ops: &mut OpCounter) -> (Self, Self, Self) {
        let mut r0 = self.clone();
        let mut r1 = rhs.clone();
        let mut s0 = Self::one(self.p);
        let mut s1 = Self::zero(self.p);
        let mut t0 = Self::zero(self.p);
        let mut t1 = Self::one(self.p);
        while !r1.is_zero() {
            let (q, r) = r0.div_rem(&r1, fp, ops);
            let ns = s0.sub(&q.mul(&s1, fp, ops), fp, ops);
            let nt = t0.sub(&q.mul(&t1, fp, ops), fp, ops);
            r0 = r1;
            r1 = r;
            s0 = s1;
            s1 = ns;
            t0 = t1;
            t1 = nt;
        }
        if r0.is_zero() {
            return (r0, s0, t0);
        }
        if r0.lead() == 1 {
            (r0, s0, t0)
        } else {
            let inv = fp.inv(r0.lead(), ops);
            (
                r0.scale(inv, fp, ops),
                s0.scale(inv, fp, ops),
                t0.scale(inv, fp, ops),
            )
        }
    }

    pub fn pow_x_mod(exp: u64, modulus: &Self, fp: &Fp, ops: &mut OpCounter) -> Self {
        if modulus.deg() <= 0 {
            return Self::zero(fp.p);
        }
        let mut base = Self::x(fp.p).rem(modulus, fp, ops);
        let mut acc = Self::one(fp.p);
        let mut e = exp;
        while e > 0 {
            if (e & 1) == 1 {
                acc = acc.mul(&base, fp, ops).rem(modulus, fp, ops);
            }
            e >>= 1;
            if e > 0 {
                base = base.sqr(fp, ops).rem(modulus, fp, ops);
            }
        }
        acc
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self, fp: &Fp, ops: &mut OpCounter) -> Self {
        let mut base = self.rem(modulus, fp, ops);
        let mut acc = Self::one(fp.p);
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(&base, fp, ops).rem(modulus, fp, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.sqr(fp, ops).rem(modulus, fp, ops);
            }
        }
        acc
    }

    /// Exact polynomial power `self^exp` (no modulus, used for Cartier-Manin `f^{(p-1)/2}`).
    pub fn pow_plain(&self, mut exp: u64, fp: &Fp, ops: &mut OpCounter) -> Self {
        let mut base = self.clone();
        let mut acc = Self::one(fp.p);
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(&base, fp, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.sqr(fp, ops);
            }
        }
        acc
    }

    pub fn compose_mod(&self, g: &Self, modulus: &Self, fp: &Fp, ops: &mut OpCounter) -> Self {
        if self.is_zero() || modulus.deg() <= 0 {
            return Self::zero(fp.p);
        }
        let g_red = g.rem(modulus, fp, ops);
        let mut iter = self.c.iter().rev();
        let mut acc = Self::constant(*iter.next().unwrap(), fp.p);
        for &co in iter {
            acc = acc.mul(&g_red, fp, ops).rem(modulus, fp, ops);
            if co != 0 {
                acc = acc.add(&Self::constant(co, fp.p), fp, ops);
            }
        }
        acc
    }

    pub fn compose(&self, inner: &Self, fp: &Fp, ops: &mut OpCounter) -> Self {
        if self.is_zero() {
            return Self::zero(fp.p);
        }
        let mut iter = self.c.iter().rev();
        let mut acc = Self::constant(*iter.next().unwrap(), fp.p);
        for &co in iter {
            acc = acc.mul(inner, fp, ops);
            if co != 0 {
                acc = acc.add(&Self::constant(co, fp.p), fp, ops);
            }
        }
        acc
    }

    pub fn discriminant_legendre(&self, fp: &Fp, ops: &mut OpCounter) -> i8 {
        let n = self.deg();
        if n <= 0 {
            return 1;
        }
        let n_u = n as usize;
        let res = Self::resultant(self, &self.deriv(fp, ops), fp, ops);
        if res == 0 {
            return 0;
        }
        let sign_exp = (n_u * (n_u - 1)) / 2;
        let signed = if (sign_exp & 1) == 1 {
            fp.neg(res, ops)
        } else {
            res
        };
        let lc_pow = fp.pow(self.lead(), (2 * n_u - 2) as u64, ops);
        let disc = fp.mul(signed, fp.inv(lc_pow, ops), ops);
        fp.legendre(disc, ops)
    }

    pub fn resultant(a: &Self, b: &Self, fp: &Fp, ops: &mut OpCounter) -> u64 {
        let mut f = a.clone();
        let mut g = b.clone();
        if f.is_zero() || g.is_zero() {
            return 0;
        }
        let mut res = 1u64;
        while g.deg() > 0 {
            let df = f.deg() as usize;
            let dg = g.deg() as usize;
            let r = f.rem(&g, fp, ops);
            if r.is_zero() {
                return 0;
            }
            if (df & 1) == 1 && (dg & 1) == 1 {
                res = fp.neg(res, ops);
            }
            let dr = r.deg() as usize;
            let pow_lg = fp.pow(g.lead(), (df - dr) as u64, ops);
            res = fp.mul(res, pow_lg, ops);
            f = g;
            g = r;
        }
        if g.is_zero() {
            0
        } else {
            let df = f.deg() as usize;
            let pow_g = fp.pow(g.c[0], df as u64, ops);
            fp.mul(res, pow_g, ops)
        }
    }

    pub fn squarefree_decomp(&self, fp: &Fp, ops: &mut OpCounter) -> Vec<(Self, usize)> {
        let u = self.monic(fp, ops);
        if u.deg() <= 0 {
            return Vec::new();
        }
        assert!(
            (u.deg() as u64) < fp.p,
            "squarefree_decomp requires deg(u) < p"
        );
        let du = u.deriv(fp, ops);
        let c = u.gcd(&du, fp, ops);
        let (mut w, _) = u.div_rem(&c, fp, ops);
        let (mut y, _) = du.div_rem(&c, fp, ops);
        let mut z = y.sub(&w.deriv(fp, ops), fp, ops);
        let mut mult = 1usize;
        let mut out = Vec::new();
        while !z.is_zero() {
            let g = w.gcd(&z, fp, ops);
            if g.deg() > 0 {
                out.push((g.clone(), mult));
                w = w.div_rem(&g, fp, ops).0;
            }
            y = z.div_rem(&g, fp, ops).0;
            z = y.sub(&w.deriv(fp, ops), fp, ops);
            mult += 1;
        }
        if w.deg() > 0 {
            out.push((w, mult));
        }
        out
    }
}

/// Balanced divide-and-conquer product `prod_{i} polys[i]` in `F_p[x]`.
pub fn product_tree_root(polys: &[Poly], fp: &Fp, ops: &mut OpCounter) -> Poly {
    if polys.is_empty() {
        return Poly::one(fp.p);
    }
    if polys.len() == 1 {
        return polys[0].clone();
    }
    let mid = polys.len() / 2;
    let left = product_tree_root(&polys[..mid], fp, ops);
    let right = product_tree_root(&polys[mid..], fp, ops);
    left.mul(&right, fp, ops)
}

/// Build the factor-base vanishing polynomial `P_B(x) = prod_{x_i in B} (x - x_i)` once in cold setup.
pub fn build_factor_base_product(xs: &[u64], fp: &Fp, ops: &mut OpCounter) -> Poly {
    let leaves: Vec<Poly> = xs
        .iter()
        .map(|&x| Poly::from_vec(vec![fp.neg(x % fp.p, ops), 1], fp.p))
        .collect();
    product_tree_root(&leaves, fp, ops)
}

/// Bernstein binary subproduct / remainder tree `T_U` over a batch of `M` candidate polynomials `u_0..u_{M-1}`.
pub struct SubproductTree {
    /// Bottom-up levels: `levels[0]` are leaves `u_j`, `levels.last()[0]` is root product.
    levels: Vec<Vec<Poly>>,
}

impl SubproductTree {
    pub fn build(candidates: &[Poly], fp: &Fp, ops: &mut OpCounter) -> Self {
        assert!(!candidates.is_empty());
        let mut levels = Vec::new();
        levels.push(candidates.to_vec());
        while levels.last().unwrap().len() > 1 {
            let prev = levels.last().unwrap();
            let mut next = Vec::with_capacity(prev.len().div_ceil(2));
            let mut i = 0usize;
            while i < prev.len() {
                if i + 1 < prev.len() {
                    next.push(prev[i].mul(&prev[i + 1], fp, ops));
                } else {
                    next.push(prev[i].clone());
                }
                i += 2;
            }
            levels.push(next);
        }
        Self { levels }
    }

    /// Top-down remainder tree computing `[p_b(x) mod u_j(x)]_{j=0..M-1}` in a single tree sweep.
    pub fn remainders(&self, p_b: &Poly, fp: &Fp, ops: &mut OpCounter) -> Vec<Poly> {
        let top_idx = self.levels.len() - 1;
        let mut cur = vec![p_b.rem(&self.levels[top_idx][0], fp, ops)];
        for lvl in (0..top_idx).rev() {
            let nodes = &self.levels[lvl];
            let mut next = Vec::with_capacity(nodes.len());
            for (p_idx, rem_parent) in cur.iter().enumerate() {
                let left_i = 2 * p_idx;
                next.push(rem_parent.rem(&nodes[left_i], fp, ops));
                if left_i + 1 < nodes.len() {
                    next.push(rem_parent.rem(&nodes[left_i + 1], fp, ops));
                }
            }
            cur = next;
        }
        cur
    }
}

pub fn lagrange_interpolate(xs: &[u64], ys: &[u64], fp: &Fp, ops: &mut OpCounter) -> Poly {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    if n == 0 {
        return Poly::zero(fp.p);
    }
    let mut master = Poly::one(fp.p);
    for &x in xs {
        let lin = Poly::from_vec(vec![fp.neg(x % fp.p, ops), 1], fp.p);
        master = master.mul(&lin, fp, ops);
    }
    let mut denoms = Vec::with_capacity(n);
    let mut bases = Vec::with_capacity(n);
    for &xi in xs {
        let (qi, _) = master.div_rem_linear(xi % fp.p, fp, ops);
        let d = qi.eval(xi % fp.p, fp, ops);
        denoms.push(d);
        bases.push(qi);
    }
    let inv_denoms = fp.batch_inv(&denoms, ops);
    let mut total = Poly::zero(fp.p);
    for i in 0..n {
        if ys[i].is_multiple_of(fp.p) {
            continue;
        }
        let w = fp.mul(ys[i] % fp.p, inv_denoms[i], ops);
        total = total.add(&bases[i].scale(w, fp, ops), fp, ops);
    }
    total
}

pub fn charpoly_mod(h: &Poly, w: &Poly, fp: &Fp, ops: &mut OpCounter) -> Poly {
    let d = w.deg() as usize;
    let n_pts = d + 1;
    assert!((n_pts as u64) < fp.p, "charpoly_mod requires deg(w)+1 < p");
    let mut zs = Vec::with_capacity(n_pts);
    let mut vals = Vec::with_capacity(n_pts);
    for z in 0..(n_pts as u64) {
        let z_minus_h = Poly::constant(z, fp.p).sub(h, fp, ops);
        let r = Poly::resultant(w, &z_minus_h, fp, ops);
        zs.push(z);
        vals.push(r);
    }
    lagrange_interpolate(&zs, &vals, fp, ops)
}

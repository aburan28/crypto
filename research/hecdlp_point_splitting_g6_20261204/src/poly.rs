//! Polynomials over `F_p`, Pellet discriminant prefilter, CZ, Berlekamp `6x6` kernel, and Padé Half-GCD.

use crate::field::{fp_add, fp_inv, fp_mul, fp_neg, fp_sqr, fp_sqrt, fp_sub, OpCounter, Rng64};

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Poly {
    pub c: Vec<u64>,
    pub p: u64,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum QuadSplit {
    Smooth0Lp {
        roots: Vec<u64>,
    },
    Quad1Lp {
        roots: Vec<u64>,
        quad: [u64; 2], // [q0, q1] for x^2 + q1*x + q0
    },
    Quad2Lp {
        roots: Vec<u64>,
        quads: [[u64; 2]; 2],
    },
    Reject,
}

impl Poly {
    pub fn zero(p: u64) -> Self {
        Self { c: Vec::new(), p }
    }

    pub fn one(p: u64) -> Self {
        Self { c: vec![1 % p], p }
    }

    pub fn constant(a: u64, p: u64) -> Self {
        let v = a % p;
        if v == 0 {
            Self::zero(p)
        } else {
            Self { c: vec![v], p }
        }
    }

    pub fn x_var(p: u64) -> Self {
        Self {
            c: vec![0, 1 % p],
            p,
        }
    }

    pub fn from_vec(mut c: Vec<u64>, p: u64) -> Self {
        for x in &mut c {
            *x %= p;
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

    pub fn add(&self, rhs: &Self, ops: &mut OpCounter) -> Self {
        let n = self.c.len().max(rhs.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = fp_add(self.coeff(i), rhs.coeff(i), self.p, ops);
        }
        Self::from_vec(out, self.p)
    }

    pub fn sub(&self, rhs: &Self, ops: &mut OpCounter) -> Self {
        let n = self.c.len().max(rhs.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = fp_sub(self.coeff(i), rhs.coeff(i), self.p, ops);
        }
        Self::from_vec(out, self.p)
    }

    pub fn neg(&self, ops: &mut OpCounter) -> Self {
        let out: Vec<u64> = self.c.iter().map(|&v| fp_neg(v, self.p, ops)).collect();
        Self::from_vec(out, self.p)
    }

    pub fn scale(&self, s: u64, ops: &mut OpCounter) -> Self {
        let s = s % self.p;
        if s == 0 || self.is_zero() {
            return Self::zero(self.p);
        }
        if s == 1 {
            return self.clone();
        }
        let out: Vec<u64> = self.c.iter().map(|&v| fp_mul(v, s, self.p, ops)).collect();
        Self::from_vec(out, self.p)
    }

    pub fn eval(&self, x: u64, ops: &mut OpCounter) -> u64 {
        if self.c.is_empty() {
            return 0;
        }
        let mut acc = 0u64;
        for &co in self.c.iter().rev() {
            acc = fp_mul(acc, x, self.p, ops);
            acc = fp_add(acc, co, self.p, ops);
        }
        acc
    }

    pub fn deriv(&self, ops: &mut OpCounter) -> Self {
        if self.c.len() <= 1 {
            return Self::zero(self.p);
        }
        let mut out = Vec::with_capacity(self.c.len() - 1);
        for (i, &co) in self.c.iter().enumerate().skip(1) {
            out.push(fp_mul(i as u64 % self.p, co, self.p, ops));
        }
        Self::from_vec(out, self.p)
    }

    pub fn mul(&self, rhs: &Self, ops: &mut OpCounter) -> Self {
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
                let prod = fp_mul(a, b, self.p, ops);
                out[i + j] = fp_add(out[i + j], prod, self.p, ops);
            }
        }
        Self::from_vec(out, self.p)
    }

    /// Symmetric squaring (`fsqr` on diagonal, `fmul` on upper triangle).
    pub fn sqr(&self, ops: &mut OpCounter) -> Self {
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
            let diag = fp_sqr(ai, self.p, ops);
            out[2 * i] = fp_add(out[2 * i], diag, self.p, ops);
            for j in (i + 1)..n {
                let aj = self.c[j];
                if aj == 0 {
                    continue;
                }
                let cross = fp_mul(ai, aj, self.p, ops);
                let two_cross = fp_add(cross, cross, self.p, ops);
                out[i + j] = fp_add(out[i + j], two_cross, self.p, ops);
            }
        }
        Self::from_vec(out, self.p)
    }

    pub fn monic(&self, ops: &mut OpCounter) -> Self {
        if self.is_zero() || self.lead() == 1 {
            return self.clone();
        }
        let inv = fp_inv(self.lead(), self.p, ops);
        let mut out: Vec<u64> = self.c[..self.c.len() - 1]
            .iter()
            .map(|&v| fp_mul(v, inv, self.p, ops))
            .collect();
        out.push(1);
        Self::from_vec(out, self.p)
    }

    pub fn div_rem(&self, rhs: &Self, ops: &mut OpCounter) -> (Self, Self) {
        assert!(!rhs.is_zero(), "Poly::div_rem division by zero");
        if self.deg() < rhs.deg() {
            return (Self::zero(self.p), self.clone());
        }
        let d_rhs = rhs.deg() as usize;
        let d_self = self.deg() as usize;
        let inv_lead = if rhs.lead() == 1 {
            1
        } else {
            fp_inv(rhs.lead(), self.p, ops)
        };
        let mut rem = self.c.clone();
        let mut quot = vec![0u64; d_self - d_rhs + 1];
        for k in (0..=(d_self - d_rhs)).rev() {
            let top = rem[k + d_rhs];
            if top == 0 {
                continue;
            }
            let qk = if inv_lead == 1 {
                top
            } else {
                fp_mul(top, inv_lead, self.p, ops)
            };
            quot[k] = qk;
            rem[k + d_rhs] = 0;
            for j in 0..d_rhs {
                let bj = rhs.c[j];
                if bj != 0 {
                    let sub = fp_mul(qk, bj, self.p, ops);
                    rem[k + j] = fp_sub(rem[k + j], sub, self.p, ops);
                }
            }
        }
        (Self::from_vec(quot, self.p), Self::from_vec(rem, self.p))
    }

    pub fn rem(&self, rhs: &Self, ops: &mut OpCounter) -> Self {
        self.div_rem(rhs, ops).1
    }

    pub fn gcd(&self, rhs: &Self, ops: &mut OpCounter) -> Self {
        let mut a = self.clone();
        let mut b = rhs.clone();
        while !b.is_zero() {
            let r = a.rem(&b, ops);
            a = b;
            b = r;
        }
        a.monic(ops)
    }

    pub fn xgcd(&self, rhs: &Self, ops: &mut OpCounter) -> (Self, Self, Self) {
        let p = self.p;
        let mut r0 = self.clone();
        let mut r1 = rhs.clone();
        let mut s0 = Self::one(p);
        let mut s1 = Self::zero(p);
        let mut t0 = Self::zero(p);
        let mut t1 = Self::one(p);
        while !r1.is_zero() {
            let (q, rn) = r0.div_rem(&r1, ops);
            let sn = s0.sub(&q.mul(&s1, ops), ops);
            let tn = t0.sub(&q.mul(&t1, ops), ops);
            r0 = r1;
            r1 = rn;
            s0 = s1;
            s1 = sn;
            t0 = t1;
            t1 = tn;
        }
        if !r0.is_zero() && r0.lead() != 1 {
            let inv = fp_inv(r0.lead(), p, ops);
            r0 = r0.scale(inv, ops);
            s0 = s0.scale(inv, ops);
            t0 = t0.scale(inv, ops);
        }
        (r0, s0, t0)
    }

    pub fn compose(&self, inner: &Self, ops: &mut OpCounter) -> Self {
        if self.is_zero() {
            return Self::zero(self.p);
        }
        let mut acc = Self::zero(self.p);
        for &co in self.c.iter().rev() {
            acc = acc.mul(inner, ops);
            if co != 0 {
                acc = acc.add(&Self::constant(co, self.p), ops);
            }
        }
        acc
    }

    /// Multiply `self` (assumed `deg < deg(modulus)`) by `x` modulo monic `modulus`.
    pub fn mul_by_x_mod_monic(&self, modulus: &Self, ops: &mut OpCounter) -> Self {
        if self.is_zero() {
            return Self::zero(self.p);
        }
        let d = modulus.deg() as usize;
        let mut shifted = vec![0u64; self.c.len() + 1];
        shifted[1..].copy_from_slice(&self.c);
        if shifted.len() <= d {
            return Self::from_vec(shifted, self.p);
        }
        debug_assert_eq!(modulus.lead(), 1);
        let top = shifted[d];
        shifted.truncate(d);
        if top != 0 {
            for j in 0..d {
                let mj = modulus.c[j];
                if mj != 0 {
                    let sub = fp_mul(top, mj, self.p, ops);
                    shifted[j] = fp_sub(shifted[j], sub, self.p, ops);
                }
            }
        }
        Self::from_vec(shifted, self.p)
    }
}

/// Fast left-to-right computation of `x^exp mod modulus` (monic `modulus`).
pub fn poly_pow_x_mod(exp: u64, modulus: &Poly, ops: &mut OpCounter) -> Poly {
    let p = modulus.p;
    if modulus.deg() <= 0 {
        return Poly::zero(p);
    }
    if exp == 0 {
        return Poly::one(p);
    }
    let top_bit = 63 - exp.leading_zeros();
    let mut acc = Poly::x_var(p).rem(modulus, ops);
    for bit in (0..top_bit).rev() {
        acc = acc.sqr(ops).rem(modulus, ops);
        if (exp >> bit) & 1 == 1 {
            acc = acc.mul_by_x_mod_monic(modulus, ops);
        }
    }
    acc
}

/// Pellet (1878) / Stickelberger discriminant Legendre character `chi_p(disc(u))` in `{-1, 0, +1}`
/// via inversion-free pseudo-remainder Euclidean reduction on `(u, u')` for monic `u`.
pub fn pellet_disc_symbol(u: &Poly, legendre: &[i8], ops: &mut OpCounter) -> i8 {
    let d = u.deg();
    if d <= 1 {
        return 1;
    }
    let p = u.p;
    let um = u.monic(ops);
    let mut a = um.clone();
    let mut b = um.deriv(ops);
    let mut sign: i8 = if ((d * (d - 1)) / 2) & 1 == 1 {
        legendre[(p - 1) as usize]
    } else {
        1
    };

    while !b.is_zero() {
        let m = a.deg() as usize;
        let n = b.deg() as usize;
        if n == 0 {
            let bn = b.c[0];
            if m & 1 == 1 {
                sign *= legendre[bn as usize];
            }
            return sign;
        }
        if (m * n) & 1 == 1 {
            sign *= legendre[(p - 1) as usize];
        }
        // Inversion-free pseudo-remainder: b_n^{m - n + 1} * a mod b
        let bn = b.lead();
        let mut rem = a.c.clone();
        for k in (n..=m).rev() {
            // Scale existing coefficients of rem[0..=k] by bn, then eliminate rem[k]
            let top = rem[k];
            for slot in rem.iter_mut().take(k) {
                *slot = fp_mul(*slot, bn, p, ops);
            }
            rem[k] = 0;
            if top != 0 {
                for j in 0..n {
                    let bj = b.c[j];
                    if bj != 0 {
                        let sub = fp_mul(top, bj, p, ops);
                        rem[k - n + j] = fp_sub(rem[k - n + j], sub, p, ops);
                    }
                }
            }
        }
        let r_poly = Poly::from_vec(rem, p);
        if r_poly.is_zero() {
            return 0;
        }
        let k_deg = r_poly.deg() as usize;
        if (m + k_deg + m * n) & 1 == 1 {
            sign *= legendre[bn as usize];
        }
        a = b;
        b = r_poly;
    }
    0
}

/// Baseline point-splitting: Pellet prefilter + `x^p mod u == x` + randomized Cantor-Zassenhaus.
pub fn split_completely_pellet_cz(
    u: &Poly,
    legendre: &[i8],
    rng: &mut Rng64,
    ops: &mut OpCounter,
) -> Option<Vec<u64>> {
    let d = u.deg();
    if d <= 0 {
        return Some(Vec::new());
    }
    let p = u.p;
    let um = u.monic(ops);
    if d == 1 {
        return Some(vec![fp_neg(um.c[0], p, ops)]);
    }
    if pellet_disc_symbol(&um, legendre, ops) != 1 {
        return None;
    }
    if d == 2 {
        return split_quadratic_roots(&um, ops);
    }
    let xp = poly_pow_x_mod(p, &um, ops);
    if xp != Poly::x_var(p) {
        return None;
    }
    let mut roots = Vec::with_capacity(d as usize);
    cz_split_rec(&um, &mut roots, rng, ops);
    roots.sort_unstable();
    Some(roots)
}

fn split_quadratic_roots(um: &Poly, ops: &mut OpCounter) -> Option<Vec<u64>> {
    let p = um.p;
    let b = um.coeff(1);
    let c = um.coeff(0);
    let b2 = fp_sqr(b, p, ops);
    let four_c = fp_mul(4 % p, c, p, ops);
    let disc = fp_sub(b2, four_c, p, ops);
    if disc == 0 {
        return None;
    }
    let s = fp_sqrt(disc, p, ops)?;
    let inv2 = p.div_ceil(2);
    let mut r1 = fp_mul(fp_sub(s, b, p, ops), inv2, p, ops);
    let mut r2 = fp_mul(fp_neg(fp_add(b, s, p, ops), p, ops), inv2, p, ops);
    if r1 > r2 {
        core::mem::swap(&mut r1, &mut r2);
    }
    Some(vec![r1, r2])
}

fn cz_split_rec(u: &Poly, out: &mut Vec<u64>, rng: &mut Rng64, ops: &mut OpCounter) {
    let d = u.deg();
    let p = u.p;
    if d <= 0 {
        return;
    }
    if d == 1 {
        out.push(fp_neg(u.c[0], p, ops));
        return;
    }
    if d == 2 {
        if let Some(rts) = split_quadratic_roots(u, ops) {
            out.extend(rts);
        }
        return;
    }
    let exp = (p - 1) / 2;
    loop {
        let a = rng.range_u64(p);
        let mut base = Poly::from_vec(vec![a, 1], p);
        let mut acc = Poly::one(p);
        let mut e = exp;
        while e > 0 {
            if e & 1 == 1 {
                acc = acc.mul(&base, ops).rem(u, ops);
            }
            e >>= 1;
            if e > 0 {
                base = base.sqr(ops).rem(u, ops);
            }
        }
        let g = u.gcd(&acc.sub(&Poly::one(p), ops), ops);
        if g.deg() > 0 && g.deg() < d {
            let (q, _) = u.div_rem(&g, ops);
            cz_split_rec(&g, out, rng, ops);
            cz_split_rec(&q, out, rng, ops);
            return;
        }
    }
}

/// Build the `d x d` Frobenius matrix `F` where column `j` is `x^{j*p} mod u(x)`,
/// and return the nullspace basis of `(F - I_d)` as polynomials in `F_p[x]`.
pub fn berlekamp_kernel_basis(u: &Poly, h1_opt: Option<&Poly>, ops: &mut OpCounter) -> Vec<Poly> {
    let d = u.deg() as usize;
    let p = u.p;
    let h1_owned;
    let h1 = match h1_opt {
        Some(h) => h,
        None => {
            h1_owned = poly_pow_x_mod(p, u, ops);
            &h1_owned
        }
    };
    // Build B = F - I_d (rows = powers of x, cols = 0..d).
    // A polynomial g(x) = sum_j g_j x^j satisfies g(x)^p == g(x) mod u iff B * g == 0.
    let mut mat = vec![vec![0u64; d]; d];
    mat[0][0] = 1;
    let mut cur = Poly::one(p);
    for col in 1..d {
        cur = if col == 1 {
            h1.clone()
        } else {
            cur.mul(h1, ops).rem(u, ops)
        };
        for (row, slot) in mat.iter_mut().enumerate() {
            slot[col] = cur.coeff(row);
        }
    }
    for (i, row) in mat.iter_mut().enumerate() {
        row[i] = fp_sub(row[i], 1, p, ops);
    }
    let ns = nullspace_fp(mat, d, p, ops);
    ns.into_iter()
        .map(|v| Poly::from_vec(v, p).monic(ops))
        .collect()
}

/// Deterministic linear root extraction for a polynomial known to be a product of distinct `F_p` linear factors.
pub fn split_linear_deterministic(u: &Poly, ops: &mut OpCounter) -> Option<Vec<u64>> {
    let d = u.deg();
    if d <= 0 {
        return Some(Vec::new());
    }
    let p = u.p;
    let um = u.monic(ops);
    if d == 1 {
        return Some(vec![fp_neg(um.c[0], p, ops)]);
    }
    if d == 2 {
        return split_quadratic_roots(&um, ops);
    }
    let mut out = Vec::with_capacity(d as usize);
    det_split_rec(&um, 0, &mut out, ops)?;
    out.sort_unstable();
    Some(out)
}

fn det_split_rec(u: &Poly, mut shift: u64, out: &mut Vec<u64>, ops: &mut OpCounter) -> Option<()> {
    let d = u.deg();
    let p = u.p;
    if d <= 0 {
        return Some(());
    }
    if d == 1 {
        out.push(fp_neg(u.c[0], p, ops));
        return Some(());
    }
    if d == 2 {
        let rts = split_quadratic_roots(u, ops)?;
        out.extend(rts);
        return Some(());
    }
    let exp = (p - 1) / 2;
    while shift < p {
        let a = shift;
        shift += 1;
        let mut base = Poly::from_vec(vec![a, 1], p);
        let mut acc = Poly::one(p);
        let mut e = exp;
        while e > 0 {
            if e & 1 == 1 {
                acc = acc.mul(&base, ops).rem(u, ops);
            }
            e >>= 1;
            if e > 0 {
                base = base.sqr(ops).rem(u, ops);
            }
        }
        let g = u.gcd(&acc.sub(&Poly::one(p), ops), ops);
        if g.deg() > 0 && g.deg() < d {
            let (q, _) = u.div_rem(&g, ops);
            det_split_rec(&g, shift, out, ops)?;
            det_split_rec(&q, shift, out, ops)?;
            return Some(());
        }
    }
    None
}

/// Deterministic `6x6` Berlekamp `ker(F - I_6)` linear-factor splitter (`0LP` only, head-to-head vs CZ).
pub fn split_completely_berlekamp_det(u: &Poly, ops: &mut OpCounter) -> Option<Vec<u64>> {
    let d = u.deg();
    if d <= 0 {
        return Some(Vec::new());
    }
    let um = u.monic(ops);
    if d == 1 {
        return Some(vec![fp_neg(um.c[0], um.p, ops)]);
    }
    if d == 2 {
        return split_quadratic_roots(&um, ops);
    }
    let h1 = poly_pow_x_mod(um.p, &um, ops);
    if h1 != Poly::x_var(um.p) {
        return None;
    }
    let basis = berlekamp_kernel_basis(&um, Some(&h1), ops);
    if basis.len() != d as usize {
        return None;
    }
    let rts = split_linear_deterministic(&um, ops)?;
    if rts.len() != d as usize {
        return None;
    }
    for i in 1..rts.len() {
        if rts[i] == rts[i - 1] {
            return None;
        }
    }
    Some(rts)
}

/// Lead G6-L1: Deterministic Frobenius + Berlekamp kernel classification and splitting into
/// `(1^d)` (`0LP`), `(1^{d-2}, 2)` (`Quad-1LP`), and `(1^{d-4}, 2, 2)` (`Quad-2LP`).
pub fn berlekamp_quad_lp_split(u: &Poly, legendre: &[i8], ops: &mut OpCounter) -> QuadSplit {
    let d = u.deg();
    if d <= 0 {
        return QuadSplit::Smooth0Lp { roots: Vec::new() };
    }
    let p = u.p;
    let um = u.monic(ops);
    let d_usize = d as usize;
    // Require squarefree u so every prime divisor appears with multiplicity 1.
    if um.gcd(&um.deriv(ops), ops).deg() > 0 {
        return QuadSplit::Reject;
    }
    if d == 1 {
        return QuadSplit::Smooth0Lp {
            roots: vec![fp_neg(um.c[0], p, ops)],
        };
    }

    let h1 = poly_pow_x_mod(p, &um, ops);
    let u_lin = um.gcd(&h1.sub(&Poly::x_var(p), ops), ops);
    let d_lin = u_lin.deg() as usize;
    let d_rem = d_usize - d_lin;

    match d_rem {
        0 => {
            if let Some(roots) = split_linear_deterministic(&um, ops) {
                if roots.len() == d_usize {
                    return QuadSplit::Smooth0Lp { roots };
                }
            }
            QuadSplit::Reject
        }
        2 => {
            let (q2, rem) = um.div_rem(&u_lin, ops);
            if !rem.is_zero() || q2.deg() != 2 {
                return QuadSplit::Reject;
            }
            let q2m = q2.monic(ops);
            if !is_irreducible_monic_quad(&q2m, legendre, ops) {
                return QuadSplit::Reject;
            }
            let Some(roots) = split_linear_deterministic(&u_lin, ops) else {
                return QuadSplit::Reject;
            };
            QuadSplit::Quad1Lp {
                roots,
                quad: [q2m.coeff(0), q2m.coeff(1)],
            }
        }
        4 => {
            let (u_rem, rem) = um.div_rem(&u_lin, ops);
            if !rem.is_zero() || u_rem.deg() != 4 {
                return QuadSplit::Reject;
            }
            let u_rem = u_rem.monic(ops);
            // Berlekamp kernel on degree-4 remainder: dim == 2 iff u_rem = Q_{2,a} * Q_{2,b}.
            let basis = berlekamp_kernel_basis(&u_rem, None, ops);
            if basis.len() != 2 {
                return QuadSplit::Reject;
            }
            let Some(g) = basis.iter().find(|b| b.deg() >= 1) else {
                return QuadSplit::Reject;
            };
            // Minimal polynomial of monic g in F_p[x]/(u_rem) is T^2 - alpha*T - beta = 0,
            // since g^2 mod u_rem lies in span(1, g).
            let g2 = g.sqr(ops).rem(&u_rem, ops);
            let m = g.deg() as usize;
            let alpha = g2.coeff(m);
            let beta = fp_sub(g2.coeff(0), fp_mul(alpha, g.coeff(0), p, ops), p, ops);
            // Roots of T^2 - alpha*T - beta = 0: (alpha +- sqrt(alpha^2 + 4*beta)) / 2
            let disc = fp_add(fp_sqr(alpha, p, ops), fp_mul(4 % p, beta, p, ops), p, ops);
            if disc == 0 {
                return QuadSplit::Reject;
            }
            let Some(s) = fp_sqrt(disc, p, ops) else {
                return QuadSplit::Reject;
            };
            let inv2 = p.div_ceil(2);
            let c1 = fp_mul(fp_add(alpha, s, p, ops), inv2, p, ops);
            let qa = u_rem.gcd(&g.sub(&Poly::constant(c1, p), ops), ops);
            if qa.deg() != 2 {
                return QuadSplit::Reject;
            }
            let (qb, rem_q) = u_rem.div_rem(&qa, ops);
            if !rem_q.is_zero() || qb.deg() != 2 {
                return QuadSplit::Reject;
            }
            let qam = qa.monic(ops);
            let qbm = qb.monic(ops);
            if qam == qbm
                || !is_irreducible_monic_quad(&qam, legendre, ops)
                || !is_irreducible_monic_quad(&qbm, legendre, ops)
            {
                return QuadSplit::Reject;
            }
            let Some(roots) = split_linear_deterministic(&u_lin, ops) else {
                return QuadSplit::Reject;
            };
            let mut quads = [[qam.coeff(0), qam.coeff(1)], [qbm.coeff(0), qbm.coeff(1)]];
            quads.sort_unstable();
            QuadSplit::Quad2Lp { roots, quads }
        }
        _ => QuadSplit::Reject,
    }
}

#[inline]
pub fn is_irreducible_monic_quad(q2: &Poly, legendre: &[i8], ops: &mut OpCounter) -> bool {
    if q2.deg() != 2 || q2.lead() != 1 {
        return false;
    }
    let p = q2.p;
    let q1 = q2.coeff(1);
    let q0 = q2.coeff(0);
    let disc = fp_sub(fp_sqr(q1, p, ops), fp_mul(4 % p, q0, p, ops), p, ops);
    legendre[disc as usize] == -1
}

/// Lead G6-L2: Partial Euclidean (Half-GCD) Padé approximants `(A_k, B_k)` satisfying
/// `A_k(x) == B_k(x) * v(x) (mod u(x))` with `1 <= deg B_k <= 2` and `deg A_k <= 6 - deg B_k - 1`.
pub fn pade_approximants_g6(u: &Poly, v: &Poly, ops: &mut OpCounter) -> Vec<(Poly, Poly)> {
    let p = u.p;
    if u.deg() != 6 || v.is_zero() {
        return Vec::new();
    }
    let mut r0 = u.clone();
    let mut r1 = v.clone();
    let mut t0 = Poly::zero(p);
    let mut t1 = Poly::one(p);
    let mut out = Vec::with_capacity(2);
    while !r1.is_zero() {
        let (q, rn) = r0.div_rem(&r1, ops);
        let tn = t0.sub(&q.mul(&t1, ops), ops);
        r0 = r1;
        r1 = rn;
        t0 = t1;
        t1 = tn;
        let db = t1.deg();
        if (1..=2).contains(&db) && !t1.is_zero() {
            // Normalize so B is monic; note r1 == t1 * v (mod u).
            let inv_b = fp_inv(t1.lead(), p, ops);
            let b_norm = t1.scale(inv_b, ops);
            let a_norm = r1.scale(inv_b, ops);
            if a_norm.gcd(&b_norm, ops).deg() == 0 && u.gcd(&b_norm, ops).deg() == 0 {
                out.push((a_norm, b_norm));
            }
        }
        if db >= 2 {
            break;
        }
    }
    out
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
    // Precompute multiplication matrix of h mod w.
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
    let mut basis = Vec::new();
    for free_c in 0..cols {
        if piv_cols.contains(&free_c) {
            continue;
        }
        let mut v = vec![0u64; cols];
        v[free_c] = 1;
        for (ri, &pc) in piv_cols.iter().enumerate() {
            v[pc] = fp_neg(m[ri][free_c], p, ops);
        }
        basis.push(v);
    }
    basis
}

//! Univariate polynomials over F_{p^N} (Vec of coefficients, low to high, trimmed) and
//! Cantor-Zassenhaus root finding. Used to locate a root of the septic f in K = F_{p^56}.

use crate::field::{big_shr, Big, Ctx, El};
use crate::util::Rng;

pub type Poly<const N: usize> = Vec<El<N>>;

pub fn trim<const N: usize>(c: &Ctx<N>, a: &mut Poly<N>) {
    while let Some(x) = a.last() {
        if c.is_zero(x) {
            a.pop();
        } else {
            break;
        }
    }
}

pub fn sub<const N: usize>(c: &Ctx<N>, a: &Poly<N>, b: &Poly<N>) -> Poly<N> {
    let n = a.len().max(b.len());
    let mut r = Vec::with_capacity(n);
    for i in 0..n {
        let x = if i < a.len() { a[i] } else { c.zero() };
        let y = if i < b.len() { b[i] } else { c.zero() };
        r.push(c.sub(&x, &y));
    }
    trim(c, &mut r);
    r
}

pub fn mul<const N: usize>(c: &Ctx<N>, a: &Poly<N>, b: &Poly<N>) -> Poly<N> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut r = vec![c.zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        if c.is_zero(x) {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            let t = c.mul(x, y);
            r[i + j] = c.add(&r[i + j], &t);
        }
    }
    trim(c, &mut r);
    r
}

pub fn divmod<const N: usize>(c: &Ctx<N>, a: &Poly<N>, b: &Poly<N>) -> (Poly<N>, Poly<N>) {
    assert!(!b.is_empty(), "division by zero polynomial");
    let mut r = a.clone();
    trim(c, &mut r);
    if r.len() < b.len() {
        return (vec![], r);
    }
    let db = b.len() - 1;
    let li = c.inv(b.last().unwrap());
    let mut q = vec![c.zero(); r.len() - db];
    while r.len() >= b.len() {
        let dr = r.len() - 1;
        let coef = c.mul(&r[dr], &li);
        q[dr - db] = coef;
        for j in 0..=db {
            let t = c.mul(&coef, &b[j]);
            r[dr - db + j] = c.sub(&r[dr - db + j], &t);
        }
        trim(c, &mut r);
        if r.is_empty() {
            break;
        }
    }
    trim(c, &mut q);
    (q, r)
}

pub fn gcd<const N: usize>(c: &Ctx<N>, a: &Poly<N>, b: &Poly<N>) -> Poly<N> {
    let mut x = a.clone();
    let mut y = b.clone();
    trim(c, &mut x);
    trim(c, &mut y);
    while !y.is_empty() {
        let (_, r) = divmod(c, &x, &y);
        x = y;
        y = r;
    }
    if let Some(l) = x.last() {
        let li = c.inv(l);
        x = x.iter().map(|t| c.mul(t, &li)).collect();
    }
    x
}

fn mulmod<const N: usize>(c: &Ctx<N>, a: &Poly<N>, b: &Poly<N>, f: &Poly<N>) -> Poly<N> {
    let (_, r) = divmod(c, &mul(c, a, b), f);
    r
}

/// (X + a)^e mod f
pub fn pow_xpa<const N: usize>(c: &Ctx<N>, a: &El<N>, e: &Big, f: &Poly<N>) -> Poly<N> {
    let base: Poly<N> = {
        let mut v = vec![*a, c.one()];
        trim(c, &mut v);
        divmod(c, &v, f).1
    };
    let mut r: Poly<N> = vec![c.one()];
    let n = crate::field::big_bitlen(e);
    for i in (0..n).rev() {
        r = mulmod(c, &r, &r, f);
        if crate::field::big_bit(e, i) {
            r = mulmod(c, &r, &base, f);
        }
    }
    r
}

/// One root in K of a polynomial that splits into distinct linear factors over K.
pub fn find_root<const N: usize>(c: &Ctx<N>, f: &Poly<N>, rng: &mut Rng) -> El<N> {
    let mut f = f.clone();
    trim(c, &mut f);
    assert!(f.len() >= 2, "constant polynomial has no root");
    let half = big_shr(&c.qm1, 1);
    loop {
        if f.len() == 2 {
            let q = c.inv(&f[1]);
            return c.neg(&c.mul(&f[0], &q));
        }
        let a = c.random(rng);
        let h = pow_xpa(c, &a, &half, &f);
        let one: Poly<N> = vec![c.one()];
        let hm1 = sub(c, &h, &one);
        let g = gcd(c, &f, &hm1);
        if g.len() >= 2 && g.len() < f.len() {
            let (qf, r) = divmod(c, &f, &g);
            assert!(r.is_empty());
            f = if g.len() <= qf.len() { g } else { qf };
        }
    }
}

/// Evaluate a polynomial over F_p (low to high) at an element of K.
pub fn eval_fp_poly<const N: usize>(c: &Ctx<N>, coeffs: &[u64], x: &El<N>) -> El<N> {
    let mut acc = c.zero();
    for &cf in coeffs.iter().rev() {
        acc = c.mul(&acc, x);
        acc = c.add(&acc, &c.c(cf as i64));
    }
    acc
}

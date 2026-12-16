//! Minimal exact polynomial arithmetic over QQ for the cubic -> Weierstrass
//! conversion: univariate polynomials as coefficient vectors, and ternary
//! polynomials as maps from exponent triples (only what the composition
//! F o M^{-1} needs).

use num_bigint::BigInt;
use num_rational::BigRational as Rat;
use num_traits::{One, Zero};
use std::collections::HashMap;

fn rat(i: i64) -> Rat {
    Rat::from(BigInt::from(i))
}

pub type Poly = Vec<Rat>; // poly[i] = coefficient of x^i

pub fn poly_trim(mut a: Poly) -> Poly {
    while a.len() > 1 && a.last() == Some(&Rat::zero()) {
        a.pop();
    }
    a
}

pub fn poly_add(a: &Poly, b: &Poly) -> Poly {
    let n = a.len().max(b.len());
    (0..n)
        .map(|i| {
            let x = a.get(i).cloned().unwrap_or_else(Rat::zero);
            let y = b.get(i).cloned().unwrap_or_else(Rat::zero);
            x + y
        })
        .collect()
}

pub fn poly_sub(a: &Poly, b: &Poly) -> Poly {
    let n = a.len().max(b.len());
    (0..n)
        .map(|i| {
            let x = a.get(i).cloned().unwrap_or_else(Rat::zero);
            let y = b.get(i).cloned().unwrap_or_else(Rat::zero);
            x - y
        })
        .collect()
}

pub fn poly_mul(a: &Poly, b: &Poly) -> Poly {
    if a.is_empty() || b.is_empty() {
        return vec![Rat::zero()];
    }
    let mut out = vec![Rat::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] = out[i + j].clone() + x.clone() * y.clone();
        }
    }
    poly_trim(out)
}

pub fn poly_scale(a: &Poly, c: &Rat) -> Poly {
    a.iter().map(|x| x.clone() * c.clone()).collect()
}

#[allow(dead_code)]
pub fn poly_eval(a: &Poly, x: &Rat) -> Rat {
    let mut acc = Rat::zero();
    for c in a.iter().rev() {
        acc = acc * x.clone() + c.clone();
    }
    acc
}

/// f(alpha*x + beta), expanded; alpha != 0.
pub fn poly_compose_linear(a: &Poly, alpha: &Rat, beta: &Rat) -> Poly {
    assert!(!alpha.is_zero());
    // powers of alpha and beta
    let mut apows = vec![Rat::one(); a.len() + 1];
    let mut bpows = vec![Rat::one(); a.len() + 1];
    for i in 1..=a.len() {
        apows[i] = apows[i - 1].clone() * alpha.clone();
        bpows[i] = bpows[i - 1].clone() * beta.clone();
    }
    let mut acc: Poly = Vec::new();
    for (k, ck) in a.iter().enumerate() {
        if ck.is_zero() {
            continue;
        }
        // (alpha x + beta)^k = sum_j C(k,j) alpha^j beta^(k-j) x^j
        let mut binom = Rat::one();
        for j in 0..=k {
            let coeff =
                ck.clone() * binom.clone() * apows[j].clone() * bpows[k - j].clone();
            if acc.len() <= j {
                acc.resize(j + 1, Rat::zero());
            }
            acc[j] = acc[j].clone() + coeff;
            // C(k, j+1) = C(k, j) * (k-j)/(j+1)
            binom = binom * rat(k as i64 - j as i64) / rat(j as i64 + 1);
        }
    }
    poly_trim(acc)
}

// ----------------------------------------------------------------------------
// Ternary polynomials: exponent triples (i, j, k) of (X, Y, Z)
// ----------------------------------------------------------------------------

pub type Exp3 = (i64, i64, i64);
pub type Poly3 = HashMap<Exp3, Rat>;

#[allow(dead_code)]
pub fn p3_add(a: &Poly3, b: &Poly3) -> Poly3 {
    let mut out = a.clone();
    for (&e, v) in b.iter() {
        *out.entry(e).or_insert_with(Rat::zero) += v.clone();
    }
    out.retain(|_, v| !v.is_zero());
    out
}

pub fn p3_mul(a: &Poly3, b: &Poly3) -> Poly3 {
    let mut out: Poly3 = HashMap::new();
    for (&ea, va) in a.iter() {
        for (&eb, vb) in b.iter() {
            let e = (ea.0 + eb.0, ea.1 + eb.1, ea.2 + eb.2);
            *out.entry(e).or_insert_with(Rat::zero) += va.clone() * vb.clone();
        }
    }
    out.retain(|_, v| !v.is_zero());
    out
}

pub fn p3_pow(a: &Poly3, n: u32) -> Poly3 {
    let mut out: Poly3 = HashMap::new();
    out.insert((0, 0, 0), Rat::one());
    for _ in 0..n {
        out = p3_mul(&out, a);
    }
    out
}

/// The linear form  alpha*X + beta*Y + gamma*Z  as a ternary polynomial.
pub fn p3_linear(alpha: &Rat, beta: &Rat, gamma: &Rat) -> Poly3 {
    let mut out: Poly3 = HashMap::new();
    if !alpha.is_zero() {
        out.insert((1, 0, 0), alpha.clone());
    }
    if !beta.is_zero() {
        out.insert((0, 1, 0), beta.clone());
    }
    if !gamma.is_zero() {
        out.insert((0, 0, 1), gamma.clone());
    }
    out
}
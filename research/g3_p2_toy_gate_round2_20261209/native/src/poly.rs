//! Univariate polynomials over a [`Field`], little-endian coefficient vectors
//! (index = degree), trimmed to a canonical representative (the zero polynomial
//! is `[zero]`). Coefficient type is `F::El`. Port of the polynomial layer of
//! `research/g3_affine_isogeny_points_20261202/src/verify_p47.py`.

use crate::ff::Field;

/// Drop trailing zeros (keep at least one coefficient).
pub fn trim<F: Field>(f: &F, a: &mut Vec<F::El>) {
    while a.len() > 1 && f.is_zero(a.last().unwrap()) {
        a.pop();
    }
}

pub fn poly_mul<F: Field>(f: &F, a: &[F::El], b: &[F::El]) -> Vec<F::El> {
    if (a.len() == 1 && f.is_zero(&a[0])) || (b.len() == 1 && f.is_zero(&b[0])) {
        return vec![f.zero()];
    }
    let mut res = vec![f.zero(); a.len() + b.len() - 1];
    for (i, ai) in a.iter().enumerate() {
        if f.is_zero(ai) {
            continue;
        }
        for (j, bj) in b.iter().enumerate() {
            if f.is_zero(bj) {
                continue;
            }
            res[i + j] = f.add(&res[i + j], &f.mul(ai, bj));
        }
    }
    trim(f, &mut res);
    res
}

/// `a mod m`; `m` must have an invertible leading coefficient (monic in all
/// uses here).
pub fn poly_mod<F: Field>(f: &F, a: &[F::El], m: &[F::El]) -> Vec<F::El> {
    let mut a = a.to_vec();
    let dm = m.len() - 1;
    let inv = f.inv(m.last().unwrap());
    while a.len() - 1 >= dm && !(a.len() == 1 && f.is_zero(&a[0])) {
        if f.is_zero(a.last().unwrap()) {
            a.pop();
            continue;
        }
        let c = f.mul(a.last().unwrap(), &inv);
        let shift = a.len() - 1 - dm;
        for i in 0..=dm {
            a[shift + i] = f.sub(&a[shift + i], &f.mul(&c, &m[i]));
        }
        trim(f, &mut a);
    }
    trim(f, &mut a);
    a
}

/// Monic gcd (Euclidean).
pub fn poly_gcd<F: Field>(f: &F, a: &[F::El], b: &[F::El]) -> Vec<F::El> {
    let mut a = a.to_vec();
    let mut b = b.to_vec();
    trim(f, &mut a);
    trim(f, &mut b);
    while !(b.len() == 1 && f.is_zero(&b[0])) {
        let r = poly_mod(f, &a, &b);
        a = b;
        b = r;
    }
    let inv = f.inv(a.last().unwrap());
    a.iter().map(|c| f.mul(c, &inv)).collect()
}

/// `x^e mod m` by square-and-multiply.
pub fn poly_powmod_x<F: Field>(f: &F, e: u64, m: &[F::El]) -> Vec<F::El> {
    let mut result = vec![f.one()];
    let mut base = poly_mod(f, &[f.zero(), f.one()], m);
    let mut e = e;
    while e > 0 {
        if e & 1 == 1 {
            let t = poly_mul(f, &result, &base);
            result = poly_mod(f, &t, m);
        }
        let t = poly_mul(f, &base, &base);
        base = poly_mod(f, &t, m);
        e >>= 1;
    }
    result
}

/// Horner evaluation of `a` at `x`.
pub fn poly_eval<F: Field>(f: &F, a: &[F::El], x: &F::El) -> F::El {
    let mut acc = f.zero();
    for c in a.iter().rev() {
        acc = f.add(&f.mul(&acc, x), c);
    }
    acc
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ff::PrimeField;

    #[test]
    fn poly_mul_matches_brute_force_p17() {
        let f = PrimeField::new(17);
        let a = vec![3u64, 5, 0, 11]; // 3 + 5x + 11x^3
        let b = vec![7u64, 2];
        let prod = poly_mul(&f, &a, &b);
        // Brute force: evaluate both sides at every point.
        for x in f.elements() {
            let lhs = poly_eval(&f, &prod, &x);
            let rhs = f.mul(&poly_eval(&f, &a, &x), &poly_eval(&f, &b, &x));
            assert_eq!(lhs, rhs, "x = {x}");
        }
    }

    #[test]
    fn poly_mod_is_correct_division_p17() {
        let f = PrimeField::new(17);
        let m = vec![1u64, 0, 1]; // x^2 + 1 (monic; reducibility irrelevant)
        let a = vec![3u64, 5, 0, 11, 7, 2];
        let r = poly_mod(&f, &a, &m);
        assert!(r.len() <= 2, "remainder degree {r:?}");
        // a - r must be a multiple of m: divide (a - r) by m to zero.
        let mut d: Vec<u64> = a.clone();
        for i in 0..r.len() {
            d[i] = f.sub(&d[i], &r[i]);
        }
        trim(&f, &mut d);
        let mut rem = d.clone();
        while rem.len() > m.len() && !(rem.len() == 1 && f.is_zero(&rem[0])) {
            rem = poly_mod(&f, &rem, &m);
        }
        assert!(rem.len() == 1 && f.is_zero(&rem[0]), "remainder {rem:?}");
        // Cross-check at a point: a(x) = r(x) + m(x)*q(x) with q = (a-r)/m
        // recovered by evaluation is not direct; instead check a and r agree
        // modulo m by verifying (a - r) has m as a factor via gcd.
        let g = poly_gcd(&f, &d, &m);
        // d is a multiple of m, so gcd(d, m) = m (monic).
        assert_eq!(g, m, "gcd(d, m) = {g:?}");
    }

    #[test]
    fn powmod_x_matches_repeated_multiplication() {
        let f = PrimeField::new(13);
        let m = vec![f.neg(&f.from_u64(2)), f.from_u64(1), f.from_u64(1)]; // x^2 + x - 2
        let r = poly_powmod_x(&f, 20, &m);
        // Reference: multiply by x twenty times, reducing mod m each step.
        let x = vec![f.zero(), f.one()];
        let mut acc = vec![f.one()];
        for _ in 0..20 {
            let t = poly_mul(&f, &acc, &x);
            acc = poly_mod(&f, &t, &m);
        }
        assert_eq!(r, acc);
    }

    #[test]
    fn poly_gcd_divides_p17() {
        let f = PrimeField::new(17);
        let a = vec![1u64, 0, 1]; // x^2 + 1
        let b = vec![1u64, 1]; // x + 1
        let g = poly_gcd(&f, &a, &b);
        // gcd is monic of degree 0 or 1; check it divides both by testing that
        // a mod g and b mod g are zero, or g is the unit.
        if g.len() > 1 {
            assert!(poly_mod(&f, &a, &g).iter().all(|c| f.is_zero(c)));
            assert!(poly_mod(&f, &b, &g).iter().all(|c| f.is_zero(c)));
        }
    }
}

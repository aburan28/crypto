//! Point counts for the two curve models of the round-2 toy instance.
//!
//! - `count_hyperelliptic`: `#C(F_q)` for the odd model `y^2 = f(x)`, `f`
//!   monic of degree 7 (one point at infinity). Port of `count_C` in
//!   `research/g3_affine_isogeny_points_20261202/src/verify_p47.py`.
//! - `count_quartic_fibre`: `#X(F_q)` for a plane quartic `G(x,y,z) = 0` given
//!   by monomial coefficients `(i,j,l) -> c` (coefficient of `x^i y^j z^l`),
//!   by x-fibre root counting on the chart `z = 1` plus the line at infinity.
//!   Port of `count_X_affine_z1` + `count_X_infinity` + `count_X` in the same
//!   file.

use crate::ff::Field;
use crate::poly::{poly_eval, poly_gcd, poly_powmod_x, trim};

/// Real entry point: `#C(F_q)` for `y^2 = f(x)` over the field `fld`
/// (`f` little-endian coefficients, monic septic in the uses here).
pub fn count_hyperelliptic<F: Field>(fld: &F, f: &[F::El]) -> u64 {
    let mut total: u64 = 1; // the point at infinity (odd-degree model)
    let half = (fld.order() - 1) / 2;
    for x in fld.elements() {
        let fx = poly_eval(fld, f, &x);
        if fld.is_zero(&fx) {
            total += 1;
        } else {
            // Euler's criterion: fx^((q-1)/2) = 1 iff fx is a nonzero square.
            let v = fld.pow(&fx, half);
            if v == fld.one() {
                total += 2;
            }
        }
    }
    total
}

/// A plane quartic in monomial-coefficient form: `((i,j,l), c)` with
/// `i+j+l = 4`; `c` is reduced mod p by the field.
pub type QuarticTerms = Vec<((u64, u64, u64), u64)>;

/// `G(x, y, 1)` as a polynomial in `y` over `F_q` (chart `z = 1`).
fn quartic_y_poly<F: Field>(fld: &F, terms: &QuarticTerms, x: &F::El) -> Vec<F::El> {
    let mut coeffs: Vec<F::El> = vec![fld.zero(); 5];
    for &((i, j, _l), c) in terms {
        let term = fld.mul(&fld.pow(x, i), &fld.from_u64(c));
        coeffs[j as usize] = fld.add(&coeffs[j as usize], &term);
    }
    let mut out = coeffs;
    trim(fld, &mut out);
    out
}

/// Number of distinct roots in `F_q` of `g` (variable `y`):
/// `deg gcd(g, y^q - y)`.
fn count_roots_in_f<F: Field>(fld: &F, g: &[F::El]) -> u64 {
    if g.len() == 1 {
        // Constant in y: every y is a root iff the constant is 0.
        return if fld.is_zero(&g[0]) { fld.order() } else { 0 };
    }
    let yq = poly_powmod_x(fld, fld.order(), g);
    let mut ym = yq.clone();
    while ym.len() < 2 {
        ym.push(fld.zero());
    }
    ym[1] = fld.sub(&ym[1], &fld.one());
    trim(fld, &mut ym);
    let gg = poly_gcd(fld, g, &ym);
    (gg.len() - 1) as u64
}

/// `#X(F_q)` for the plane quartic `terms`.
pub fn count_quartic_fibre<F: Field>(fld: &F, terms: &QuarticTerms) -> u64 {
    // Affine chart z = 1: x-fibre root counting.
    let mut total: u64 = 0;
    for x in fld.elements() {
        let gpoly = quartic_y_poly(fld, terms, &x);
        total += count_roots_in_f(fld, &gpoly);
    }
    // Line at infinity z = 0: projective points [x:y:0] with G(x,y,0) = 0.
    // Chart y = 1: roots x of G(x,1,0); plus [1:0:0] iff the x^4 coefficient
    // of G(x,y,0) vanishes.
    let mut gx: Vec<F::El> = vec![fld.zero(); 5];
    for &((i, _j, l), c) in terms {
        if l == 0 {
            gx[i as usize] = fld.add(&gx[i as usize], &fld.from_u64(c));
        }
    }
    let mut gpoly = gx;
    trim(fld, &mut gpoly);
    total += count_roots_in_f(fld, &gpoly);
    let c400 = terms
        .iter()
        .find(|&&((i, j, l), _)| i == 4 && j == 0 && l == 0)
        .map(|&(_, c)| fld.from_u64(c))
        .unwrap_or_else(|| fld.zero());
    if fld.is_zero(&c400) {
        total += 1;
    }
    total
}

/// Brute-force reference for `#X(F_q)`: enumerate all nonzero triples
/// `(x,y,z) != 0` with `G = 0`; each projective point is hit exactly `q-1`
/// times (one per nonzero scalar), so divide. Used only in tests.
#[cfg(test)]
pub fn count_quartic_brute<F: Field>(fld: &F, terms: &QuarticTerms) -> u64 {
    let els = fld.elements();
    let q = fld.order();
    let mut hits: u64 = 0;
    for x in &els {
        for y in &els {
            for z in &els {
                if fld.is_zero(x) && fld.is_zero(y) && fld.is_zero(z) {
                    continue;
                }
                let mut v = fld.zero();
                for &((i, j, l), c) in terms {
                    let t = fld.mul(
                        &fld.mul(&fld.pow(x, i), &fld.pow(y, j)),
                        &fld.mul(&fld.pow(z, l), &fld.from_u64(c)),
                    );
                    v = fld.add(&v, &t);
                }
                if fld.is_zero(&v) {
                    hits += 1;
                }
            }
        }
    }
    hits / (q - 1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ff::{ExtField, PrimeField};

    /// Fermat quartic x^4 + y^4 + z^4 = 0 (smooth in every characteristic
    /// not dividing 4; here p = 7 and p = 5).
    fn fermat() -> QuarticTerms {
        vec![((4, 0, 0), 1), ((0, 4, 0), 1), ((0, 0, 4), 1)]
    }

    #[test]
    fn quartic_counts_match_brute_force_p7() {
        let pf = PrimeField::new(7);
        let a = count_quartic_fibre(&pf, &fermat());
        let b = count_quartic_brute(&pf, &fermat());
        assert_eq!(a, b, "fibre {a} vs brute {b}");
    }

    #[test]
    fn quartic_counts_match_brute_force_p5_k2() {
        let pf = PrimeField::new(5);
        let f25 = ExtField::new(&pf, 2);
        let a = count_quartic_fibre(&f25, &fermat());
        let b = count_quartic_brute(&f25, &fermat());
        assert_eq!(a, b, "fibre {a} vs brute {b}");
    }

    #[test]
    fn hyperelliptic_count_matches_brute_force_p17() {
        // y^2 = x^7 + x + 1 over F_17.
        let pf = PrimeField::new(17);
        let f: Vec<u64> = vec![1u64, 1, 0, 0, 0, 0, 0, 1]
            .into_iter()
            .map(|c| pf.from_u64(c))
            .collect();
        let fast = count_hyperelliptic(&pf, &f);
        // Brute force: enumerate (x, y) plus the point at infinity.
        let mut total: u64 = 1;
        for x in pf.elements() {
            let fx = poly_eval(&pf, &f, &x);
            for y in pf.elements() {
                if pf.mul(&y, &y) == fx {
                    total += 1;
                }
            }
        }
        assert_eq!(fast, total, "fast {fast} vs brute {total}");
    }

    #[test]
    fn fermat_quartic_p7_hasse_weil() {
        // Sanity: |#X(F_7) - 8| <= 6*sqrt(7) ~ 15.8 for genus 3.
        let pf = PrimeField::new(7);
        let n = count_quartic_fibre(&pf, &fermat());
        assert!((n as i64 - 8).abs() <= 16, "n = {n}");
    }
}

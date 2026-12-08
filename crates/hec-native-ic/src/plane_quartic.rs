//! Plane quartic curves `F(X, Y, Z) = 0` of genus 3 (non-hyperelliptic)
//! over `F_p`.
//!
//! This is a stub: the type captures the 10 homogeneous coefficients and
//! the genus-3 invariant, but the `Pic⁰` group law, place arithmetic and
//! Diem line relations live in the cryptanalysis repository's
//! `suite/src/highgenus/quartic.rs` (2558 lines, deeply integrated with
//! that repo's `Fq`, `Place`, `IndexCalculusCurve` and `JacobianGroup`
//! traits). Porting that engine here is a follow-up; this module gives
//! the type a name so callers can refer to it and so the gap is visible.
//!
//! ## Representation
//!
//! A smooth plane quartic is a homogeneous degree-4 polynomial in three
//! variables:
//!
//! ```text
//! F(X, Y, Z) = Σ_{i+j+k=4} c_{ijk} X^i Y^j Z^k
//! ```
//!
//! with 10 coefficients `c_{ijk}`. Smoothness is checked by the vanishing
//! of the three partial derivatives on `C` (a resultant computation in the
//! full port).
//!
//! ## Group law (deferred)
//!
//! `Pic⁰(C)(F_q)` for a non-hyperelliptic genus-3 curve is not a Mumford
//! representation; it is computed through Riemann–Roch spaces `H⁰(nH)` on
//! the canonical model, with `K` the canonical class (the line section)
//! and a rational base point `P₀`. The cryptanalysis engine stores a class
//! through `x + D_∞` of degree 3 and reduces by conics and cubics through
//! the support. See `quartic.rs` in cryptanalysis for the full algorithm.

use crate::fp::Fp;

/// A smooth plane quartic over `F_p`, stored as the 10 coefficients of
/// the homogeneous degree-4 polynomial `F(X, Y, Z)` in the order
/// `X⁴, X³Y, X²Y², XY³, Y⁴, X²Z, XYZ, Y²Z, XZ², YZ², Z⁴` — actually 11
/// monomials of degree 4 in 3 variables; we keep all 11 and require
/// `F ≠ 0`.
///
/// The monomial order matches `mons_of_degree(4)` in cryptanalysis's
/// `quartic.rs` so a future port can copy coefficients positionally.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PlaneQuartic {
    /// The 11 homogeneous coefficients `c_{ijk}` of `X^i Y^j Z^k`, `i+j+k=4`.
    /// Index by `mon_index(4, i, j)` where
    /// `mon_index(n, a, b) = (n - a)(n - a + 1)/2 + (n - a - b)`.
    pub coeffs: [u64; 11],
    pub fp: Fp,
}

impl PlaneQuartic {
    /// Construct from the 11 coefficients, reducing each mod `p`.
    pub fn new(fp: Fp, coeffs: [u64; 11]) -> Self {
        let p = fp.p;
        PlaneQuartic {
            coeffs: coeffs.map(|c| c % p),
            fp,
        }
    }

    /// The genus of a smooth plane quartic is `(4-1)(4-2)/2 = 3`.
    pub fn genus(&self) -> usize {
        3
    }

    /// Evaluate `F(X, Y, Z)` at an affine point `(x, y)` (with `Z = 1`).
    pub fn eval_affine(&self, x: u64, y: u64) -> u64 {
        let p = self.fp.p;
        let x = x % p;
        let y = y % p;
        let fp = &self.fp;
        let x2 = fp.mul(x, x);
        let x3 = fp.mul(x2, x);
        let x4 = fp.mul(x3, x);
        let y2 = fp.mul(y, y);
        let y3 = fp.mul(y2, y);
        let y4 = fp.mul(y3, y);
        let xy = fp.mul(x, y);
        let x2y = fp.mul(x2, y);
        let c = &self.coeffs;
        // c0 X^4 + c1 X^3 Y + c2 X^2 Y^2 + c3 X Y^3 + c4 Y^4
        // + c5 X^2 + c6 X Y + c7 Y^2 + c8 X + c9 Y + c10
        let mut acc = fp.mul(c[0], x4);
        acc = fp.add(acc, fp.mul(c[1], fp.mul(x3, y)));
        acc = fp.add(acc, fp.mul(c[2], x2y));
        acc = fp.add(acc, fp.mul(c[3], fp.mul(x, y3)));
        acc = fp.add(acc, fp.mul(c[4], y4));
        acc = fp.add(acc, fp.mul(c[5], x2));
        acc = fp.add(acc, fp.mul(c[6], xy));
        acc = fp.add(acc, fp.mul(c[7], y2));
        acc = fp.add(acc, fp.mul(c[8], x));
        acc = fp.add(acc, fp.mul(c[9], y));
        acc = fp.add(acc, c[10]);
        acc
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn genus_is_three() {
        let fp = Fp::new(101);
        // Fisher quartic over F_101: a known smooth plane quartic.
        // Use a placeholder here; the real Fisher curve is in cryptanalysis.
        let q = PlaneQuartic::new(fp, [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]);
        assert_eq!(q.genus(), 3);
    }

    #[test]
    fn eval_affine_at_origin() {
        let fp = Fp::new(101);
        // F = Z^4 (only c10 nonzero): F(X, Y, 1) = 1.
        let q = PlaneQuartic::new(fp, [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]);
        assert_eq!(q.eval_affine(0, 0), 1);
        assert_eq!(q.eval_affine(5, 7), 1);
    }

    #[test]
    fn eval_affine_x4_only() {
        let fp = Fp::new(101);
        // F = X^4: F(x, y) = x^4.
        let q = PlaneQuartic::new(fp, [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]);
        assert_eq!(q.eval_affine(0, 5), 0);
        assert_eq!(q.eval_affine(1, 5), 1);
        assert_eq!(q.eval_affine(2, 5), 16);
        assert_eq!(q.eval_affine(3, 5), 81);
    }
}

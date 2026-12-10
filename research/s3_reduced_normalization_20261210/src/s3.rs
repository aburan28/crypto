//! The reduced S₃ and the elimination form f_elim of PR #7622, over F₁₇.
//!
//! Objects (short Weierstrass y² = x³ + ax + b, e_i the elementary symmetric
//! polynomials of (x₁, x₂, x₃), u_i = x_i³ + a x_i + b):
//!
//! - reduced S₃ (the normalization identified in NOTES.md):
//!       f_red(x₁,x₂,x₃) = (a − e₂)² − 4·e₁·(e₃ + b)
//!   total degree 4, bidegree (2,2) in (x₁,x₂) with x₃ fixed. Vanishes iff
//!   SOME sign choice (±√u_i) is collinear, i.e. the x-triple is realizable
//!   as P₁+P₂+P₃ = O over F̄_p (degenerate loci excluded, NOTES.md §4).
//!
//! - the elimination form measured by `toy_macaulay_tower.py` (PR #7622):
//!       f_elim(x₁,x₂,x₃) = [(x₃+x₁+x₂)(x₂−x₁)² − (u₁+u₂)]² − 4·u₁·u₂
//!
//! - the exact identity (verified exhaustively in tests, all 17³ triples ×
//!   four curves):
//!       f_elim = (x₂ − x₁)² · f_red
//!   so f_elim's "extra components beyond the reduced S₃" are exactly the
//!   double diagonal x₁ = x₂; off the diagonal the two have the same zeros.

use crate::f17::{self as f, F};

/// Elementary symmetric polynomials (e₁, e₂, e₃) of (x₁, x₂, x₃).
#[inline]
pub fn e123(x1: F, x2: F, x3: F) -> (F, F, F) {
    (
        f::add(f::add(x1, x2), x3),
        f::add(
            f::add(f::mul(x1, x2), f::mul(x1, x3)),
            f::mul(x2, x3),
        ),
        f::mul(f::mul(x1, x2), x3),
    )
}

/// The reduced S₃: f_red = (a − e₂)² − 4·e₁·(e₃ + b).
pub fn f_red(x1: F, x2: F, x3: F, a: F, b: F) -> F {
    let (e1, e2, e3) = e123(x1, x2, x3);
    f::sub(
        f::sqr(f::sub(a, e2)),
        f::mul(f::mul(4, e1), f::add(e3, b)),
    )
}

/// u_i = x_i³ + a·x_i + b.
#[inline]
pub fn u(x: F, a: F, b: F) -> F {
    f::add(f::add(f::pow(x, 3), f::mul(a, x)), b)
}

/// The elimination form of PR #7622 (total degree 6 in x).
pub fn f_elim(x1: F, x2: F, x3: F, a: F, b: F) -> F {
    let (u1, u2) = (u(x1, a, b), u(x2, a, b));
    let e1 = f::add(f::add(x1, x2), x3);
    let lhs = f::sub(
        f::mul(e1, f::sqr(f::sub(x2, x1))),
        f::add(u1, u2),
    );
    f::sub(f::sqr(lhs), f::mul(f::mul(4, u1), u2))
}

/// The cofactor G of the exact identity f_elim = (x₂−x₁)²·G:
/// G = e₁²·s² − 2·e₁·(u₁+u₂) + Q², with s = x₂−x₁, Q = x₁²+x₁x₂+x₂²+a.
/// Tests verify G = f_red exactly (exhaustively).
pub fn g_factor(x1: F, x2: F, x3: F, a: F, b: F) -> F {
    let e1 = f::add(f::add(x1, x2), x3);
    let s2 = f::sqr(f::sub(x2, x1));
    let (u1, u2) = (u(x1, a, b), u(x2, a, b));
    let q = f::add(
        f::add(f::mul(x1, x1), f::mul(x1, x2)),
        f::add(f::mul(x2, x2), a),
    );
    f::add(
        f::add(
            f::mul(f::sqr(e1), s2),
            f::neg(f::mul(f::mul(2, e1), f::add(u1, u2))),
        ),
        f::sqr(q),
    )
}

/// f_red as a quadratic polynomial in x₃ with (x₁, x₂) fixed:
/// f_red(x₁,x₂,x₃) = c₂·x₃² + c₁·x₃ + c₀ with
///   c₂ = (x₁−x₂)²,
///   c₁ = −2(x₁+x₂)(a+x₁x₂) − 4b,
///   c₀ = (a−x₁x₂)² − 4(x₁+x₂)b.
/// For x₁ ≠ x₂ the leading coefficient is nonzero, so f_red(x₁,x₂,·) has
/// exactly two roots over F̄_p — the two realizable third x-coordinates
/// x(P₁+P₂) and x(P₁−P₂) (NOTES.md §4).
pub fn f_red_quadratic_in_x3(x1: F, x2: F, a: F, b: F) -> (F, F, F) {
    let s = f::add(x1, x2);
    let q = f::mul(x1, x2);
    let c2 = f::sqr(f::sub(x1, x2));
    let c1 = f::sub(
        f::neg(f::mul(f::mul(2, s), f::add(a, q))),
        f::mul(4, b),
    );
    let c0 = f::sub(f::sqr(f::sub(a, q)), f::mul(f::mul(4, s), b));
    (c2, c1, c0)
}

/// Evaluate the quadratic c₂t²+c₁t+c₀ at t.
#[inline]
pub fn quad_eval(c2: F, c1: F, c0: F, t: F) -> F {
    f::add(
        f::add(f::mul(c2, f::sqr(t)), f::mul(c1, t)),
        c0,
    )
}

/// The roots of c₂t²+c₁t+c₀ = 0 over F₁₇ (c₂ ≠ 0): [] if the discriminant
/// is a non-QR, [r] if it is 0, [min, max] otherwise.
pub fn quad_roots(c2: F, c1: F, c0: F) -> Vec<F> {
    let disc = f::sub(f::sqr(c1), f::mul(f::mul(4, c2), c0));
    match f::sqrt(disc) {
        None => vec![],
        Some(0) => vec![f::neg(f::mul(c1, f::inv(f::mul(2, c2))))],
        Some(d) => {
            let inv2c2 = f::inv(f::mul(2, c2));
            let r_plus = f::mul(f::add(f::neg(c1), d), inv2c2);
            let r_minus = f::mul(f::sub(f::neg(c1), d), inv2c2);
            vec![r_minus.min(r_plus), r_minus.max(r_plus)]
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// All 17³ triples, exhaustively — no probabilistic residue.
    fn all_triples() -> Vec<(F, F, F)> {
        let mut v = Vec::new();
        for x1 in 0..17u64 {
            for x2 in 0..17 {
                for x3 in 0..17 {
                    v.push((x1, x2, x3));
                }
            }
        }
        v
    }

    const CURVES: [(F, F); 4] = [(10, 16), (5, 14), (12, 5), (2, 0)];

    #[test]
    fn identity_f_elim_equals_diag_sq_times_f_red_exhaustive() {
        for (a, b) in CURVES {
            for (x1, x2, x3) in all_triples() {
                let fe = f_elim(x1, x2, x3, a, b);
                let rhs = f::mul(f::sqr(f::sub(x2, x1)), f_red(x1, x2, x3, a, b));
                assert_eq!(
                    fe, rhs,
                    "identity failed at ({x1},{x2},{x3}) a={a} b={b}"
                );
            }
        }
    }

    #[test]
    fn identity_g_factor_equals_f_red_exhaustive() {
        for (a, b) in CURVES {
            for (x1, x2, x3) in all_triples() {
                assert_eq!(
                    g_factor(x1, x2, x3, a, b),
                    f_red(x1, x2, x3, a, b),
                    "G = f_red failed at ({x1},{x2},{x3}) a={a} b={b}"
                );
            }
        }
    }

    #[test]
    fn quadratic_form_matches_direct_evaluation_exhaustive() {
        for (a, b) in CURVES {
            for x1 in 0..17u64 {
                for x2 in 0..17 {
                    let (c2, c1, c0) = f_red_quadratic_in_x3(x1, x2, a, b);
                    for x3 in 0..17 {
                        assert_eq!(
                            quad_eval(c2, c1, c0, x3),
                            f_red(x1, x2, x3, a, b),
                            "quadratic form mismatch at ({x1},{x2},{x3})"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn f_red_is_symmetric() {
        for (a, b) in CURVES {
            for (x1, x2, x3) in all_triples() {
                let base = f_red(x1, x2, x3, a, b);
                assert_eq!(f_red(x2, x1, x3, a, b), base);
                assert_eq!(f_red(x3, x2, x1, a, b), base);
            }
        }
    }

    #[test]
    fn quadratic_roots_agree_with_brute_force() {
        for (a, b) in CURVES {
            for x1 in 0..17u64 {
                for x2 in 0..17 {
                    if x1 == x2 {
                        continue;
                    }
                    let (c2, c1, c0) = f_red_quadratic_in_x3(x1, x2, a, b);
                    let roots = quad_roots(c2, c1, c0);
                    let brute: Vec<F> = (0..17)
                        .filter(|t| quad_eval(c2, c1, c0, *t) == 0)
                        .collect();
                    assert_eq!(roots, brute, "root mismatch for ({x1},{x2})");
                }
            }
        }
    }

    #[test]
    fn naive_candidate_e2_minus_a_is_not_identically_the_reduced_s3() {
        // The naive candidate e₂ − a (PR #7622) is not the reduced S₃: on the
        // valid triple built from the first two study points of (a,b)=(10,16),
        // f_red vanishes while e₂ − a does not. Exact counts over the sampled
        // populations are recorded in receipts/zero_test.json.
        use crate::curve::{Curve, Point};
        let c = Curve::new(10, 16);
        let pts = c.affine_points();
        let p1 = Point::Affine(pts[0].0, pts[0].1);
        let p2 = Point::Affine(pts[3].0, pts[3].1);
        let p3 = c.neg(c.add(p1, p2));
        if let (Point::Affine(x1, _), Point::Affine(x2, _), Point::Affine(x3, _)) =
            (p1, p2, p3)
        {
            assert_eq!(f_red(x1, x2, x3, c.a, c.b), 0, "valid triple");
            let (_, e2, _) = e123(x1, x2, x3);
            assert_ne!(
                f::sub(e2, c.a),
                0,
                "naive candidate e₂−a must fail on this valid triple"
            );
        } else {
            panic!("unexpected point at infinity in the sample");
        }
    }
}

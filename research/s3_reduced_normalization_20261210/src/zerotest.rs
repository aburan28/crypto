//! Zero test for the reduced S₃ normalization, over F₁₇.
//!
//! Convention (NOTES.md §4): `f_red(x₁,x₂,x₃) = 0` says SOME sign choice
//! (±√u_i) of the three x-coordinates is collinear, i.e. the x-triple is
//! realizable as P₁+P₂+P₃ = O over F̄_p. Valid triples are generated with
//! sign choices consistent by construction: sample affine P₁, P₂ from the
//! curve's F₁₇-points, set P₃ = −(P₁+P₂) with the crate's own group law, and
//! record the exact (x_i, y_i) of the collinear representative. Pairs with
//! P₁+P₂ = O (vertical line, P₃ = O) are skipped and counted.
//!
//! Invalid triples are certified WITHOUT circularity: for x₁ ≠ x₂,
//! `f_red(x₁,x₂,·)` is a quadratic in x₃ with leading coefficient
//! (x₁−x₂)² ≠ 0 ([`crate::s3::f_red_quadratic_in_x3`]); its root set is
//! computed from the coefficients (quadratic formula over F₁₇), and x₃ is
//! chosen off that set, so f_red ≠ 0 follows from the algebra, not from
//! evaluating f_red. When u(x₁), u(x₂) are QRs, the root set is
//! cross-checked against the group-law realizable set {x(P₁+P₂), x(P₁−P₂)}
//! (converse direction of the normalization).

use crate::curve::{Curve, Point};
use crate::f17::{self as f, F};
use crate::s3::{e123, f_red, f_red_quadratic_in_x3, quad_roots};

/// Deterministic splitmix64 RNG (no external crates; seed recorded in the
/// receipt manifest).
pub struct Rng {
    state: u64,
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }

    /// Uniform index in 0..n.
    pub fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % n as u64) as usize
    }
}

#[derive(Clone, Debug)]
pub struct ValidTriple {
    pub p1: (F, F),
    pub p2: (F, F),
    pub p3: (F, F),
    pub f_red_value: F,
    pub naive_e2_minus_a: F,
    /// The line y = mx + c of the triple (chord if x1 != x2, tangent if x1 == x2).
    pub line_m: F,
    pub line_c: F,
    /// true when e₂ − a = −2mc held (Vieta identity for a collinear triple).
    pub naive_eq_neg_2mc: bool,
    /// When naive_e2_minus_a == 0: which degenerate line type it was
    /// ("horizontal" m=0, "through_origin" c=0, "both", or "other").
    pub naive_zero_line_type: Option<String>,
}

/// The line y = mx + c through the triple's points: the chord when x1 != x2,
/// the tangent when x1 == x2 (a doubling, y1 != 0). For a valid triple
/// P3 = -(P1+P2) all three points lie on this line.
pub fn line_of_triple(c: &Curve, x1: F, y1: F, x2: F, y2: F) -> (F, F) {
    let m = if x1 != x2 {
        f::mul(f::sub(y2, y1), f::inv(f::sub(x2, x1)))
    } else {
        // tangent at P1 (y1 != 0: a vertical pair with y1 + y2 = 0 was
        // skipped as P1 + P2 = O, and y1 = 0 doubles to O with no line)
        f::mul(
            f::add(f::mul(3, f::sqr(x1)), c.a),
            f::inv(f::mul(2, y1)),
        )
    };
    let cc = f::sub(y1, f::mul(m, x1));
    (m, cc)
}

fn line_type(m: F, c: F) -> &'static str {
    match (m == 0, c == 0) {
        (true, true) => "both",
        (true, false) => "horizontal",
        (false, true) => "through_origin",
        (false, false) => "other",
    }
}

#[derive(Clone, Debug)]
pub struct InvalidTriple {
    pub x1: F,
    pub x2: F,
    pub x3: F,
    pub f_red_value: F,
    pub roots: Vec<F>,
    /// Group-law realizable x₃ values for this (x₁,x₂), when lifts exist.
    pub realizable: Option<Vec<F>>,
    /// true when `realizable` is Some and root ⊆ realizable holds.
    pub cross_check_subset: bool,
    /// true when both root and realizable sets have 2 elements and are equal.
    pub cross_check_equal: bool,
}

/// Sample ≥ `n` valid triples (P₃ = −(P₁+P₂)) and assert f_red = 0 on each.
pub fn sample_valid(c: &Curve, rng: &mut Rng, n: usize) -> ZeroTestValid {
    let pts = c.affine_points();
    assert!(!pts.is_empty());
    let mut out = Vec::with_capacity(n);
    let mut skipped = 0usize;
    let mut guard = 0usize;
    while out.len() < n {
        guard += 1;
        assert!(guard < 1000 * n, "valid-triple sampling stuck");
        let (x1, y1) = pts[rng.below(pts.len())];
        let (x2, y2) = pts[rng.below(pts.len())];
        let p1 = Point::Affine(x1, y1);
        let p2 = Point::Affine(x2, y2);
        let sum = c.add(p1, p2);
        if sum == Point::O {
            skipped += 1; // vertical line: P₃ = O, not an affine triple
            continue;
        }
        let p3 = c.neg(sum);
        let (x3, y3) = match p3 {
            Point::Affine(x, y) => (x, y),
            Point::O => {
                skipped += 1;
                continue;
            }
        };
        let v = f_red(x1, x2, x3, c.a, c.b);
        assert_eq!(v, 0, "valid triple ({x1},{y1}) ({x2},{y2}) ({x3},{y3}) gives f_red = {v}");
        let (_, e2, _) = e123(x1, x2, x3);
        let naive = f::sub(e2, c.a);
        // Vieta identity for a collinear triple on y = mx + c:
        // e₂ = a − 2mc, hence e₂ − a = −2mc. The naive candidate e₂ − a
        // therefore vanishes exactly on lines with m = 0 or c = 0.
        let (lm, lc) = line_of_triple(c, x1, y1, x2, y2);
        let neg2mc = f::neg(f::mul(f::mul(2, lm), lc));
        assert_eq!(
            naive, neg2mc,
            "Vieta identity e₂−a = −2mc failed at ({x1},{x2},{x3})"
        );
        let naive_zero_line_type = if naive == 0 {
            Some(line_type(lm, lc).to_string())
        } else {
            None
        };
        out.push(ValidTriple {
            p1: (x1, y1),
            p2: (x2, y2),
            p3: (x3, y3),
            f_red_value: v,
            naive_e2_minus_a: naive,
            line_m: lm,
            line_c: lc,
            naive_eq_neg_2mc: true,
            naive_zero_line_type,
        });
    }
    ZeroTestValid { valid: out, skipped_sum_is_o: skipped }
}

pub struct ZeroTestValid {
    pub valid: Vec<ValidTriple>,
    pub skipped_sum_is_o: usize,
}

/// Sample ≥ `n` invalid triples certified by the quadratic-root argument and
/// assert f_red ≠ 0 on each.
pub fn sample_invalid(c: &Curve, rng: &mut Rng, n: usize) -> ZeroTestInvalid {
    let mut out = Vec::with_capacity(n);
    let mut skipped_x1eq = 0usize;
    let mut skipped_onroots = 0usize;
    let mut guard = 0usize;
    while out.len() < n {
        guard += 1;
        assert!(guard < 2000 * n, "invalid-triple sampling stuck");
        let x1 = rng.next_u64() % f::P;
        let x2 = rng.next_u64() % f::P;
        if x1 == x2 {
            skipped_x1eq += 1; // leading coefficient (x₁−x₂)² vanishes
            continue;
        }
        let (c2, c1, c0) = f_red_quadratic_in_x3(x1, x2, c.a, c.b);
        assert_ne!(c2, 0);
        let roots = quad_roots(c2, c1, c0);
        let x3 = rng.next_u64() % f::P;
        if roots.contains(&x3) {
            skipped_onroots += 1;
            continue;
        }
        let v = f_red(x1, x2, x3, c.a, c.b);
        assert_ne!(v, 0, "invalid triple ({x1},{x2},{x3}) gives f_red = 0");
        // Converse cross-check with the group law when lifts exist. With
        // x1 != x2 the sums P1+P2 and P1-P2 are affine, so their x-coordinates
        // are honest field elements; they are exactly the two roots of
        // f_red(x1,x2,·) when the roots lie in F17.
        let mut realizable = None;
        let (subset_ok, equal_ok) = if f::is_qr(c.u(x1)) && f::is_qr(c.u(x2)) {
            let p1 = Point::Affine(x1, sqrt_of(c.u(x1)));
            let p2 = Point::Affine(x2, sqrt_of(c.u(x2)));
            let p2flip = Point::Affine(x2, f::neg(sqrt_of(c.u(x2))));
            let mut rs = vec![x_of(c.add(p1, p2)), x_of(c.add(p1, p2flip))];
            rs.sort();
            rs.dedup();
            realizable = Some(rs.clone());
            // valid direction: every realizable value is a root
            let subset = rs.iter().all(|r| roots.contains(r));
            // equality when both sets have two elements
            let equal = rs.len() == 2 && roots.len() == 2 && rs == roots;
            (subset, equal)
        } else {
            (true, false) // vacuous subset check; equality not applicable
        };
        if realizable.is_some() {
            assert!(subset_ok, "realizable set not a subset of roots at ({x1},{x2})");
            if equal_ok {
                assert_eq!(realizable, Some(roots.clone()), "root/realizable mismatch");
            }
        }
        out.push(InvalidTriple {
            x1,
            x2,
            x3,
            f_red_value: v,
            roots,
            realizable,
            cross_check_subset: subset_ok,
            cross_check_equal: equal_ok,
        });
    }
    ZeroTestInvalid {
        invalid: out,
        skipped_x1_eq_x2: skipped_x1eq,
        skipped_x3_on_roots: skipped_onroots,
    }
}

pub struct ZeroTestInvalid {
    pub invalid: Vec<InvalidTriple>,
    pub skipped_x1_eq_x2: usize,
    pub skipped_x3_on_roots: usize,
}

fn sqrt_of(u: F) -> F {
    crate::f17::sqrt(u).expect("QR has a square root")
}

/// x-coordinate of an affine point. Callers guarantee x₁ ≠ x₂, so both group
/// sums used here are affine (no vertical line, no 2-torsion lift).
fn x_of(p: Point) -> F {
    match p {
        Point::Affine(x, _) => x,
        Point::O => panic!("unexpected point at infinity in the cross-check"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn valid_zero_test_on_all_three_instances() {
        for (a, b) in [(10u64, 16u64), (5, 14), (12, 5)] {
            let c = Curve::new(a, b);
            let mut rng = Rng::new(0xC0FFEE ^ (a << 8) ^ b);
            let out = sample_valid(&c, &mut rng, 220);
            assert_eq!(out.valid.len(), 220);
            assert!(out.valid.iter().all(|t| t.f_red_value == 0));
        }
    }

    #[test]
    fn invalid_zero_test_on_all_three_instances() {
        for (a, b) in [(10u64, 16u64), (5, 14), (12, 5)] {
            let c = Curve::new(a, b);
            let mut rng = Rng::new(0xDEADBEEF ^ (a << 8) ^ b);
            let out = sample_invalid(&c, &mut rng, 220);
            assert_eq!(out.invalid.len(), 220);
            assert!(out.invalid.iter().all(|t| t.f_red_value != 0));
            assert!(out.invalid.iter().all(|t| !t.roots.contains(&t.x3)));
        }
    }

    #[test]
    fn naive_candidate_counts_are_recorded_not_asserted_zero() {
        // The naive candidate e₂−a fails on the sampled valid triples; the
        // exact counts live in the receipt. Pin only that it is not the
        // normalization: it is nonzero on at least one valid triple per curve.
        for (a, b) in [(10u64, 16u64), (5, 14), (12, 5)] {
            let c = Curve::new(a, b);
            let mut rng = Rng::new(7);
            let out = sample_valid(&c, &mut rng, 60);
            let nonzero_naive = out.valid.iter().filter(|t| t.naive_e2_minus_a != 0).count();
            assert!(nonzero_naive >= 1, "naive candidate unexpectedly always zero");
        }
    }

    #[test]
    fn exhaustive_zero_test_over_all_point_pairs() {
        // Stronger than the sampled test: EVERY ordered pair (P1, P2) with
        // P1+P2 != O gives a valid triple with f_red = 0 and the Vieta
        // identity e₂ − a = −2mc for the triple's line.
        for (a, b) in [(10u64, 16u64), (5, 14), (12, 5)] {
            let c = Curve::new(a, b);
            let pts = c.affine_points();
            for &(x1, y1) in &pts {
                for &(x2, y2) in &pts {
                    let p1 = Point::Affine(x1, y1);
                    let p2 = Point::Affine(x2, y2);
                    let sum = c.add(p1, p2);
                    if sum == Point::O {
                        continue;
                    }
                    let (x3, y3) = match c.neg(sum) {
                        Point::Affine(x, y) => (x, y),
                        Point::O => unreachable!(),
                    };
                    assert_eq!(f_red(x1, x2, x3, c.a, c.b), 0, "({x1},{x2},{x3})");
                    let (_, e2, _) = e123(x1, x2, x3);
                    let (lm, lc) = line_of_triple(&c, x1, y1, x2, y2);
                    assert_eq!(
                        f::sub(e2, c.a),
                        f::neg(f::mul(f::mul(2, lm), lc)),
                        "Vieta identity at ({x1},{x2},{x3})"
                    );
                    // The third point lies on the same line (collinearity).
                    assert_eq!(y3, f::add(f::mul(lm, x3), lc));
                }
            }
        }
    }

    #[test]
    fn rng_is_deterministic() {
        let mut r1 = Rng::new(42);
        let mut r2 = Rng::new(42);
        for _ in 0..100 {
            assert_eq!(r1.next_u64(), r2.next_u64());
        }
    }
}

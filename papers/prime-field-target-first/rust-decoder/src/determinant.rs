//! Fixed-anchor determinant guards built from the additive tag cocycle.

use crate::curve::{field_mul, field_sub, Curve, Point};
use crate::guard::HintGuard;
use crate::tag::TagEvaluator;
use crate::{Interval, WorkStats};

/// Tests whether the anchored `(tag, x)` determinant lies in a centered band.
///
/// The reported scalar interval is fixed at construction time.  In particular,
/// evaluation receives only a point and never its discrete logarithm.
pub struct DeterminantGuard {
    curve: Curve,
    multiplier: u64,
    multiplier_in_field: u64,
    anchor: Point,
    multiplied_anchor: Point,
    anchor_tag: u64,
    multiplied_anchor_tag: u64,
    band_width: u64,
    interval: Interval,
    tags: TagEvaluator,
}

impl DeterminantGuard {
    pub fn new(
        curve: Curve,
        multiplier: u64,
        anchor_scalar: u64,
        band_width: u64,
        interval_length: u64,
        work: &mut WorkStats,
    ) -> Result<Self, String> {
        let order = curve.order();
        let prime = curve.field_modulus();
        let multiplier = multiplier % order;
        let anchor_scalar = anchor_scalar % order;
        if multiplier == 0 {
            return Err("determinant multiplier must be nonzero modulo the subgroup order".into());
        }
        if anchor_scalar == 0 {
            return Err("determinant anchor must be nonzero modulo the subgroup order".into());
        }
        if band_width == 0 || band_width > prime {
            return Err("determinant band width must be between one and the field modulus".into());
        }
        if interval_length == 0 || interval_length > order {
            return Err(
                "determinant interval length must be between one and the subgroup order".into(),
            );
        }

        work.guard_scalar_multiplications += 2;
        let anchor = curve.mul(anchor_scalar, curve.generator());
        let multiplied_anchor = curve.mul(multiplier, anchor);
        if !matches!(anchor, Point::Affine { .. })
            || !matches!(multiplied_anchor, Point::Affine { .. })
        {
            return Err("determinant anchor probes must be finite".into());
        }

        let tags = TagEvaluator::new(curve, work)?;
        let anchor_tag = tags.evaluate(anchor, work)?;
        let multiplied_anchor_tag = tags.evaluate(multiplied_anchor, work)?;
        let interval = Interval {
            start: ((anchor_scalar as u128 + order as u128 - (interval_length / 2) as u128)
                % order as u128) as u64,
            length: interval_length,
        };

        Ok(Self {
            curve,
            multiplier,
            multiplier_in_field: multiplier % prime,
            anchor,
            multiplied_anchor,
            anchor_tag,
            multiplied_anchor_tag,
            band_width,
            interval,
            tags,
        })
    }
}

impl HintGuard for DeterminantGuard {
    fn hint(&mut self, curve: &Curve, point: Point, work: &mut WorkStats) -> Option<Interval> {
        if *curve != self.curve {
            work.guard_tag_errors += 1;
            return None;
        }
        let prime = curve.field_modulus();
        let Point::Affine { x, .. } = point else {
            work.guard_pole_rejections += 1;
            return None;
        };
        let Point::Affine { x: anchor_x, .. } = self.anchor else {
            unreachable!("constructor requires a finite anchor");
        };

        work.guard_scalar_multiplications += 1;
        let multiplied_point = curve.mul(self.multiplier, point);
        let Point::Affine {
            x: multiplied_x, ..
        } = multiplied_point
        else {
            work.guard_pole_rejections += 1;
            return None;
        };
        let Point::Affine {
            x: multiplied_anchor_x,
            ..
        } = self.multiplied_anchor
        else {
            unreachable!("constructor requires a finite multiplied anchor");
        };

        let x_difference = field_sub(x, anchor_x, prime);
        let multiplied_x_difference = field_sub(multiplied_x, multiplied_anchor_x, prime);
        let coefficient = field_sub(
            field_mul(self.multiplier_in_field, x_difference, prime),
            multiplied_x_difference,
            prime,
        );
        if coefficient == 0 {
            work.guard_degenerate_rejections += 1;
            return None;
        }

        let tag = match self.tags.evaluate(point, work) {
            Ok(tag) => tag,
            Err(_) => {
                work.guard_tag_errors += 1;
                return None;
            }
        };
        let multiplied_tag = match self.tags.evaluate(multiplied_point, work) {
            Ok(tag) => tag,
            Err(_) => {
                work.guard_tag_errors += 1;
                return None;
            }
        };
        let determinant = field_sub(
            field_mul(
                field_sub(multiplied_tag, self.multiplied_anchor_tag, prime),
                x_difference,
                prime,
            ),
            field_mul(
                field_sub(tag, self.anchor_tag, prime),
                multiplied_x_difference,
                prime,
            ),
            prime,
        );
        let centered =
            ((determinant as u128 + (self.band_width / 2) as u128) % prime as u128) as u64;
        (centered < self.band_width).then_some(self.interval)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> Curve {
        Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 }).unwrap()
    }

    fn inverse(value: u64, prime: u64) -> u64 {
        let mut result = 1_u64;
        for _ in 0..prime - 2 {
            result = field_mul(result, value, prime);
        }
        result
    }

    #[test]
    fn doubled_tag_obeys_the_tangent_cocycle() {
        let curve = fixture();
        let prime = curve.field_modulus();
        let mut work = WorkStats::default();
        let tags = TagEvaluator::new(curve, &mut work).unwrap();
        for scalar in 1..curve.order() {
            let point = curve.mul(scalar, curve.generator());
            let doubled = curve.mul(2, point);
            let Point::Affine { x, y } = point else {
                panic!("nonzero odd-order control points are finite");
            };
            assert_ne!(doubled, Point::Infinity);
            let tag = tags.evaluate(point, &mut work).unwrap();
            let doubled_tag = tags.evaluate(doubled, &mut work).unwrap();
            let tangent = field_mul(
                (3 * field_mul(x, x, prime) + 6) % prime,
                inverse(2 * y % prime, prime),
                prime,
            );
            assert_eq!(doubled_tag, field_sub(2 * tag % prime, tangent, prime));
        }
    }

    #[test]
    fn guard_rejects_its_degenerate_anchor_from_point_input_only() {
        let curve = fixture();
        let mut setup_work = WorkStats::default();
        let mut guard = DeterminantGuard::new(curve, 2, 17, 11, 9, &mut setup_work).unwrap();
        assert_eq!(setup_work.guard_scalar_multiplications, 2);
        assert_eq!(setup_work.tag_evaluations, 2);
        let anchor = curve.mul(17, curve.generator());
        let mut work = WorkStats::default();
        assert_eq!(guard.hint(&curve, anchor, &mut work), None);
        assert_eq!(work.guard_scalar_multiplications, 1);
        assert_eq!(work.guard_degenerate_rejections, 1);
    }

    #[test]
    fn validates_public_parameters() {
        let curve = fixture();
        for parameters in [
            (0, 1, 1, 1),
            (83, 1, 1, 1),
            (1, 0, 1, 1),
            (1, 83, 1, 1),
            (1, 1, 0, 1),
            (1, 1, 102, 1),
            (1, 1, 1, 0),
            (1, 1, 1, 84),
        ] {
            let (multiplier, anchor, band, length) = parameters;
            let mut work = WorkStats::default();
            assert!(
                DeterminantGuard::new(curve, multiplier, anchor, band, length, &mut work).is_err()
            );
        }
    }

    #[test]
    fn field_helper_counts_include_setup_and_all_rejection_branches() {
        use crate::curve::field_multiplication_count;
        let curve = fixture();
        let point = curve.mul(37, curve.generator());
        let mut setup = WorkStats::default();
        let started = field_multiplication_count();
        let mut guard = DeterminantGuard::new(curve, 2, 1, 22, 40, &mut setup).unwrap();
        assert_eq!(field_multiplication_count() - started, 309);

        let mut work = WorkStats::default();
        let started = field_multiplication_count();
        guard.hint(&curve, point, &mut work);
        assert_eq!(field_multiplication_count() - started, 285);
        let started = field_multiplication_count();
        assert_eq!(guard.hint(&curve, curve.generator(), &mut work), None);
        assert_eq!(field_multiplication_count() - started, 33);
        let started = field_multiplication_count();
        assert_eq!(guard.hint(&curve, Point::Infinity, &mut work), None);
        assert_eq!(field_multiplication_count() - started, 0);
    }

    #[test]
    fn identity_multiplier_is_rejected_as_degenerate_on_every_point() {
        let curve = fixture();
        let mut setup = WorkStats::default();
        let mut guard = DeterminantGuard::new(curve, 1, 1, 22, 40, &mut setup).unwrap();
        let mut work = WorkStats::default();
        for scalar in 0..curve.order() {
            assert_eq!(
                guard.hint(&curve, curve.mul(scalar, curve.generator()), &mut work),
                None
            );
        }
        assert_eq!(work.guard_pole_rejections, 1);
        assert_eq!(work.guard_degenerate_rejections, 82);
        assert_eq!(work.tag_evaluations, 0);
    }

    #[test]
    fn incompatible_curve_context_is_an_explicit_tag_error() {
        let curve = fixture();
        let other = Curve::new(509, 2, 10, 479, Point::Affine { x: 3, y: 68 }).unwrap();
        let mut setup = WorkStats::default();
        let mut guard = DeterminantGuard::new(curve, 2, 1, 22, 40, &mut setup).unwrap();
        let mut work = WorkStats::default();
        assert_eq!(guard.hint(&other, other.generator(), &mut work), None);
        assert_eq!(work.guard_tag_errors, 1);
    }
}

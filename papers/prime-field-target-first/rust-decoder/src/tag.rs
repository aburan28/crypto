//! Coordinate-only evaluation of the slope-cocycle tag.
//!
//! Lift the group law by (P,c)+(Q,d)=(P+Q,c+d+ell(P,Q)).
//! Here ell is the finite slope, with zero on identity and inverse branches.
//! Multiplication by the subgroup order gives [n](P,0)=(O,n*kappa(P)).

use crate::curve::{field_mul, field_pow, Curve, Point};
use crate::WorkStats;

#[derive(Clone, Copy, Debug)]
pub struct TagEvaluator {
    curve: Curve,
    inverse_order: u64,
}

impl TagEvaluator {
    /// Prepare the inverse subgroup order once, charging its field inversion.
    pub fn new(curve: Curve, work: &mut WorkStats) -> Result<Self, String> {
        let prime = curve.field_modulus();
        let order_mod_prime = curve.order() % prime;
        if order_mod_prime == 0 {
            return Err("slope tag requires a subgroup order nonzero modulo the field".into());
        }
        work.tag_field_inversions += 1;
        Ok(Self {
            curve,
            inverse_order: field_pow(order_mod_prime, prime - 2, prime),
        })
    }

    /// Evaluate a validated point on this curve without its scalar logarithm.
    ///
    /// The point must be on this curve, as for Curve::add. A point that is
    /// not annihilated by the selected subgroup order returns an error.
    /// The identity has tag zero. Every extension addition and finite slope
    /// inversion is charged, including the final inverse addition.
    pub fn evaluate(&self, point: Point, work: &mut WorkStats) -> Result<u64, String> {
        work.tag_evaluations += 1;
        if point == Point::Infinity {
            return Ok(0);
        }
        let prime = self.curve.field_modulus();
        let order = self.curve.order();
        let highest_bit = u64::BITS - 1 - order.leading_zeros();
        let mut multiple = point;
        let mut central = 0;
        for bit in (0..highest_bit).rev() {
            let (doubled, slope) = self.extension_add(multiple, multiple, work);
            central = (2 * central + slope) % prime;
            multiple = doubled;
            if order & (1_u64 << bit) != 0 {
                let (next, slope) = self.extension_add(multiple, point, work);
                central = (central + slope) % prime;
                multiple = next;
            }
        }
        if multiple != Point::Infinity {
            return Err("point is not annihilated by the selected subgroup order".into());
        }
        Ok(field_mul(central, self.inverse_order, prime))
    }

    fn extension_add(&self, left: Point, right: Point, work: &mut WorkStats) -> (Point, u64) {
        work.tag_group_additions += 1;
        let (point, slope) = self.curve.add_with_slope(left, right);
        if slope.is_some() {
            work.tag_slopes += 1;
            work.tag_field_inversions += 1;
        }
        (point, slope.unwrap_or(0))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Construct the independent dense quotient of f(X)^((p-1)/2) by X^p.
    fn dense_quotient(prime: u64, coefficient_a: u64, coefficient_b: u64) -> Vec<u64> {
        let mut coefficients = vec![1];
        for _ in 0..(prime - 1) / 2 {
            let mut expanded = vec![0; coefficients.len() + 3];
            for (index, coefficient) in coefficients.into_iter().enumerate() {
                for (shift, factor) in [(0, coefficient_b), (1, coefficient_a), (3, 1)] {
                    expanded[index + shift] =
                        (expanded[index + shift] + field_mul(coefficient, factor, prime)) % prime;
                }
            }
            coefficients = expanded;
        }
        coefficients[prime as usize..].to_vec()
    }

    fn reference_tag(point: Point, quotient: &[u64], prime: u64, inverse_order: u64) -> u64 {
        let Point::Affine { x, y } = point else {
            return 0;
        };
        let value = quotient.iter().rev().fold(0, |value, &coefficient| {
            (field_mul(value, x, prime) + coefficient) % prime
        });
        field_mul(field_mul(y, value, prime), inverse_order, prime)
    }

    #[test]
    fn matches_dense_polynomial_on_all_three_control_groups() {
        let fixtures = [
            (101, 6, 9, 83, Point::Affine { x: 0, y: 3 }, 22, 23),
            (509, 2, 10, 479, Point::Affine { x: 3, y: 68 }, 121, 396),
            (1009, 4, 10, 1069, Point::Affine { x: 0, y: 162 }, 180, 81),
        ];
        let mut checked = 0;
        for (prime, coefficient_a, coefficient_b, order, generator, known_base, known_37) in
            fixtures
        {
            let curve = Curve::new(prime, coefficient_a, coefficient_b, order, generator).unwrap();
            let quotient = dense_quotient(prime, coefficient_a, coefficient_b);
            // Exhaustive inversion is confined to the small independent reference.
            let inverse_order = (1..prime)
                .find(|&value| field_mul(value, order % prime, prime) == 1)
                .unwrap();
            let mut work = WorkStats::default();
            let tag = TagEvaluator::new(curve, &mut work).unwrap();
            for scalar in 0..order {
                let point = curve.mul(scalar, generator);
                assert_eq!(
                    tag.evaluate(point, &mut work).unwrap(),
                    reference_tag(point, &quotient, prime, inverse_order),
                    "field={prime}, scalar={scalar}"
                );
                checked += 1;
            }
            assert_eq!(work.tag_evaluations, order);
            assert_eq!(work.tag_field_inversions, 1 + work.tag_slopes);
            let mut reference_work = WorkStats::default();
            assert_eq!(
                tag.evaluate(generator, &mut reference_work).unwrap(),
                known_base
            );
            assert_eq!(
                tag.evaluate(curve.mul(37, generator), &mut reference_work)
                    .unwrap(),
                known_37
            );
        }
        assert_eq!(checked, 1631);
    }

    #[test]
    fn checks_every_cocycle_pair_on_the_order_83_control() {
        let curve = Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 }).unwrap();
        let mut work = WorkStats::default();
        let tag = TagEvaluator::new(curve, &mut work).unwrap();
        let points: Vec<_> = (0..curve.order())
            .map(|scalar| curve.mul(scalar, curve.generator()))
            .collect();
        let tags: Vec<_> = points
            .iter()
            .map(|&point| tag.evaluate(point, &mut work).unwrap())
            .collect();
        for (left_index, &left) in points.iter().enumerate() {
            for (right_index, &right) in points.iter().enumerate() {
                let (_, slope) = curve.add_with_slope(left, right);
                let sum_tag = tags[(left_index + right_index) % points.len()];
                assert_eq!(
                    (tags[left_index] + tags[right_index] + 101 - sum_tag) % 101,
                    slope.unwrap_or(0)
                );
            }
        }
    }

    #[test]
    fn charges_setup_slopes_and_chart_branches() {
        let curve = Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 }).unwrap();
        let mut work = WorkStats::default();
        let tag = TagEvaluator::new(curve, &mut work).unwrap();
        assert_eq!(work.tag_field_inversions, 1);
        assert_eq!(tag.evaluate(Point::Infinity, &mut work).unwrap(), 0);
        assert_eq!(work.tag_group_additions, 0);
        assert_eq!(tag.evaluate(curve.generator(), &mut work).unwrap(), 22);
        assert_eq!(work.tag_evaluations, 2);
        assert_eq!(work.tag_group_additions, 9);
        assert_eq!(work.tag_slopes, 8);
        assert_eq!(work.tag_field_inversions, 9);
        let two_torsion = Curve::new(5, 0, 1, 2, Point::Affine { x: 4, y: 0 }).unwrap();
        let tag = TagEvaluator::new(two_torsion, &mut work).unwrap();
        assert_eq!(tag.evaluate(two_torsion.generator(), &mut work).unwrap(), 0);
    }

    #[test]
    fn rejects_anomalous_order_and_nonannihilated_point() {
        let anomalous = Curve::new(5, 3, 2, 5, Point::Affine { x: 1, y: 1 }).unwrap();
        let mut work = WorkStats::default();
        assert!(TagEvaluator::new(anomalous, &mut work).is_err());
        assert_eq!(work.tag_field_inversions, 0);
        let curve = Curve::new(5, 0, 1, 3, Point::Affine { x: 0, y: 1 }).unwrap();
        let tag = TagEvaluator::new(curve, &mut work).unwrap();
        assert!(tag
            .evaluate(Point::Affine { x: 4, y: 0 }, &mut work)
            .is_err());
        assert_eq!(work.tag_evaluations, 1);
    }
}

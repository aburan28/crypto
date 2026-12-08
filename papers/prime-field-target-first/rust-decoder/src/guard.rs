//! Coordinate-only interval hints and exhaustive audits on finite controls.

use crate::curve::{Curve, Point};
use crate::{Interval, WorkStats};

/// A guard receives the input point and public curve parameters.
pub trait HintGuard {
    fn hint(&mut self, curve: &Curve, point: Point, work: &mut WorkStats) -> Option<Interval>;
}

/// Reports an interval relative to x([multiplier]P), optionally minus x(P).
///
/// The configuration is fixed before evaluating the target. The implementation
/// receives curve coordinates through `point`; the scalar used by a test to
/// construct that point is held by the audit caller.
#[derive(Clone, Copy, Debug)]
pub struct CoordinateGuard {
    multiplier: u64,
    interval_length: u64,
    coordinate_offset: u64,
    subtract_input_x: bool,
}

impl CoordinateGuard {
    pub fn new(
        curve: &Curve,
        multiplier: u64,
        interval_length: u64,
        coordinate_offset: u64,
    ) -> Result<Self, String> {
        let order = curve.order();
        if multiplier % order == 0 {
            return Err("guard multiplier must be nonzero modulo the subgroup order".into());
        }
        if interval_length == 0 || interval_length > order {
            return Err("guard interval length must be between one and the subgroup order".into());
        }
        Ok(Self {
            multiplier: multiplier % order,
            interval_length,
            coordinate_offset: coordinate_offset % order,
            subtract_input_x: false,
        })
    }

    /// Use the integer coordinate difference x([multiplier]P) - x(P).
    ///
    /// Coordinates retain their canonical integer representatives. Their
    /// difference is reduced modulo the subgroup order when forming the hint.
    pub fn difference(
        curve: &Curve,
        multiplier: u64,
        interval_length: u64,
        coordinate_offset: u64,
    ) -> Result<Self, String> {
        let mut guard = Self::new(curve, multiplier, interval_length, coordinate_offset)?;
        guard.subtract_input_x = true;
        Ok(guard)
    }
}

impl HintGuard for CoordinateGuard {
    fn hint(&mut self, curve: &Curve, point: Point, work: &mut WorkStats) -> Option<Interval> {
        work.guard_scalar_multiplications += 1;
        let shifted_point = curve.mul(self.multiplier, point);
        let Point::Affine { x, .. } = shifted_point else {
            return None;
        };
        let order = curve.order();
        let input_x = if self.subtract_input_x {
            let Point::Affine { x, .. } = point else {
                return None;
            };
            x % order
        } else {
            0
        };
        let start = ((x as u128 + order as u128 - input_x as u128 + self.coordinate_offset as u128)
            % order as u128) as u64;
        Some(Interval {
            start,
            length: self.interval_length,
        })
    }
}

/// Exact counts obtained by visiting every scalar of a small control group.
#[derive(Debug)]
pub struct GuardAudit {
    pub accepted: u64,
    pub true_hints: u64,
    pub queries: u64,
    pub max_interval_length: u64,
    pub point_generation_scalar_multiplications: u64,
    pub work: WorkStats,
}

/// The exhaustive evaluator keeps its known scalar outside the guard API.
pub fn audit_guard(curve: &Curve, guard: &mut impl HintGuard) -> Result<GuardAudit, String> {
    let mut audit = GuardAudit {
        accepted: 0,
        true_hints: 0,
        queries: 0,
        max_interval_length: 0,
        point_generation_scalar_multiplications: 0,
        work: WorkStats::default(),
    };
    let order = curve.order();
    for scalar in 0..order {
        let point = curve.mul(scalar, curve.generator());
        audit.point_generation_scalar_multiplications += 1;
        audit.queries += 1;
        audit.work.guard_queries += 1;
        if let Some(interval) = guard.hint(curve, point, &mut audit.work) {
            if interval.start >= order || interval.length == 0 || interval.length > order {
                return Err("guard returned an invalid cyclic interval".into());
            }
            audit.accepted += 1;
            audit.max_interval_length = audit.max_interval_length.max(interval.length);
            let distance =
                (scalar as u128 + order as u128 - interval.start as u128) % order as u128;
            if distance < interval.length as u128 {
                audit.true_hints += 1;
            }
        }
    }
    Ok(audit)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> Curve {
        Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 }).unwrap()
    }

    #[test]
    fn coordinate_guard_has_fixed_point_only_behavior() {
        let curve = fixture();
        let point = curve.mul(37, curve.generator());
        let mut guard = CoordinateGuard::new(&curve, 34, 17, 75).unwrap();
        let mut work = WorkStats::default();
        let first = guard.hint(&curve, point, &mut work).unwrap();
        let second = guard.hint(&curve, point, &mut work).unwrap();
        assert_eq!(first.start, second.start);
        assert_eq!(first.length, second.length);
        assert_eq!(work.guard_scalar_multiplications, 2);
    }

    #[test]
    fn exhaustive_audit_counts_rejected_points_and_all_guard_work() {
        let curve = fixture();
        let mut guard = CoordinateGuard::new(&curve, 34, 17, 75).unwrap();
        let audit = audit_guard(&curve, &mut guard).unwrap();
        assert_eq!(audit.queries, 83);
        assert_eq!(audit.work.guard_queries, audit.queries);
        assert_eq!(audit.accepted, 82);
        assert_eq!(audit.true_hints, 17);
        assert_eq!(audit.max_interval_length, 17);
        assert_eq!(audit.point_generation_scalar_multiplications, 83);
        assert_eq!(audit.work.guard_scalar_multiplications, 83);
    }

    #[test]
    fn construction_rejects_empty_and_oversized_intervals() {
        let curve = fixture();
        assert!(CoordinateGuard::new(&curve, 0, 17, 0).is_err());
        assert!(CoordinateGuard::new(&curve, 83, 17, 0).is_err());
        assert!(CoordinateGuard::new(&curve, 1, 0, 0).is_err());
        assert!(CoordinateGuard::new(&curve, 1, 84, 0).is_err());
        assert!(CoordinateGuard::new(&curve, 84, 83, u64::MAX).is_ok());
        assert!(CoordinateGuard::difference(&curve, 0, 17, 0).is_err());
        assert!(CoordinateGuard::difference(&curve, 34, 0, 0).is_err());
    }

    #[test]
    fn mixed_guard_matches_integer_coordinate_differences_for_every_point() {
        let curve = fixture();
        let mut observed_field_disagreement = false;
        for multiplier in [1, 2, 34, 82] {
            let mut guard = CoordinateGuard::difference(&curve, multiplier, 17, 75).unwrap();
            let mut work = WorkStats::default();
            for scalar in 0..curve.order() {
                let point = curve.mul(scalar, curve.generator());
                let shifted_point = curve.mul(multiplier, point);
                let interval = guard.hint(&curve, point, &mut work);
                match (point, shifted_point) {
                    (Point::Affine { x: input_x, .. }, Point::Affine { x: shifted_x, .. }) => {
                        let expected = (i128::from(shifted_x) - i128::from(input_x) + 75)
                            .rem_euclid(i128::from(curve.order()))
                            as u64;
                        let actual = interval.expect("finite subgroup inputs have affine probes");
                        assert_eq!(actual.start, expected);
                        assert_eq!(actual.length, 17);
                        let field_difference =
                            (i128::from(shifted_x) - i128::from(input_x)).rem_euclid(101);
                        let field_based_start =
                            (field_difference + 75).rem_euclid(i128::from(curve.order())) as u64;
                        observed_field_disagreement |= expected != field_based_start;
                    }
                    _ => assert!(interval.is_none()),
                }
            }
            assert_eq!(work.guard_scalar_multiplications, curve.order());
        }
        assert!(observed_field_disagreement);
    }

    #[test]
    fn audit_rejects_malformed_custom_guard_output() {
        struct InvalidGuard;
        impl HintGuard for InvalidGuard {
            fn hint(
                &mut self,
                _curve: &Curve,
                _point: Point,
                _work: &mut WorkStats,
            ) -> Option<Interval> {
                Some(Interval {
                    start: 83,
                    length: 1,
                })
            }
        }
        assert!(audit_guard(&fixture(), &mut InvalidGuard).is_err());
    }
}

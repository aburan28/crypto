//! Same-arithmetic Pollard rho reference for finite elliptic-curve controls.
//!
//! This uses a three-way point partition and Floyd cycle detection. The
//! field-helper count includes target validation, every random initialization,
//! all failed walks, and final scalar verification. Collision inversions
//! modulo the subgroup order are counted separately.

use crate::curve::{field_multiplication_count, Curve, Point};

#[derive(Clone, Copy, Debug)]
pub struct RhoConfig {
    pub seed: u64,
    /// Maximum state transitions across all walks, including failed walks.
    pub max_steps: u64,
    /// Maximum additional random initializations after the first walk.
    pub max_restarts: u32,
}

impl Default for RhoConfig {
    fn default() -> Self {
        Self {
            seed: 0x719c_4bd3_25af_860e,
            max_steps: 1_000_000,
            max_restarts: 64,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RhoReport {
    pub scalar: Option<u64>,
    pub steps: u64,
    /// Random initializations after the first walk.
    pub restarts: u32,
    pub collision_inversions: u64,
    pub field_multiplications: u128,
}

#[derive(Clone, Copy)]
struct State {
    point: Point,
    generator_coefficient: u64,
    target_coefficient: u64,
}

struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut value = self.0;
        value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        value ^ (value >> 31)
    }

    fn below(&mut self, limit: u64) -> u64 {
        let threshold = limit.wrapping_neg() % limit;
        loop {
            let value = self.next();
            if value >= threshold {
                return value % limit;
            }
        }
    }
}

/// Recover a scalar from a point supplied in curve coordinates.
///
/// A report with scalar None retains work through exhausted walk/restart
/// budgets. Invalid parameters and invalid target coordinates return errors.
/// SplitMix64 supplies reproducible finite-control starts.
pub fn solve(curve: &Curve, target: Point, config: RhoConfig) -> Result<RhoReport, String> {
    if config.max_steps == 0 {
        return Err("rho step budget must be positive".into());
    }
    let started = field_multiplication_count();
    if let Point::Affine { x, y } = target {
        curve.point(x, y)?;
    }
    let mut report = RhoReport::default();
    if target == Point::Infinity {
        if curve.mul(0, curve.generator()) != target {
            return Err("identity verification failed".into());
        }
        report.scalar = Some(0);
        return Ok(finish(report, started));
    }
    if curve.order() == 2 {
        if curve.mul(1, curve.generator()) != target {
            return Err("order-two target verification failed".into());
        }
        report.scalar = Some(1);
        return Ok(finish(report, started));
    }

    let order = curve.order();
    let mut random = Random(config.seed);
    for attempt in 0..=config.max_restarts {
        let generator_coefficient = random.below(order);
        let target_coefficient = random.below(order);
        let mut slow = State {
            point: curve.add(
                curve.mul(generator_coefficient, curve.generator()),
                curve.mul(target_coefficient, target),
            ),
            generator_coefficient,
            target_coefficient,
        };
        let mut fast = slow;
        loop {
            if !advance(
                curve,
                target,
                &mut slow,
                &mut report.steps,
                config.max_steps,
            ) || !advance(
                curve,
                target,
                &mut fast,
                &mut report.steps,
                config.max_steps,
            ) || !advance(
                curve,
                target,
                &mut fast,
                &mut report.steps,
                config.max_steps,
            ) {
                return Ok(finish(report, started));
            }
            if slow.point != fast.point {
                continue;
            }
            let denominator = difference(fast.target_coefficient, slow.target_coefficient, order);
            if denominator != 0 {
                report.collision_inversions += 1;
                let inverse = inverse(denominator, order)
                    .ok_or("nonzero collision denominator has no subgroup inverse")?;
                let numerator = difference(
                    slow.generator_coefficient,
                    fast.generator_coefficient,
                    order,
                );
                let candidate =
                    (u128::from(numerator) * u128::from(inverse) % u128::from(order)) as u64;
                if curve.mul(candidate, curve.generator()) == target {
                    report.scalar = Some(candidate);
                    return Ok(finish(report, started));
                }
            }
            break;
        }
        if report.steps == config.max_steps {
            return Ok(finish(report, started));
        }
        if attempt < config.max_restarts {
            report.restarts += 1;
        }
    }
    Ok(finish(report, started))
}

fn advance(
    curve: &Curve,
    target: Point,
    state: &mut State,
    steps: &mut u64,
    max_steps: u64,
) -> bool {
    if *steps == max_steps {
        return false;
    }
    let partition = match state.point {
        Point::Infinity => 0,
        Point::Affine { x, .. } => x % 3,
    };
    let order = curve.order();
    match partition {
        0 => {
            state.point = curve.add(state.point, curve.generator());
            state.generator_coefficient = (state.generator_coefficient + 1) % order;
        }
        1 => {
            state.point = curve.add(state.point, state.point);
            state.generator_coefficient = 2 * state.generator_coefficient % order;
            state.target_coefficient = 2 * state.target_coefficient % order;
        }
        _ => {
            state.point = curve.add(state.point, target);
            state.target_coefficient = (state.target_coefficient + 1) % order;
        }
    }
    *steps += 1;
    true
}

fn finish(mut report: RhoReport, started: u128) -> RhoReport {
    report.field_multiplications = field_multiplication_count() - started;
    report
}

fn difference(left: u64, right: u64, modulus: u64) -> u64 {
    (left + modulus - right) % modulus
}

fn inverse(value: u64, modulus: u64) -> Option<u64> {
    let (mut remainder, mut next_remainder) = (i128::from(modulus), i128::from(value));
    let (mut coefficient, mut next_coefficient) = (0_i128, 1_i128);
    while next_remainder != 0 {
        let quotient = remainder / next_remainder;
        (remainder, next_remainder) = (next_remainder, remainder - quotient * next_remainder);
        (coefficient, next_coefficient) =
            (next_coefficient, coefficient - quotient * next_coefficient);
    }
    (remainder == 1).then(|| coefficient.rem_euclid(i128::from(modulus)) as u64)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> Curve {
        Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 }).unwrap()
    }

    #[test]
    fn recovers_every_control_target_from_points() {
        let curve = fixture();
        for scalar in 0..curve.order() {
            let target = curve.mul(scalar, curve.generator());
            let report = solve(&curve, target, RhoConfig::default()).unwrap();
            assert_eq!(report.scalar, Some(scalar), "scalar={scalar}");
            assert!(report.steps <= RhoConfig::default().max_steps);
            if scalar != 0 {
                assert!(report.collision_inversions > 0);
                assert!(report.field_multiplications > 0);
            }
        }
    }

    #[test]
    fn exhausted_walk_budget_retains_every_completed_transition() {
        let curve = fixture();
        let target = curve.mul(37, curve.generator());
        let config = RhoConfig {
            max_steps: 1,
            max_restarts: 0,
            ..RhoConfig::default()
        };
        let first = solve(&curve, target, config).unwrap();
        let second = solve(&curve, target, config).unwrap();
        assert_eq!(first.scalar, None);
        assert_eq!(first.steps, 1);
        assert_eq!(first.restarts, 0);
        assert!(first.field_multiplications > 0);
        assert_eq!(first, second);
    }

    #[test]
    fn rejects_invalid_targets_and_zero_step_budget() {
        let curve = fixture();
        assert!(solve(&curve, Point::Affine { x: 101, y: 3 }, RhoConfig::default(),).is_err());
        assert!(solve(
            &curve,
            curve.generator(),
            RhoConfig {
                max_steps: 0,
                ..RhoConfig::default()
            },
        )
        .is_err());
    }

    #[test]
    fn collision_denominator_inverse_is_exact() {
        for value in 1..83 {
            assert_eq!(value * inverse(value, 83).unwrap() % 83, 1);
        }
        assert_eq!(inverse(0, 83), None);
        assert_eq!(inverse(6, 15), None);
    }

    #[test]
    fn solves_the_order_two_subgroup_after_membership_validation() {
        let curve = Curve::new(5, 0, 1, 2, Point::Affine { x: 4, y: 0 }).unwrap();
        let report = solve(&curve, curve.generator(), RhoConfig::default()).unwrap();
        assert_eq!(report.scalar, Some(1));
        assert_eq!(report.steps, 0);
        assert_eq!(report.collision_inversions, 0);
    }

    #[test]
    fn degenerate_collision_restarts_preserve_the_failed_prefix_cost() {
        let curve = fixture();
        let target = curve.mul(37, curve.generator());
        let failed = solve(
            &curve,
            target,
            RhoConfig {
                seed: 11,
                max_restarts: 0,
                ..RhoConfig::default()
            },
        )
        .unwrap();
        assert_eq!(failed.scalar, None);
        assert_eq!(failed.restarts, 0);
        assert_eq!(failed.collision_inversions, 0);
        assert!(failed.steps > 0);
        assert!(failed.field_multiplications > 0);

        let recovered = solve(
            &curve,
            target,
            RhoConfig {
                seed: 11,
                ..RhoConfig::default()
            },
        )
        .unwrap();
        assert_eq!(recovered.scalar, Some(37));
        assert_eq!(recovered.restarts, 1);
        assert_eq!(recovered.collision_inversions, 1);
        assert!(recovered.steps > failed.steps);
        assert!(recovered.field_multiplications > failed.field_multiplications);
    }
}

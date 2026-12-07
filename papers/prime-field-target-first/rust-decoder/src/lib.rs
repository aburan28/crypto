//! Exact two-dimensional interval-hint decoding on validated toy curves.
//!
//! Guards receive points. The exhaustive evaluator alone uses known logarithms.
//! Work counters measure logical calls and list entries, with retries accumulated.

pub mod coverage;
pub mod curve;
pub mod determinant;
pub mod guard;
pub mod holdout;
pub mod lattice;
pub mod rho;
pub mod tag;

use curve::{Curve, Point};
use guard::HintGuard;
use lattice::{decode_hints, Basis};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Interval {
    pub start: u64,
    pub length: u64,
}

impl Interval {
    pub fn contains(self, scalar: u64, order: u64) -> bool {
        order != 0
            && self.start < order
            && self.length > 0
            && self.length <= order
            && ((scalar % order) as u128 + order as u128 - self.start as u128) % (order as u128)
                < self.length as u128
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct WorkStats {
    /// Field helper calls inside the public decode boundary, on this thread.
    pub field_multiplications: u128,
    pub rounds: u64,
    pub lattice_setups: u64,
    pub lattice_reduction_steps: u64,
    pub target_validations: u64,
    pub guard_queries: u64,
    pub guard_scalar_multiplications: u64,
    pub guard_degenerate_rejections: u64,
    pub guard_pole_rejections: u64,
    pub guard_tag_errors: u64,
    pub tag_evaluations: u64,
    pub tag_group_additions: u64,
    pub tag_slopes: u64,
    pub tag_field_inversions: u64,
    pub sampler_scalar_multiplications: u64,
    pub sampler_additions: u64,
    pub sampled_hints: u64,
    pub decoder_scalar_multiplications: u64,
    pub decoder_additions: u64,
    pub left_entries: u64,
    pub right_entries: u64,
    pub lookups: u64,
    pub verifications: u64,
    pub peak_table_entries: u64,
    pub peak_table_capacity: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct DecodeConfig {
    pub seed: u64,
    pub hints_per_block: usize,
    pub max_rounds: u32,
    pub max_lattice_setups: u64,
    pub max_guard_queries: u64,
    pub max_side_entries: usize,
}

impl Default for DecodeConfig {
    fn default() -> Self {
        Self {
            seed: 0x86a9_217b_a35d_46e1,
            hints_per_block: 32,
            max_rounds: 16,
            max_lattice_setups: 256,
            max_guard_queries: 100_000,
            max_side_entries: 100_000,
        }
    }
}

#[derive(Clone, Debug)]
pub struct Decoded {
    pub scalar: u64,
    pub work: WorkStats,
}

#[derive(Clone, Debug)]
pub struct DecodeFailure {
    pub reason: String,
    pub work: Box<WorkStats>,
}

impl DecodeFailure {
    fn new(reason: impl Into<String>, work: WorkStats) -> Self {
        Self {
            reason: reason.into(),
            work: Box::new(work),
        }
    }
}

impl std::fmt::Display for DecodeFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.reason)
    }
}

impl std::error::Error for DecodeFailure {}

/// A reproducible, rejection-sampled source for finite controls.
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

/// Solve a coordinate-supplied target using a point-only hint guard.
///
/// The finite run ends with either a verified scalar or a failure that retains
/// its accumulated counters. Budgets bound unsuccessful guards and retries.
pub fn decode<G: HintGuard>(
    curve: &Curve,
    target: Point,
    guard: &mut G,
    config: DecodeConfig,
) -> Result<Decoded, DecodeFailure> {
    let before = curve::field_multiplication_count();
    let mut result = decode_inner(curve, target, guard, config);
    let count = curve::field_multiplication_count() - before;
    match &mut result {
        Ok(report) => report.work.field_multiplications = count,
        Err(failure) => failure.work.field_multiplications = count,
    }
    result
}

fn decode_inner<G: HintGuard>(
    curve: &Curve,
    target: Point,
    guard: &mut G,
    config: DecodeConfig,
) -> Result<Decoded, DecodeFailure> {
    let mut work = WorkStats::default();
    if config.hints_per_block == 0
        || config.max_rounds == 0
        || config.max_lattice_setups == 0
        || config.max_guard_queries == 0
        || config.max_side_entries == 0
        || config.hints_per_block > config.max_side_entries
    {
        return Err(DecodeFailure::new(
            "decoder budgets must be positive and allow each hint block",
            work,
        ));
    }
    if let Point::Affine { x, y } = target {
        work.target_validations += 1;
        if let Err(reason) = curve.point(x, y) {
            return Err(DecodeFailure::new(reason, work));
        }
    }

    let mut random = Random(config.seed);
    let order = curve.order();
    for _ in 0..config.max_rounds {
        let (basis, multiplier) = loop {
            if work.lattice_setups >= config.max_lattice_setups {
                return Err(DecodeFailure::new("lattice setup budget exhausted", work));
            }
            work.lattice_setups += 1;
            let multiplier = 1 + random.below(order - 1);
            let (basis, steps) = Basis::reduce(order, multiplier)
                .map_err(|reason| DecodeFailure::new(reason, work.clone()))?;
            work.lattice_reduction_steps += steps;
            let [[a, c], [b, d]] = basis.columns;
            let row_sum = (d.abs() + b.abs()).max(c.abs() + a.abs());
            // Certify ||B^-1||_infinity <= 8 / sqrt(n) using exact integers.
            if row_sum * row_sum <= 64 * i128::from(order) {
                break (basis, multiplier);
            }
        };
        work.rounds += 1;

        let mut hints: [Vec<Interval>; 2] = [Vec::new(), Vec::new()];
        for block in &mut hints {
            block.try_reserve(config.hints_per_block).map_err(|_| {
                DecodeFailure::new("could not allocate the hint blocks", work.clone())
            })?;
        }
        for (block, factor) in [1, multiplier].into_iter().enumerate() {
            work.sampler_scalar_multiplications += 1;
            let shifted_target = curve.mul(factor, target);
            while hints[block].len() < config.hints_per_block {
                if work.guard_queries >= config.max_guard_queries {
                    return Err(DecodeFailure::new("guard query budget exhausted", work));
                }
                let known_addend = random.below(order);
                work.sampler_scalar_multiplications += 1;
                work.sampler_additions += 1;
                let point = curve.add(curve.mul(known_addend, curve.generator()), shifted_target);
                work.guard_queries += 1;
                let hint = guard.hint(curve, point, &mut work);
                if work.guard_tag_errors != 0 {
                    return Err(DecodeFailure::new("guard tag evaluation failed", work));
                }
                if let Some(interval) = hint {
                    if interval.start >= order || interval.length == 0 || interval.length > order {
                        return Err(DecodeFailure::new(
                            "guard returned an invalid interval",
                            work,
                        ));
                    }
                    hints[block].push(Interval {
                        start: (interval.start + order - known_addend) % order,
                        length: interval.length,
                    });
                    work.sampled_hints += 1;
                }
            }
        }
        match decode_hints(
            curve,
            target,
            &basis,
            &hints,
            config.max_side_entries,
            &mut work,
        ) {
            Ok(Some(scalar)) => return Ok(Decoded { scalar, work }),
            Ok(None) => {}
            Err(reason) => return Err(DecodeFailure::new(reason, work)),
        }
    }
    Err(DecodeFailure::new("round budget exhausted", work))
}

pub fn control_curve() -> Curve {
    Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 })
        .expect("the published finite control curve is valid")
}

#[cfg(test)]
mod tests {
    use super::*;
    use determinant::DeterminantGuard;
    use guard::CoordinateGuard;

    #[test]
    fn coordinate_guard_recovers_every_control_target() {
        let curve = control_curve();
        for scalar in 0..curve.order() {
            let target = curve.mul(scalar, curve.generator());
            let mut guard = CoordinateGuard::new(&curve, 34, 17, 75).unwrap();
            let result = decode(
                &curve,
                target,
                &mut guard,
                DecodeConfig {
                    seed: 1234 + scalar,
                    ..DecodeConfig::default()
                },
            )
            .unwrap();
            assert_eq!(result.scalar, scalar);
            assert_eq!(
                result.work.guard_queries,
                result.work.guard_scalar_multiplications
            );
            assert_eq!(result.work.sampled_hints, 64 * result.work.rounds);
            assert!(result.work.verifications > 0);
        }
    }

    #[test]
    fn recovers_every_target_on_a_second_curve() {
        let curve = Curve::new(509, 2, 10, 479, Point::Affine { x: 3, y: 68 }).unwrap();
        for scalar in 0..curve.order() {
            let mut guard = CoordinateGuard::new(&curve, 34, 97, 431).unwrap();
            let result = decode(
                &curve,
                curve.mul(scalar, curve.generator()),
                &mut guard,
                DecodeConfig {
                    seed: 4567 + scalar,
                    ..DecodeConfig::default()
                },
            )
            .unwrap();
            assert_eq!(result.scalar, scalar);
        }
    }

    #[test]
    fn determinant_guard_recovers_every_control_target_from_points() {
        let curve = control_curve();
        for scalar in 0..curve.order() {
            let mut setup = WorkStats::default();
            let mut guard = DeterminantGuard::new(curve, 2, 1, 22, 40, &mut setup).unwrap();
            let result = decode(
                &curve,
                curve.mul(scalar, curve.generator()),
                &mut guard,
                DecodeConfig {
                    seed: 5678 + scalar,
                    ..DecodeConfig::default()
                },
            )
            .unwrap();
            assert_eq!(result.scalar, scalar);
            assert_eq!(result.work.guard_tag_errors, 0);
            assert_eq!(setup.tag_evaluations, 2);
            assert_eq!(setup.tag_field_inversions, 17);
        }
    }

    #[test]
    fn tag_errors_end_the_run_and_retain_the_failed_call() {
        struct BrokenTag;
        impl HintGuard for BrokenTag {
            fn hint(&mut self, _: &Curve, _: Point, work: &mut WorkStats) -> Option<Interval> {
                work.guard_tag_errors += 1;
                Some(Interval {
                    start: 0,
                    length: 1,
                })
            }
        }
        let curve = control_curve();
        let failure = decode(
            &curve,
            curve.generator(),
            &mut BrokenTag,
            DecodeConfig::default(),
        )
        .unwrap_err();
        assert_eq!(failure.reason, "guard tag evaluation failed");
        assert_eq!(failure.work.guard_queries, 1);
        assert_eq!(failure.work.guard_tag_errors, 1);
        assert_eq!(failure.work.sampled_hints, 0);
    }

    struct RejectAll;

    impl HintGuard for RejectAll {
        fn hint(&mut self, _: &Curve, _: Point, _: &mut WorkStats) -> Option<Interval> {
            None
        }
    }

    #[test]
    fn failed_queries_keep_exact_work_and_stop_at_budget() {
        let curve = control_curve();
        let started = curve::field_multiplication_count();
        let failure = decode(
            &curve,
            curve.generator(),
            &mut RejectAll,
            DecodeConfig {
                max_guard_queries: 7,
                ..DecodeConfig::default()
            },
        )
        .unwrap_err();
        assert_eq!(failure.work.guard_queries, 7);
        assert_eq!(failure.work.sampled_hints, 0);
        assert_eq!(failure.work.sampler_scalar_multiplications, 8);
        assert_eq!(failure.work.sampler_additions, 7);
        assert_eq!(
            failure.work.field_multiplications,
            curve::field_multiplication_count() - started
        );
        assert!(failure.work.field_multiplications > 0);
    }

    #[test]
    fn successful_decoder_counter_matches_the_complete_call_boundary() {
        let curve = control_curve();
        let target = curve.mul(37, curve.generator());
        let mut guard = CoordinateGuard::new(&curve, 34, 17, 75).unwrap();
        let started = curve::field_multiplication_count();
        let result = decode(&curve, target, &mut guard, DecodeConfig::default()).unwrap();
        assert_eq!(result.scalar, 37);
        assert_eq!(
            result.work.field_multiplications,
            curve::field_multiplication_count() - started
        );
        assert!(result.work.peak_table_capacity >= result.work.peak_table_entries);
    }

    #[test]
    fn failed_rounds_accumulate_list_and_query_work() {
        struct FixedHint;
        impl HintGuard for FixedHint {
            fn hint(&mut self, _: &Curve, _: Point, _: &mut WorkStats) -> Option<Interval> {
                Some(Interval {
                    start: 0,
                    length: 1,
                })
            }
        }
        let curve = control_curve();
        let mut failed_runs = 0;
        for scalar in 0..curve.order() {
            let result = decode(
                &curve,
                curve.mul(scalar, curve.generator()),
                &mut FixedHint,
                DecodeConfig {
                    hints_per_block: 1,
                    max_rounds: 3,
                    ..DecodeConfig::default()
                },
            );
            match result {
                Ok(decoded) => assert_eq!(decoded.scalar, scalar),
                Err(failure) => {
                    assert_eq!(failure.reason, "round budget exhausted");
                    assert_eq!(failure.work.rounds, 3);
                    assert_eq!(failure.work.guard_queries, 6);
                    assert_eq!(failure.work.sampled_hints, 6);
                    assert_eq!(failure.work.left_entries, 9);
                    assert_eq!(failure.work.right_entries, 9);
                    assert_eq!(failure.work.lookups, 9);
                    failed_runs += 1;
                }
            }
        }
        assert!(failed_runs > 0);
    }

    #[test]
    fn rejects_invalid_targets_and_preflight_memory_budgets() {
        let curve = control_curve();
        let mut guard = CoordinateGuard::new(&curve, 34, 17, 75).unwrap();
        let invalid = decode(
            &curve,
            Point::Affine { x: 101, y: 3 },
            &mut guard,
            DecodeConfig::default(),
        )
        .unwrap_err();
        assert_eq!(invalid.work.target_validations, 1);
        assert_eq!(invalid.work.guard_queries, 0);
        let budget = decode(
            &curve,
            curve.generator(),
            &mut guard,
            DecodeConfig {
                max_side_entries: 1,
                ..DecodeConfig::default()
            },
        )
        .unwrap_err();
        assert_eq!(budget.work.guard_queries, 0);
        assert_eq!(budget.work.lattice_setups, 0);
    }

    #[test]
    fn interval_contains_handles_wrapping_and_invalid_bounds() {
        let interval = Interval {
            start: 80,
            length: 5,
        };
        for value in [80, 81, 82, 0, 1] {
            assert!(interval.contains(value, 83));
        }
        assert!(!interval.contains(2, 83));
        assert!(!Interval {
            start: 83,
            length: 5
        }
        .contains(0, 83));
        assert!(!interval.contains(0, 0));
        assert!(Interval {
            start: u64::MAX - 1,
            length: 2
        }
        .contains(0, u64::MAX));
    }

    #[test]
    fn signed_binary_probe_counts_for_three_four_and_five_leaves() {
        use std::collections::HashSet;
        for probes in [3, 4, 5] {
            let signed_sums: HashSet<u64> = (0..1 << probes)
                .map(|bits| {
                    (0..probes)
                        .map(|index| {
                            let digit = 1_i64 << index;
                            if bits & (1 << index) == 0 {
                                -digit
                            } else {
                                digit
                            }
                        })
                        .sum::<i64>()
                        .rem_euclid(83) as u64
                })
                .collect();
            assert_eq!(signed_sums.len(), 1 << probes);
            for target in 1..83 {
                let count = (1..83)
                    .filter(|scalar| signed_sums.iter().any(|sum| sum * scalar % 83 == target))
                    .count();
                assert_eq!(count, 1 << probes);
            }
        }
    }
}

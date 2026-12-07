//! Exact finite coverage of the residual supersets in `lattice::decode_hints`.
//!
//! This is an exhaustive evaluator, not part of the point-only solver. Its input
//! scalars are known only to the evaluator. In particular, a successful candidate
//! pair need not contain the target in either reported interval.

use crate::lattice::Basis;
use crate::Interval;

/// Deliberately bounded exhaustive work; this does not scale as a DLP attack.
pub const MAX_AUDIT_ORDER: u64 = 4096;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PairCoverage {
    pub order: u64,
    pub target_scalar: u64,
    pub accepted: u64,
    /// Numerator of the exact one-hint-per-side success probability, over h².
    pub compatible_pairs: u64,
    /// Corresponding numerator when all n input scalars are accepted, over n².
    pub neutral_compatible_pairs: u64,
    /// Sum of squared row degrees in the accepted-pair compatibility matrix.
    pub row_degree_square_sum: u128,
    /// Sum of squared column degrees in the same matrix.
    pub column_degree_square_sum: u128,
    /// Entries generated per hint by the actual decoder, before deduplication.
    pub residual_count: usize,
    pub residual_sumset_size: u64,
    /// Cyclic support lengths centered at the *reported interval start*.
    pub expanded_left_length: u64,
    pub expanded_right_length: u64,
    pub accepted_expanded_left: u64,
    pub accepted_expanded_right: u64,
    /// The remaining counters describe evaluator work, not solver work.
    pub base_evaluations: u64,
    pub accepted_pair_tests: u64,
    pub neutral_pair_tests: u64,
    pub residual_pair_tests: u64,
}

struct CoverageKernel {
    order: u64,
    inverse: [[i128; 2]; 2],
    first_row: [i128; 2],
    residual_count: usize,
    residual_sumset: Vec<bool>,
    residual_pair_tests: u64,
    expanded_radii: [i128; 2],
}

impl CoverageKernel {
    fn new(basis: &Basis, multiplier: u64, length: u64) -> Result<Self, String> {
        let n = basis.order;
        if !(2..=MAX_AUDIT_ORDER).contains(&n) {
            return Err("coverage audit order must be between 2 and 4096".into());
        }
        if multiplier == 0 || multiplier >= n || length == 0 || length > n {
            return Err("coverage multiplier or interval length is out of range".into());
        }
        let order = i128::from(n);
        let overflow = || "coverage basis exceeds checked i128 arithmetic".to_owned();
        let [[a, c], [b, d]] = basis.columns;
        let determinant = a
            .checked_mul(d)
            .and_then(|ad| b.checked_mul(c).and_then(|bc| ad.checked_sub(bc)))
            .ok_or_else(overflow)?;
        if determinant != order {
            return Err("coverage basis determinant must equal its positive order".into());
        }
        for [x, y] in basis.columns {
            let relation = i128::from(multiplier)
                .checked_mul(x)
                .and_then(|product| y.checked_sub(product))
                .ok_or_else(overflow)?;
            if relation.rem_euclid(order) != 0 {
                return Err("coverage basis does not represent the stated multiplier".into());
            }
        }
        let inverse = [
            [d, b.checked_neg().ok_or_else(overflow)?],
            [c.checked_neg().ok_or_else(overflow)?, a],
        ];
        let mut max_row_sum = 0;
        for [x, y] in inverse {
            let row_sum = x
                .checked_abs()
                .and_then(|abs_x| y.checked_abs().and_then(|abs_y| abs_x.checked_add(abs_y)))
                .ok_or_else(overflow)?;
            max_row_sum = max_row_sum.max(row_sum);
        }
        let maximum_numerator = max_row_sum
            .checked_mul(i128::from(length - 1))
            .ok_or_else(overflow)?;
        let bound = maximum_numerator / order + i128::from(maximum_numerator % order != 0);
        let residual_count = bound
            .checked_mul(2)
            .and_then(|count| count.checked_add(3))
            .and_then(|count| usize::try_from(count).ok())
            .ok_or_else(overflow)?;
        let expanded_radius = |row: [i128; 2]| {
            row[0]
                .checked_abs()
                .and_then(|left| {
                    row[1]
                        .checked_abs()
                        .and_then(|right| left.checked_add(right))
                })
                .and_then(|sum| {
                    bound
                        .checked_add(2)
                        .and_then(|factor| sum.checked_mul(factor))
                })
                .ok_or_else(overflow)
        };
        // Summing the separately rounded inverse images leaves a rounding
        // vector epsilon in [0,2)^2. A recovering residual pair therefore
        // differs from the input starts by B*(residual-epsilon), with each
        // coordinate bounded by (row absolute sum)*(bound+2).
        let expanded_radii = [expanded_radius([a, b])?, expanded_radius([c, d])?];
        let first_row = [a.rem_euclid(order), b.rem_euclid(order)];
        let mut offsets = [Vec::new(), Vec::new()];
        for side in 0..2 {
            let mut seen = vec![false; n as usize];
            // Each modular sequence has period dividing n. This compression
            // preserves the sumset even if the decoder's raw range is larger.
            for index in 0..residual_count.min(n as usize) {
                let residual = (-bound).rem_euclid(order) + index as i128;
                let offset = (first_row[side] * residual).rem_euclid(order) as usize;
                if !seen[offset] {
                    seen[offset] = true;
                    offsets[side].push(offset);
                }
            }
        }
        let mut residual_sumset = vec![false; n as usize];
        let mut residual_pair_tests = 0;
        for &left in &offsets[0] {
            for &right in &offsets[1] {
                residual_sumset[(left + right) % n as usize] = true;
                residual_pair_tests += 1;
            }
        }
        Ok(Self {
            order: n,
            inverse,
            first_row,
            residual_count,
            residual_sumset,
            residual_pair_tests,
            expanded_radii,
        })
    }

    fn base(&self, start: u64, side: usize) -> Result<u64, String> {
        let order = i128::from(self.order);
        let mut rounded = [0; 2];
        for (row, value) in rounded.iter_mut().enumerate() {
            *value = self.inverse[row][side]
                .checked_mul(i128::from(start))
                .ok_or("coverage base exceeds checked i128 arithmetic")?
                .div_euclid(order)
                .rem_euclid(order);
        }
        Ok(
            ((self.first_row[0] * rounded[0] + self.first_row[1] * rounded[1]).rem_euclid(order))
                as u64,
        )
    }

    fn compatible(&self, target: u64, left: u64, right: u64) -> bool {
        let residue = (i128::from(target) - i128::from(left) - i128::from(right))
            .rem_euclid(i128::from(self.order)) as usize;
        self.residual_sumset[residue]
    }

    fn expanded_interval(&self, center: u64, side: usize) -> Interval {
        let radius = self.expanded_radii[side].min(i128::from(self.order)) as u64;
        Interval {
            start: (center + self.order - radius) % self.order,
            length: (2 * radius + 1).min(self.order),
        }
    }
}

/// Audit a fixed-interval guard using its exhaustive accepted-scalar set.
///
/// For an accepted input scalar t, the two translated interval starts are
/// c-t+u and c-t+multiplier*u modulo n. The guard itself must have returned
/// the same `interval` for every accepted point. Uniform independent shifts
/// make accepted t values uniform on this supplied set. The neutral control
/// accepts all n scalars while retaining the identical interval and basis.
/// An empty support has zero compatible pairs; its conditional probability
/// is undefined rather than zero, so callers must retain the denominator h².
pub fn audit_fixed_interval_coverage(
    basis: &Basis,
    multiplier: u64,
    target_scalar: u64,
    accepted_scalars: &[u64],
    interval: Interval,
) -> Result<PairCoverage, String> {
    let kernel = CoverageKernel::new(basis, multiplier, interval.length)?;
    let n = basis.order;
    if target_scalar >= n || interval.start >= n {
        return Err("coverage target or interval start is out of range".into());
    }
    let mut seen = vec![false; n as usize];
    for &scalar in accepted_scalars {
        if scalar >= n || seen[scalar as usize] {
            return Err("accepted scalars must be distinct canonical subgroup scalars".into());
        }
        seen[scalar as usize] = true;
    }

    let mut bases = [
        Vec::with_capacity(n as usize),
        Vec::with_capacity(n as usize),
    ];
    for (side, factor) in [1, multiplier].into_iter().enumerate() {
        for scalar in 0..n {
            let start = (interval.start + n - scalar + factor * target_scalar) % n;
            bases[side].push(kernel.base(start, side)?);
        }
    }
    let h = accepted_scalars.len();
    let expanded = [
        kernel.expanded_interval(interval.start, 0),
        kernel.expanded_interval(interval.start, 1),
    ];
    let expanded_counts = expanded.map(|range| {
        accepted_scalars
            .iter()
            .filter(|&&scalar| range.contains(scalar, n))
            .count() as u64
    });
    let mut row_degrees = vec![0_u64; h];
    let mut column_degrees = vec![0_u64; h];
    let mut compatible_pairs = 0;
    for (row, &left_scalar) in accepted_scalars.iter().enumerate() {
        for (column, &right_scalar) in accepted_scalars.iter().enumerate() {
            if kernel.compatible(
                target_scalar,
                bases[0][left_scalar as usize],
                bases[1][right_scalar as usize],
            ) {
                if !expanded[0].contains(left_scalar, n) || !expanded[1].contains(right_scalar, n) {
                    return Err("compatible pair escaped the certified expanded intervals".into());
                }
                compatible_pairs += 1;
                row_degrees[row] += 1;
                column_degrees[column] += 1;
            }
        }
    }
    let mut neutral_compatible_pairs = 0;
    for &left in &bases[0] {
        for &right in &bases[1] {
            neutral_compatible_pairs += u64::from(kernel.compatible(target_scalar, left, right));
        }
    }
    let sum_squares = |degrees: Vec<u64>| {
        degrees
            .into_iter()
            .map(|degree| u128::from(degree) * u128::from(degree))
            .sum()
    };
    Ok(PairCoverage {
        order: n,
        target_scalar,
        accepted: h as u64,
        compatible_pairs,
        neutral_compatible_pairs,
        row_degree_square_sum: sum_squares(row_degrees),
        column_degree_square_sum: sum_squares(column_degrees),
        residual_count: kernel.residual_count,
        residual_sumset_size: kernel
            .residual_sumset
            .iter()
            .filter(|&&value| value)
            .count() as u64,
        expanded_left_length: expanded[0].length,
        expanded_right_length: expanded[1].length,
        accepted_expanded_left: expanded_counts[0],
        accepted_expanded_right: expanded_counts[1],
        base_evaluations: 2 * n,
        accepted_pair_tests: (h * h) as u64,
        neutral_pair_tests: n * n,
        residual_pair_tests: kernel.residual_pair_tests,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::{Curve, Point};
    use crate::lattice::decode_hints;
    use crate::WorkStats;

    fn fixture() -> (Curve, Basis, u64) {
        let curve = Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 }).unwrap();
        let multiplier = 9;
        let (basis, _) = Basis::reduce(83, multiplier).unwrap();
        (curve, basis, multiplier)
    }

    #[test]
    fn pair_predicate_matches_actual_decoder_including_false_hints() {
        let (curve, basis, multiplier) = fixture();
        let order = curve.order();
        let mut false_hint_recoveries = 0;
        for length in [1, 7, 31] {
            let kernel = CoverageKernel::new(&basis, multiplier, length).unwrap();
            for target_scalar in 0..order {
                let target = curve.mul(target_scalar, curve.generator());
                for [left_start, right_start] in [[0, 0], [82, 81], [17, 59], [43, 21]] {
                    let hints = [
                        vec![Interval {
                            start: left_start,
                            length,
                        }],
                        vec![Interval {
                            start: right_start,
                            length,
                        }],
                    ];
                    let expected = kernel.compatible(
                        target_scalar,
                        kernel.base(left_start, 0).unwrap(),
                        kernel.base(right_start, 1).unwrap(),
                    );
                    let actual = decode_hints(
                        &curve,
                        target,
                        &basis,
                        &hints,
                        10_000,
                        &mut WorkStats::default(),
                    )
                    .unwrap();
                    assert_eq!(actual.is_some(), expected);
                    if let Some(recovered) = actual {
                        assert_eq!(recovered, target_scalar);
                        if !hints[0][0].contains(target_scalar, order)
                            && !hints[1][0].contains(multiplier * target_scalar % order, order)
                        {
                            false_hint_recoveries += 1;
                        }
                    }
                }
            }
        }
        assert!(false_hint_recoveries > 0);
    }

    #[test]
    fn full_support_matches_neutral_control_and_saturation_is_explicit() {
        let (_, basis, multiplier) = fixture();
        let all: Vec<_> = (0..83).collect();
        for length in [1, 7, 83] {
            let report = audit_fixed_interval_coverage(
                &basis,
                multiplier,
                37,
                &all,
                Interval { start: 79, length },
            )
            .unwrap();
            assert_eq!(report.compatible_pairs, report.neutral_compatible_pairs);
            assert_eq!(report.accepted_pair_tests, 83 * 83);
            assert_eq!(report.base_evaluations, 166);
            if length == 83 {
                assert_eq!(report.residual_sumset_size, 83);
                assert_eq!(report.compatible_pairs, 83 * 83);
                assert_eq!(report.row_degree_square_sum, 83 * 83 * 83);
                assert_eq!(report.column_degree_square_sum, 83 * 83 * 83);
            }
        }
    }

    #[test]
    fn moments_and_pair_counts_match_explicit_accepted_pair_decoding() {
        let (curve, basis, multiplier) = fixture();
        let accepted = [0, 1, 5, 17, 38, 82];
        let interval = Interval {
            start: 80,
            length: 3,
        };
        let target_scalar = 37;
        let report =
            audit_fixed_interval_coverage(&basis, multiplier, target_scalar, &accepted, interval)
                .unwrap();
        let mut row_degrees = [0_u128; 6];
        let mut column_degrees = [0_u128; 6];
        let mut pairs = 0;
        for (row, left) in accepted.into_iter().enumerate() {
            for (column, right) in accepted.into_iter().enumerate() {
                let hints = [
                    vec![Interval {
                        start: (interval.start + 83 - left + target_scalar) % 83,
                        ..interval
                    }],
                    vec![Interval {
                        start: (interval.start + 83 - right + multiplier * target_scalar) % 83,
                        ..interval
                    }],
                ];
                if decode_hints(
                    &curve,
                    curve.mul(target_scalar, curve.generator()),
                    &basis,
                    &hints,
                    1000,
                    &mut WorkStats::default(),
                )
                .unwrap()
                .is_some()
                {
                    pairs += 1;
                    row_degrees[row] += 1;
                    column_degrees[column] += 1;
                }
            }
        }
        assert_eq!(report.compatible_pairs, pairs);
        assert_eq!(
            report.row_degree_square_sum,
            row_degrees.map(|d| d * d).iter().sum()
        );
        assert_eq!(
            report.column_degree_square_sum,
            column_degrees.map(|d| d * d).iter().sum()
        );
        let empty = audit_fixed_interval_coverage(&basis, multiplier, 37, &[], interval).unwrap();
        assert_eq!(empty.accepted, 0);
        assert_eq!(empty.compatible_pairs, 0);
        assert_eq!(empty.row_degree_square_sum, 0);
    }

    #[test]
    fn false_hints_are_confined_to_larger_cyclic_supports() {
        let (_, basis, multiplier) = fixture();
        let interval = Interval {
            start: 80,
            length: 5,
        };
        // Both hinted intervals are false after the target-dependent shift
        // exactly when their original accepted scalars lie outside interval.
        let false_scalars: Vec<_> = (0..83)
            .filter(|&scalar| !interval.contains(scalar, 83))
            .collect();
        let report =
            audit_fixed_interval_coverage(&basis, multiplier, 37, &false_scalars, interval)
                .unwrap();
        assert!(report.compatible_pairs > 0);
        assert!(report.expanded_left_length > interval.length);
        assert!(report.expanded_right_length > interval.length);
        assert!(report.expanded_left_length < 83);
        assert!(report.expanded_right_length < 83);
        assert!(
            report.compatible_pairs
                <= report.accepted_expanded_left * report.accepted_expanded_right
        );
    }

    #[test]
    fn rejects_invalid_or_unbounded_evaluator_inputs() {
        let (_, basis, multiplier) = fixture();
        let interval = Interval {
            start: 0,
            length: 3,
        };
        for accepted in [&[1, 1][..], &[83][..]] {
            assert!(
                audit_fixed_interval_coverage(&basis, multiplier, 1, accepted, interval).is_err()
            );
        }
        assert!(audit_fixed_interval_coverage(&basis, multiplier, 83, &[], interval).is_err());
        assert!(audit_fixed_interval_coverage(&basis, 0, 1, &[], interval).is_err());
        assert!(audit_fixed_interval_coverage(&basis, 2, 1, &[], interval).is_err());
        let invalid_basis = Basis {
            columns: [[i128::MAX, 0], [0, i128::MAX]],
            order: 83,
        };
        assert!(
            audit_fixed_interval_coverage(&invalid_basis, multiplier, 1, &[], interval).is_err()
        );
        let large_basis = Basis {
            order: MAX_AUDIT_ORDER + 1,
            ..basis
        };
        assert!(audit_fixed_interval_coverage(&large_basis, multiplier, 1, &[], interval).is_err());
        for interval in [
            Interval {
                start: 83,
                length: 1,
            },
            Interval {
                start: 0,
                length: 0,
            },
        ] {
            assert!(audit_fixed_interval_coverage(&basis, multiplier, 1, &[], interval).is_err());
        }
    }
}

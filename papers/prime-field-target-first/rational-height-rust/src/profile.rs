//! Coordinate-input relation enumeration and intermediate-height diagnostics.
//!
//! This module does not receive logarithms. Enumeration and profiling are
//! deliberately explicit finite controls, not a sub-square-root algorithm.

use std::collections::{BTreeMap, BTreeSet};

use interval_hint_decoder::curve::{Curve, Point};

use crate::factor_base::{BasePoint, FactorBase};
use crate::rational::{ArithmeticStats, RationalHeight};

pub const MAX_PREFIXES: u64 = 1_000_000;
pub const MAX_BASE_POINTS: usize = 64;
pub const MAX_COLUMNS: usize = 64;
pub const MAX_AGGREGATE_ROWS: usize = 100_000;

#[derive(Clone, Debug, Default)]
pub struct RankWork {
    pub rows_processed: u64,
    pub pivot_inversions: u64,
    pub modular_multiplications: u64,
    pub field_subtractions: u64,
}

#[derive(Clone, Debug, Default)]
pub struct RowSummary {
    /// Distinct integer signed rows, before reduction modulo the subgroup.
    pub distinct_rows: usize,
    pub rank: usize,
    pub zero_row_present: bool,
    pub work: RankWork,
    /// Unique signed integer rows, retained for independently checked unions.
    pub rows: Vec<Vec<i64>>,
}

#[derive(Clone, Debug)]
pub struct CutoffProfile {
    pub height: u64,
    pub finite_only_ordered: u64,
    pub projective_ordered: u64,
    pub finite_only_rows: RowSummary,
    pub projective_rows: RowSummary,
}

#[derive(Clone, Debug, Default)]
pub struct TreeProfile {
    pub relations_with_infinity: u64,
    pub infinity_nodes: u64,
    pub finite_nodes: u64,
    pub cutoffs: Vec<CutoffProfile>,
}

#[derive(Clone, Debug, Default)]
pub struct ProfileWork {
    pub target_validations: u64,
    pub base_point_validations: u64,
    pub enumeration_additions: u64,
    pub last_subtractions: u64,
    pub verification_additions: u64,
    pub tree_additions: u64,
    pub last_infinity_rejections: u64,
    pub last_membership_queries: u64,
    pub accepted_but_unlisted: u64,
    pub validation_arithmetic: ArithmeticStats,
    pub finder_arithmetic: ArithmeticStats,
    pub profile_arithmetic: ArithmeticStats,
    /// Unique row records in the accumulator sets. These sets only grow, so
    /// their final count is their peak. Exported copies are counted separately.
    pub row_records_peak: u64,
    pub coefficient_slots_retained: u64,
    pub exported_row_records: u64,
}

#[derive(Clone, Debug)]
pub struct RelationProfile {
    pub complete: bool,
    pub possible_prefixes: u64,
    pub prefixes: u64,
    pub failed_prefixes: u64,
    pub ordered_relations: u64,
    pub ordered_zero_rows: u64,
    /// The first independently verified coordinate witness, if one was found.
    pub first_relation: Option<Vec<Point>>,
    pub all_rows: RowSummary,
    pub left_deep: TreeProfile,
    pub balanced: TreeProfile,
    pub work: ProfileWork,
}

#[derive(Default)]
struct CutoffAccumulator {
    finite_only_ordered: u64,
    projective_ordered: u64,
    finite_only_rows: BTreeSet<Vec<i64>>,
    projective_rows: BTreeSet<Vec<i64>>,
}

#[derive(Default)]
struct TreeAccumulator {
    relations_with_infinity: u64,
    infinity_nodes: u64,
    finite_nodes: u64,
    cutoffs: Vec<CutoffAccumulator>,
}

impl TreeAccumulator {
    fn new() -> Self {
        Self {
            cutoffs: vec![CutoffAccumulator::default(), CutoffAccumulator::default()],
            ..Self::default()
        }
    }

    fn observe(
        &mut self,
        points: &[Point],
        row: &[i64],
        domains: &[RationalHeight; 2],
        arithmetic: &mut ArithmeticStats,
    ) -> Result<(), String> {
        let infinity_count = points
            .iter()
            .filter(|&&point| point == Point::Infinity)
            .count() as u64;
        self.relations_with_infinity += u64::from(infinity_count != 0);
        self.infinity_nodes += infinity_count;
        self.finite_nodes += points.len() as u64 - infinity_count;
        for (cutoff, domain) in self.cutoffs.iter_mut().zip(domains) {
            let mut projective = true;
            // Visit every finite node even after a rejection. This preserves
            // the complete profile and its named arithmetic counters.
            for point in points {
                if let Point::Affine { x, .. } = point {
                    if domain.reconstruct(*x, arithmetic)?.is_none() {
                        projective = false;
                    }
                }
            }
            if projective {
                cutoff.projective_ordered += 1;
                cutoff.projective_rows.insert(row.to_vec());
                if infinity_count == 0 {
                    cutoff.finite_only_ordered += 1;
                    cutoff.finite_only_rows.insert(row.to_vec());
                }
            }
        }
        Ok(())
    }

    fn row_records(&self) -> usize {
        self.cutoffs
            .iter()
            .map(|cutoff| cutoff.finite_only_rows.len() + cutoff.projective_rows.len())
            .sum()
    }

    fn finish(self, heights: [u64; 2], modulus: u64) -> TreeProfile {
        TreeProfile {
            relations_with_infinity: self.relations_with_infinity,
            infinity_nodes: self.infinity_nodes,
            finite_nodes: self.finite_nodes,
            cutoffs: self
                .cutoffs
                .into_iter()
                .zip(heights)
                .map(|(cutoff, height)| CutoffProfile {
                    height,
                    finite_only_ordered: cutoff.finite_only_ordered,
                    projective_ordered: cutoff.projective_ordered,
                    finite_only_rows: summarize_rows(&cutoff.finite_only_rows, modulus),
                    projective_rows: summarize_rows(&cutoff.projective_rows, modulus),
                })
                .collect(),
        }
    }
}

struct Enumerator<'a> {
    curve: &'a Curve,
    base: &'a FactorBase,
    target: Point,
    summands: usize,
    max_prefixes: u64,
    domains: [RationalHeight; 2],
    lookup: BTreeMap<Point, BasePoint>,
    tuple: Vec<BasePoint>,
    prefixes: u64,
    ordered_relations: u64,
    ordered_zero_rows: u64,
    first_relation: Option<Vec<Point>>,
    all_rows: BTreeSet<Vec<i64>>,
    left_deep: TreeAccumulator,
    balanced: TreeAccumulator,
    work: ProfileWork,
}

impl Enumerator<'_> {
    fn visit(&mut self, depth: usize, sum: Point) -> Result<(), String> {
        if self.prefixes >= self.max_prefixes {
            return Ok(());
        }
        if depth == self.summands - 1 {
            self.prefixes += 1;
            self.work.last_subtractions += 1;
            let residual = self.curve.add(self.target, negate(sum, self.base.modulus));
            let Point::Affine { x, .. } = residual else {
                self.work.last_infinity_rejections += 1;
                return Ok(());
            };
            self.work.last_membership_queries += 1;
            if self.domains[0]
                .reconstruct(x, &mut self.work.finder_arithmetic)?
                .is_none()
            {
                return Ok(());
            }
            let Some(&last) = self.lookup.get(&residual) else {
                self.work.accepted_but_unlisted += 1;
                return Ok(());
            };
            self.tuple.push(last);
            self.observe_relation()?;
            self.tuple.pop();
            return Ok(());
        }
        for index in 0..self.base.points.len() {
            if self.prefixes >= self.max_prefixes {
                break;
            }
            let point = self.base.points[index];
            self.work.enumeration_additions += 1;
            let next = self.curve.add(sum, point.point);
            self.tuple.push(point);
            self.visit(depth + 1, next)?;
            self.tuple.pop();
        }
        Ok(())
    }

    fn observe_relation(&mut self) -> Result<(), String> {
        let mut verified = Point::Infinity;
        for leaf in &self.tuple {
            self.work.verification_additions += 1;
            verified = self.curve.add(verified, leaf.point);
        }
        if verified != self.target {
            return Err("enumerated relation failed independent group verification".into());
        }
        if self.first_relation.is_none() {
            self.first_relation = Some(self.tuple.iter().map(|leaf| leaf.point).collect());
        }
        let mut row = vec![0_i64; self.base.abscissas.len()];
        for leaf in &self.tuple {
            row[leaf.column] += leaf.sign;
        }
        self.ordered_relations += 1;
        self.ordered_zero_rows += u64::from(
            row.iter()
                .all(|&coefficient| coefficient.rem_euclid(self.curve.order() as i64) == 0),
        );
        self.all_rows.insert(row.clone());

        let mut left = Vec::with_capacity(self.summands - 2);
        let mut sum = self.tuple[0].point;
        for leaf in &self.tuple[1..self.summands - 1] {
            self.work.tree_additions += 1;
            sum = self.curve.add(sum, leaf.point);
            left.push(sum);
        }
        let mut balanced = Vec::with_capacity(self.summands - 2);
        let balanced_root = balanced_sum(
            self.curve,
            &self.tuple,
            true,
            &mut balanced,
            &mut self.work.tree_additions,
        );
        if balanced_root != self.target
            || left.len() != self.summands - 2
            || balanced.len() != self.summands - 2
        {
            return Err("split tree root or intermediate-node count is inconsistent".into());
        }
        self.left_deep.observe(
            &left,
            &row,
            &self.domains,
            &mut self.work.profile_arithmetic,
        )?;
        self.balanced.observe(
            &balanced,
            &row,
            &self.domains,
            &mut self.work.profile_arithmetic,
        )?;
        Ok(())
    }
}

fn balanced_sum(
    curve: &Curve,
    leaves: &[BasePoint],
    is_root: bool,
    intermediates: &mut Vec<Point>,
    additions: &mut u64,
) -> Point {
    if leaves.len() == 1 {
        return leaves[0].point;
    }
    let middle = leaves.len() / 2;
    let left = balanced_sum(curve, &leaves[..middle], false, intermediates, additions);
    let right = balanced_sum(curve, &leaves[middle..], false, intermediates, additions);
    *additions += 1;
    let sum = curve.add(left, right);
    if !is_root {
        intermediates.push(sum);
    }
    sum
}

fn negate(point: Point, modulus: u64) -> Point {
    match point {
        Point::Infinity => Point::Infinity,
        Point::Affine { x, y } => Point::Affine {
            x,
            y: if y == 0 { 0 } else { modulus - y },
        },
    }
}

/// Enumerate an explicit, budgeted set of native-coordinate relations.
///
/// The solver receives no target scalar. A last-leaf membership success is
/// accepted only when the exact signed point belongs to the supplied base.
/// Public bases may be subsets of the full rational domain; the unlisted
/// successes are counted. All listed points are validated before enumeration.
pub fn profile_relations(
    curve: &Curve,
    base: &FactorBase,
    target: Point,
    summands: usize,
    max_prefixes: u64,
) -> Result<RelationProfile, String> {
    if !(3..=5).contains(&summands) {
        return Err("height profiles support exactly 3, 4, or 5 summands".into());
    }
    if max_prefixes > MAX_PREFIXES
        || base.points.len() > MAX_BASE_POINTS
        || base.abscissas.len() > MAX_COLUMNS
    {
        return Err("finite profile input exceeds its resource cap".into());
    }
    if base.modulus != curve.field_modulus()
        || base.abscissas.windows(2).any(|pair| pair[0] >= pair[1])
    {
        return Err("factor base has a different modulus or noncanonical columns".into());
    }
    let doubled = base.height.checked_mul(2).ok_or("height cutoff overflow")?;
    let domains = [
        RationalHeight::new(base.modulus, base.height)?,
        RationalHeight::new(base.modulus, doubled)?,
    ];
    let mut work = ProfileWork::default();
    if let Point::Affine { x, y } = target {
        work.target_validations += 1;
        curve.point(x, y)?;
    }
    let mut lookup = BTreeMap::new();
    for &leaf in &base.points {
        let Point::Affine { x, y } = leaf.point else {
            return Err("factor-base leaves must be finite".into());
        };
        work.base_point_validations += 1;
        curve.point(x, y)?;
        if leaf.column >= base.abscissas.len() || base.abscissas[leaf.column] != x {
            return Err("factor-base point has an invalid abscissa column".into());
        }
        let canonical_sign = if y <= (base.modulus - y) % base.modulus {
            1
        } else {
            -1
        };
        if leaf.sign != canonical_sign
            || domains[0]
                .reconstruct(x, &mut work.validation_arithmetic)?
                .is_none()
        {
            return Err("factor-base point has an invalid sign or rational height".into());
        }
        if lookup.insert(leaf.point, leaf).is_some() {
            return Err("factor-base points must be distinct".into());
        }
    }
    let mut used_columns = vec![false; base.abscissas.len()];
    for leaf in &base.points {
        used_columns[leaf.column] = true;
        if !lookup.contains_key(&negate(leaf.point, base.modulus)) {
            return Err("factor base must contain both signs of each point".into());
        }
    }
    if used_columns.contains(&false) {
        return Err("factor base contains an unused abscissa column".into());
    }
    let possible_prefixes = (base.points.len() as u64)
        .checked_pow((summands - 1) as u32)
        .ok_or("prefix-count overflow")?;
    let mut enumerator = Enumerator {
        curve,
        base,
        target,
        summands,
        max_prefixes,
        domains,
        lookup,
        tuple: Vec::with_capacity(summands),
        prefixes: 0,
        ordered_relations: 0,
        ordered_zero_rows: 0,
        first_relation: None,
        all_rows: BTreeSet::new(),
        left_deep: TreeAccumulator::new(),
        balanced: TreeAccumulator::new(),
        work,
    };
    enumerator.visit(0, Point::Infinity)?;
    let records = enumerator.all_rows.len()
        + enumerator.left_deep.row_records()
        + enumerator.balanced.row_records();
    enumerator.work.row_records_peak = records as u64;
    enumerator.work.coefficient_slots_retained = records as u64 * base.abscissas.len() as u64;
    enumerator.work.exported_row_records = records as u64;
    let heights = [base.height, doubled];
    Ok(RelationProfile {
        complete: enumerator.prefixes == possible_prefixes,
        possible_prefixes,
        prefixes: enumerator.prefixes,
        failed_prefixes: enumerator.prefixes - enumerator.ordered_relations,
        ordered_relations: enumerator.ordered_relations,
        ordered_zero_rows: enumerator.ordered_zero_rows,
        first_relation: enumerator.first_relation,
        all_rows: summarize_rows(&enumerator.all_rows, curve.order()),
        left_deep: enumerator.left_deep.finish(heights, curve.order()),
        balanced: enumerator.balanced.finish(heights, curve.order()),
        work: enumerator.work,
    })
}

/// Deduplicate and rank a finite union of signed rows over the validated
/// curve's prime subgroup order. This makes no assertion about row-generation
/// probability, rank sufficiency for a DLP, or the right-hand sides.
pub fn summarize_relation_rows(
    curve: &Curve,
    rows: &[Vec<i64>],
    columns: usize,
) -> Result<RowSummary, String> {
    if rows.len() > MAX_AGGREGATE_ROWS || columns > MAX_COLUMNS {
        return Err("aggregate relation rows exceed the finite resource cap".into());
    }
    if rows.iter().any(|row| row.len() != columns) {
        return Err("aggregate relation row width differs from its column count".into());
    }
    let distinct = rows.iter().cloned().collect();
    Ok(summarize_rows(&distinct, curve.order()))
}

fn summarize_rows(rows: &BTreeSet<Vec<i64>>, modulus: u64) -> RowSummary {
    let columns = rows.first().map_or(0, Vec::len);
    let mut pivots: Vec<Option<Vec<u64>>> = vec![None; columns];
    let mut work = RankWork::default();
    let mut rank = 0;
    for source in rows {
        work.rows_processed += 1;
        let mut row: Vec<_> = source
            .iter()
            .map(|&coefficient| coefficient.rem_euclid(modulus as i64) as u64)
            .collect();
        for column in 0..columns {
            if row[column] == 0 {
                continue;
            }
            if let Some(pivot) = &pivots[column] {
                let factor = row[column];
                for index in column..columns {
                    let product = rank_mul(factor, pivot[index], modulus, &mut work);
                    row[index] = (row[index] + modulus - product) % modulus;
                    work.field_subtractions += 1;
                }
            } else {
                work.pivot_inversions += 1;
                let inverse = rank_pow(row[column], modulus - 2, modulus, &mut work);
                for value in &mut row[column..] {
                    *value = rank_mul(*value, inverse, modulus, &mut work);
                }
                pivots[column] = Some(row);
                rank += 1;
                break;
            }
        }
    }
    RowSummary {
        distinct_rows: rows.len(),
        rank,
        zero_row_present: rows.iter().any(|row| {
            row.iter()
                .all(|&value| value.rem_euclid(modulus as i64) == 0)
        }),
        work,
        rows: rows.iter().cloned().collect(),
    }
}

fn rank_mul(left: u64, right: u64, modulus: u64, work: &mut RankWork) -> u64 {
    work.modular_multiplications += 1;
    (u128::from(left) * u128::from(right) % u128::from(modulus)) as u64
}

fn rank_pow(mut value: u64, mut exponent: u64, modulus: u64, work: &mut RankWork) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = rank_mul(result, value, modulus, work);
        }
        exponent >>= 1;
        if exponent != 0 {
            value = rank_mul(value, value, modulus, work);
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(two_columns: bool) -> (Curve, FactorBase) {
        let curve = Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 }).unwrap();
        let mut points = vec![
            BasePoint {
                point: Point::Affine { x: 0, y: 3 },
                column: 0,
                sign: 1,
            },
            BasePoint {
                point: Point::Affine { x: 0, y: 98 },
                column: 0,
                sign: -1,
            },
        ];
        let mut abscissas = vec![0];
        if two_columns {
            abscissas.push(1);
            points.extend([
                BasePoint {
                    point: Point::Affine { x: 1, y: 4 },
                    column: 1,
                    sign: 1,
                },
                BasePoint {
                    point: Point::Affine { x: 1, y: 97 },
                    column: 1,
                    sign: -1,
                },
            ]);
        }
        (
            curve,
            FactorBase {
                height: 1,
                modulus: 101,
                raw_residue_count: 3,
                abscissas,
                points,
            },
        )
    }

    #[test]
    fn coordinate_finder_matches_independent_tuple_truth_for_every_target() {
        let (curve, base) = fixture(true);
        let mut total = 0;
        let mut empty_targets = 0;
        for scalar in 0..83 {
            let target = curve.mul(scalar, curve.generator());
            let mut expected = 0;
            for first in &base.points {
                for second in &base.points {
                    for third in &base.points {
                        let sum = curve.add(curve.add(first.point, second.point), third.point);
                        expected += u64::from(sum == target);
                    }
                }
            }
            let report = profile_relations(&curve, &base, target, 3, MAX_PREFIXES).unwrap();
            assert!(report.complete);
            assert_eq!(report.possible_prefixes, 16);
            assert_eq!(report.prefixes, 16);
            assert_eq!(report.ordered_relations, expected);
            assert_eq!(report.first_relation.is_some(), expected != 0);
            if let Some(witness) = &report.first_relation {
                assert_eq!(witness.len(), 3);
                let sum = witness
                    .iter()
                    .fold(Point::Infinity, |sum, &point| curve.add(sum, point));
                assert_eq!(sum, target);
                assert!(witness
                    .iter()
                    .all(|point| { base.points.iter().any(|entry| entry.point == *point) }));
            }
            assert_eq!(report.failed_prefixes + report.ordered_relations, 16);
            assert_eq!(report.work.last_subtractions, 16);
            assert_eq!(report.work.verification_additions, 3 * expected);
            assert_eq!(report.work.tree_additions, 3 * expected);
            assert_eq!(
                report.left_deep.finite_nodes + report.left_deep.infinity_nodes,
                expected
            );
            assert_eq!(
                report.balanced.finite_nodes + report.balanced.infinity_nodes,
                expected
            );
            total += expected;
            empty_targets += u64::from(expected == 0);
        }
        assert_eq!(total, 4_u64.pow(3));
        assert!(empty_targets > 0);
    }

    #[test]
    fn cancellation_branches_and_zero_rank_are_explicit() {
        let (curve, base) = fixture(false);
        let report = profile_relations(&curve, &base, Point::Infinity, 4, MAX_PREFIXES).unwrap();
        assert_eq!(report.ordered_relations, 6);
        assert_eq!(report.ordered_zero_rows, 6);
        assert_eq!(report.all_rows.distinct_rows, 1);
        assert_eq!(report.all_rows.rank, 0);
        assert!(report.all_rows.zero_row_present);
        assert_eq!(report.left_deep.relations_with_infinity, 4);
        assert_eq!(report.left_deep.infinity_nodes, 4);
        assert_eq!(report.balanced.relations_with_infinity, 4);
        assert_eq!(report.balanced.infinity_nodes, 8);
        for tree in [&report.left_deep, &report.balanced] {
            let cutoff = &tree.cutoffs[0];
            assert_eq!(cutoff.height, 1);
            assert_eq!(cutoff.finite_only_ordered, 2);
            assert_eq!(cutoff.projective_ordered, 6);
            assert_eq!(cutoff.finite_only_rows.rank, 0);
            assert_eq!(cutoff.projective_rows.rank, 0);
        }
        let nonzero = profile_relations(&curve, &base, curve.generator(), 3, MAX_PREFIXES).unwrap();
        assert_eq!(nonzero.ordered_relations, 3);
        assert_eq!(nonzero.ordered_zero_rows, 0);
        assert_eq!(nonzero.all_rows.distinct_rows, 1);
        assert_eq!(nonzero.all_rows.rank, 1);
        assert!(!nonzero.all_rows.zero_row_present);
    }

    #[test]
    fn budget_exhaustion_retains_the_full_completed_prefix() {
        let (curve, base) = fixture(false);
        let limited = profile_relations(&curve, &base, Point::Infinity, 4, 3).unwrap();
        assert!(!limited.complete);
        assert_eq!(limited.possible_prefixes, 8);
        assert_eq!(limited.prefixes, 3);
        assert_eq!(limited.work.last_subtractions, 3);
        assert_eq!(limited.failed_prefixes + limited.ordered_relations, 3);
        assert_eq!(limited.ordered_relations, 2);
        let zero = profile_relations(&curve, &base, Point::Infinity, 4, 0).unwrap();
        assert!(!zero.complete);
        assert_eq!(zero.prefixes, 0);
        assert_eq!(zero.ordered_relations, 0);
        assert_eq!(zero.work.enumeration_additions, 0);
        assert!(zero.first_relation.is_none());
    }

    #[test]
    fn ranks_are_computed_over_the_subgroup_field() {
        let rows = BTreeSet::from([vec![1, 1, 0], vec![0, 1, 1], vec![1, 0, -1]]);
        let report = summarize_rows(&rows, 83);
        assert_eq!(report.distinct_rows, 3);
        assert_eq!(report.rank, 2);
        assert_eq!(report.work.rows_processed, 3);
        assert_eq!(report.work.pivot_inversions, 2);
        assert!(report.work.modular_multiplications > 0);
        let dependent_only_mod_n = BTreeSet::from([vec![1, 0], vec![0, 83]]);
        let modular = summarize_rows(&dependent_only_mod_n, 83);
        assert_eq!(modular.rank, 1);
        assert!(modular.zero_row_present);
    }

    #[test]
    fn validates_coordinate_inputs_and_finite_resources() {
        let (curve, mut base) = fixture(false);
        for summands in [0, 2, 6] {
            assert!(profile_relations(&curve, &base, Point::Infinity, summands, 1).is_err());
        }
        assert!(profile_relations(&curve, &base, Point::Infinity, 3, MAX_PREFIXES + 1).is_err());
        assert!(profile_relations(&curve, &base, Point::Affine { x: 101, y: 3 }, 3, 1).is_err());
        base.points[0].sign = -1;
        assert!(profile_relations(&curve, &base, Point::Infinity, 3, 1).is_err());
        base.points[0].sign = 1;
        base.points.pop();
        assert!(profile_relations(&curve, &base, Point::Infinity, 3, 1).is_err());
    }

    #[test]
    fn retained_rows_support_exact_cross_target_rank_unions() {
        let (curve, base) = fixture(true);
        let reports = [curve.generator(), curve.mul(3, curve.generator())]
            .map(|target| profile_relations(&curve, &base, target, 3, MAX_PREFIXES).unwrap());
        let mut all = Vec::new();
        let mut finite = Vec::new();
        let mut projective = Vec::new();
        for report in &reports {
            assert_eq!(report.all_rows.rows.len(), report.all_rows.distinct_rows);
            all.extend(report.all_rows.rows.iter().cloned());
            finite.extend(
                report.left_deep.cutoffs[0]
                    .finite_only_rows
                    .rows
                    .iter()
                    .cloned(),
            );
            projective.extend(
                report.left_deep.cutoffs[0]
                    .projective_rows
                    .rows
                    .iter()
                    .cloned(),
            );
        }
        for rows in [&all, &finite, &projective] {
            let summary = summarize_relation_rows(&curve, rows, base.abscissas.len()).unwrap();
            let mut doubled = rows.to_vec();
            doubled.extend(rows.iter().cloned());
            let duplicate_union =
                summarize_relation_rows(&curve, &doubled, base.abscissas.len()).unwrap();
            assert_eq!(summary.rows, duplicate_union.rows);
            assert_eq!(summary.rank, duplicate_union.rank);
            assert_eq!(summary.distinct_rows, duplicate_union.distinct_rows);
            assert_eq!(
                summary.rank,
                summarize_rows(&rows.iter().cloned().collect(), 83).rank
            );
        }
        let expected_rank_two = vec![vec![1, 0], vec![0, 1], vec![1, 1], vec![0, 1]];
        let independent = summarize_relation_rows(&curve, &expected_rank_two, 2).unwrap();
        assert_eq!(independent.rank, 2);
        assert_eq!(independent.distinct_rows, 3);
        assert!(summarize_relation_rows(&curve, &[vec![1]], 2).is_err());
        assert!(summarize_relation_rows(&curve, &[], MAX_COLUMNS + 1).is_err());
    }
}

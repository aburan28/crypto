//! Evaluator-only scalar oracle for intermediate-domain retention.
//!
//! No coordinate solver receives these labels. Exact dynamic programming and an
//! independent tuple traversal are compared before a completed report is issued.
//! Random-domain expectations concern ordered tuple mass, never distinct rows.

use std::collections::{BTreeMap, BTreeSet};

pub const MAX_ORDER: u64 = 4096;
pub const MAX_LEAVES: usize = 64;
pub const MAX_COLUMNS: usize = 64;
pub const MAX_DOMAINS: usize = 8;
pub const MAX_TUPLES: u64 = 3_000_000;
pub const MAX_ROW_RECORDS: usize = 1_000_000;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct KnownLeaf {
    pub scalar: u64,
    pub column: usize,
    pub sign: i64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum TreeShape {
    LeftDeep,
    Balanced,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ExactFraction {
    pub numerator: u128,
    pub denominator: u128,
}

#[derive(Clone, Debug)]
pub struct DomainPolicy {
    /// Full exact DP distribution, including root zero. Only nonroot nodes are filtered.
    pub distribution: Vec<u128>,
    pub nonzero_mass: u128,
    /// Partial when DomainOracle.complete=false.
    pub enumerated_nonzero_mass: u128,
    /// Distinct signed integer rows across all enumerated nonzero-root tuples.
    pub rows: Vec<Vec<i64>>,
    /// Exact random b-subset expectation only after complete tuple enumeration.
    pub matched_density: Option<ExactFraction>,
}

#[derive(Clone, Debug)]
pub struct DomainResult {
    pub admitted_classes: usize,
    pub finite: DomainPolicy,
    pub projective: DomainPolicy,
}

#[derive(Clone, Debug, Default)]
pub struct OracleWork {
    pub dp_convolution_products: u64,
    pub dp_coefficient_additions: u64,
    pub dp_mask_visits: u64,
    pub enum_tuple_visits: u64,
    pub enum_nonzero_roots: u64,
    pub internal_scalar_additions: u64,
    pub domain_class_tests: u64,
    pub row_insert_attempts: u64,
    /// Total stored records across all domain/policy sets; sets only grow.
    pub peak_row_records: usize,
    pub coefficient_slots_retained: usize,
}

#[derive(Clone, Debug)]
pub struct DomainOracle {
    pub order: u64,
    pub summands: usize,
    pub shape: TreeShape,
    pub possible_tuples: u64,
    pub enumerated_tuples: u64,
    pub complete: bool,
    /// Unrestricted ordered tuple mass over all nonzero root scalars.
    pub all_nonzero_mass: u128,
    /// Partial if complete=false; internal zero excludes a tuple from this histogram.
    pub finite_histogram: Vec<u128>,
    /// Partial if complete=false; internal zero does not contribute a class.
    pub projective_histogram: Vec<u128>,
    pub domains: Vec<DomainResult>,
    pub work: OracleWork,
}

fn checked_sum(values: &[u128]) -> Result<u128, String> {
    values.iter().try_fold(0_u128, |sum, value| {
        sum.checked_add(*value)
            .ok_or_else(|| "oracle mass overflow".to_owned())
    })
}

fn convolve(left: &[u128], right: &[u128], work: &mut OracleWork) -> Result<Vec<u128>, String> {
    let order = left.len();
    if order == 0 || right.len() != order {
        return Err("oracle convolution dimensions differ".into());
    }
    let mut output = vec![0_u128; order];
    for (i, &x) in left.iter().enumerate().filter(|(_, count)| **count != 0) {
        for (j, &y) in right.iter().enumerate().filter(|(_, count)| **count != 0) {
            work.dp_convolution_products += 1;
            let product = x
                .checked_mul(y)
                .ok_or("oracle convolution product overflow")?;
            let slot = &mut output[(i + j) % order];
            *slot = slot
                .checked_add(product)
                .ok_or("oracle convolution mass overflow")?;
            work.dp_coefficient_additions += 1;
        }
    }
    Ok(output)
}

fn subtree_distribution(
    size: usize,
    shape: TreeShape,
    leaf: &[u128],
    mask: &[bool],
    projective: bool,
    cache: &mut [Option<Vec<u128>>],
    work: &mut OracleWork,
) -> Result<Vec<u128>, String> {
    if size == 1 {
        return Ok(leaf.to_vec());
    }
    if let Some(saved) = &cache[size] {
        return Ok(saved.clone());
    }
    let split = match shape {
        TreeShape::LeftDeep => size - 1,
        TreeShape::Balanced => size / 2,
    };
    let left = subtree_distribution(split, shape, leaf, mask, projective, cache, work)?;
    let right = subtree_distribution(size - split, shape, leaf, mask, projective, cache, work)?;
    let mut result = convolve(&left, &right, work)?;
    for (scalar, count) in result.iter_mut().enumerate() {
        work.dp_mask_visits += 1;
        if !(mask[scalar] || (projective && scalar == 0)) {
            *count = 0;
        }
    }
    cache[size] = Some(result.clone());
    Ok(result)
}

fn root_distribution(
    summands: usize,
    shape: TreeShape,
    leaf: &[u128],
    mask: &[bool],
    projective: bool,
    work: &mut OracleWork,
) -> Result<Vec<u128>, String> {
    let split = match shape {
        TreeShape::LeftDeep => summands - 1,
        TreeShape::Balanced => summands / 2,
    };
    let mut cache = vec![None; summands];
    let left = subtree_distribution(split, shape, leaf, mask, projective, &mut cache, work)?;
    let right = subtree_distribution(
        summands - split,
        shape,
        leaf,
        mask,
        projective,
        &mut cache,
        work,
    )?;
    convolve(&left, &right, work)
}

fn falling(value: usize, length: usize) -> Result<u128, String> {
    if length > value {
        return Ok(0);
    }
    (0..length).try_fold(1_u128, |product, offset| {
        product
            .checked_mul((value - offset) as u128)
            .ok_or_else(|| "falling-factorial overflow".to_owned())
    })
}

/// Exact expectation of ordered tuple mass under a random b-subset of the N
/// nonzero +/- classes. The common denominator is (N)_k, not a density power.
pub fn matched_density_expectation(
    histogram: &[u128],
    classes: usize,
    admitted: usize,
) -> Result<ExactFraction, String> {
    if classes == 0 || admitted > classes || histogram.is_empty() || histogram.len() - 1 > classes {
        return Err("matched-density histogram or class count is invalid".into());
    }
    let k = histogram.len() - 1;
    let denominator = falling(classes, k)?;
    let mut numerator = 0_u128;
    for (distinct, &mass) in histogram.iter().enumerate() {
        let included = falling(admitted, distinct)?;
        let complement = falling(classes - distinct, k - distinct)?;
        let weight = included
            .checked_mul(complement)
            .ok_or("matched-density weight overflow")?;
        let contribution = mass
            .checked_mul(weight)
            .ok_or("matched-density numerator overflow")?;
        numerator = numerator
            .checked_add(contribution)
            .ok_or("matched-density total overflow")?;
    }
    Ok(ExactFraction {
        numerator,
        denominator,
    })
}

#[derive(Default)]
struct EnumPolicy {
    mass: u128,
    rows: BTreeSet<Vec<i64>>,
}

#[derive(Default)]
struct EnumDomain {
    finite: EnumPolicy,
    projective: EnumPolicy,
}

struct TupleEnumerator<'a> {
    order: u64,
    summands: usize,
    shape: TreeShape,
    leaves: &'a [KnownLeaf],
    masks: &'a [Vec<bool>],
    max_tuples: u64,
    max_row_records: usize,
    tuple: Vec<KnownLeaf>,
    row: Vec<i64>,
    finite_histogram: Vec<u128>,
    projective_histogram: Vec<u128>,
    domains: Vec<EnumDomain>,
    work: OracleWork,
}

fn tree_sum(
    tuple: &[KnownLeaf],
    shape: TreeShape,
    order: u64,
    is_root: bool,
    internal: &mut Vec<u64>,
    additions: &mut u64,
) -> u64 {
    if tuple.len() == 1 {
        return tuple[0].scalar;
    }
    let split = match shape {
        TreeShape::LeftDeep => tuple.len() - 1,
        TreeShape::Balanced => tuple.len() / 2,
    };
    let left = tree_sum(&tuple[..split], shape, order, false, internal, additions);
    let right = tree_sum(&tuple[split..], shape, order, false, internal, additions);
    *additions += 1;
    let result = (left + right) % order;
    if !is_root {
        internal.push(result);
    }
    result
}

fn insert_row(
    policy: &mut EnumPolicy,
    row: &[i64],
    max_records: usize,
    work: &mut OracleWork,
) -> Result<(), String> {
    policy.mass = policy
        .mass
        .checked_add(1)
        .ok_or("enumerated mass overflow")?;
    work.row_insert_attempts += 1;
    if !policy.rows.contains(row) {
        if work.peak_row_records >= max_records {
            return Err("domain oracle distinct-row storage budget exhausted".into());
        }
        policy.rows.insert(row.to_vec());
        work.peak_row_records += 1;
        work.coefficient_slots_retained = work
            .peak_row_records
            .checked_mul(row.len())
            .ok_or("oracle row-slot overflow")?;
    }
    Ok(())
}

impl TupleEnumerator<'_> {
    fn visit(&mut self, depth: usize) -> Result<(), String> {
        if self.work.enum_tuple_visits >= self.max_tuples {
            return Ok(());
        }
        if depth == self.summands {
            self.work.enum_tuple_visits += 1;
            let mut internal = Vec::with_capacity(self.summands - 2);
            let root = tree_sum(
                &self.tuple,
                self.shape,
                self.order,
                true,
                &mut internal,
                &mut self.work.internal_scalar_additions,
            );
            if internal.len() != self.summands - 2 {
                return Err("tuple tree produced the wrong internal-node count".into());
            }
            if root == 0 {
                return Ok(());
            }
            self.work.enum_nonzero_roots += 1;
            let finite = internal.iter().all(|&scalar| scalar != 0);
            let mut classes: Vec<_> = internal
                .iter()
                .copied()
                .filter(|&scalar| scalar != 0)
                .map(|scalar| scalar.min(self.order - scalar))
                .collect();
            classes.sort_unstable();
            classes.dedup();
            self.projective_histogram[classes.len()] += 1;
            if finite {
                self.finite_histogram[classes.len()] += 1;
            }
            for (mask, domain) in self.masks.iter().zip(&mut self.domains) {
                let mut admitted = true;
                for &class in &classes {
                    self.work.domain_class_tests += 1;
                    if !mask[class as usize] {
                        admitted = false;
                    }
                }
                if admitted {
                    insert_row(
                        &mut domain.projective,
                        &self.row,
                        self.max_row_records,
                        &mut self.work,
                    )?;
                    if finite {
                        insert_row(
                            &mut domain.finite,
                            &self.row,
                            self.max_row_records,
                            &mut self.work,
                        )?;
                    }
                }
            }
            return Ok(());
        }
        for index in 0..self.leaves.len() {
            if self.work.enum_tuple_visits >= self.max_tuples {
                break;
            }
            let leaf = self.leaves[index];
            self.tuple.push(leaf);
            self.row[leaf.column] += leaf.sign;
            self.visit(depth + 1)?;
            self.row[leaf.column] -= leaf.sign;
            self.tuple.pop();
        }
        Ok(())
    }
}

/// Exact evaluator-only cyclic-group control. Masks must be symmetric under
/// negation and exclude scalar zero. The finite policy forbids internal zero;
/// the projective policy permits it independently of the supplied mask.
///
/// Tuple-budget exhaustion returns an explicitly incomplete report, with no
/// matched-density expectation. Row-storage exhaustion is an error, never a
/// silent truncation. Partial row sets must not be used as a complete row bound.
#[allow(clippy::too_many_arguments)]
pub fn audit_domains(
    order: u64,
    leaves: &[KnownLeaf],
    columns: usize,
    summands: usize,
    shape: TreeShape,
    domains: &[Vec<bool>],
    max_tuples: u64,
    max_row_records: usize,
) -> Result<DomainOracle, String> {
    if !(3..=MAX_ORDER).contains(&order) || order % 2 == 0 {
        return Err("domain oracle requires odd order between 3 and 4096".into());
    }
    if !(3..=5).contains(&summands)
        || leaves.len() > MAX_LEAVES
        || columns > MAX_COLUMNS
        || domains.len() > MAX_DOMAINS
    {
        return Err("domain oracle arity or input exceeds its resource cap".into());
    }
    if max_tuples > MAX_TUPLES || max_row_records > MAX_ROW_RECORDS {
        return Err("domain oracle tuple or row budget exceeds its resource cap".into());
    }
    let mut by_scalar = BTreeMap::new();
    let mut positive = vec![None; columns];
    let mut negative = vec![None; columns];
    for &leaf in leaves {
        if leaf.scalar == 0
            || leaf.scalar >= order
            || leaf.column >= columns
            || ![-1, 1].contains(&leaf.sign)
            || by_scalar.insert(leaf.scalar, leaf).is_some()
        {
            return Err(
                "known leaves must have distinct canonical nonzero scalars and valid columns/signs"
                    .into(),
            );
        }
        let slot = if leaf.sign == 1 {
            &mut positive[leaf.column]
        } else {
            &mut negative[leaf.column]
        };
        if slot.replace(leaf.scalar).is_some() {
            return Err("a known-leaf column has duplicate sign labels".into());
        }
    }
    for (plus, minus) in positive.iter().zip(&negative) {
        match (plus, minus) {
            (Some(x), Some(y)) if (x + y) % order == 0 => {}
            (None, None) => {}
            _ => return Err("known-leaf columns must contain an opposite signed pair".into()),
        }
    }
    let classes = ((order - 1) / 2) as usize;
    let mut admitted_classes = Vec::new();
    for mask in domains {
        if mask.len() != order as usize
            || mask[0]
            || (1..order).any(|scalar| mask[scalar as usize] != mask[(order - scalar) as usize])
        {
            return Err(
                "domain masks must have canonical length, exclude zero, and preserve +/- classes"
                    .into(),
            );
        }
        admitted_classes.push((1..=classes).filter(|&class| mask[class]).count());
    }
    let possible_tuples = (leaves.len() as u64)
        .checked_pow(summands as u32)
        .ok_or("oracle tuple-count overflow")?;
    let mut leaf_distribution = vec![0_u128; order as usize];
    for leaf in leaves {
        leaf_distribution[leaf.scalar as usize] += 1;
    }
    let full_mask: Vec<_> = (0..order).map(|scalar| scalar != 0).collect();
    let mut work = OracleWork::default();
    let unrestricted = root_distribution(
        summands,
        shape,
        &leaf_distribution,
        &full_mask,
        true,
        &mut work,
    )?;
    let full_finite = root_distribution(
        summands,
        shape,
        &leaf_distribution,
        &full_mask,
        false,
        &mut work,
    )?;
    let all_nonzero_mass = checked_sum(&unrestricted[1..])?;
    let full_finite_mass = checked_sum(&full_finite[1..])?;
    let mut distributions = Vec::new();
    for mask in domains {
        distributions.push((
            root_distribution(summands, shape, &leaf_distribution, mask, false, &mut work)?,
            root_distribution(summands, shape, &leaf_distribution, mask, true, &mut work)?,
        ));
    }
    let k = (summands - 2).min(classes);
    let mut enumerator = TupleEnumerator {
        order,
        summands,
        shape,
        leaves,
        masks: domains,
        max_tuples,
        max_row_records,
        tuple: Vec::with_capacity(summands),
        row: vec![0_i64; columns],
        finite_histogram: vec![0; k + 1],
        projective_histogram: vec![0; k + 1],
        domains: (0..domains.len()).map(|_| EnumDomain::default()).collect(),
        work,
    };
    enumerator.visit(0)?;
    let complete = enumerator.work.enum_tuple_visits == possible_tuples;
    if complete
        && (checked_sum(&enumerator.projective_histogram)? != all_nonzero_mass
            || checked_sum(&enumerator.finite_histogram)? != full_finite_mass)
    {
        return Err("full-mask DP and distinct-class tuple histograms disagree".into());
    }
    let mut output_domains = Vec::new();
    for ((index, (finite_distribution, projective_distribution)), enumerated) in distributions
        .into_iter()
        .enumerate()
        .zip(enumerator.domains)
    {
        let finite_mass = checked_sum(&finite_distribution[1..])?;
        let projective_mass = checked_sum(&projective_distribution[1..])?;
        if enumerated.finite.mass > finite_mass
            || enumerated.projective.mass > projective_mass
            || (complete
                && (enumerated.finite.mass != finite_mass
                    || enumerated.projective.mass != projective_mass))
        {
            return Err("domain DP and tuple enumeration masses disagree".into());
        }
        let finite_expectation = if complete {
            Some(matched_density_expectation(
                &enumerator.finite_histogram,
                classes,
                admitted_classes[index],
            )?)
        } else {
            None
        };
        let projective_expectation = if complete {
            Some(matched_density_expectation(
                &enumerator.projective_histogram,
                classes,
                admitted_classes[index],
            )?)
        } else {
            None
        };
        output_domains.push(DomainResult {
            admitted_classes: admitted_classes[index],
            finite: DomainPolicy {
                distribution: finite_distribution,
                nonzero_mass: finite_mass,
                enumerated_nonzero_mass: enumerated.finite.mass,
                rows: enumerated.finite.rows.into_iter().collect(),
                matched_density: finite_expectation,
            },
            projective: DomainPolicy {
                distribution: projective_distribution,
                nonzero_mass: projective_mass,
                enumerated_nonzero_mass: enumerated.projective.mass,
                rows: enumerated.projective.rows.into_iter().collect(),
                matched_density: projective_expectation,
            },
        });
    }
    Ok(DomainOracle {
        order,
        summands,
        shape,
        possible_tuples,
        enumerated_tuples: enumerator.work.enum_tuple_visits,
        complete,
        all_nonzero_mass,
        finite_histogram: enumerator.finite_histogram,
        projective_histogram: enumerator.projective_histogram,
        domains: output_domains,
        work: enumerator.work,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn leaves() -> Vec<KnownLeaf> {
        vec![
            KnownLeaf {
                scalar: 1,
                column: 0,
                sign: 1,
            },
            KnownLeaf {
                scalar: 6,
                column: 0,
                sign: -1,
            },
            KnownLeaf {
                scalar: 2,
                column: 1,
                sign: 1,
            },
            KnownLeaf {
                scalar: 5,
                column: 1,
                sign: -1,
            },
        ]
    }

    fn mask(order: u64, classes: &[usize]) -> Vec<bool> {
        let mut mask = vec![false; order as usize];
        for &class in classes {
            mask[class] = true;
            mask[order as usize - class] = true;
        }
        mask
    }

    #[test]
    fn every_target_distribution_matches_direct_three_leaf_enumeration() {
        let leaves = leaves();
        let domains = [mask(7, &[1]), mask(7, &[1, 2, 3])];
        let report = audit_domains(
            7,
            &leaves,
            2,
            3,
            TreeShape::LeftDeep,
            &domains,
            MAX_TUPLES,
            10_000,
        )
        .unwrap();
        assert!(report.complete);
        assert_eq!(report.enumerated_tuples, 64);
        for (domain_index, mask) in domains.iter().enumerate() {
            let mut finite = vec![0_u128; 7];
            let mut projective = vec![0_u128; 7];
            for x in &leaves {
                for y in &leaves {
                    for z in &leaves {
                        let partial = (x.scalar + y.scalar) % 7;
                        let root = ((partial + z.scalar) % 7) as usize;
                        if mask[partial as usize] {
                            finite[root] += 1;
                            projective[root] += 1;
                        } else if partial == 0 {
                            projective[root] += 1;
                        }
                    }
                }
            }
            assert_eq!(report.domains[domain_index].finite.distribution, finite);
            assert_eq!(
                report.domains[domain_index].projective.distribution,
                projective
            );
        }
        assert_eq!(report.projective_histogram[0], 16);
        assert_eq!(report.finite_histogram[0], 0);
        assert_eq!(
            report.domains[1].projective.nonzero_mass,
            report.all_nonzero_mass
        );
    }

    #[test]
    fn matched_density_is_exact_across_all_same_size_masks_and_repeated_classes() {
        let leaves = leaves();
        for shape in [TreeShape::LeftDeep, TreeShape::Balanced] {
            for admitted in 0..=3 {
                let subsets: Vec<_> = (0_u8..8)
                    .filter(|bits| bits.count_ones() as usize == admitted)
                    .map(|bits| {
                        let classes: Vec<_> = (1..=3)
                            .filter(|class| bits & (1 << (class - 1)) != 0)
                            .collect();
                        mask(7, &classes)
                    })
                    .collect();
                let report =
                    audit_domains(7, &leaves, 2, 5, shape, &subsets, MAX_TUPLES, 100_000).unwrap();
                let finite_total: u128 = report
                    .domains
                    .iter()
                    .map(|domain| domain.finite.nonzero_mass)
                    .sum();
                let projective_total: u128 = report
                    .domains
                    .iter()
                    .map(|domain| domain.projective.nonzero_mass)
                    .sum();
                let ef = report.domains[0].finite.matched_density.as_ref().unwrap();
                let ep = report.domains[0]
                    .projective
                    .matched_density
                    .as_ref()
                    .unwrap();
                assert_eq!(
                    ef.numerator * (subsets.len() as u128),
                    finite_total * ef.denominator
                );
                assert_eq!(
                    ep.numerator * (subsets.len() as u128),
                    projective_total * ep.denominator
                );
                assert_eq!(ef.denominator, 6);
                assert!(report.projective_histogram[1] > 0);
                if admitted == 3 {
                    assert_eq!(ep.numerator, report.all_nonzero_mass * ep.denominator);
                    assert_eq!(
                        ef.numerator,
                        checked_sum(&report.finite_histogram).unwrap() * ef.denominator
                    );
                }
            }
        }
    }

    #[test]
    fn row_root_is_unique_and_zero_root_tuples_do_not_enter_rows_or_mass() {
        let leaves = leaves();
        let report = audit_domains(
            7,
            &leaves,
            2,
            4,
            TreeShape::Balanced,
            &[mask(7, &[1, 2, 3])],
            MAX_TUPLES,
            100_000,
        )
        .unwrap();
        for policy in [&report.domains[0].finite, &report.domains[0].projective] {
            for row in &policy.rows {
                let root = (row[0] + 2 * row[1]).rem_euclid(7);
                assert_ne!(root, 0);
                assert!(policy.distribution[root as usize] > 0);
            }
        }
        assert!(report.all_nonzero_mass < 256);
        assert!(report.projective_histogram[1] > 0);
    }

    #[test]
    fn zero_base_and_small_class_space_are_handled_without_invalid_fractions() {
        let empty =
            audit_domains(7, &[], 0, 5, TreeShape::Balanced, &[mask(7, &[1])], 0, 0).unwrap();
        assert!(empty.complete);
        assert_eq!(empty.all_nonzero_mass, 0);
        assert_eq!(
            empty.domains[0]
                .finite
                .matched_density
                .as_ref()
                .unwrap()
                .numerator,
            0
        );
        assert!(empty.domains[0].finite.rows.is_empty());
        let tiny = vec![
            KnownLeaf {
                scalar: 1,
                column: 0,
                sign: 1,
            },
            KnownLeaf {
                scalar: 2,
                column: 0,
                sign: -1,
            },
        ];
        let report = audit_domains(
            3,
            &tiny,
            1,
            5,
            TreeShape::LeftDeep,
            &[mask(3, &[1])],
            MAX_TUPLES,
            1000,
        )
        .unwrap();
        assert_eq!(report.finite_histogram.len(), 2);
        assert_eq!(
            report.domains[0]
                .finite
                .matched_density
                .as_ref()
                .unwrap()
                .denominator,
            1
        );
    }

    #[test]
    fn truncation_is_visible_and_storage_exhaustion_never_silently_truncates_rows() {
        let leaves = leaves();
        let domains = [mask(7, &[1, 2, 3])];
        let truncated =
            audit_domains(7, &leaves, 2, 5, TreeShape::Balanced, &domains, 3, 100_000).unwrap();
        assert!(!truncated.complete);
        assert_eq!(truncated.enumerated_tuples, 3);
        assert_eq!(truncated.possible_tuples, 1024);
        assert!(truncated.domains[0].projective.matched_density.is_none());
        assert!(audit_domains(
            7,
            &leaves,
            2,
            3,
            TreeShape::LeftDeep,
            &domains,
            MAX_TUPLES,
            0
        )
        .unwrap_err()
        .contains("storage budget"));
    }

    #[test]
    fn malformed_masks_and_inconsistent_leaf_labels_are_rejected() {
        let leaves = leaves();
        assert!(audit_domains(8, &leaves, 2, 3, TreeShape::Balanced, &[], 1, 1).is_err());
        let mut asym = mask(7, &[1]);
        asym[6] = false;
        assert!(audit_domains(7, &leaves, 2, 3, TreeShape::Balanced, &[asym], 1, 1).is_err());
        let mut identity = mask(7, &[1]);
        identity[0] = true;
        assert!(audit_domains(7, &leaves, 2, 3, TreeShape::Balanced, &[identity], 1, 1).is_err());
        let mut bad = leaves.clone();
        bad[1].scalar = 5;
        assert!(audit_domains(7, &bad, 2, 3, TreeShape::Balanced, &[], 1, 1).is_err());
        let mut bad = leaves;
        bad[1].sign = 1;
        assert!(audit_domains(7, &bad, 2, 3, TreeShape::Balanced, &[], 1, 1).is_err());
        assert!(matched_density_expectation(&[1, 2], 1, 2).is_err());
    }
}

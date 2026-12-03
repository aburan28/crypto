//! Frozen finite controls. Known scalars occur only in the evaluator and never
//! enter `profile_relations_with_domains`.
use std::collections::BTreeMap;

use interval_hint_decoder::curve::{field_multiplication_count, Curve, Point};
use rational_height_relations::domain_oracle::{audit_domains, KnownLeaf, TreeShape};
use rational_height_relations::factor_base;
use rational_height_relations::profile::{
    profile_relations_with_domains, summarize_relation_rows, IntermediateDomain, RankWork,
};
use rational_height_relations::rational::ArithmeticStats;

const GAMMAS: [(u32, u32); 4] = [(1, 2), (2, 3), (4, 5), (1, 1)];
const MAX_TUPLES: u64 = 3_000_000;
const MAX_ROW_RECORDS: usize = 1_000_000;

fn ceil_power(prime: u64, numerator: u32, denominator: u32) -> Result<u64, String> {
    if denominator == 0 || numerator > denominator || prime < 3 {
        return Err("unsupported centered-band exponent".into());
    }
    let target = u128::from(prime)
        .checked_pow(numerator)
        .ok_or("centered-band power overflow")?;
    let mut low = 1;
    let mut high = prime;
    while low < high {
        let middle = low + (high - low) / 2;
        let power = u128::from(middle)
            .checked_pow(denominator)
            .ok_or("centered-band comparison overflow")?;
        if power >= target {
            high = middle;
        } else {
            low = middle + 1;
        }
    }
    Ok(low)
}

fn row_root(row: &[i64], canonical_labels: &[u64], order: u64) -> Result<u64, String> {
    if row.len() != canonical_labels.len() {
        return Err("row and canonical label dimensions disagree".into());
    }
    let mut root = 0_u128;
    for (&coefficient, &scalar) in row.iter().zip(canonical_labels) {
        let residue = coefficient.rem_euclid(order as i64) as u128;
        root = (root + residue * u128::from(scalar)) % u128::from(order);
    }
    Ok(root as u64)
}

fn expected_target_bound(columns: usize, order: u64, mass: usize) -> String {
    if columns == 0 {
        "unavailable_empty_base".into()
    } else if mass == 0 {
        "impossible_zero_row_mass".into()
    } else {
        format!(
            "{}/{}",
            columns as u128 * u128::from(order - 1),
            2 * mass as u128
        )
    }
}

fn per_root_rank_mass(
    curve: &Curve,
    rows_by_root: &BTreeMap<u64, Vec<Vec<i64>>>,
    columns: usize,
) -> Result<(usize, RankWork), String> {
    let mut mass = 0;
    let mut work = RankWork::default();
    for (&root, rows) in rows_by_root {
        if root == 0 || root >= curve.order() {
            return Err("rank mass requires canonical nonidentity roots".into());
        }
        let summary = summarize_relation_rows(curve, rows, columns)?;
        mass += summary.rank;
        work.rows_processed += summary.work.rows_processed;
        work.pivot_inversions += summary.work.pivot_inversions;
        work.modular_multiplications += summary.work.modular_multiplications;
        work.field_subtractions += summary.work.field_subtractions;
    }
    Ok((mass, work))
}

fn audit() -> Result<(), String> {
    println!("scope=finite_centered_domain_audit solver_speedup_claim=false fields=101,509,1009 leaf_heights=2,3 summands=3,4,5 targets=floor_i_n_over_9 gammas=1/2,2/3,4/5,1 prefix_cap=1000000 tuple_cap={MAX_TUPLES} oracle_row_record_cap={MAX_ROW_RECORDS}");
    println!("oracle_scope=known_scalar_evaluator_only coordinate_solver_access=curve_base_target_coordinates random_mask=shared_uniform_b_subset_of_nonzero_group_abscissa_classes random_baseline_applies_to=ordered_tuples_not_distinct_rows_or_rank target_bound=necessary_full_column_rank_policy_c_1/2 machine_cost_claim=false");
    let fixtures = [
        (101, 6, 9, 83, 0, 3),
        (509, 2, 10, 479, 3, 68),
        (1009, 4, 10, 1069, 0, 162),
    ];
    let mut target_cases = 0_u64;
    let mut target_relations = 0_u128;
    let mut all_root_cases = 0_u64;
    let mut rank_deficient = 0_u64;
    let mut above_random = 0_u64;
    let mut equal_random = 0_u64;
    let mut below_random = 0_u64;
    for (p, a, b, n, gx, gy) in fixtures {
        let started = field_multiplication_count();
        let curve = Curve::new(p, a, b, n, Point::Affine { x: gx, y: gy })?;
        println!("fixture field={p} a={a} b={b} order={n} generator_x={gx} generator_y={gy} constructor_field_muls={}", field_multiplication_count() - started);
        let started = field_multiplication_count();
        let mut points = Vec::with_capacity(n as usize);
        let mut labels = BTreeMap::new();
        let mut point = Point::Infinity;
        for scalar in 0..n {
            points.push(point);
            if labels.insert(point, scalar).is_some() {
                return Err("evaluator table repeated before its claimed order".into());
            }
            point = curve.add(point, curve.generator());
        }
        if point != Point::Infinity {
            return Err("evaluator table failed to close".into());
        }
        println!("oracle_table field={p} group_additions={n} curve_field_muls={} scope=outside_coordinate_finder", field_multiplication_count() - started);
        let bands = GAMMAS
            .iter()
            .map(|&(num, den)| ceil_power(p, num, den).map(|width| (width - 1) / 2))
            .collect::<Result<Vec<_>, _>>()?;
        let domains = bands
            .iter()
            .map(|&radius| IntermediateDomain::CenteredX(radius))
            .collect::<Vec<_>>();
        let masks = bands
            .iter()
            .map(|&radius| {
                points
                    .iter()
                    .map(|&member| match member {
                        Point::Infinity => false,
                        Point::Affine { x, .. } => x.min(p - x) <= radius,
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        for (index, &radius) in bands.iter().enumerate() {
            let admitted_points = masks[index].iter().filter(|&&allowed| allowed).count();
            if admitted_points % 2 != 0 {
                return Err("centered mask has odd nonzero point cardinality".into());
            }
            println!("band field={p} gamma={}/{} radius={radius} actual_field_width={} admitted_group_points={admitted_points} admitted_group_classes={} total_group_classes={}", GAMMAS[index].0, GAMMAS[index].1, 2 * radius + 1, admitted_points / 2, (n - 1) / 2);
        }
        for height in [2, 3] {
            let started = field_multiplication_count();
            let mut setup = ArithmeticStats::default();
            let base = factor_base::build(&curve, a, b, height, &mut setup)?;
            println!("base field={p} H={height} columns={} signed_points={} raw_residues={} curve_field_muls={} arithmetic={setup:?} abscissas={:?}", base.abscissas.len(), base.points.len(), base.raw_residue_count, field_multiplication_count() - started, base.abscissas);
            let known_leaves = base
                .points
                .iter()
                .map(|entry| {
                    Ok(KnownLeaf {
                        scalar: *labels
                            .get(&entry.point)
                            .ok_or("base point missing from evaluator")?,
                        column: entry.column,
                        sign: entry.sign,
                    })
                })
                .collect::<Result<Vec<_>, String>>()?;
            let mut canonical_labels = vec![0; base.abscissas.len()];
            for entry in &known_leaves {
                if entry.sign == 1 {
                    canonical_labels[entry.column] = entry.scalar;
                }
            }
            if canonical_labels.contains(&0) {
                return Err("missing canonical positive orientation".into());
            }
            for m in 3..=5 {
                let mut oracles = Vec::new();
                for shape in [TreeShape::LeftDeep, TreeShape::Balanced] {
                    oracles.push(audit_domains(
                        n,
                        &known_leaves,
                        base.abscissas.len(),
                        m,
                        shape,
                        &masks,
                        MAX_TUPLES,
                        MAX_ROW_RECORDS,
                    )?);
                }
                for (shape, report) in oracles.iter().enumerate() {
                    if !report.complete {
                        return Err(format!("incomplete evaluator field={p} H={height} m={m} shape={shape} enumerated={} possible={} work={:?}", report.enumerated_tuples, report.possible_tuples, report.work));
                    }
                }
                if oracles[0].all_nonzero_mass != oracles[1].all_nonzero_mass {
                    return Err("inconsistent full-tuple evaluator".into());
                }
                for (tree_index, oracle) in oracles.iter().enumerate() {
                    println!("oracle_work field={p} H={height} m={m} shape={tree_index} complete={} possible_tuples={} enumerated_tuples={} all_nonzero_mass={} finite_histogram={:?} projective_histogram={:?} work={:?}", oracle.complete, oracle.possible_tuples, oracle.enumerated_tuples, oracle.all_nonzero_mass, oracle.finite_histogram, oracle.projective_histogram, oracle.work);
                    for (domain_index, result) in oracle.domains.iter().enumerate() {
                        for (policy_index, policy) in
                            [&result.finite, &result.projective].iter().enumerate()
                        {
                            if policy.nonzero_mass != policy.enumerated_nonzero_mass
                                || policy.rows.len() as u128 > policy.nonzero_mass
                            {
                                return Err("DP/tuple/row-mass consistency failure".into());
                            }
                            let mut rows_at_root = vec![0_u128; n as usize];
                            let mut grouped_rows = BTreeMap::<u64, Vec<Vec<i64>>>::new();
                            for row in &policy.rows {
                                let root = row_root(row, &canonical_labels, n)?;
                                if root == 0 {
                                    return Err("global nonzero-root row has identity root".into());
                                }
                                rows_at_root[root as usize] += 1;
                                grouped_rows.entry(root).or_default().push(row.clone());
                            }
                            if rows_at_root
                                .iter()
                                .zip(&policy.distribution)
                                .any(|(&rows, &mass)| rows > mass)
                            {
                                return Err("distinct rows exceed ordered mass at a root".into());
                            }
                            let rows = summarize_relation_rows(
                                &curve,
                                &policy.rows,
                                base.abscissas.len(),
                            )?;
                            let (rank_mass, per_root_work) =
                                per_root_rank_mass(&curve, &grouped_rows, base.abscissas.len())?;
                            if rank_mass > rows.distinct_rows {
                                return Err("per-root rank mass exceeds distinct row mass".into());
                            }
                            if rows.distinct_rows != policy.rows.len() {
                                return Err("global row set contains duplicates".into());
                            }
                            let fraction = policy
                                .matched_density
                                .as_ref()
                                .ok_or("complete oracle lacks random-mask baseline")?;
                            let actual_scaled = policy
                                .nonzero_mass
                                .checked_mul(fraction.denominator)
                                .ok_or("matched-density comparison overflow")?;
                            let comparison = match actual_scaled.cmp(&fraction.numerator) {
                                std::cmp::Ordering::Greater => {
                                    above_random += 1;
                                    "above"
                                }
                                std::cmp::Ordering::Equal => {
                                    equal_random += 1;
                                    "equal"
                                }
                                std::cmp::Ordering::Less => {
                                    below_random += 1;
                                    "below"
                                }
                            };
                            all_root_cases += 1;
                            let full_rank_status = if base.abscissas.is_empty() {
                                "unavailable_empty_base"
                            } else if rows.rank < base.abscissas.len() {
                                rank_deficient += 1;
                                "impossible_global_rank_deficit"
                            } else {
                                "not_ruled_out_by_rank"
                            };
                            println!("all_roots field={p} H={height} m={m} shape={tree_index} policy={policy_index} gamma={}/{} radius={} group_classes={} mass={} distinct_rows={} rank={} columns={} random_ordered_num={} random_ordered_den={} versus_random={comparison} expected_target_lower_bound_c_half={} full_column_policy={full_rank_status} rank_work={:?}", GAMMAS[domain_index].0, GAMMAS[domain_index].1, bands[domain_index], result.admitted_classes, policy.nonzero_mass, rows.distinct_rows, rows.rank, base.abscissas.len(), fraction.numerator, fraction.denominator, expected_target_bound(base.abscissas.len(), n, rows.distinct_rows), rows.work);
                            println!("per_root_rank field={p} H={height} m={m} shape={tree_index} policy={policy_index} gamma={}/{} rank_mass={rank_mass} represented_nonzero_roots={} expected_target_lower_bound_c_half={} rank_work={per_root_work:?} grouped_row_copy_records={} grouped_coefficient_slots={}", GAMMAS[domain_index].0, GAMMAS[domain_index].1, grouped_rows.len(), expected_target_bound(base.abscissas.len(), n, rank_mass), policy.rows.len(), policy.rows.len() * base.abscissas.len());
                        }
                    }
                }
                let mut pooled = vec![vec![(Vec::new(), Vec::new()); domains.len()]; 2];
                for index in 1..=8 {
                    let scalar = index * n / 9;
                    let started = field_multiplication_count();
                    let target = curve.mul(scalar, curve.generator());
                    let target_muls = field_multiplication_count() - started;
                    let started = field_multiplication_count();
                    let profile = profile_relations_with_domains(
                        &curve, &base, target, m, 1_000_000, &domains,
                    )?;
                    let profile_muls = field_multiplication_count() - started;
                    if !profile.complete || profile.work.accepted_but_unlisted != 0 {
                        return Err(
                            "coordinate relation profile incomplete or omitted a leaf".into()
                        );
                    }
                    // The unrestricted distributions agree for both trees;
                    // the final centered domain admits every finite point.
                    let expected_all = oracles[0]
                        .domains
                        .last()
                        .ok_or("missing full domain")?
                        .projective
                        .distribution[scalar as usize];
                    if u128::from(profile.ordered_relations) != expected_all {
                        return Err("coordinate total differs from evaluator distribution".into());
                    }
                    for row in &profile.all_rows.rows {
                        if row_root(row, &canonical_labels, n)? != scalar {
                            return Err("coordinate row does not reconstruct its root".into());
                        }
                    }
                    target_cases += 1;
                    target_relations += u128::from(profile.ordered_relations);
                    println!("case field={p} H={height} m={m} target={scalar} complete={} prefixes={} failed_prefixes={} relations={} rank={} target_curve_field_muls={target_muls} finder_and_profile_curve_field_muls={profile_muls} work={:?} all_row_work={:?}", profile.complete, profile.prefixes, profile.failed_prefixes, profile.ordered_relations, profile.all_rows.rank, profile.work, profile.all_rows.work);
                    println!(
                        "witness field={p} H={height} m={m} target={scalar} points={:?}",
                        profile.first_relation
                    );
                    for (tree_index, tree) in
                        [&profile.left_deep, &profile.balanced].iter().enumerate()
                    {
                        println!("tree_work field={p} H={height} m={m} target={scalar} shape={tree_index} centered_x_tests={} relations_with_infinity={} infinity_nodes={} finite_nodes={}", tree.centered_x_tests, tree.relations_with_infinity, tree.infinity_nodes, tree.finite_nodes);
                        for (domain_index, cutoff) in tree.cutoffs.iter().enumerate() {
                            let oracle = &oracles[tree_index].domains[domain_index];
                            if u128::from(cutoff.finite_only_ordered)
                                != oracle.finite.distribution[scalar as usize]
                                || u128::from(cutoff.projective_ordered)
                                    != oracle.projective.distribution[scalar as usize]
                            {
                                return Err(format!("coordinate/DP cutoff disagreement field={p} H={height} m={m} target={scalar} shape={tree_index} band={domain_index}"));
                            }
                            pooled[tree_index][domain_index]
                                .0
                                .extend(cutoff.finite_only_rows.rows.iter().cloned());
                            pooled[tree_index][domain_index]
                                .1
                                .extend(cutoff.projective_rows.rows.iter().cloned());
                            println!("target_domain field={p} H={height} m={m} target={scalar} shape={tree_index} gamma={}/{} radius={} finite_mass={} projective_mass={} finite_rows={} finite_rank={} projective_rows={} projective_rank={} finite_row_work={:?} projective_row_work={:?}", GAMMAS[domain_index].0, GAMMAS[domain_index].1, bands[domain_index], cutoff.finite_only_ordered, cutoff.projective_ordered, cutoff.finite_only_rows.distinct_rows, cutoff.finite_only_rows.rank, cutoff.projective_rows.distinct_rows, cutoff.projective_rows.rank, cutoff.finite_only_rows.work, cutoff.projective_rows.work);
                        }
                    }
                }
                for (tree_index, by_domain) in pooled.into_iter().enumerate() {
                    for (domain_index, (finite_rows, projective_rows)) in
                        by_domain.into_iter().enumerate()
                    {
                        let finite =
                            summarize_relation_rows(&curve, &finite_rows, base.abscissas.len())?;
                        let projective = summarize_relation_rows(
                            &curve,
                            &projective_rows,
                            base.abscissas.len(),
                        )?;
                        println!("pooled_eight field={p} H={height} m={m} shape={tree_index} gamma={}/{} finite_rows={} finite_rank={} projective_rows={} projective_rank={} finite_row_work={:?} projective_row_work={:?}", GAMMAS[domain_index].0, GAMMAS[domain_index].1, finite.distinct_rows, finite.rank, projective.distinct_rows, projective.rank, finite.work, projective.work);
                    }
                }
            }
        }
    }
    println!("summary target_cases={target_cases} target_relations={target_relations} all_root_policy_cases={all_root_cases} rank_deficient_positive_base={rank_deficient} ordered_above_random={above_random} ordered_equal_random={equal_random} ordered_below_random={below_random}");
    Ok(())
}

fn main() {
    if std::env::args().len() != 1 {
        eprintln!("usage: centered-domain-audit");
        std::process::exit(2);
    }
    if let Err(error) = audit() {
        eprintln!("centered-domain-audit: {error}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frozen_band_rounding_uses_integer_powers() {
        assert_eq!(ceil_power(101, 1, 2).unwrap(), 11);
        assert_eq!(ceil_power(509, 1, 2).unwrap(), 23);
        assert_eq!(ceil_power(1009, 1, 2).unwrap(), 32);
        for p in [101, 509, 1009] {
            for (num, den) in GAMMAS {
                let value = ceil_power(p, num, den).unwrap();
                assert!(u128::from(value).pow(den) >= u128::from(p).pow(num));
                assert!(u128::from(value - 1).pow(den) < u128::from(p).pow(num));
            }
        }
    }

    #[test]
    fn row_budget_empty_cases_and_unique_root_are_explicit() {
        assert_eq!(expected_target_bound(0, 83, 0), "unavailable_empty_base");
        assert_eq!(expected_target_bound(2, 83, 0), "impossible_zero_row_mass");
        assert_eq!(expected_target_bound(2, 83, 4), "164/8");
        assert_eq!(row_root(&[2, -1], &[5, 11], 83).unwrap(), 82);
    }

    #[test]
    fn rank_mass_deduplicates_dependence_within_each_root() {
        let curve = Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 }).unwrap();
        let rows = vec![vec![1, 0], vec![-1, 1], vec![-3, 2], vec![2, 0]];
        let mut grouped = BTreeMap::<u64, Vec<Vec<i64>>>::new();
        for row in rows {
            let root = row_root(&row, &[1, 2], 83).unwrap();
            grouped.entry(root).or_default().push(row);
        }
        let (mass, work) = per_root_rank_mass(&curve, &grouped, 2).unwrap();
        assert_eq!(grouped.len(), 2);
        assert_eq!(mass, 3); // rank two at root1, rank one at root2.
        assert_eq!(work.rows_processed, 4);
        grouped.insert(0, vec![vec![0, 0]]);
        assert!(per_root_rank_mass(&curve, &grouped, 2).is_err());
    }
}

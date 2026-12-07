use std::collections::BTreeMap;

use interval_hint_decoder::curve::{field_multiplication_count, Curve, Point};
use rational_height_relations::factor_base;
use rational_height_relations::profile::{profile_relations, summarize_relation_rows};
use rational_height_relations::rational::{ArithmeticStats, RationalHeight};

#[derive(Default, Debug)]
struct OracleWork {
    convolution_products: u64,
    mask_reconstruction: ArithmeticStats,
}

#[derive(Default, Debug)]
struct RetentionSummary {
    ordered: u128,
    finite_ordered: u128,
    projective_ordered: u128,
    cases_with_relations: u64,
    cases_losing_finite_rank: u64,
    cases_losing_projective_rank: u64,
    cases_without_finite_relations: u64,
    cases_without_projective_relations: u64,
}

fn convolve(left: &[u128], right: &[u128], work: &mut OracleWork) -> Result<Vec<u128>, String> {
    if left.len() != right.len() || left.is_empty() {
        return Err("oracle convolution dimensions do not match".into());
    }
    let n = left.len();
    let mut result = vec![0_u128; n];
    for (i, &x) in left.iter().enumerate().filter(|(_, x)| **x != 0) {
        for (j, &y) in right.iter().enumerate().filter(|(_, y)| **y != 0) {
            work.convolution_products += 1;
            let product = x.checked_mul(y).ok_or("oracle count product overflow")?;
            let slot = &mut result[(i + j) % n];
            *slot = slot
                .checked_add(product)
                .ok_or("oracle count sum overflow")?;
        }
    }
    Ok(result)
}

fn subtree_distribution(
    leaves: usize,
    balanced: bool,
    leaf: &[u128],
    mask: &[bool],
    cache: &mut [Option<Vec<u128>>],
    work: &mut OracleWork,
) -> Result<Vec<u128>, String> {
    if leaves == 1 {
        return Ok(leaf.to_vec());
    }
    if let Some(saved) = &cache[leaves] {
        return Ok(saved.clone());
    }
    let split = if balanced { leaves / 2 } else { leaves - 1 };
    let left = subtree_distribution(split, balanced, leaf, mask, cache, work)?;
    let right = subtree_distribution(leaves - split, balanced, leaf, mask, cache, work)?;
    let mut result = convolve(&left, &right, work)?;
    for (count, &allowed) in result.iter_mut().zip(mask) {
        if !allowed {
            *count = 0;
        }
    }
    cache[leaves] = Some(result.clone());
    Ok(result)
}

/// Known-scalar oracle only: all nonroot internal nodes satisfy mask.
fn filtered_distribution(
    leaves: usize,
    balanced: bool,
    leaf: &[u128],
    mask: &[bool],
    work: &mut OracleWork,
) -> Result<Vec<u128>, String> {
    let mut cache = vec![None; leaves];
    let split = if balanced { leaves / 2 } else { leaves - 1 };
    let left = subtree_distribution(split, balanced, leaf, mask, &mut cache, work)?;
    let right = subtree_distribution(leaves - split, balanced, leaf, mask, &mut cache, work)?;
    convolve(&left, &right, work)
}

fn audit() -> Result<(), String> {
    println!("scope=finite_relation_and_height_audit solver_speedup_claim=false prefix_budget_per_case=1000000 fields=101,509,1009 leaf_heights=2,3 summands=3,4,5 targets=floor_i_n_over_9 intermediate_cutoffs=H,2H");
    println!("oracle_scope=known_scalar_convolution_only solver_input=target_coordinates fraction_domain=signed_primitive infinity_leaves=excluded");
    let fixtures = [
        (101, 6, 9, 83, 0, 3),
        (509, 2, 10, 479, 3, 68),
        (1009, 4, 10, 1069, 0, 162),
    ];
    let mut cases = 0_u64;
    let mut no_relation_cases = 0_u64;
    let mut truncated_cases = 0_u64;
    let mut ordered_relations = 0_u128;
    let mut summaries = BTreeMap::<(usize, usize, usize), RetentionSummary>::new();
    for (p, a, b, n, gx, gy) in fixtures {
        let before = field_multiplication_count();
        let curve = Curve::new(p, a, b, n, Point::Affine { x: gx, y: gy })?;
        println!("fixture field={p} a={a} b={b} order={n} generator_x={gx} generator_y={gy} constructor_field_muls={}", field_multiplication_count() - before);

        // This full-group table is an independent finite oracle, never an
        // input to the coordinate-only relation finder.
        let oracle_started = field_multiplication_count();
        let mut points = Vec::with_capacity(n as usize);
        let mut logs = BTreeMap::new();
        let mut point = Point::Infinity;
        for scalar in 0..n {
            points.push(point);
            if logs.insert(point, scalar).is_some() {
                return Err("oracle generator repeated before its claimed order".into());
            }
            point = curve.add(point, curve.generator());
        }
        if point != Point::Infinity {
            return Err("oracle generator failed to close".into());
        }
        println!("oracle_table field={p} entries={n} group_additions={n} field_muls={} scope=outside_coordinate_finder", field_multiplication_count() - oracle_started);

        for height in [2, 3] {
            let setup_started = field_multiplication_count();
            let mut setup_arithmetic = ArithmeticStats::default();
            let base = factor_base::build(&curve, a, b, height, &mut setup_arithmetic)?;
            let setup_curve_muls = field_multiplication_count() - setup_started;
            println!("base field={p} height={height} raw_residues={} columns={} signed_points={} curve_field_muls={setup_curve_muls} arithmetic={setup_arithmetic:?} abscissas={:?}", base.raw_residue_count, base.abscissas.len(), base.points.len(), base.abscissas);
            let mut leaf_distribution = vec![0_u128; n as usize];
            for entry in &base.points {
                let scalar = *logs
                    .get(&entry.point)
                    .ok_or("base point missing from oracle group")?;
                leaf_distribution[scalar as usize] += 1;
            }
            let mut oracle_work = OracleWork::default();
            let mut full = vec![vec![0_u128; n as usize]; 6];
            full[1] = leaf_distribution.clone();
            for m in 2..=5 {
                full[m] = convolve(&full[m - 1], &leaf_distribution, &mut oracle_work)?;
            }
            let mut masks = Vec::new();
            for cutoff in [height, 2 * height] {
                let reconstruction = RationalHeight::new(p, cutoff)?;
                let mut finite_mask = vec![false; n as usize];
                for (scalar, &member) in points.iter().enumerate() {
                    if let Point::Affine { x, .. } = member {
                        finite_mask[scalar] = reconstruction
                            .reconstruct(x, &mut oracle_work.mask_reconstruction)?
                            .is_some();
                    }
                }
                let mut projective_mask = finite_mask.clone();
                projective_mask[0] = true;
                masks.push((cutoff, finite_mask, projective_mask));
            }
            for (m, unfiltered_distribution) in full.iter().enumerate().take(6).skip(3) {
                let mut filtered = Vec::new();
                for (_, finite_mask, projective_mask) in &masks {
                    let mut by_tree = Vec::new();
                    for balanced in [false, true] {
                        by_tree.push((
                            filtered_distribution(
                                m,
                                balanced,
                                &leaf_distribution,
                                finite_mask,
                                &mut oracle_work,
                            )?,
                            filtered_distribution(
                                m,
                                balanced,
                                &leaf_distribution,
                                projective_mask,
                                &mut oracle_work,
                            )?,
                        ));
                    }
                    filtered.push(by_tree);
                }
                let mut collected_rows = Vec::new();
                let mut retained_collections = vec![vec![(Vec::new(), Vec::new()); 2]; 2];
                for index in 1..=8 {
                    let scalar = index * n / 9;
                    let target_started = field_multiplication_count();
                    let target = curve.mul(scalar, curve.generator());
                    let target_muls = field_multiplication_count() - target_started;
                    let finder_started = field_multiplication_count();
                    let report = profile_relations(&curve, &base, target, m, 1_000_000)?;
                    let finder_muls = field_multiplication_count() - finder_started;
                    let expected = unfiltered_distribution[scalar as usize];
                    if report.work.accepted_but_unlisted != 0 {
                        return Err(
                            "complete constructed factor base omitted an accepted leaf".into()
                        );
                    }
                    if report.complete && u128::from(report.ordered_relations) != expected {
                        return Err(format!("relation-count oracle mismatch at field={p},H={height},m={m},target={scalar}"));
                    }
                    if u128::from(report.ordered_relations) > expected {
                        return Err("partial count exceeds exact oracle".into());
                    }
                    cases += 1;
                    no_relation_cases += u64::from(report.complete && expected == 0);
                    truncated_cases += u64::from(!report.complete);
                    ordered_relations += u128::from(report.ordered_relations);
                    collected_rows.extend(report.all_rows.rows.iter().cloned());
                    if report.first_relation.is_some() != (report.ordered_relations != 0) {
                        return Err(
                            "explicit coordinate witness does not match the relation count".into(),
                        );
                    }
                    println!("case field={p} H={height} m={m} target={scalar} complete={} possible_prefixes={} prefixes={} failed_prefixes={} relations={} expected={expected} columns={} distinct_rows={} rank={} ordered_zero_rows={} target_generation_field_muls={target_muls} finder_and_profile_curve_field_muls={finder_muls}", report.complete, report.possible_prefixes, report.prefixes, report.failed_prefixes, report.ordered_relations, base.abscissas.len(), report.all_rows.distinct_rows, report.all_rows.rank, report.ordered_zero_rows);
                    println!(
                        "work field={p} H={height} m={m} target={scalar} {:?} all_row_work={:?}",
                        report.work, report.all_rows.work
                    );
                    println!(
                        "witness field={p} H={height} m={m} target={scalar} points={:?}",
                        report.first_relation
                    );
                    for (tree_index, (name, tree)) in [
                        ("left_deep", &report.left_deep),
                        ("balanced", &report.balanced),
                    ]
                    .into_iter()
                    .enumerate()
                    {
                        println!("tree field={p} H={height} m={m} target={scalar} kind={name} relations_with_infinity={} infinity_nodes={} finite_nodes={}", tree.relations_with_infinity, tree.infinity_nodes, tree.finite_nodes);
                        for (cutoff_index, cutoff) in tree.cutoffs.iter().enumerate() {
                            let (finite_expected, projective_expected) =
                                &filtered[cutoff_index][tree_index];
                            if cutoff.height != masks[cutoff_index].0 {
                                return Err("profile cutoff order differs from oracle".into());
                            }
                            let ef = finite_expected[scalar as usize];
                            let ep = projective_expected[scalar as usize];
                            if report.complete
                                && (u128::from(cutoff.finite_only_ordered) != ef
                                    || u128::from(cutoff.projective_ordered) != ep)
                            {
                                return Err(format!("height-retention oracle mismatch at field={p},H={height},m={m},target={scalar},tree={name}"));
                            }
                            let summary =
                                summaries.entry((m, tree_index, cutoff_index)).or_default();
                            retained_collections[tree_index][cutoff_index]
                                .0
                                .extend(cutoff.finite_only_rows.rows.iter().cloned());
                            retained_collections[tree_index][cutoff_index]
                                .1
                                .extend(cutoff.projective_rows.rows.iter().cloned());
                            summary.ordered += u128::from(report.ordered_relations);
                            summary.finite_ordered += u128::from(cutoff.finite_only_ordered);
                            summary.projective_ordered += u128::from(cutoff.projective_ordered);
                            if report.ordered_relations != 0 {
                                summary.cases_with_relations += 1;
                                summary.cases_losing_finite_rank +=
                                    u64::from(cutoff.finite_only_rows.rank < report.all_rows.rank);
                                summary.cases_losing_projective_rank +=
                                    u64::from(cutoff.projective_rows.rank < report.all_rows.rank);
                                summary.cases_without_finite_relations +=
                                    u64::from(cutoff.finite_only_ordered == 0);
                                summary.cases_without_projective_relations +=
                                    u64::from(cutoff.projective_ordered == 0);
                            }
                            println!("cutoff field={p} H={height} m={m} target={scalar} kind={name} height={} finite_relations={} projective_relations={} expected_finite={ef} expected_projective={ep} finite_rows={} finite_rank={} projective_rows={} projective_rank={} finite_row_work={:?} projective_row_work={:?}", cutoff.height, cutoff.finite_only_ordered, cutoff.projective_ordered, cutoff.finite_only_rows.distinct_rows, cutoff.finite_only_rows.rank, cutoff.projective_rows.distinct_rows, cutoff.projective_rows.rank, cutoff.finite_only_rows.work, cutoff.projective_rows.work);
                        }
                    }
                }
                let all_collection =
                    summarize_relation_rows(&curve, &collected_rows, base.abscissas.len())?;
                println!("collection field={p} H={height} m={m} targets=8 columns={} distinct_rows={} rank={} work={:?}", base.abscissas.len(), all_collection.distinct_rows, all_collection.rank, all_collection.work);
                for (tree_index, by_cutoff) in retained_collections.iter().enumerate() {
                    let name = ["left_deep", "balanced"][tree_index];
                    for (cutoff_index, (finite_rows, projective_rows)) in
                        by_cutoff.iter().enumerate()
                    {
                        let finite =
                            summarize_relation_rows(&curve, finite_rows, base.abscissas.len())?;
                        let projective =
                            summarize_relation_rows(&curve, projective_rows, base.abscissas.len())?;
                        let cutoff = masks[cutoff_index].0;
                        println!("collection_cutoff field={p} H={height} m={m} kind={name} height={cutoff} finite_rows={} finite_rank={} projective_rows={} projective_rank={} finite_row_work={:?} projective_row_work={:?}", finite.distinct_rows, finite.rank, projective.distinct_rows, projective.rank, finite.work, projective.work);
                    }
                }
            }
            println!(
                "oracle_work field={p} H={height} {oracle_work:?} scope=outside_coordinate_finder"
            );
        }
    }
    for ((m, tree, cutoff), summary) in summaries {
        let tree = ["left_deep", "balanced"][tree];
        let cutoff_multiplier = cutoff + 1;
        println!(
            "retention_summary m={m} tree={tree} cutoff_multiplier={cutoff_multiplier} {summary:?}"
        );
    }
    println!("summary cases={cases} no_relation_cases={no_relation_cases} truncated_cases={truncated_cases} ordered_relations={ordered_relations}");
    Ok(())
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 1 || args[0] != "audit" {
        eprintln!("usage: rational-height-relations audit");
        std::process::exit(2);
    }
    if let Err(error) = audit() {
        eprintln!("audit failed: {error}");
        std::process::exit(1);
    }
}

//! Target-first mixed-domain certificates followed by an independently charged
//! two-leaf solver. Known scalar labels occur only in fixture target generation.
use std::collections::{btree_map::Entry, BTreeMap, BTreeSet};

use interval_hint_decoder::curve::{field_multiplication_count, Curve, Point};
use num_bigint::BigInt;
use rational_height_relations::factor_base;
use rational_height_relations::mixed_solver::solve_mixed_stage;
use rational_height_relations::norm_solver::solve_two_leaf;
use rational_height_relations::profile::{
    profile_relations_with_domains, summarize_relation_rows, IntermediateDomain,
};
use rational_height_relations::rational::ArithmeticStats;
use rational_height_relations::split_matrix::audit_small_window;

const GAMMAS: [(u32, u32); 4] = [(1, 2), (2, 3), (4, 5), (1, 1)];

fn ceil_power(prime: u64, numerator: u32, denominator: u32) -> Result<u64, String> {
    let target = u128::from(prime)
        .checked_pow(numerator)
        .ok_or("band power overflow")?;
    let (mut low, mut high) = (1, prime);
    while low < high {
        let middle = low + (high - low) / 2;
        if u128::from(middle)
            .checked_pow(denominator)
            .ok_or("band comparison overflow")?
            >= target
        {
            high = middle;
        } else {
            low = middle + 1;
        }
    }
    Ok(low)
}

fn negate(point: Point, prime: u64) -> Point {
    match point {
        Point::Infinity => Point::Infinity,
        Point::Affine { x, y } => Point::Affine {
            x,
            y: if y == 0 { 0 } else { prime - y },
        },
    }
}

fn verify_tuple(
    curve: &Curve,
    target: Point,
    tuple: &[Point],
    base: &BTreeSet<Point>,
) -> Result<(), String> {
    if tuple.len() != 3 || tuple.iter().any(|point| !base.contains(point)) {
        return Err("three-leaf witness has invalid factor-base points".into());
    }
    let sum = tuple
        .iter()
        .fold(Point::Infinity, |sum, &point| curve.add(sum, point));
    if sum != target {
        return Err("three-leaf witness failed its oriented group sum".into());
    }
    Ok(())
}

fn run() -> Result<(), String> {
    println!("scope=sequential_mixed_domain_solver_control solver_speedup_claim=false fields=101,509,1009 heights=1,2,3 summands=3 gammas=1/2,2/3,4/5,1 targets=floor_i_n_over_9 max_lll_steps=10000 max_root_steps=100000");
    println!("outer_certificate=weighted_l1_strictly_less_than_p outer_weights=H_squared_times_C_power_i finite_extraction=two_nonzero_resultants_then_exact_integer_root_isolation leaf_extraction=charged_primitive_fraction_scan inner_solver=existing_unshifted_nine_monomial_norm_slice truth_access=point_coordinates_only collector_speedup_claim=false");
    let fixtures = [
        (101, 6, 9, 83, 0, 3),
        (509, 2, 10, 479, 3, 68),
        (1009, 4, 10, 1069, 0, 162),
    ];
    let mut cases = 0_u64;
    let mut truth_nonempty = 0_u64;
    let mut outer_nonempty = 0_u64;
    let mut recovered_cases = 0_u64;
    let mut recovered_relations = 0_u64;
    let mut complete_extractions = 0_u64;
    let mut inner_calls = 0_u64;
    let mut outer_blocked = 0_u64;
    let mut window_excluded = 0_u64;
    let mut inner_independence_blocked = 0_u64;
    let mut incomplete_lll = 0_u64;
    let mut incomplete_roots = 0_u64;
    for (p, a, b, n, gx, gy) in fixtures {
        let started = field_multiplication_count();
        let curve = Curve::new(p, a, b, n, Point::Affine { x: gx, y: gy })?;
        println!(
            "fixture field={p} a={a} b={b} order={n} constructor_field_muls={}",
            field_multiplication_count() - started
        );
        for height in [1_u64, 2, 3] {
            let started = field_multiplication_count();
            let mut setup = ArithmeticStats::default();
            let base = factor_base::build(&curve, a, b, height, &mut setup)?;
            let point_set: BTreeSet<_> = base.points.iter().map(|entry| entry.point).collect();
            let by_point: BTreeMap<_, _> = base
                .points
                .iter()
                .map(|entry| (entry.point, *entry))
                .collect();
            println!("base field={p} H={height} columns={} signed_points={} raw_residues={} curve_field_muls={} arithmetic={setup:?}",base.abscissas.len(),base.points.len(),base.raw_residue_count,field_multiplication_count()-started);
            let inner_blocked = BigInt::from(height).pow(8) >= BigInt::from(p);
            for (numerator, denominator) in GAMMAS {
                let radius = (ceil_power(p, numerator, denominator)? - 1) / 2;
                for index in 1..=8 {
                    let scalar = index * n / 9;
                    let started = field_multiplication_count();
                    let target = curve.mul(scalar, curve.generator());
                    let target_muls = field_multiplication_count() - started;
                    let started = field_multiplication_count();
                    let truth = profile_relations_with_domains(
                        &curve,
                        &base,
                        target,
                        3,
                        1_000_000,
                        &[IntermediateDomain::CenteredX(radius)],
                    )?;
                    if !truth.complete {
                        return Err("coordinate truth unexpectedly truncated".into());
                    }
                    let expected = truth.left_deep.cutoffs[0].finite_only_ordered;
                    let mut outer_truth = BTreeSet::new();
                    for entry in &base.points {
                        let intermediate = curve.add(target, negate(entry.point, p));
                        if let Point::Affine { x, .. } = intermediate {
                            if x.min(p - x) <= radius {
                                outer_truth.insert((intermediate, entry.point));
                            }
                        }
                    }
                    let truth_muls = field_multiplication_count() - started;
                    let started = field_multiplication_count();
                    let window = audit_small_window(&curve, a, b, target, height, radius)?;
                    let window_muls = field_multiplication_count() - started;
                    if !window.hypotheses_verified || !window.certificate_verified {
                        return Err("joint-window certificate did not verify".into());
                    }
                    window_excluded += u64::from(window.no_strict_norm_certificate);
                    println!("joint_window field={p} H={height} C={radius} target={scalar} rows={} columns={} rank={} quadratic_rank={} positive_rank={} kernel_dimension={} bound={} excluded={} g0={:?} combination={:?} arithmetic={:?} curve_field_muls={window_muls}",window.row_count,window.column_count,window.rank,window.quadratic_projection_rank,window.positive_projection_rank,window.quadratic_kernel_dimension,window.norm_lower_bound,window.no_strict_norm_certificate,window.g0,window.g0_combination,window.work);
                    let started = field_multiplication_count();
                    let outer =
                        solve_mixed_stage(&curve, a, b, &base, target, radius, 10_000, 100_000)?;
                    let outer_muls = field_multiplication_count() - started;
                    let got_outer: BTreeSet<_> = outer
                        .witnesses
                        .iter()
                        .map(|w| (w.intermediate, w.leaf))
                        .collect();
                    if got_outer.len() != outer.witnesses.len()
                        || !got_outer.is_subset(&outer_truth)
                    {
                        return Err(
                            "outer extraction returned duplicate or false coordinate witnesses"
                                .into(),
                        );
                    }
                    if outer.extraction_complete && got_outer != outer_truth {
                        return Err(format!("complete outer extraction missed coordinate truth field={p},H={height},C={radius},target={scalar}"));
                    }
                    let mut fully_decided = outer.extraction_complete;
                    let mut tuples = BTreeSet::new();
                    let mut recovered_rows = Vec::new();
                    let mut cache = BTreeMap::new();
                    let mut stage_two_muls = 0_u128;
                    let mut witness_muls = 0_u128;
                    let mut cache_hits = 0_u64;
                    for witness in &outer.witnesses {
                        if let Entry::Vacant(entry) = cache.entry(witness.intermediate) {
                            let started = field_multiplication_count();
                            let inner =
                                solve_two_leaf(&curve, a, b, &base, witness.intermediate, 10_000)?;
                            stage_two_muls += field_multiplication_count() - started;
                            inner_calls += 1;
                            if inner.recovered_relations.len() as u64 != inner.verified_relations {
                                return Err("inner witness export count mismatch".into());
                            }
                            fully_decided &= inner.zero_dimensional_pair.is_some();
                            if inner_blocked && inner.zero_dimensional_pair.is_some() {
                                return Err(
                                    "inner pair violates coefficient-minor obstruction".into()
                                );
                            }
                            println!("inner field={p} H={height} C={radius} target={scalar} intermediate={:?} status={:?} lll_complete={} transform_verified={} certified={} finite_pair={:?} relations={} norms={:?} lll={:?} work={:?} copied_point_records={}",witness.intermediate,inner.status,inner.lll_complete,inner.transform_verified,inner.certified_polynomials.len(),inner.zero_dimensional_pair,inner.verified_relations,inner.candidate_l1_norms,inner.lll_work,inner.work,inner.recovered_relations.len()*2);
                            entry.insert(inner);
                        } else {
                            cache_hits += 1;
                        }
                        let inner = cache
                            .get(&witness.intermediate)
                            .ok_or("inner cache lookup failed")?;
                        for pair in &inner.recovered_relations {
                            let tuple = vec![pair[0], pair[1], witness.leaf];
                            let started = field_multiplication_count();
                            verify_tuple(&curve, target, &tuple, &point_set)?;
                            witness_muls += field_multiplication_count() - started;
                            if !tuples.insert(tuple.clone()) {
                                return Err(
                                    "sequential extraction returned a duplicate ordered tuple"
                                        .into(),
                                );
                            }
                            let mut row = vec![0_i64; base.abscissas.len()];
                            for point in &tuple {
                                let entry = by_point
                                    .get(point)
                                    .ok_or("verified leaf missing metadata")?;
                                row[entry.column] += entry.sign;
                            }
                            recovered_rows.push(row);
                        }
                    }
                    if tuples.len() as u64 > expected
                        || (fully_decided && tuples.len() as u64 != expected)
                    {
                        return Err(
                            "sequential output differs from complete coordinate truth".into()
                        );
                    }
                    let rank =
                        summarize_relation_rows(&curve, &recovered_rows, base.abscissas.len())?;
                    cases += 1;
                    truth_nonempty += u64::from(expected != 0);
                    outer_nonempty += u64::from(!outer_truth.is_empty());
                    recovered_cases += u64::from(!tuples.is_empty());
                    recovered_relations += tuples.len() as u64;
                    complete_extractions += u64::from(fully_decided);
                    outer_blocked += u64::from(outer.norm_class_weight >= BigInt::from(p));
                    inner_independence_blocked += u64::from(inner_blocked);
                    incomplete_lll +=
                        u64::from(!outer.input_basis.is_empty() && !outer.lll_complete);
                    incomplete_roots +=
                        u64::from(outer.root_report.is_some() && !outer.root_isolation_complete);
                    println!("case field={p} H={height} C={radius} gamma={numerator}/{denominator} target={scalar} truth_triples={expected} truth_outer_pairs={} outer_status={:?} outer_witnesses={} inner_independence_blocked={inner_blocked} recovered_triples={} distinct_rows={} rank={} complete_extraction={fully_decided} first_witness={:?}",outer_truth.len(),outer.status,outer.witnesses.len(),tuples.len(),rank.distinct_rows,rank.rank,tuples.first());
                    println!("outer_details field={p} H={height} C={radius} target={scalar} class_weight={} weights={:?} lll_complete={} transform_verified={} reduced={} selected_pair={:?} norms={:?} polys={:?} pairs={:?} resultant_z={:?} roots={:?} coordinate_witnesses={:?}",outer.norm_class_weight,outer.column_weights,outer.lll_complete,outer.transform_verified,outer.lll_reduced,outer.selected_pair,outer.candidate_l1_norms,outer.certified_polynomials,outer.pair_certificates,outer.resultant_z,outer.root_report,outer.witnesses);
                    println!("outer_lattice field={p} H={height} C={radius} target={scalar} input={:?} reduced={:?} transformation={:?}",outer.input_basis,outer.reduced_basis,outer.transformation);
                    println!("work field={p} H={height} C={radius} target={scalar} target_generation_curve_field_muls={target_muls} truth_and_oracle_curve_field_muls={truth_muls} outer_curve_field_muls={outer_muls} inner_curve_field_muls={stage_two_muls} witness_verification_curve_field_muls={witness_muls} cache_hits={cache_hits} cache_entry_queries={} cache_read_queries={} cache_entries={} outer_lll={:?} outer_work={:?} rank_work={:?} exported_tuple_point_records={}",outer.witnesses.len(),outer.witnesses.len(),cache.len(),outer.lll_work,outer.work,rank.work,tuples.len()*3);
                }
            }
        }
    }
    println!("summary cases={cases} truth_nonempty={truth_nonempty} outer_truth_nonempty={outer_nonempty} recovered_cases={recovered_cases} recovered_ordered_relations={recovered_relations} complete_extractions={complete_extractions} inner_calls={inner_calls} outer_norm_blocked={outer_blocked} joint_window_excluded={window_excluded} inner_independence_blocked={inner_independence_blocked} incomplete_outer_lll={incomplete_lll} incomplete_roots={incomplete_roots}");
    Ok(())
}

fn main() {
    if std::env::args().len() != 1 {
        eprintln!("usage: sequential-split-audit");
        std::process::exit(2);
    }
    if let Err(error) = run() {
        eprintln!("sequential-split-audit: {error}");
        std::process::exit(1);
    }
}

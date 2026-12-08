//! Complete short-certificate control, with separately chosen coordinate targets.
//! Pair-generated targets are diagnostic positives, not uniform relation trials.
use std::collections::{BTreeMap, BTreeSet};

use interval_hint_decoder::curve::{field_multiplication_count, Curve, Point};
use num_bigint::BigInt;
use num_traits::Zero;
use rational_height_relations::factor_base;
use rational_height_relations::power_module::audit_power_module;
use rational_height_relations::rational::ArithmeticStats;
use rational_height_relations::shifted_solver::{solve_shifted_two_leaf, verify_shifted_pair};

const TARGET_CAP: usize = 48;

#[derive(Clone, Copy)]
struct Target {
    point: Point,
    from_pair: bool,
    from_fixed: bool,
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

fn x_of(point: Point) -> Result<u64, String> {
    match point {
        Point::Infinity => Err("cannot form an affine target from infinity".into()),
        Point::Affine { x, .. } => Ok(x),
    }
}

fn padded(values: [i64; 9]) -> Vec<BigInt> {
    let mut out = vec![BigInt::zero(); 16];
    for i in 0..3 {
        for j in 0..3 {
            out[i * 4 + j] = BigInt::from(values[i * 3 + j]);
        }
    }
    out
}

fn positive_control() -> Result<(), String> {
    let curve = Curve::new(101, 6, 9, 83, Point::Affine { x: 0, y: 3 })?;
    let mut setup = ArithmeticStats::default();
    let base = factor_base::build(&curve, 6, 9, 1, &mut setup)?;
    let target = curve.mul(2, curve.generator());
    let first = padded([0, 5, 2, 5, -28, -4, 2, -4, 2]);
    let second = padded([0, 15, 6, 15, 17, -12, 6, -12, 6]);
    let started = field_multiplication_count();
    let result = verify_shifted_pair(&curve, 6, 9, &base, target, &first, &second)?;
    if !result.independent
        || !result.resultants.both_nonzero()
        || result.recovered_relations.len() != 1
    {
        return Err("shifted positive control failed its finite affine pair or recovery".into());
    }
    for pair in &result.recovered_relations {
        if pair.len() != 2 || curve.add(pair[0], pair[1]) != target {
            return Err("positive pair failed oriented sum".into());
        }
    }
    println!("positive_control field=101 H=1 target=2G exhaustive_search=false padding=V1V2 affine_chart=V1_V2_equal_1 first={first:?} second={second:?} first_norm={} second_norm={} resultants={:?} recovered={:?} curve_field_muls={} arithmetic={:?} setup={setup:?}",result.first_l1_norm,result.second_l1_norm,result.resultants,result.recovered_relations,field_multiplication_count()-started,result.work);
    Ok(())
}

fn run() -> Result<(), String> {
    println!("scope=complete_shifted_certificate_and_power_module_audit solver_speedup_claim=false fields=101,509,1009 shifted_height=2 shifted_degree=3,3 shifted_columns=16 shifted_rows=4 enumeration_cap=1000000 pair_test_cap=100000 target_x_cap={TARGET_CAP} power_stages=1,2,3");
    println!("targets=all_finite_base_pair_sum_abscissas_union_original_eight sorted_by=x positive_target_bias=explicit uniform_probability_claim=false certificate_list=complete_primitive_sign_classes extraction_requires=both_nonzero_affine_resultants_then_charged_fraction_grid coefficient_rank_is_not_algebraic_independence=true");
    positive_control()?;
    let fixtures = [
        (101, 6, 9, 83, 0, 3),
        (509, 2, 10, 479, 3, 68),
        (1009, 4, 10, 1069, 0, 162),
    ];
    let mut shifted_cases = 0_u64;
    let mut nonempty_truth = 0_u64;
    let mut pair_target_cases = 0_u64;
    let mut complete_enumerations = 0_u64;
    let mut zero_certificate_cases = 0_u64;
    let mut independent_certificate_cases = 0_u64;
    let mut finite_pair_cases = 0_u64;
    let mut recovered_cases = 0_u64;
    let mut recovered_pairs = 0_u64;
    let mut power_cases = 0_u64;
    let mut total_visited = 0_u64;
    for (p, a, b, n, gx, gy) in fixtures {
        let started = field_multiplication_count();
        let curve = Curve::new(p, a, b, n, Point::Affine { x: gx, y: gy })?;
        println!(
            "fixture field={p} a={a} b={b} order={n} constructor_curve_field_muls={}",
            field_multiplication_count() - started
        );
        let mut fixed = Vec::new();
        for index in 1..=8 {
            let scalar = index * n / 9;
            let started = field_multiplication_count();
            let point = curve.mul(scalar, curve.generator());
            println!("fixed_target field={p} scalar={scalar} point={point:?} generation_curve_field_muls={}",field_multiplication_count()-started);
            fixed.push((scalar, point));
        }
        for &(scalar, target) in &fixed {
            for stage in 1..=3 {
                let started = field_multiplication_count();
                let report = audit_power_module(&curve, a, b, target, stage)?;
                if !report.triangular_verified || !report.all_containments_verified {
                    return Err("power-module certificate failed".into());
                }
                let expected_n = (2 * stage as usize + 1).pow(2);
                let expected_valuation = 8 * (1..=stage).map(|j| u64::from(j).pow(2)).sum::<u64>();
                if report.dimension != expected_n
                    || report.determinant_p_valuation != expected_valuation
                    || report.cumulative_exponents[2] != 1
                {
                    return Err(
                        "verified power-module invariants disagree with the stated formula".into(),
                    );
                }
                power_cases += 1;
                println!("power_module field={p} target={scalar} stage={stage} grade={} dimension={} raw_rows={} unit_triangular={} containments={} exponents={:?} cumulative_exponents={:?} determinant_p_valuation={} generator_witnesses={:?} curve_field_muls={} work={:?}",report.grade,report.dimension,report.raw_rows,report.triangular_verified,report.all_containments_verified,report.exponents,report.cumulative_exponents,report.determinant_p_valuation,report.raw_generator_index_for_basis,field_multiplication_count()-started,report.work);
                println!("power_basis field={p} target={scalar} stage={stage} source={:?} triangular={:?} scaled={:?}",report.source_coefficients,report.triangular_basis,report.scaled_basis);
                let lhs = BigInt::from(2).pow(8 * stage);
                let rhs = BigInt::from(p).pow(2 * stage - 1);
                println!("two_row_minor_gate field={p} target={scalar} stage={stage} H=2 lhs={lhs} rhs={rhs} excluded={} certificate_existence_claim=false",lhs>=rhs);
            }
        }
        let started = field_multiplication_count();
        let mut setup = ArithmeticStats::default();
        let base = factor_base::build(&curve, a, b, 2, &mut setup)?;
        let point_set: BTreeSet<_> = base.points.iter().map(|entry| entry.point).collect();
        println!("base field={p} H=2 raw_residues={} columns={} signed_points={} setup_curve_field_muls={} arithmetic={setup:?}",base.raw_residue_count,base.abscissas.len(),base.points.len(),field_multiplication_count()-started);
        let started = field_multiplication_count();
        let mut targets = BTreeMap::<u64, Target>::new();
        let mut pair_sums = 0_u64;
        let mut identity_sums = 0_u64;
        for left in &base.points {
            for right in &base.points {
                pair_sums += 1;
                let point = curve.add(left.point, right.point);
                if point == Point::Infinity {
                    identity_sums += 1;
                    continue;
                }
                let x = x_of(point)?;
                targets
                    .entry(x)
                    .or_insert(Target {
                        point,
                        from_pair: true,
                        from_fixed: false,
                    })
                    .from_pair = true;
            }
        }
        for &(_, point) in &fixed {
            let x = x_of(point)?;
            targets
                .entry(x)
                .or_insert(Target {
                    point,
                    from_pair: false,
                    from_fixed: true,
                })
                .from_fixed = true;
        }
        println!("target_catalog field={p} ordered_pair_sums={pair_sums} identity_sums={identity_sums} distinct_target_x={} cap={TARGET_CAP} catalog_curve_field_muls={}",targets.len(),field_multiplication_count()-started);
        if targets.len() > TARGET_CAP {
            return Err(format!(
                "target catalog cap exceeded at field={p}: {}>{TARGET_CAP}; no target dropped",
                targets.len()
            ));
        }
        for (x, choice) in targets {
            let started = field_multiplication_count();
            let mut truth = 0_u64;
            for left in &base.points {
                let last = curve.add(choice.point, negate(left.point, p));
                truth += u64::from(point_set.contains(&last));
            }
            let truth_muls = field_multiplication_count() - started;
            if choice.from_pair && truth == 0 {
                return Err("pair-generated target has no coordinate relation".into());
            }
            let started = field_multiplication_count();
            let report =
                solve_shifted_two_leaf(&curve, a, b, &base, choice.point, 1_000_000, 100_000)?;
            let solver_muls = field_multiplication_count() - started;
            if !report.pivot_inverse_verified {
                return Err("shifted pivot certificate failed".into());
            }
            if report.finite_pair.is_some() && report.recovered_relations.len() as u64 != truth {
                return Err(
                    "finite shifted pair did not recover complete bounded coordinate truth".into(),
                );
            }
            if report.recovered_relations.len() as u64 > truth {
                return Err("shifted output exceeds coordinate truth".into());
            }
            let started = field_multiplication_count();
            for pair in &report.recovered_relations {
                if pair.len() != 2
                    || !pair.iter().all(|point| point_set.contains(point))
                    || curve.add(pair[0], pair[1]) != choice.point
                {
                    return Err("shifted output failed independent point verification".into());
                }
            }
            let verification_muls = field_multiplication_count() - started;
            shifted_cases += 1;
            nonempty_truth += u64::from(truth != 0);
            pair_target_cases += u64::from(choice.from_pair);
            complete_enumerations += u64::from(report.enumeration_complete);
            zero_certificate_cases +=
                u64::from(report.enumeration_complete && report.short_certificates.is_empty());
            independent_certificate_cases += u64::from(report.rational_span_rank >= 2);
            finite_pair_cases += u64::from(report.finite_pair.is_some());
            recovered_cases += u64::from(!report.recovered_relations.is_empty());
            recovered_pairs += report.recovered_relations.len() as u64;
            total_visited += report.work.visited_pivot_tuples;
            println!("shifted_case field={p} target_x={x} target={:?} from_pair={} from_fixed={} truth_pairs={truth} status={:?} enum_complete={} pair_search_complete={} common_weight={} unscaled_budget={} primitive_classes={} rational_rank={} finite_pair={:?} recovered_pairs={} first_witness={:?}",choice.point,choice.from_pair,choice.from_fixed,report.status,report.enumeration_complete,report.pair_search_complete,report.common_weight,report.unscaled_l1_budget,report.short_certificates.len(),report.rational_span_rank,report.finite_pair,report.recovered_relations.len(),report.first_witness);
            println!("shifted_matrices field={p} target_x={x} source={:?} rows={:?} pivots={:?} pivot_matrix={:?} inverse={:?} short_certificates={:?} norms={:?}",report.source_coefficients,report.shift_rows_mod_p,report.pivot_columns,report.pivot_matrix,report.pivot_inverse,report.short_certificates,report.short_l1_norms);
            println!("shifted_work field={p} target_x={x} truth_curve_field_muls={truth_muls} solver_curve_field_muls={solver_muls} independent_verification_curve_field_muls={verification_muls} raw_fractions={} {:?}",report.raw_fraction_count,report.work);
        }
    }
    println!("summary shifted_cases={shifted_cases} truth_nonempty={nonempty_truth} pair_generated_targets={pair_target_cases} complete_enumerations={complete_enumerations} zero_certificate_cases={zero_certificate_cases} independent_certificate_cases={independent_certificate_cases} finite_pair_cases={finite_pair_cases} recovered_cases={recovered_cases} recovered_ordered_pairs={recovered_pairs} visited_pivot_tuples={total_visited} power_cases={power_cases}");
    Ok(())
}

fn main() {
    if std::env::args().len() != 1 {
        eprintln!("usage: shifted-module-audit");
        std::process::exit(2);
    }
    if let Err(error) = run() {
        eprintln!("shifted-module-audit: {error}");
        std::process::exit(1);
    }
}

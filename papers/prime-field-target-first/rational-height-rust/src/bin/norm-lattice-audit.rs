use std::collections::BTreeSet;

use interval_hint_decoder::curve::{field_multiplication_count, Curve, Point};
use num_bigint::BigInt;
use rational_height_relations::factor_base;
use rational_height_relations::norm_solver::solve_two_leaf;
use rational_height_relations::rational::ArithmeticStats;

fn negate(point: Point, prime: u64) -> Point {
    match point {
        Point::Infinity => Point::Infinity,
        Point::Affine { x, y } => Point::Affine {
            x,
            y: if y == 0 { 0 } else { prime - y },
        },
    }
}

fn run() -> Result<(), String> {
    println!("scope=exact_norm_lattice_control solver_speedup_claim=false summands=2 module_stage=1 monomials=9 extra_shifts=false max_lll_steps=10000 heights=1,2,3 targets=floor_i_n_over_9");
    println!("certificate=scaled_integer_l1_strictly_less_than_p extraction_requires=two_nonzero_opposite_variable_resultants extraction_method=explicit_bounded_fraction_grid");
    let fixtures = [
        (101, 6, 9, 83, 0, 3),
        (509, 2, 10, 479, 3, 68),
        (1009, 4, 10, 1069, 0, 162),
    ];
    let mut cases = 0_u64;
    let mut truth_nonempty = 0_u64;
    let mut recovered_cases = 0_u64;
    let mut extraction_cases = 0_u64;
    let mut incomplete_reductions = 0_u64;
    for (p, a, b, n, gx, gy) in fixtures {
        let fixture_started = field_multiplication_count();
        let curve = Curve::new(p, a, b, n, Point::Affine { x: gx, y: gy })?;
        println!(
            "fixture field={p} a={a} b={b} order={n} constructor_curve_field_muls={}",
            field_multiplication_count() - fixture_started
        );
        for summands in 3_u32..=5 {
            let block_degree = 1_u32 << (summands - 1);
            let total_degree = summands * block_degree;
            for height in [2_u64, 3] {
                let weight = BigInt::from(height).pow(total_degree);
                println!("preflight field={p} m={summands} height={height} block_degree={block_degree} total_degree={total_degree} full_monomial_weight={weight} no_norm_certificate={}", weight >= BigInt::from(p));
            }
        }
        for height in [1_u64, 2, 3] {
            let setup_started = field_multiplication_count();
            let mut setup_arithmetic = ArithmeticStats::default();
            let base = factor_base::build(&curve, a, b, height, &mut setup_arithmetic)?;
            let setup_muls = field_multiplication_count() - setup_started;
            println!("base field={p} H={height} raw_residues={} columns={} points={} setup_curve_field_muls={setup_muls} arithmetic={setup_arithmetic:?}", base.raw_residue_count, base.abscissas.len(), base.points.len());
            let point_set: BTreeSet<_> = base.points.iter().map(|entry| entry.point).collect();
            for index in 1..=8 {
                let scalar = index * n / 9;
                let target_started = field_multiplication_count();
                let target = curve.mul(scalar, curve.generator());
                let target_muls = field_multiplication_count() - target_started;
                let truth_started = field_multiplication_count();
                let mut expected = 0_u64;
                for first in &base.points {
                    let last = curve.add(target, negate(first.point, p));
                    expected += u64::from(point_set.contains(&last));
                }
                let truth_muls = field_multiplication_count() - truth_started;
                let solver_started = field_multiplication_count();
                let report = solve_two_leaf(&curve, a, b, &base, target, 10_000)?;
                let solver_muls = field_multiplication_count() - solver_started;
                if !report.transform_verified {
                    return Err("lattice transform was not independently verified".into());
                }
                let has_extraction = report.zero_dimensional_pair.is_some();
                if has_extraction && report.verified_relations != expected {
                    return Err(format!("extracted relation count differs from coordinate truth at field={p},H={height},target={scalar}"));
                }
                if report.verified_relations > expected {
                    return Err("solver returned more relations than coordinate truth".into());
                }
                let check_started = field_multiplication_count();
                if let Some(witness) = &report.first_witness {
                    if witness.len() != 2 || curve.add(witness[0], witness[1]) != target {
                        return Err(
                            "returned coordinate witness fails independent verification".into()
                        );
                    }
                }
                let witness_check_muls = field_multiplication_count() - check_started;
                cases += 1;
                truth_nonempty += u64::from(expected != 0);
                recovered_cases += u64::from(report.first_witness.is_some());
                extraction_cases += u64::from(has_extraction);
                incomplete_reductions += u64::from(!report.lll_complete);
                println!("case field={p} H={height} target={scalar} truth_relations={expected} status={:?} lll_complete={} lll_reduced={} transform_verified={} certified_polynomials={} zero_dimensional_pair={:?} recovered_relations={} witness={:?}", report.status, report.lll_complete, report.lll_reduced, report.transform_verified, report.certified_polynomials.len(), report.zero_dimensional_pair, report.verified_relations, report.first_witness);
                println!("norms field={p} H={height} target={scalar} scaled_l1={:?} source_coefficients={:?}", report.candidate_l1_norms, report.source_coefficients);
                println!("lattice field={p} H={height} target={scalar} input={:?} reduced={:?} transformation={:?}", report.input_basis, report.reduced_basis, report.transformation);
                println!("certificates field={p} H={height} target={scalar} polynomials={:?} tested_pairs={:?}", report.certified_polynomials, report.pair_certificates);
                println!("work field={p} H={height} target={scalar} target_generation_curve_field_muls={target_muls} truth_group_subtractions={} truth_curve_field_muls={truth_muls} solver_curve_field_muls={solver_muls} witness_check_curve_field_muls={witness_check_muls} lll={:?} solver={:?}", base.points.len(), report.lll_work, report.work);
                if has_extraction {
                    println!(
                        "resultants field={p} H={height} target={scalar} x={:?} y={:?}",
                        report.resultant_x, report.resultant_y
                    );
                }
            }
        }
    }
    println!("summary cases={cases} truth_nonempty={truth_nonempty} recovered_cases={recovered_cases} zero_dimensional_cases={extraction_cases} incomplete_reductions={incomplete_reductions}");
    Ok(())
}

fn main() {
    if std::env::args().len() != 1 {
        eprintln!("usage: norm-lattice-audit");
        std::process::exit(2);
    }
    if let Err(error) = run() {
        eprintln!("norm audit failed: {error}");
        std::process::exit(1);
    }
}

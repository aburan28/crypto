use interval_hint_decoder::curve::{field_multiplication_count, Curve, Point};
use rational_height_relations::split_matrix::{
    analyze_three_leaf, eval_eliminant, SplitMatrixWork,
};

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
    println!("scope=affine_split_elimination_control solver_speedup_claim=false m=3 equations=2 variables=7 leaf_block_degrees=4,4,4 maximum_intermediate_degree=3 expected_rows=240 expected_columns=500 targets=floor_i_n_over_9");
    println!("point_control_scalars=1,2,n-1,n-2,floor_n_over_3,floor_n_over_2,n-floor_n_over_3,n-floor_n_over_2 negative_control=lexicographic_0_through_4_cube auxiliary_norm_weight=p");
    let fixtures = [
        (101, 6, 9, 83, 0, 3),
        (509, 2, 10, 479, 3, 68),
        (1009, 4, 10, 1069, 0, 162),
    ];
    let mut cases = 0_u64;
    let mut expected_rank_cases = 0_u64;
    let mut checked_triples = 0_u64;
    let mut intermediate_infinity_checks = 0_u64;
    let mut leaf_infinity_exclusions = 0_u64;
    for (p, a, b, n, gx, gy) in fixtures {
        let fixture_started = field_multiplication_count();
        let curve = Curve::new(p, a, b, n, Point::Affine { x: gx, y: gy })?;
        let fixture_muls = field_multiplication_count() - fixture_started;
        let controls_started = field_multiplication_count();
        let controls = [1, 2, n - 1, n - 2, n / 3, n / 2, n - n / 3, n - n / 2]
            .map(|scalar| curve.mul(scalar, curve.generator()));
        println!("fixture field={p} a={a} b={b} order={n} constructor_curve_field_muls={fixture_muls} control_point_generation_curve_field_muls={}", field_multiplication_count() - controls_started);
        for index in 1..=8 {
            let scalar = index * n / 9;
            let target_started = field_multiplication_count();
            let target = curve.mul(scalar, curve.generator());
            let target_muls = field_multiplication_count() - target_started;
            let matrix_started = field_multiplication_count();
            let report = analyze_three_leaf(&curve, a, b, target)?;
            let matrix_curve_muls = field_multiplication_count() - matrix_started;
            if !report.certificate_verified || !report.resultant_verified {
                return Err("matrix control did not provide verified elimination evidence".into());
            }
            let mut checks = 0_u64;
            let mut intermediate_poles = 0_u64;
            let mut leaf_poles = 0_u64;
            let mut verification_work = SplitMatrixWork::default();
            let group_started = field_multiplication_count();
            for &first in &controls {
                for &second in &controls {
                    let partial = curve.add(first, second);
                    let third = curve.add(target, negate(partial, p));
                    let (
                        Point::Affine { x: x1, .. },
                        Point::Affine { x: x2, .. },
                        Point::Affine { x: x3, .. },
                    ) = (first, second, third)
                    else {
                        leaf_poles += 1;
                        continue;
                    };
                    if eval_eliminant(&report.eliminant, [x1, x2, x3], p, &mut verification_work)?
                        != 0
                    {
                        return Err(format!("eliminant rejected a genuine point triple at field={p},target={scalar}"));
                    }
                    checks += 1;
                    intermediate_poles += u64::from(partial == Point::Infinity);
                }
            }
            let verification_curve_muls = field_multiplication_count() - group_started;
            let mut negative = None;
            'negative: for x in 0..=4 {
                for y in 0..=4 {
                    for z in 0..=4 {
                        let value = eval_eliminant(
                            &report.eliminant,
                            [x, y, z],
                            p,
                            &mut verification_work,
                        )?;
                        if value != 0 {
                            negative = Some(([x, y, z], value));
                            break 'negative;
                        }
                    }
                }
            }
            if negative.is_none() {
                return Err(
                    "nonzero degree-four eliminant vanished on a five-point product grid".into(),
                );
            }
            cases += 1;
            expected_rank_cases += u64::from(
                report.rank == 240
                    && report.intermediate_rank == 239
                    && report.elimination_rank == 1,
            );
            checked_triples += checks;
            intermediate_infinity_checks += intermediate_poles;
            leaf_infinity_exclusions += leaf_poles;
            println!("case field={p} target={scalar} rows={} columns={} intermediate_columns={} leaf_columns={} rank={} intermediate_rank={} elimination_rank={} certificate_verified={} resultant_verified={} checked_triples={checks} checked_infinity_intermediates={intermediate_poles} leaf_infinity_exclusions={leaf_poles} negative_control={negative:?}", report.row_count, report.column_count, report.intermediate_columns, report.leaf_columns, report.rank, report.intermediate_rank, report.elimination_rank, report.certificate_verified, report.resultant_verified);
            println!("evidence field={p} target={scalar} pivots={:?} eliminant={:?} row_combination={:?} direct_resultant={:?}", report.pivot_columns, report.eliminant, report.eliminant_combination, report.determinant_eliminant);
            println!("work field={p} target={scalar} target_generation_curve_field_muls={target_muls} parameter_validation_curve_field_muls={matrix_curve_muls} group_control_curve_field_muls={verification_curve_muls} matrix={:?} verification={verification_work:?}", report.work);
        }
    }
    println!("summary cases={cases} expected_rank_cases={expected_rank_cases} checked_triples={checked_triples} intermediate_infinity_checks={intermediate_infinity_checks} leaf_infinity_exclusions={leaf_infinity_exclusions}");
    Ok(())
}

fn main() {
    if std::env::args().len() != 1 {
        eprintln!("usage: split-tree-audit");
        std::process::exit(2);
    }
    if let Err(error) = run() {
        eprintln!("split-tree audit failed: {error}");
        std::process::exit(1);
    }
}

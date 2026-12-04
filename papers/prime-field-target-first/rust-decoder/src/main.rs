use interval_hint_decoder::coverage::audit_fixed_interval_coverage;
use interval_hint_decoder::curve::{field_multiplication_count, Curve, Point};
use interval_hint_decoder::determinant::DeterminantGuard;
use interval_hint_decoder::guard::{audit_guard, CoordinateGuard, HintGuard};
use interval_hint_decoder::holdout;
use interval_hint_decoder::lattice::{high_height_probes, probe_relation, Basis};
use interval_hint_decoder::rho::{self, RhoConfig};
use interval_hint_decoder::{control_curve, decode, DecodeConfig, Interval, WorkStats};

fn number(text: &str) -> Result<u64, String> {
    text.parse()
        .map_err(|_| format!("invalid unsigned integer {text:?}"))
}

fn ceil_root(value: u128, degree: u32) -> u64 {
    let mut lower = 0;
    let mut upper = value.min(u128::from(u64::MAX)) as u64;
    while lower < upper {
        let middle = lower + (upper - lower) / 2;
        let reaches = u128::from(middle)
            .checked_pow(degree)
            .is_none_or(|power| power >= value);
        if reaches {
            upper = middle;
        } else {
            lower = middle + 1;
        }
    }
    lower
}

fn determinant_parameters(curve: Curve) -> Result<(u64, u64), String> {
    let prime = u128::from(curve.field_modulus());
    let order = u128::from(curve.order());
    let fifth_power = order
        .checked_pow(5)
        .ok_or("control order is too large for exact sixth-root parameters")?;
    Ok((ceil_root(prime * prime, 3), ceil_root(fifth_power, 6)))
}

fn tag_audit() -> Result<(), String> {
    let controls = [
        control_curve(),
        Curve::new(509, 2, 10, 479, Point::Affine { x: 3, y: 68 })?,
        Curve::new(1009, 4, 10, 1069, Point::Affine { x: 0, y: 162 })?,
        Curve::new(5003, 2, 13, 5011, Point::Affine { x: 1, y: 4 })?,
    ];
    println!("field multiplier band interval accepted true_hints expected_numerator expected_denominator queries slopes inversions pole_rejections degenerate_rejections tag_errors setup_scalar_mults setup_tag_evaluations setup_inversions");
    for curve in controls {
        let prime = curve.field_modulus();
        let order = curve.order();
        let (band, length) = determinant_parameters(curve)?;
        for multiplier in [2, order / 3, order / 2] {
            let mut setup = WorkStats::default();
            let mut guard = DeterminantGuard::new(curve, multiplier, 1, band, length, &mut setup)?;
            let audit = audit_guard(&curve, &mut guard)?;
            if audit.work.guard_tag_errors != 0 {
                return Err(format!(
                    "tag audit failed on field {prime}, multiplier {multiplier}"
                ));
            }
            println!(
                "{prime} {multiplier} {band} {length} {} {} {} {order} {} {} {} {} {} {} {} {} {}",
                audit.accepted,
                audit.true_hints,
                audit.accepted * length,
                audit.queries,
                audit.work.tag_slopes,
                audit.work.tag_field_inversions,
                audit.work.guard_pole_rejections,
                audit.work.guard_degenerate_rejections,
                audit.work.guard_tag_errors,
                setup.guard_scalar_multiplications,
                setup.tag_evaluations,
                setup.tag_field_inversions,
            );
        }
    }
    println!("control_curves=4 catalog_entries_per_curve=3 anchor_scalar=1 band=ceil_p_to_two_thirds interval=ceil_n_to_five_sixths");
    Ok(())
}

fn height_audit() -> Result<(), String> {
    let controls = [
        control_curve(),
        Curve::new(509, 2, 10, 479, Point::Affine { x: 3, y: 68 })?,
        Curve::new(1009, 4, 10, 1069, Point::Affine { x: 0, y: 162 })?,
        Curve::new(5003, 2, 13, 5011, Point::Affine { x: 1, y: 4 })?,
    ];
    println!("preparation_scope=public_parameters relation_algorithm=exact_two_dimensional_gauss reduction_host_work=O(log_order) hidden_log_selection=false");
    println!("field multiplier denominator numerator squared_height band interval accepted true_hints uniform_numerator order tag_errors slopes");
    for curve in controls {
        let prime = curve.field_modulus();
        let order = curve.order();
        let (band, length) = determinant_parameters(curve)?;
        let preparation_started = field_multiplication_count();
        let high = high_height_probes(order)?;
        let probes = [2, order / 3, order / 2, high[0], high[1], high[2]];
        let relations = probes
            .map(|multiplier| probe_relation(&curve, multiplier))
            .into_iter()
            .collect::<Result<Vec<_>, _>>()?;
        let preparation_field_muls = field_multiplication_count() - preparation_started;
        println!("preparation field={prime} relation_count=6 field_muls={preparation_field_muls} scope=outside_guard_setup");
        for (multiplier, relation) in probes.into_iter().zip(relations) {
            let mut setup = WorkStats::default();
            let mut guard = DeterminantGuard::new(curve, multiplier, 1, band, length, &mut setup)?;
            let audit = audit_guard(&curve, &mut guard)?;
            if audit.work.guard_tag_errors != 0 {
                return Err(format!(
                    "height audit failed on field {prime}, multiplier {multiplier}"
                ));
            }
            println!(
                "{prime} {multiplier} {} {} {} {band} {length} {} {} {} {order} {} {}",
                relation.denominator,
                relation.numerator,
                relation.squared_height,
                audit.accepted,
                audit.true_hints,
                audit.accepted * length,
                audit.work.guard_tag_errors,
                audit.work.tag_slopes,
            );
        }
    }
    println!("control_curves=4 catalog_entries_per_curve=6 anchor_scalar=1 band=ceil_p_to_two_thirds interval=ceil_n_to_five_sixths high_probes=floor_sqrt_n,floor_sqrt_n_plus_1,twice_floor_sqrt_n_minus_1");
    Ok(())
}

fn coverage_audit(shorter_intervals: bool) -> Result<(), String> {
    let controls = [
        control_curve(),
        Curve::new(509, 2, 10, 479, Point::Affine { x: 3, y: 68 })?,
        Curve::new(1009, 4, 10, 1069, Point::Affine { x: 0, y: 162 })?,
    ];
    println!("scope=exhaustive_scalar_evaluator solver_benchmark=false shifts_model=ideal_independent_uniform baseline=unconditional_fixed_interval target_catalog=floor_i_n_over_9");
    println!("columns length_catalog field order guard_multiplier lattice_multiplier target band length accepted true_hints compatible_pairs accepted_pairs neutral_compatible_pairs neutral_pairs row_degree_square_sum column_degree_square_sum residual_count residual_sumset_size expanded_left_length expanded_right_length accepted_expanded_left accepted_expanded_right base_evaluations accepted_pair_tests neutral_pair_tests residual_pair_tests");
    let mut cases = 0;
    let mut higher = 0;
    let mut equal = 0;
    let mut saturated = 0;
    for curve in controls {
        let prime = curve.field_modulus();
        let order = curve.order();
        let (band, native_length) = determinant_parameters(curve)?;
        let high = high_height_probes(order)?;
        let probes = [2, order / 3, order / 2, high[0], high[1], high[2]];
        let lattice_multiplier = order.isqrt();
        let (basis, reductions) = Basis::reduce(order, lattice_multiplier)?;
        let [[a, c], [b, d]] = basis.columns;
        let row_sum = (d.abs() + b.abs()).max(c.abs() + a.abs());
        if row_sum * row_sum > 64 * i128::from(order) {
            return Err("public coverage basis fails the decoder admission condition".into());
        }
        let lengths = if shorter_intervals {
            vec![
                (
                    "two_thirds",
                    ceil_root(u128::from(order) * u128::from(order), 3),
                ),
                ("square_root", ceil_root(u128::from(order), 2)),
            ]
        } else {
            vec![("native", native_length)]
        };
        for (length_catalog, length) in lengths {
            let interval = Interval {
                start: (1 + order - length / 2) % order,
                length,
            };
            println!("basis field={prime} multiplier={lattice_multiplier} columns={:?} reductions={reductions}", basis.columns);
            for multiplier in probes {
                let setup_started = field_multiplication_count();
                let mut setup = WorkStats::default();
                let mut guard =
                    DeterminantGuard::new(curve, multiplier, 1, band, length, &mut setup)?;
                let setup_muls = field_multiplication_count() - setup_started;
                let evaluation_started = field_multiplication_count();
                let mut accepted = Vec::new();
                let mut true_hints = 0;
                let mut work = WorkStats::default();
                for scalar in 0..order {
                    let point = curve.mul(scalar, curve.generator());
                    work.guard_queries += 1;
                    if let Some(reported) = guard.hint(&curve, point, &mut work) {
                        if reported != interval {
                            return Err("coverage requires a single fixed guard interval".into());
                        }
                        accepted.push(scalar);
                        true_hints += u64::from(interval.contains(scalar, order));
                    }
                }
                if work.guard_tag_errors != 0 {
                    return Err("coverage guard evaluation failed".into());
                }
                let evaluation_muls = field_multiplication_count() - evaluation_started;
                println!("catalog length_catalog={length_catalog} field={prime} multiplier={multiplier} queries={} setup_field_muls={setup_muls} exhaustive_generation_and_guard_field_muls={evaluation_muls} tag_errors={}", work.guard_queries, work.guard_tag_errors);
                for index in 1..=8 {
                    let target = index * order / 9;
                    let report = audit_fixed_interval_coverage(
                        &basis,
                        lattice_multiplier,
                        target,
                        &accepted,
                        interval,
                    )?;
                    let denominator = report.accepted * report.accepted;
                    let neutral_denominator = order * order;
                    if denominator != 0 {
                        let left =
                            u128::from(report.compatible_pairs) * u128::from(neutral_denominator);
                        let right =
                            u128::from(report.neutral_compatible_pairs) * u128::from(denominator);
                        higher += u64::from(left > right);
                        equal += u64::from(left == right);
                    }
                    saturated += u64::from(report.residual_sumset_size == order);
                    cases += 1;
                    println!("case {length_catalog} {prime} {order} {multiplier} {lattice_multiplier} {target} {band} {length} {} {true_hints} {} {denominator} {} {neutral_denominator} {} {} {} {} {} {} {} {} {} {} {} {}",
                    report.accepted, report.compatible_pairs, report.neutral_compatible_pairs,
                    report.row_degree_square_sum, report.column_degree_square_sum,
                    report.residual_count, report.residual_sumset_size,
                    report.expanded_left_length, report.expanded_right_length,
                    report.accepted_expanded_left, report.accepted_expanded_right,
                    report.base_evaluations, report.accepted_pair_tests,
                    report.neutral_pair_tests, report.residual_pair_tests,
                );
                }
            }
        }
    }
    println!("summary cases={cases} accepted_pair_probability_above_neutral={higher} equal_to_neutral={equal} saturated_residual_sumsets={saturated}");
    Ok(())
}

fn cost_controls(certified_high_height: bool) -> Result<(), String> {
    let mut comparisons = 0;
    let mut lower_field_counts = 0;
    let mut decoder_failures = 0;
    let mut rho_failures = 0;
    if certified_high_height {
        println!("probe_catalog=certified_high_height");
        println!("probe_preparation_scope=public_parameters relation_algorithm=exact_two_dimensional_gauss reduction_host_work=O(log_order) hidden_log_selection=false");
    }
    println!("config targets_per_curve=8 hints_per_block=32 max_guard_queries=100000 max_rounds=16 max_side_entries=100000 rho_max_steps=1000000 rho_max_restarts=64");
    println!("fixture_columns field a b order generator_x generator_y candidate_curves cardinality_x_evaluations square_entries");
    println!("case_columns field scalar multiplier rho_status rho_cold_field_muls rho_steps rho_restarts rho_collision_inversions decoder_status decoder_cold_field_muls decoder_queries decoder_rounds left_entries right_entries peak_distinct peak_capacity decoder_field_muls table_bytes");
    for prime in [2003, 4001, 8009, 16001] {
        let fixture = holdout::qualify(prime, 64)?;
        let Point::Affine { x, y } = fixture.generator else {
            return Err("qualified fixture requires a finite generator".into());
        };
        println!(
            "fixture {prime} {} {} {} {x} {y} {} {} {}",
            fixture.coefficient_a,
            fixture.coefficient_b,
            fixture.order,
            fixture.candidates_tested,
            fixture.cardinality_x_evaluations,
            fixture.square_table_entries,
        );
        let curve = fixture.instantiate()?;
        let (band, length) = determinant_parameters(curve)?;
        // Public probe preparation is outside either solver's cold window.
        // Keep the historical control path free of new preparation work.
        let probes = if certified_high_height {
            let preparation_started = field_multiplication_count();
            let probes = high_height_probes(fixture.order)?;
            let relations = probes
                .map(|multiplier| probe_relation(&curve, multiplier))
                .into_iter()
                .collect::<Result<Vec<_>, _>>()?;
            let preparation_field_muls = field_multiplication_count() - preparation_started;
            println!("probe_preparation field={prime} relation_count=3 field_muls={preparation_field_muls} scope=outside_cold_windows");
            for (multiplier, relation) in probes.into_iter().zip(relations) {
                println!(
                    "probe field={prime} multiplier={multiplier} denominator={} numerator={} squared_height={}",
                    relation.denominator, relation.numerator, relation.squared_height,
                );
            }
            probes
        } else {
            [2, fixture.order / 3, fixture.order / 2]
        };
        for index in 1..=8 {
            let expected = index * fixture.order / 9;
            // Target generation belongs to the finite-control caller.
            let target = curve.mul(expected, fixture.generator);
            let before_rho = field_multiplication_count();
            let rho_curve = fixture.instantiate()?;
            let baseline = rho::solve(
                &rho_curve,
                target,
                RhoConfig {
                    seed: 0x5a17_2036 ^ prime,
                    ..RhoConfig::default()
                },
            )?;
            let rho_cold = field_multiplication_count() - before_rho;
            if baseline.scalar.is_some_and(|scalar| scalar != expected) {
                return Err("rho reference returned an incorrect scalar".into());
            }
            let rho_status = if baseline.scalar.is_some() {
                "ok"
            } else {
                "budget"
            };
            if baseline.scalar.is_none() {
                rho_failures += 1;
            }
            for multiplier in probes {
                let before_decoder = field_multiplication_count();
                let decoder_curve = fixture.instantiate()?;
                let mut setup = WorkStats::default();
                let mut guard =
                    DeterminantGuard::new(decoder_curve, multiplier, 1, band, length, &mut setup)?;
                let result = decode(
                    &decoder_curve,
                    target,
                    &mut guard,
                    DecodeConfig {
                        seed: 0x2d61_1043 ^ prime ^ multiplier,
                        ..DecodeConfig::default()
                    },
                );
                let decoder_cold = field_multiplication_count() - before_decoder;
                let (recovered, work, status) = match result {
                    Ok(report) => (Some(report.scalar), report.work, "ok".to_owned()),
                    Err(failure) => {
                        decoder_failures += 1;
                        (None, *failure.work, failure.reason.replace(' ', "_"))
                    }
                };
                if recovered.is_some_and(|scalar| scalar != expected) {
                    return Err("interval decoder returned an incorrect scalar".into());
                }
                if recovered.is_some() && baseline.scalar.is_some() {
                    comparisons += 1;
                    lower_field_counts += u64::from(decoder_cold < rho_cold);
                }
                let table_bytes = u128::from(work.peak_table_capacity)
                    * std::mem::size_of::<(Point, u64)>() as u128;
                println!(
                    "case {prime} {expected} {multiplier} {rho_status} {rho_cold} {} {} {} {status} {decoder_cold} {} {} {} {} {} {} {} {table_bytes}",
                    baseline.steps, baseline.restarts, baseline.collision_inversions,
                    work.guard_queries, work.rounds, work.left_entries, work.right_entries,
                    work.peak_table_entries, work.peak_table_capacity,
                    work.field_multiplications,
                );
            }
        }
    }
    println!("summary successful_comparisons={comparisons} decoder_lower_field_counts={lower_field_counts} decoder_failures={decoder_failures} rho_failures={rho_failures}");
    Ok(())
}

fn run() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let cold_started = field_multiplication_count();
    let curve = control_curve();
    match args.first().map(String::as_str) {
        Some("self-check") if args.len() == 1 => {
            let mut queries = 0;
            let mut left_entries = 0;
            let mut right_entries = 0;
            let mut rounds = 0;
            for expected in 0..curve.order() {
                let target = curve.mul(expected, curve.generator());
                let mut guard = CoordinateGuard::new(&curve, 34, 17, 75)?;
                let decoded = decode(
                    &curve,
                    target,
                    &mut guard,
                    DecodeConfig {
                        seed: 1234 + expected,
                        ..DecodeConfig::default()
                    },
                )
                .map_err(|failure| format!("{failure}; work={:?}", failure.work))?;
                if decoded.scalar != expected {
                    return Err(format!("target {expected} recovered as {}", decoded.scalar));
                }
                queries += decoded.work.guard_queries;
                left_entries += decoded.work.left_entries;
                right_entries += decoded.work.right_entries;
                rounds += decoded.work.rounds;
            }
            let mut guard = CoordinateGuard::new(&curve, 34, 17, 75)?;
            let audit = audit_guard(&curve, &mut guard)?;
            println!("control_curve p=101 a=6 b=9 subgroup_order=83 generator=(0,3)");
            println!("recovered_targets=83 checked_targets=83");
            println!(
                "guard_accepted={} guard_true_hints={} guard_audit_queries={}",
                audit.accepted, audit.true_hints, audit.queries
            );
            println!("decoder_guard_queries={queries} rounds={rounds} left_entries={left_entries} right_entries={right_entries}");
            println!(
                "example_scalar_37_target={:?}",
                curve.mul(37, curve.generator())
            );
        }
        Some("audit") if args.len() == 1 => {
            println!(
                "field family multiplier length accepted true_hints expected_numerator expected_denominator queries guard_scalar_mults"
            );
            let controls = [
                (101, curve),
                (
                    509,
                    Curve::new(509, 2, 10, 479, Point::Affine { x: 3, y: 68 })?,
                ),
                (
                    1009,
                    Curve::new(1009, 4, 10, 1069, Point::Affine { x: 0, y: 162 })?,
                ),
            ];
            for (field, control) in controls {
                let order = control.order();
                for family in ["multiple_x", "x_difference"] {
                    for multiplier in [1, 2, 9, 34, order / 3, order / 2, order - 1] {
                        for length in [order / 16, order.div_ceil(5), order / 2] {
                            let offset = order - length / 2;
                            let mut guard = if family == "multiple_x" {
                                CoordinateGuard::new(&control, multiplier, length, offset)?
                            } else {
                                CoordinateGuard::difference(&control, multiplier, length, offset)?
                            };
                            let audit = audit_guard(&control, &mut guard)?;
                            println!(
                                "{field} {family} {multiplier} {length} {} {} {} {} {} {}",
                                audit.accepted,
                                audit.true_hints,
                                audit.accepted * length,
                                order,
                                audit.queries,
                                audit.work.guard_scalar_multiplications,
                            );
                        }
                    }
                }
            }
            println!("control_curves=3 catalog_entries_per_curve=42");
        }
        Some("tag-audit") if args.len() == 1 => tag_audit()?,
        Some("height-audit") if args.len() == 1 => height_audit()?,
        Some("cost-controls") if args.len() == 1 => cost_controls(false)?,
        Some("height-cost-controls") if args.len() == 1 => cost_controls(true)?,
        Some("coverage-audit") if args.len() == 1 => coverage_audit(false)?,
        Some("coverage-length-audit") if args.len() == 1 => coverage_audit(true)?,
        Some("tag-solve") if args.len() == 3 => {
            let target = Point::Affine { x: number(&args[1])?, y: number(&args[2])? };
            let (band, length) = determinant_parameters(curve)?;
            let setup_started = field_multiplication_count();
            let mut setup = WorkStats::default();
            let mut guard = DeterminantGuard::new(curve, 2, 1, band, length, &mut setup)?;
            setup.field_multiplications = field_multiplication_count() - setup_started;
            let decoded = decode(&curve, target, &mut guard, DecodeConfig::default())
                .map_err(|failure| format!("{failure}; work={:?}", failure.work))?;
            println!("scalar={}", decoded.scalar);
            println!("guard_setup={setup:?}");
            println!("work={:?}", decoded.work);
            println!("cold_field_multiplications={}", field_multiplication_count() - cold_started);
        }
        Some("solve") if args.len() == 3 => {
            let target = Point::Affine { x: number(&args[1])?, y: number(&args[2])? };
            let mut guard = CoordinateGuard::new(&curve, 34, 17, 75)?;
            let decoded = decode(&curve, target, &mut guard, DecodeConfig::default())
                .map_err(|failure| format!("{failure}; work={:?}", failure.work))?;
            println!("scalar={}", decoded.scalar);
            println!("work={:?}", decoded.work);
            println!("cold_field_multiplications={}", field_multiplication_count() - cold_started);
        }
        Some("solve") if args.len() == 2 && args[1] == "infinity" => {
            let mut guard = CoordinateGuard::new(&curve, 34, 17, 75)?;
            let decoded = decode(&curve, Point::Infinity, &mut guard, DecodeConfig::default())
                .map_err(|failure| format!("{failure}; work={:?}", failure.work))?;
            println!("scalar={}", decoded.scalar);
            println!("work={:?}", decoded.work);
        }
        _ => {
            return Err(
                "usage: interval-hint-decoder self-check | audit | tag-audit | height-audit | cost-controls | height-cost-controls | coverage-audit | coverage-length-audit | solve X Y | solve infinity | tag-solve X Y"
                    .into(),
            )
        }
    }
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("{error}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_root_parameters_round_up_at_integer_boundaries() {
        assert_eq!(ceil_root(0, 3), 0);
        assert_eq!(ceil_root(27, 3), 3);
        assert_eq!(ceil_root(28, 3), 4);
        assert_eq!(ceil_root(1 << 60, 6), 1 << 10);
        assert_eq!(ceil_root((1 << 60) + 1, 6), (1 << 10) + 1);
        assert_eq!(determinant_parameters(control_curve()).unwrap(), (22, 40));
    }
}

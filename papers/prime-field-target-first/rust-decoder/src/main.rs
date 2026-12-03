use interval_hint_decoder::curve::{Curve, Point};
use interval_hint_decoder::determinant::DeterminantGuard;
use interval_hint_decoder::guard::{audit_guard, CoordinateGuard};
use interval_hint_decoder::{control_curve, decode, DecodeConfig, WorkStats};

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

fn run() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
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
        Some("tag-solve") if args.len() == 3 => {
            let target = curve.point(number(&args[1])?, number(&args[2])?)?;
            let (band, length) = determinant_parameters(curve)?;
            let mut setup = WorkStats::default();
            let mut guard = DeterminantGuard::new(curve, 2, 1, band, length, &mut setup)?;
            let decoded = decode(&curve, target, &mut guard, DecodeConfig::default())
                .map_err(|failure| format!("{failure}; work={:?}", failure.work))?;
            println!("scalar={}", decoded.scalar);
            println!("guard_setup={setup:?}");
            println!("work={:?}", decoded.work);
        }
        Some("solve") if args.len() == 3 => {
            let target = curve.point(number(&args[1])?, number(&args[2])?)?;
            let mut guard = CoordinateGuard::new(&curve, 34, 17, 75)?;
            let decoded = decode(&curve, target, &mut guard, DecodeConfig::default())
                .map_err(|failure| format!("{failure}; work={:?}", failure.work))?;
            println!("scalar={}", decoded.scalar);
            println!("work={:?}", decoded.work);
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
                "usage: interval-hint-decoder self-check | audit | tag-audit | solve X Y | solve infinity | tag-solve X Y"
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

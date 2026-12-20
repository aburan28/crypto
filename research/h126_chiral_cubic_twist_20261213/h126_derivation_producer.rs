use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fmt;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    generator: Point,
}

const CURVE: Curve = Curve {
    p: 157,
    a: 1,
    b: 4,
    r: 151,
    generator: Point::Affine { x: 0, y: 2 },
};

#[derive(Clone, Copy, Debug, Default)]
struct Counts {
    field_add_sub: u64,
    field_mul: u64,
    field_inv: u64,
    field_pow_mul: u64,
    group_add: u64,
    group_double: u64,
    marker_evaluations: u64,
    class_evaluations: u64,
}

impl Counts {
    fn add_assign(&mut self, other: Self) {
        self.field_add_sub += other.field_add_sub;
        self.field_mul += other.field_mul;
        self.field_inv += other.field_inv;
        self.field_pow_mul += other.field_pow_mul;
        self.group_add += other.group_add;
        self.group_double += other.group_double;
        self.marker_evaluations += other.marker_evaluations;
        self.class_evaluations += other.class_evaluations;
    }

    fn fields(self) -> [u64; 8] {
        [
            self.field_add_sub,
            self.field_mul,
            self.field_inv,
            self.field_pow_mul,
            self.group_add,
            self.group_double,
            self.marker_evaluations,
            self.class_evaluations,
        ]
    }
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Phase {
    Class(u8),
    Branch,
    Pole,
}

impl Phase {
    fn is_regular(self) -> bool {
        matches!(self, Self::Class(_))
    }
}

impl fmt::Display for Phase {
    fn fmt(&self, output: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Class(value) => write!(output, "{value}"),
            Self::Branch => write!(output, "B"),
            Self::Pole => write!(output, "P"),
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Observation {
    normalized: [Phase; 8],
    raw: [Phase; 8],
    leading: u64,
    regular_values: [u64; 8],
}

#[derive(Clone, Copy, Debug)]
struct TraceRow {
    point: Point,
    traces: [i64; 3],
}

fn add_raw(left: u64, right: u64, p: u64) -> u64 {
    ((left as u128 + right as u128) % p as u128) as u64
}

fn sub_raw(left: u64, right: u64, p: u64) -> u64 {
    if left >= right {
        left - right
    } else {
        p - (right - left)
    }
}

fn mul_raw(left: u64, right: u64, p: u64) -> u64 {
    ((left as u128 * right as u128) % p as u128) as u64
}

fn pow_raw(mut base: u64, mut exponent: u64, p: u64) -> u64 {
    let mut result = 1_u64;
    while exponent > 0 {
        if exponent & 1 == 1 {
            result = mul_raw(result, base, p);
        }
        base = mul_raw(base, base, p);
        exponent >>= 1;
    }
    result
}

fn add(left: u64, right: u64, curve: Curve, counts: &mut Counts) -> u64 {
    counts.field_add_sub += 1;
    add_raw(left, right, curve.p)
}

fn sub(left: u64, right: u64, curve: Curve, counts: &mut Counts) -> u64 {
    counts.field_add_sub += 1;
    sub_raw(left, right, curve.p)
}

fn mul(left: u64, right: u64, curve: Curve, counts: &mut Counts) -> u64 {
    counts.field_mul += 1;
    mul_raw(left, right, curve.p)
}

fn pow(base: u64, mut exponent: u64, curve: Curve, counts: &mut Counts) -> u64 {
    let mut result = 1_u64;
    let mut value = base;
    while exponent > 0 {
        if exponent & 1 == 1 {
            result = mul(result, value, curve, counts);
            counts.field_pow_mul += 1;
        }
        value = mul(value, value, curve, counts);
        counts.field_pow_mul += 1;
        exponent >>= 1;
    }
    result
}

fn inv(value: u64, curve: Curve, counts: &mut Counts) -> Result<u64, String> {
    if value == 0 {
        return Err("attempted inversion of zero".to_string());
    }
    counts.field_inv += 1;
    Ok(pow(value, curve.p - 2, curve, counts))
}

fn div(numerator: u64, denominator: u64, curve: Curve, counts: &mut Counts) -> Result<u64, String> {
    Ok(mul(
        numerator,
        inv(denominator, curve, counts)?,
        curve,
        counts,
    ))
}

fn affine(point: Point) -> Result<(u64, u64), String> {
    match point {
        Point::Infinity => Err("expected affine point".to_string()),
        Point::Affine { x, y } => Ok((x, y)),
    }
}

fn negate(point: Point, p: u64) -> Point {
    match point {
        Point::Infinity => Point::Infinity,
        Point::Affine { x, y } => Point::Affine {
            x,
            y: if y == 0 { 0 } else { p - y },
        },
    }
}

fn on_curve(point: Point, curve: Curve) -> bool {
    match point {
        Point::Infinity => true,
        Point::Affine { x, y } => {
            mul_raw(y, y, curve.p)
                == add_raw(
                    add_raw(
                        mul_raw(x, mul_raw(x, x, curve.p), curve.p),
                        mul_raw(curve.a, x, curve.p),
                        curve.p,
                    ),
                    curve.b,
                    curve.p,
                )
        }
    }
}

fn point_add(
    left: Point,
    right: Point,
    curve: Curve,
    counts: &mut Counts,
) -> Result<Point, String> {
    match (left, right) {
        (Point::Infinity, point) | (point, Point::Infinity) => Ok(point),
        (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
            if x1 == x2 && add(y1, y2, curve, counts) == 0 {
                counts.group_add += 1;
                return Ok(Point::Infinity);
            }
            let slope = if x1 == x2 {
                counts.group_double += 1;
                let numerator = add(
                    mul(3, mul(x1, x1, curve, counts), curve, counts),
                    curve.a,
                    curve,
                    counts,
                );
                div(numerator, mul(2, y1, curve, counts), curve, counts)?
            } else {
                counts.group_add += 1;
                div(
                    sub(y2, y1, curve, counts),
                    sub(x2, x1, curve, counts),
                    curve,
                    counts,
                )?
            };
            let x3 = sub(
                sub(mul(slope, slope, curve, counts), x1, curve, counts),
                x2,
                curve,
                counts,
            );
            let y3 = sub(
                mul(slope, sub(x1, x3, curve, counts), curve, counts),
                y1,
                curve,
                counts,
            );
            let output = Point::Affine { x: x3, y: y3 };
            if !on_curve(output, curve) {
                return Err("point addition left curve".to_string());
            }
            Ok(output)
        }
    }
}

fn scalar_mul(
    mut scalar: u64,
    point: Point,
    curve: Curve,
    counts: &mut Counts,
) -> Result<Point, String> {
    let mut result = Point::Infinity;
    let mut addend = point;
    while scalar > 0 {
        if scalar & 1 == 1 {
            result = point_add(result, addend, curve, counts)?;
        }
        addend = point_add(addend, addend, curve, counts)?;
        scalar >>= 1;
    }
    Ok(result)
}

fn tangent_slope(point: Point, curve: Curve, counts: &mut Counts) -> Result<u64, String> {
    let (x, y) = affine(point)?;
    let numerator = add(
        mul(3, mul(x, x, curve, counts), curve, counts),
        curve.a,
        curve,
        counts,
    );
    div(numerator, mul(2, y, curve, counts), curve, counts)
}

fn chord_slope(
    left: Point,
    right: Point,
    curve: Curve,
    counts: &mut Counts,
) -> Result<u64, String> {
    let (x1, y1) = affine(left)?;
    let (x2, y2) = affine(right)?;
    if x1 == x2 {
        return Err("vertical Miller chord".to_string());
    }
    div(
        sub(y2, y1, curve, counts),
        sub(x2, x1, curve, counts),
        curve,
        counts,
    )
}

fn line_value(
    base: Point,
    slope: u64,
    input: Point,
    curve: Curve,
    counts: &mut Counts,
) -> Result<u64, String> {
    let (xb, yb) = affine(base)?;
    let (x, y) = affine(input)?;
    Ok(sub(
        sub(y, yb, curve, counts),
        mul(slope, sub(x, xb, curve, counts), curve, counts),
        curve,
        counts,
    ))
}

fn regular_value(
    input: Point,
    q: Point,
    q2: Point,
    q3: Point,
    slope1: u64,
    slope2: u64,
    curve: Curve,
    counts: &mut Counts,
) -> Result<u64, String> {
    let (x, _) = affine(input)?;
    let (x2, _) = affine(q2)?;
    let (x3, _) = affine(q3)?;
    let line1 = line_value(q, slope1, input, curve, counts)?;
    let line2 = line_value(q2, slope2, input, curve, counts)?;
    let vertical2 = sub(x, x2, curve, counts);
    let vertical3 = sub(x, x3, curve, counts);
    let numerator = mul(line1, line2, curve, counts);
    let denominator = mul(vertical2, vertical3, curve, counts);
    if denominator != 0 {
        let value = div(numerator, denominator, curve, counts)?;
        if value == 0 {
            return Err("unexpected regular Miller zero".to_string());
        }
        return Ok(value);
    }
    if numerator != 0 || input == q3 {
        return Err("unexpected Miller pole".to_string());
    }
    let derivative_y = tangent_slope(input, curve, counts)?;
    let derivative_line1 = sub(derivative_y, slope1, curve, counts);
    let derivative_line2 = sub(derivative_y, slope2, curve, counts);
    let derivative_numerator = add(
        mul(derivative_line1, line2, curve, counts),
        mul(line1, derivative_line2, curve, counts),
        curve,
        counts,
    );
    let derivative_denominator = add(vertical2, vertical3, curve, counts);
    let value = div(derivative_numerator, derivative_denominator, curve, counts)?;
    if value == 0 {
        return Err("cancelled Miller unit is zero".to_string());
    }
    Ok(value)
}

fn leading_unit(
    q: Point,
    q2: Point,
    q3: Point,
    slope1: u64,
    slope2: u64,
    curve: Curve,
    counts: &mut Counts,
) -> Result<u64, String> {
    let (x, y) = affine(q)?;
    let (x2, _) = affine(q2)?;
    let (x3, _) = affine(q3)?;
    let slope1_squared = mul(slope1, slope1, curve, counts);
    let second = div(
        sub(mul(3, x, curve, counts), slope1_squared, curve, counts),
        mul(2, y, curve, counts),
        curve,
        counts,
    )?;
    let numerator = mul(second, sub(slope1, slope2, curve, counts), curve, counts);
    let denominator = mul(
        sub(x, x2, curve, counts),
        sub(x, x3, curve, counts),
        curve,
        counts,
    );
    let value = div(numerator, denominator, curve, counts)?;
    if value == 0 {
        return Err("leading Miller unit is zero".to_string());
    }
    Ok(value)
}

fn least_cubic_nonresidue(curve: Curve, counts: &mut Counts) -> Result<u64, String> {
    for candidate in 2..curve.p {
        if pow(candidate, (curve.p - 1) / 3, curve, counts) != 1 {
            return Ok(candidate);
        }
    }
    Err("cubic nonresidue not found".to_string())
}

fn cubic_class(
    value: u64,
    nonresidue_key: u64,
    curve: Curve,
    counts: &mut Counts,
) -> Result<u8, String> {
    if value == 0 {
        return Err("zero has no cubic class".to_string());
    }
    counts.class_evaluations += 1;
    let key = pow(value, (curve.p - 1) / 3, curve, counts);
    if key == 1 {
        Ok(0)
    } else if key == nonresidue_key {
        Ok(1)
    } else if key == mul_raw(nonresidue_key, nonresidue_key, curve.p) {
        Ok(2)
    } else {
        Err("cubic class key not represented".to_string())
    }
}

fn markers(curve: Curve, counts: &mut Counts) -> Result<[Point; 8], String> {
    let mut output = [Point::Infinity; 8];
    let mut point = Point::Infinity;
    for marker in &mut output {
        point = point_add(point, curve.generator, curve, counts)?;
        *marker = point;
    }
    Ok(output)
}

fn observe(
    curve: Curve,
    q: Point,
    marker_points: [Point; 8],
    nonresidue_key: u64,
    counts: &mut Counts,
) -> Result<Observation, String> {
    if q == Point::Infinity || !on_curve(q, curve) {
        return Err("invalid target".to_string());
    }
    let q2 = point_add(q, q, curve, counts)?;
    let q3 = point_add(q2, q, curve, counts)?;
    if q2 == Point::Infinity || q3 == Point::Infinity {
        return Err("exceptional low-order target".to_string());
    }
    let slope1 = tangent_slope(q, curve, counts)?;
    let slope2 = chord_slope(q2, q, curve, counts)?;
    let leading = leading_unit(q, q2, q3, slope1, slope2, curve, counts)?;
    let inverse_leading = inv(leading, curve, counts)?;
    let mut normalized = [Phase::Branch; 8];
    let mut raw = [Phase::Branch; 8];
    let mut regular_values = [0_u64; 8];
    for (index, marker) in marker_points.into_iter().enumerate() {
        counts.marker_evaluations += 1;
        if marker == q {
            normalized[index] = Phase::Branch;
            raw[index] = Phase::Branch;
        } else if marker == q3 {
            normalized[index] = Phase::Pole;
            raw[index] = Phase::Pole;
        } else {
            let value = regular_value(marker, q, q2, q3, slope1, slope2, curve, counts)?;
            regular_values[index] = value;
            raw[index] = Phase::Class(cubic_class(value, nonresidue_key, curve, counts)?);
            let normalized_value = mul(value, inverse_leading, curve, counts);
            normalized[index] = Phase::Class(cubic_class(
                normalized_value,
                nonresidue_key,
                curve,
                counts,
            )?);
        }
    }
    Ok(Observation {
        normalized,
        raw,
        leading,
        regular_values,
    })
}

fn enumerate_affine(curve: Curve) -> Vec<Point> {
    let mut points = Vec::new();
    for x in 0..curve.p {
        let rhs = add_raw(
            add_raw(
                mul_raw(x, mul_raw(x, x, curve.p), curve.p),
                mul_raw(curve.a, x, curve.p),
                curve.p,
            ),
            curve.b,
            curve.p,
        );
        for y in 0..curve.p {
            if mul_raw(y, y, curve.p) == rhs {
                points.push(Point::Affine { x, y });
            }
        }
    }
    points
}

fn scale_point(point: Point, u: u64, p: u64) -> Point {
    match point {
        Point::Infinity => Point::Infinity,
        Point::Affine { x, y } => {
            let u2 = mul_raw(u, u, p);
            Point::Affine {
                x: mul_raw(u2, x, p),
                y: mul_raw(mul_raw(u2, u, p), y, p),
            }
        }
    }
}

fn scale_curve(curve: Curve, u: u64) -> Curve {
    let u2 = mul_raw(u, u, curve.p);
    let u4 = mul_raw(u2, u2, curve.p);
    Curve {
        p: curve.p,
        a: mul_raw(u4, curve.a, curve.p),
        b: mul_raw(mul_raw(u4, u2, curve.p), curve.b, curve.p),
        r: curve.r,
        generator: scale_point(curve.generator, u, curve.p),
    }
}

fn point_coordinates(point: Point) -> Result<(u64, u64), String> {
    affine(point)
}

fn phase_vector(phases: &[Phase; 8]) -> String {
    phases
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(",")
}

fn parse_u64(value: &str, field: &str) -> Result<u64, String> {
    value
        .parse()
        .map_err(|_| format!("invalid {field}: {value}"))
}

fn parse_i64(value: &str, field: &str) -> Result<i64, String> {
    value
        .parse()
        .map_err(|_| format!("invalid {field}: {value}"))
}

fn read_trace_rows(path: &Path) -> Result<Vec<TraceRow>, String> {
    let input = fs::read_to_string(path).map_err(|error| error.to_string())?;
    let mut lines = input.lines();
    let header =
        "curve_id\tx\ty\tcount0\tcount1\tcount2\ttau0\ttau1\ttau2\te2\te3\tfeature_a\tfeature_b";
    if lines.next() != Some(header) {
        return Err("H125 feature header mismatch".to_string());
    }
    let mut rows = Vec::new();
    for (index, line) in lines.enumerate() {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 13 || fields[0] != "h125-fp157-a1-b4-r151" {
            return Err(format!("H125 trace row {} mismatch", index + 2));
        }
        rows.push(TraceRow {
            point: Point::Affine {
                x: parse_u64(fields[1], "trace x")?,
                y: parse_u64(fields[2], "trace y")?,
            },
            traces: [
                parse_i64(fields[6], "tau0")?,
                parse_i64(fields[7], "tau1")?,
                parse_i64(fields[8], "tau2")?,
            ],
        });
    }
    if rows.len() != 150 {
        return Err(format!("expected 150 H125 rows, got {}", rows.len()));
    }
    Ok(rows)
}

fn vandermonde(traces: [i64; 3]) -> i64 {
    (traces[0] - traces[1]) * (traces[1] - traces[2]) * (traces[2] - traces[0])
}

fn trace_audit(rows: &[TraceRow]) -> Result<(u64, u64, u64), String> {
    let by_point: BTreeMap<Point, [i64; 3]> =
        rows.iter().map(|row| (row.point, row.traces)).collect();
    if by_point.len() != 150 {
        return Err("duplicate H125 trace point".to_string());
    }
    let nonzero = rows
        .iter()
        .filter(|row| vandermonde(row.traces) != 0)
        .count() as u64;
    let mut pairs = 0_u64;
    let mut ordered_differences = 0_u64;
    for row in rows {
        let negative = negate(row.point, CURVE.p);
        if row.point < negative {
            pairs += 1;
            if by_point.get(&negative).copied() != Some(row.traces) {
                ordered_differences += 1;
            }
        }
    }
    if pairs != 75 {
        return Err(format!("expected 75 trace negation pairs, got {pairs}"));
    }
    Ok((pairs, ordered_differences, nonzero))
}

fn run(trace_path: &Path, output_dir: &Path) -> Result<(), String> {
    if CURVE.p % 3 != 1 || !on_curve(CURVE.generator, CURVE) {
        return Err("invalid frozen curve".to_string());
    }
    let mut order_counts = Counts::default();
    if scalar_mul(CURVE.r, CURVE.generator, CURVE, &mut order_counts)? != Point::Infinity {
        return Err("generator order mismatch".to_string());
    }
    let points = enumerate_affine(CURVE);
    if points.len() as u64 + 1 != CURVE.r {
        return Err("curve census mismatch".to_string());
    }
    let trace_rows = read_trace_rows(trace_path)?;
    let (trace_pairs, trace_ordered_differences, nonzero_vandermonde_rows) =
        trace_audit(&trace_rows)?;

    fs::create_dir_all(output_dir).map_err(|error| error.to_string())?;
    let phase_file =
        File::create(output_dir.join("phases.tsv")).map_err(|error| error.to_string())?;
    let mut phase_output = BufWriter::new(phase_file);
    write!(phase_output, "x\ty").map_err(|error| error.to_string())?;
    for index in 1..=8 {
        write!(phase_output, "\tphi{index}").map_err(|error| error.to_string())?;
    }
    for index in 1..=8 {
        write!(phase_output, "\traw{index}").map_err(|error| error.to_string())?;
    }
    writeln!(phase_output).map_err(|error| error.to_string())?;

    let mut primary_setup = Counts::default();
    let marker_points = markers(CURVE, &mut primary_setup)?;
    let nonresidue = least_cubic_nonresidue(CURVE, &mut primary_setup)?;
    let nonresidue_key = pow(nonresidue, (CURVE.p - 1) / 3, CURVE, &mut primary_setup);
    let mut observations = BTreeMap::new();
    let mut primary_total = primary_setup;
    let mut scale_totals = Counts::default();
    let mut raw_scale_mismatch_rows = 0_u64;
    let mut branch_entries = 0_u64;
    let mut pole_entries = 0_u64;
    let mut unique_vectors = BTreeSet::new();

    for &point in &points {
        let mut target_counts = Counts::default();
        let observation = observe(
            CURVE,
            point,
            marker_points,
            nonresidue_key,
            &mut target_counts,
        )?;
        primary_total.add_assign(target_counts);
        unique_vectors.insert(phase_vector(&observation.normalized));
        branch_entries += observation
            .normalized
            .iter()
            .filter(|&&phase| phase == Phase::Branch)
            .count() as u64;
        pole_entries += observation
            .normalized
            .iter()
            .filter(|&&phase| phase == Phase::Pole)
            .count() as u64;

        let mut raw_changed = false;
        for u in [2_u64, 3] {
            let scaled_curve = scale_curve(CURVE, u);
            let scaled_point = scale_point(point, u, CURVE.p);
            let mut scaled_counts = Counts::default();
            let scaled_markers = markers(scaled_curve, &mut scaled_counts)?;
            let scaled = observe(
                scaled_curve,
                scaled_point,
                scaled_markers,
                nonresidue_key,
                &mut scaled_counts,
            )?;
            scale_totals.add_assign(scaled_counts);
            let u2 = mul_raw(u, u, CURVE.p);
            let u4 = mul_raw(u2, u2, CURVE.p);
            let expected_leading = mul_raw(
                observation.leading,
                pow_raw(u4, CURVE.p - 2, CURVE.p),
                CURVE.p,
            );
            if scaled.leading != expected_leading {
                return Err(format!(
                    "leading-unit scale law failed at {:?} for u={u}",
                    point
                ));
            }
            for index in 0..8 {
                if observation.normalized[index].is_regular()
                    && scaled.regular_values[index]
                        != mul_raw(u2, observation.regular_values[index], CURVE.p)
                {
                    return Err(format!(
                        "Miller-value scale law failed at {:?}, marker {}, u={u}",
                        point,
                        index + 1
                    ));
                }
            }
            if scaled.normalized != observation.normalized {
                return Err(format!(
                    "normalized scale invariance failed at {:?} for u={u}",
                    point
                ));
            }
            raw_changed |= scaled.raw != observation.raw;
        }
        raw_scale_mismatch_rows += u64::from(raw_changed);
        let (x, y) = point_coordinates(point)?;
        write!(phase_output, "{x}\t{y}").map_err(|error| error.to_string())?;
        for phase in observation.normalized {
            write!(phase_output, "\t{phase}").map_err(|error| error.to_string())?;
        }
        for phase in observation.raw {
            write!(phase_output, "\t{phase}").map_err(|error| error.to_string())?;
        }
        writeln!(phase_output).map_err(|error| error.to_string())?;
        observations.insert(point, observation);
    }
    phase_output.flush().map_err(|error| error.to_string())?;

    let mut negation_pairs = 0_u64;
    let mut complete_vector_differences = 0_u64;
    let mut regular_phase_differences = 0_u64;
    let mut regular_compared_entries = 0_u64;
    for (&point, observation) in &observations {
        let negative = negate(point, CURVE.p);
        if point < negative {
            negation_pairs += 1;
            let other = observations
                .get(&negative)
                .ok_or_else(|| "missing negated observation".to_string())?;
            complete_vector_differences += u64::from(observation.normalized != other.normalized);
            let mut pair_differs = false;
            for index in 0..8 {
                let left = observation.normalized[index];
                let right = other.normalized[index];
                if left.is_regular() && right.is_regular() {
                    regular_compared_entries += 1;
                    pair_differs |= left != right;
                }
            }
            regular_phase_differences += u64::from(pair_differs);
        }
    }
    if negation_pairs != 75 {
        return Err(format!(
            "expected 75 phase negation pairs, got {negation_pairs}"
        ));
    }

    let costs_file =
        File::create(output_dir.join("costs.tsv")).map_err(|error| error.to_string())?;
    let mut costs = BufWriter::new(costs_file);
    writeln!(costs, "stream\tfield_add_sub\tfield_mul\tfield_inv\tfield_pow_mul\tgroup_add\tgroup_double\tmarker_evaluations\tclass_evaluations")
        .map_err(|error| error.to_string())?;
    for (name, values) in [
        ("primary", primary_total.fields()),
        ("scale_controls", scale_totals.fields()),
    ] {
        write!(costs, "{name}").map_err(|error| error.to_string())?;
        for value in values {
            write!(costs, "\t{value}").map_err(|error| error.to_string())?;
        }
        writeln!(costs).map_err(|error| error.to_string())?;
    }
    costs.flush().map_err(|error| error.to_string())?;

    let admitted = unique_vectors.len() >= 2 && regular_phase_differences >= 1;
    let summary = format!(
        concat!(
            "{{\n",
            "  \"schema\": \"h126-derivation-summary-v1\",\n",
            "  \"target_rows\": {},\n",
            "  \"trace_negation_pairs\": {},\n",
            "  \"trace_ordered_differences\": {},\n",
            "  \"nonzero_vandermonde_rows\": {},\n",
            "  \"unique_normalized_vectors\": {},\n",
            "  \"branch_entries\": {},\n",
            "  \"pole_entries\": {},\n",
            "  \"negation_pairs\": {},\n",
            "  \"complete_vector_distinguished_pairs\": {},\n",
            "  \"regular_both_compared_entries\": {},\n",
            "  \"regular_phase_distinguished_pairs\": {},\n",
            "  \"raw_scale_mismatch_rows\": {},\n",
            "  \"normalized_scale_failures\": 0,\n",
            "  \"fresh_panel_admitted\": {}\n",
            "}}\n"
        ),
        points.len(),
        trace_pairs,
        trace_ordered_differences,
        nonzero_vandermonde_rows,
        unique_vectors.len(),
        branch_entries,
        pole_entries,
        negation_pairs,
        complete_vector_differences,
        regular_compared_entries,
        regular_phase_differences,
        raw_scale_mismatch_rows,
        admitted
    );
    fs::write(output_dir.join("summary.json"), summary).map_err(|error| error.to_string())?;
    println!(
        "h126 derivation: targets={} vectors={} regular-negation={}/{} admitted={}",
        points.len(),
        unique_vectors.len(),
        regular_phase_differences,
        negation_pairs,
        admitted
    );
    Ok(())
}

fn self_test() -> Result<(), String> {
    let mut setup_counts = Counts::default();
    let nonresidue = least_cubic_nonresidue(CURVE, &mut setup_counts)?;
    if nonresidue < 2 || pow_raw(nonresidue, 52, 157) == 1 {
        return Err("invalid cubic nonresidue".to_string());
    }
    let nonresidue_key = pow_raw(nonresidue, 52, 157);
    let mut counts = Counts::default();
    let marker_points = markers(CURVE, &mut counts)?;
    let observation = observe(
        CURVE,
        CURVE.generator,
        marker_points,
        nonresidue_key,
        &mut counts,
    )?;
    if observation.normalized[0] != Phase::Branch {
        return Err("generator marker should be a branch".to_string());
    }
    for u in [2_u64, 3] {
        let scaled = scale_curve(CURVE, u);
        let mut scaled_counts = Counts::default();
        let scaled_markers = markers(scaled, &mut scaled_counts)?;
        let transformed = observe(
            scaled,
            scale_point(CURVE.generator, u, CURVE.p),
            scaled_markers,
            nonresidue_key,
            &mut scaled_counts,
        )?;
        if transformed.normalized != observation.normalized {
            return Err("self-test scale invariance failure".to_string());
        }
    }
    println!("h126 derivation producer self-test: pass");
    Ok(())
}

fn main() {
    let arguments: Vec<String> = env::args().collect();
    let result = match arguments.as_slice() {
        [_, flag] if flag == "--self-test" => self_test(),
        [_, trace_path, output_dir] => run(Path::new(trace_path), Path::new(output_dir)),
        _ => Err(format!(
            "usage: {} --self-test | <h125-features.tsv> <output-dir>",
            arguments.first().map(String::as_str).unwrap_or("h126")
        )),
    };
    if let Err(error) = result {
        eprintln!("h126 derivation producer: {error}");
        std::process::exit(1);
    }
}

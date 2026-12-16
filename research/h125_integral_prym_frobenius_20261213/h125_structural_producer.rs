use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs::File;
use std::io::{BufWriter, Write};

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    id: &'static str,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    generator: Point,
}

#[derive(Clone, Copy, Debug, Default)]
struct Counts {
    field_add_sub: u64,
    field_mul: u64,
    field_inv: u64,
    field_pow_mul: u64,
    group_add: u64,
    group_double: u64,
    base_points_visited: u64,
    cube_table_lookups: u64,
}

impl Counts {
    fn add_assign(&mut self, other: Self) {
        self.field_add_sub += other.field_add_sub;
        self.field_mul += other.field_mul;
        self.field_inv += other.field_inv;
        self.field_pow_mul += other.field_pow_mul;
        self.group_add += other.group_add;
        self.group_double += other.group_double;
        self.base_points_visited += other.base_points_visited;
        self.cube_table_lookups += other.cube_table_lookups;
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Observation {
    cover_counts: [u64; 3],
    traces: [i64; 3],
    e2: i64,
    e3: i64,
    feature_a: u8,
    feature_b: u8,
}

const CURVES: [Curve; 5] = [
    Curve {
        id: "h125-fp157-a1-b4-r151",
        p: 157,
        a: 1,
        b: 4,
        r: 151,
        generator: Point::Affine { x: 0, y: 2 },
    },
    Curve {
        id: "h125-fp163-a1-b4-r163",
        p: 163,
        a: 1,
        b: 4,
        r: 163,
        generator: Point::Affine { x: 0, y: 2 },
    },
    Curve {
        id: "h125-fp181-a1-b5-r199",
        p: 181,
        a: 1,
        b: 5,
        r: 199,
        generator: Point::Affine { x: 0, y: 27 },
    },
    Curve {
        id: "h125-fp193-a1-b5-r193",
        p: 193,
        a: 1,
        b: 5,
        r: 193,
        generator: Point::Affine { x: 1, y: 59 },
    },
    Curve {
        id: "h125-fp199-a1-b3-r197",
        p: 199,
        a: 1,
        b: 3,
        r: 197,
        generator: Point::Affine { x: 1, y: 76 },
    },
];

fn add_raw(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 + y as u128) % p as u128) as u64
}

fn sub_raw(x: u64, y: u64, p: u64) -> u64 {
    if x >= y {
        x - y
    } else {
        p - (y - x)
    }
}

fn mul_raw(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 * y as u128) % p as u128) as u64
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

fn add(x: u64, y: u64, curve: Curve, counts: &mut Counts) -> u64 {
    counts.field_add_sub += 1;
    add_raw(x, y, curve.p)
}

fn sub(x: u64, y: u64, curve: Curve, counts: &mut Counts) -> u64 {
    counts.field_add_sub += 1;
    sub_raw(x, y, curve.p)
}

fn mul(x: u64, y: u64, curve: Curve, counts: &mut Counts) -> u64 {
    counts.field_mul += 1;
    mul_raw(x, y, curve.p)
}

fn pow(base: u64, mut exponent: u64, curve: Curve, counts: &mut Counts) -> u64 {
    let mut value = base;
    let mut result = 1_u64;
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
    let inverse = inv(denominator, curve, counts)?;
    Ok(mul(numerator, inverse, curve, counts))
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

fn enumerate_affine(curve: Curve) -> Vec<Point> {
    let mut roots = vec![Vec::<u64>::new(); curve.p as usize];
    for y in 0..curve.p {
        roots[mul_raw(y, y, curve.p) as usize].push(y);
    }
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
        for &y in &roots[rhs as usize] {
            points.push(Point::Affine { x, y });
        }
    }
    points
}

fn least_cubic_nonresidue(p: u64) -> Result<u64, String> {
    for value in 2..p {
        if pow_raw(value, (p - 1) / 3, p) != 1 {
            return Ok(value);
        }
    }
    Err("no cubic nonresidue".to_string())
}

fn cube_root_counts(p: u64) -> Vec<u8> {
    let mut roots = vec![0_u8; p as usize];
    for z in 0..p {
        roots[pow_raw(z, 3, p) as usize] += 1;
    }
    roots
}

fn affine(point: Point) -> Result<(u64, u64), String> {
    match point {
        Point::Infinity => Err("expected affine point".to_string()),
        Point::Affine { x, y } => Ok((x, y)),
    }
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
        return Err("vertical chord in Miller function".to_string());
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

fn miller_regular_value(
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
            return Err("unexpected uncancelled finite zero".to_string());
        }
        return Ok(value);
    }
    if numerator != 0 || input == q3 {
        return Err("unexpected Miller denominator zero".to_string());
    }
    let derivative_y = tangent_slope(input, curve, counts)?;
    let d_line1 = sub(derivative_y, slope1, curve, counts);
    let d_line2 = sub(derivative_y, slope2, curve, counts);
    let d_numerator = add(
        mul(d_line1, line2, curve, counts),
        mul(line1, d_line2, curve, counts),
        curve,
        counts,
    );
    let d_denominator = add(vertical3, vertical2, curve, counts);
    let value = div(d_numerator, d_denominator, curve, counts)?;
    if value == 0 {
        return Err("cancelled Miller unit is zero".to_string());
    }
    Ok(value)
}

fn q_leading_unit(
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
    let second = div(
        sub(
            mul(3, x, curve, counts),
            mul(slope1, slope1, curve, counts),
            curve,
            counts,
        ),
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
        return Err("leading Miller unit at Q is zero".to_string());
    }
    Ok(value)
}

fn mod5(value: i64) -> u8 {
    value.rem_euclid(5) as u8
}

fn observe(curve: Curve, q: Point, counts: &mut Counts) -> Result<Observation, String> {
    if q == Point::Infinity || !on_curve(q, curve) {
        return Err("invalid target input".to_string());
    }
    let q2 = point_add(q, q, curve, counts)?;
    let q3 = point_add(q2, q, curve, counts)?;
    if [q2, q3, negate(q2, curve.p), negate(q3, curve.p)]
        .iter()
        .any(|&point| point == Point::Infinity)
    {
        return Err("exceptional low-order target".to_string());
    }
    let slope1 = tangent_slope(q, curve, counts)?;
    let slope2 = chord_slope(q2, q, curve, counts)?;
    let leading = q_leading_unit(q, q2, q3, slope1, slope2, curve, counts)?;
    let nu = least_cubic_nonresidue(curve.p)?;
    let twists = [1_u64, nu, mul_raw(nu, nu, curve.p)];
    let root_counts = cube_root_counts(curve.p);
    if root_counts.iter().map(|&value| value as u64).sum::<u64>() != curve.p {
        return Err("cube table census mismatch".to_string());
    }
    let points = enumerate_affine(curve);
    if points.len() as u64 + 1 != curve.r {
        return Err("ambient curve census mismatch".to_string());
    }
    let mut cover_counts = [2_u64; 3];
    for point in points {
        counts.base_points_visited += 1;
        if point == q3 {
            continue;
        }
        let value = if point == q {
            leading
        } else {
            miller_regular_value(point, q, q2, q3, slope1, slope2, curve, counts)?
        };
        for (index, twist) in twists.iter().enumerate() {
            counts.cube_table_lookups += 1;
            let twisted = mul(value, *twist, curve, counts);
            cover_counts[index] += root_counts[twisted as usize] as u64;
        }
    }
    if cover_counts.iter().sum::<u64>() != 3 * curve.r {
        return Err("three-twist point-count sum mismatch".to_string());
    }
    if cover_counts.iter().any(|count| count % 3 != 2) {
        return Err("cover-count residue mismatch".to_string());
    }
    let traces = [
        curve.r as i64 - cover_counts[0] as i64,
        curve.r as i64 - cover_counts[1] as i64,
        curve.r as i64 - cover_counts[2] as i64,
    ];
    if traces.iter().sum::<i64>() != 0 {
        return Err("three-twist trace sum mismatch".to_string());
    }
    if traces[0].rem_euclid(3) != traces[1].rem_euclid(3)
        || traces[0].rem_euclid(3) != traces[2].rem_euclid(3)
    {
        return Err("trace residue mismatch".to_string());
    }
    if traces
        .iter()
        .any(|trace| trace * trace > 16 * curve.p as i64)
    {
        return Err("Prym first-trace Weil bound mismatch".to_string());
    }
    let e2 = traces[0] * traces[1] + traces[1] * traces[2] + traces[2] * traces[0];
    let e3 = traces[0] * traces[1] * traces[2];
    if e2 > 0 || e2 % 3 != 0 {
        return Err("integral e2 identity mismatch".to_string());
    }
    let square_sum = traces.iter().map(|trace| trace * trace).sum::<i64>();
    if -2 * e2 != square_sum {
        return Err("zero-sum square identity mismatch".to_string());
    }
    Ok(Observation {
        cover_counts,
        traces,
        e2,
        e3,
        feature_a: mod5(-e2 / 3),
        feature_b: mod5(e3),
    })
}

fn scale_point(point: Point, u: u64, p: u64) -> Point {
    match point {
        Point::Infinity => Point::Infinity,
        Point::Affine { x, y } => Point::Affine {
            x: mul_raw(mul_raw(u, u, p), x, p),
            y: mul_raw(mul_raw(mul_raw(u, u, p), u, p), y, p),
        },
    }
}

fn scaled_curve(curve: Curve, u: u64) -> Curve {
    let u2 = mul_raw(u, u, curve.p);
    let u4 = mul_raw(u2, u2, curve.p);
    let u6 = mul_raw(u4, u2, curve.p);
    Curve {
        id: curve.id,
        p: curve.p,
        a: mul_raw(u4, curve.a, curve.p),
        b: mul_raw(u6, curve.b, curve.p),
        r: curve.r,
        generator: scale_point(curve.generator, u, curve.p),
    }
}

fn class_key(value: u64, p: u64) -> u64 {
    pow_raw(value, (p - 1) / 3, p)
}

fn check_scaled(curve: Curve, q: Point, original: &Observation, u: u64) -> Result<Counts, String> {
    let scaled = scaled_curve(curve, u);
    let scaled_q = scale_point(q, u, curve.p);
    let mut counts = Counts::default();
    let transformed = observe(scaled, scaled_q, &mut counts)?;
    if (
        original.e2,
        original.e3,
        original.feature_a,
        original.feature_b,
    ) != (
        transformed.e2,
        transformed.e3,
        transformed.feature_a,
        transformed.feature_b,
    ) {
        return Err("coordinate scaling changed integral feature".to_string());
    }
    let nu = least_cubic_nonresidue(curve.p)?;
    let twists = [1_u64, nu, mul_raw(nu, nu, curve.p)];
    let multiplier = mul_raw(u, u, curve.p);
    for index in 0..3 {
        let wanted = class_key(mul_raw(twists[index], multiplier, curve.p), curve.p);
        let mapped = twists
            .iter()
            .position(|&twist| class_key(twist, curve.p) == wanted)
            .ok_or("scaled twist class not found")?;
        if transformed.cover_counts[index] != original.cover_counts[mapped] {
            return Err("coordinate scaling failed predicted twist permutation".to_string());
        }
    }
    Ok(counts)
}

fn selftest() -> Result<(), String> {
    for curve in CURVES {
        if !on_curve(curve.generator, curve) {
            return Err(format!("generator off curve: {}", curve.id));
        }
        let mut order_counts = Counts::default();
        if scalar_mul(curve.r, curve.generator, curve, &mut order_counts)? != Point::Infinity {
            return Err(format!("generator order mismatch: {}", curve.id));
        }
    }
    let curve = CURVES[0];
    let mut counts = Counts::default();
    let observation = observe(curve, curve.generator, &mut counts)?;
    check_scaled(curve, curve.generator, &observation, 2)?;
    check_scaled(curve, curve.generator, &observation, 3)?;
    println!(
        "h125 structural producer selftest: pass curve={} traces={:?} exact=({}, {}) feature=({}, {})",
        curve.id,
        observation.traces,
        observation.e2,
        observation.e3,
        observation.feature_a,
        observation.feature_b
    );
    Ok(())
}

fn scan(feature_path: &str, cost_path: &str, summary_path: &str) -> Result<(), String> {
    let mut features =
        BufWriter::new(File::create(feature_path).map_err(|error| error.to_string())?);
    let mut costs = BufWriter::new(File::create(cost_path).map_err(|error| error.to_string())?);
    writeln!(
        features,
        "curve_id\tx\ty\tcount0\tcount1\tcount2\ttau0\ttau1\ttau2\te2\te3\tfeature_a\tfeature_b"
    )
    .map_err(|error| error.to_string())?;
    writeln!(costs, "curve_id\tx\ty\tfield_add_sub\tfield_mul\tfield_inv\tfield_pow_mul\tgroup_add\tgroup_double\tbase_points_visited\tcube_table_lookups\tscale_field_add_sub\tscale_field_mul\tscale_field_inv\tscale_field_pow_mul\tscale_group_add\tscale_group_double\tscale_base_points_visited\tscale_cube_table_lookups")
        .map_err(|error| error.to_string())?;

    let mut summaries = Vec::<String>::new();
    let mut total_targets = 0_u64;
    for curve in CURVES {
        let points = enumerate_affine(curve);
        if points.len() as u64 != curve.r - 1 {
            return Err(format!("fresh panel count mismatch: {}", curve.id));
        }
        let mut exact = BTreeSet::<(i64, i64)>::new();
        let mut reduced = BTreeSet::<(u8, u8)>::new();
        let mut point_features = BTreeMap::<Point, (u8, u8)>::new();
        for q in points.iter().copied() {
            let mut primary_counts = Counts::default();
            let observation = observe(curve, q, &mut primary_counts)?;
            let mut scale_counts = check_scaled(curve, q, &observation, 2)?;
            scale_counts.add_assign(check_scaled(curve, q, &observation, 3)?);
            let (x, y) = affine(q)?;
            writeln!(
                features,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                curve.id,
                x,
                y,
                observation.cover_counts[0],
                observation.cover_counts[1],
                observation.cover_counts[2],
                observation.traces[0],
                observation.traces[1],
                observation.traces[2],
                observation.e2,
                observation.e3,
                observation.feature_a,
                observation.feature_b
            )
            .map_err(|error| error.to_string())?;
            writeln!(
                costs,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                curve.id,
                x,
                y,
                primary_counts.field_add_sub,
                primary_counts.field_mul,
                primary_counts.field_inv,
                primary_counts.field_pow_mul,
                primary_counts.group_add,
                primary_counts.group_double,
                primary_counts.base_points_visited,
                primary_counts.cube_table_lookups,
                scale_counts.field_add_sub,
                scale_counts.field_mul,
                scale_counts.field_inv,
                scale_counts.field_pow_mul,
                scale_counts.group_add,
                scale_counts.group_double,
                scale_counts.base_points_visited,
                scale_counts.cube_table_lookups
            )
            .map_err(|error| error.to_string())?;
            exact.insert((observation.e2, observation.e3));
            reduced.insert((observation.feature_a, observation.feature_b));
            point_features.insert(q, (observation.feature_a, observation.feature_b));
            total_targets += 1;
        }
        let mut pairs = 0_u64;
        let mut distinguished = 0_u64;
        for (&point, &feature) in &point_features {
            let negated = negate(point, curve.p);
            if point < negated {
                pairs += 1;
                if point_features.get(&negated).copied() != Some(feature) {
                    distinguished += 1;
                }
            }
        }
        if pairs * 2 != curve.r - 1 {
            return Err(format!("negation pair census mismatch: {}", curve.id));
        }
        let accepted = exact.len() >= 2 && reduced.len() >= 2 && distinguished >= 1;
        if !accepted {
            return Err(format!(
                "structural admission failed: {} exact={} reduced={} distinguished={}",
                curve.id,
                exact.len(),
                reduced.len(),
                distinguished
            ));
        }
        summaries.push(format!(
            "    {{\"curve_id\":\"{}\",\"targets\":{},\"exact_pairs\":{},\"reduced_pairs\":{},\"negation_pairs\":{},\"negation_distinguished\":{},\"accepted\":true}}",
            curve.id,
            curve.r - 1,
            exact.len(),
            reduced.len(),
            pairs,
            distinguished
        ));
    }
    features.flush().map_err(|error| error.to_string())?;
    costs.flush().map_err(|error| error.to_string())?;
    let mut summary =
        BufWriter::new(File::create(summary_path).map_err(|error| error.to_string())?);
    writeln!(summary, "{{").map_err(|error| error.to_string())?;
    writeln!(summary, "  \"format\": \"h125-structural-summary-v1\",")
        .map_err(|error| error.to_string())?;
    writeln!(summary, "  \"label_stream_created\": false,").map_err(|error| error.to_string())?;
    writeln!(summary, "  \"coordinate_sorted\": true,").map_err(|error| error.to_string())?;
    writeln!(summary, "  \"targets\": {total_targets},").map_err(|error| error.to_string())?;
    writeln!(summary, "  \"curves\": [").map_err(|error| error.to_string())?;
    for (index, row) in summaries.iter().enumerate() {
        let comma = if index + 1 == summaries.len() {
            ""
        } else {
            ","
        };
        writeln!(summary, "{row}{comma}").map_err(|error| error.to_string())?;
    }
    writeln!(summary, "  ],").map_err(|error| error.to_string())?;
    writeln!(summary, "  \"accepted\": true").map_err(|error| error.to_string())?;
    writeln!(summary, "}}").map_err(|error| error.to_string())?;
    summary.flush().map_err(|error| error.to_string())?;
    println!(
        "h125 structural producer: pass curves={} targets={total_targets}",
        CURVES.len()
    );
    Ok(())
}

fn run() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    match args.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, flag, features, costs, summary] if flag == "--scan" => scan(features, costs, summary),
        _ => Err("usage: h125-structural-producer --selftest | --scan FEATURES.tsv COSTS.tsv SUMMARY.json".to_string()),
    }
}

fn main() {
    if let Err(error) = run() {
        eprintln!("{error}");
        std::process::exit(1);
    }
}

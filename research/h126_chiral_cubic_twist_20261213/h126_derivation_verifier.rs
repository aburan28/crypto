use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;
use std::path::Path;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Affine {
    x: u64,
    y: u64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Element {
    Infinity,
    Finite(Affine),
}

#[derive(Clone, Copy)]
struct Model {
    modulus: u64,
    coefficient_a: u64,
    coefficient_b: u64,
    order: u64,
    base: Element,
}

const BASE_MODEL: Model = Model {
    modulus: 157,
    coefficient_a: 1,
    coefficient_b: 4,
    order: 151,
    base: Element::Finite(Affine { x: 0, y: 2 }),
};

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct Meter {
    add_sub: u64,
    multiply: u64,
    inverse: u64,
    power_multiply: u64,
    group_add: u64,
    group_double: u64,
    marker: u64,
    class: u64,
}

impl Meter {
    fn absorb(&mut self, rhs: Self) {
        self.add_sub += rhs.add_sub;
        self.multiply += rhs.multiply;
        self.inverse += rhs.inverse;
        self.power_multiply += rhs.power_multiply;
        self.group_add += rhs.group_add;
        self.group_double += rhs.group_double;
        self.marker += rhs.marker;
        self.class += rhs.class;
    }

    fn columns(self) -> [u64; 8] {
        [
            self.add_sub,
            self.multiply,
            self.inverse,
            self.power_multiply,
            self.group_add,
            self.group_double,
            self.marker,
            self.class,
        ]
    }
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Mark {
    Residue(u8),
    Branch,
    Pole,
}

impl Mark {
    fn regular(self) -> bool {
        matches!(self, Self::Residue(_))
    }

    fn text(self) -> String {
        match self {
            Self::Residue(value) => value.to_string(),
            Self::Branch => "B".to_string(),
            Self::Pole => "P".to_string(),
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Fingerprint {
    normalized: [Mark; 8],
    raw: [Mark; 8],
    leading: u64,
    values: [u64; 8],
}

fn plus_plain(left: u64, right: u64, modulus: u64) -> u64 {
    ((left as u128 + right as u128) % modulus as u128) as u64
}

fn minus_plain(left: u64, right: u64, modulus: u64) -> u64 {
    if left >= right {
        left - right
    } else {
        modulus - (right - left)
    }
}

fn times_plain(left: u64, right: u64, modulus: u64) -> u64 {
    ((left as u128 * right as u128) % modulus as u128) as u64
}

fn power_plain(mut base: u64, mut exponent: u64, modulus: u64) -> u64 {
    let mut output = 1;
    while exponent != 0 {
        if exponent & 1 == 1 {
            output = times_plain(output, base, modulus);
        }
        base = times_plain(base, base, modulus);
        exponent >>= 1;
    }
    output
}

fn plus(left: u64, right: u64, model: Model, meter: &mut Meter) -> u64 {
    meter.add_sub += 1;
    plus_plain(left, right, model.modulus)
}

fn minus(left: u64, right: u64, model: Model, meter: &mut Meter) -> u64 {
    meter.add_sub += 1;
    minus_plain(left, right, model.modulus)
}

fn times(left: u64, right: u64, model: Model, meter: &mut Meter) -> u64 {
    meter.multiply += 1;
    times_plain(left, right, model.modulus)
}

fn power(base: u64, mut exponent: u64, model: Model, meter: &mut Meter) -> u64 {
    let mut output = 1;
    let mut current = base;
    while exponent != 0 {
        if exponent & 1 == 1 {
            output = times(output, current, model, meter);
            meter.power_multiply += 1;
        }
        current = times(current, current, model, meter);
        meter.power_multiply += 1;
        exponent >>= 1;
    }
    output
}

fn reciprocal(value: u64, model: Model, meter: &mut Meter) -> Result<u64, String> {
    if value == 0 {
        return Err("verifier inverse of zero".to_string());
    }
    meter.inverse += 1;
    Ok(power(value, model.modulus - 2, model, meter))
}

fn quotient(
    numerator: u64,
    denominator: u64,
    model: Model,
    meter: &mut Meter,
) -> Result<u64, String> {
    Ok(times(
        numerator,
        reciprocal(denominator, model, meter)?,
        model,
        meter,
    ))
}

fn coordinates(point: Element) -> Result<Affine, String> {
    match point {
        Element::Infinity => Err("verifier expected affine point".to_string()),
        Element::Finite(point) => Ok(point),
    }
}

fn belongs(point: Element, model: Model) -> bool {
    match point {
        Element::Infinity => true,
        Element::Finite(Affine { x, y }) => {
            times_plain(y, y, model.modulus)
                == plus_plain(
                    plus_plain(
                        times_plain(x, times_plain(x, x, model.modulus), model.modulus),
                        times_plain(model.coefficient_a, x, model.modulus),
                        model.modulus,
                    ),
                    model.coefficient_b,
                    model.modulus,
                )
        }
    }
}

fn opposite(point: Affine, modulus: u64) -> Affine {
    Affine {
        x: point.x,
        y: if point.y == 0 { 0 } else { modulus - point.y },
    }
}

fn compose(
    left: Element,
    right: Element,
    model: Model,
    meter: &mut Meter,
) -> Result<Element, String> {
    match (left, right) {
        (Element::Infinity, point) | (point, Element::Infinity) => Ok(point),
        (Element::Finite(left), Element::Finite(right)) => {
            if left.x == right.x && plus(left.y, right.y, model, meter) == 0 {
                meter.group_add += 1;
                return Ok(Element::Infinity);
            }
            let slope = if left.x == right.x {
                meter.group_double += 1;
                let square = times(left.x, left.x, model, meter);
                let numerator = plus(
                    times(3, square, model, meter),
                    model.coefficient_a,
                    model,
                    meter,
                );
                quotient(numerator, times(2, left.y, model, meter), model, meter)?
            } else {
                meter.group_add += 1;
                quotient(
                    minus(right.y, left.y, model, meter),
                    minus(right.x, left.x, model, meter),
                    model,
                    meter,
                )?
            };
            let x = minus(
                minus(times(slope, slope, model, meter), left.x, model, meter),
                right.x,
                model,
                meter,
            );
            let y = minus(
                times(slope, minus(left.x, x, model, meter), model, meter),
                left.y,
                model,
                meter,
            );
            let output = Element::Finite(Affine { x, y });
            if !belongs(output, model) {
                return Err("verifier addition left model".to_string());
            }
            Ok(output)
        }
    }
}

fn multiply_point(
    mut scalar: u64,
    point: Element,
    model: Model,
    meter: &mut Meter,
) -> Result<Element, String> {
    let mut output = Element::Infinity;
    let mut power_point = point;
    while scalar != 0 {
        if scalar & 1 == 1 {
            output = compose(output, power_point, model, meter)?;
        }
        power_point = compose(power_point, power_point, model, meter)?;
        scalar >>= 1;
    }
    Ok(output)
}

fn tangent(point: Element, model: Model, meter: &mut Meter) -> Result<u64, String> {
    let point = coordinates(point)?;
    let square = times(point.x, point.x, model, meter);
    let numerator = plus(
        times(3, square, model, meter),
        model.coefficient_a,
        model,
        meter,
    );
    quotient(numerator, times(2, point.y, model, meter), model, meter)
}

fn chord(left: Element, right: Element, model: Model, meter: &mut Meter) -> Result<u64, String> {
    let left = coordinates(left)?;
    let right = coordinates(right)?;
    if left.x == right.x {
        return Err("verifier vertical chord".to_string());
    }
    quotient(
        minus(right.y, left.y, model, meter),
        minus(right.x, left.x, model, meter),
        model,
        meter,
    )
}

fn line(
    base: Element,
    slope: u64,
    input: Element,
    model: Model,
    meter: &mut Meter,
) -> Result<u64, String> {
    let base = coordinates(base)?;
    let input = coordinates(input)?;
    Ok(minus(
        minus(input.y, base.y, model, meter),
        times(slope, minus(input.x, base.x, model, meter), model, meter),
        model,
        meter,
    ))
}

#[allow(clippy::too_many_arguments)]
fn evaluate_miller(
    input: Element,
    q: Element,
    q2: Element,
    q3: Element,
    first_slope: u64,
    second_slope: u64,
    model: Model,
    meter: &mut Meter,
) -> Result<u64, String> {
    let input_coordinates = coordinates(input)?;
    let q2_coordinates = coordinates(q2)?;
    let q3_coordinates = coordinates(q3)?;
    let first_line = line(q, first_slope, input, model, meter)?;
    let second_line = line(q2, second_slope, input, model, meter)?;
    let first_vertical = minus(input_coordinates.x, q2_coordinates.x, model, meter);
    let second_vertical = minus(input_coordinates.x, q3_coordinates.x, model, meter);
    let numerator = times(first_line, second_line, model, meter);
    let denominator = times(first_vertical, second_vertical, model, meter);
    if denominator != 0 {
        let value = quotient(numerator, denominator, model, meter)?;
        return (value != 0)
            .then_some(value)
            .ok_or_else(|| "verifier unexpected Miller zero".to_string());
    }
    if numerator != 0 || input == q3 {
        return Err("verifier unexpected Miller pole".to_string());
    }
    let curve_derivative = tangent(input, model, meter)?;
    let numerator_derivative = plus(
        times(
            minus(curve_derivative, first_slope, model, meter),
            second_line,
            model,
            meter,
        ),
        times(
            first_line,
            minus(curve_derivative, second_slope, model, meter),
            model,
            meter,
        ),
        model,
        meter,
    );
    let denominator_derivative = plus(first_vertical, second_vertical, model, meter);
    let value = quotient(numerator_derivative, denominator_derivative, model, meter)?;
    (value != 0)
        .then_some(value)
        .ok_or_else(|| "verifier cancelled unit is zero".to_string())
}

fn local_coefficient(
    q: Element,
    q2: Element,
    q3: Element,
    first_slope: u64,
    second_slope: u64,
    model: Model,
    meter: &mut Meter,
) -> Result<u64, String> {
    let q_coordinates = coordinates(q)?;
    let q2_coordinates = coordinates(q2)?;
    let q3_coordinates = coordinates(q3)?;
    let squared_slope = times(first_slope, first_slope, model, meter);
    let second_derivative = quotient(
        minus(
            times(3, q_coordinates.x, model, meter),
            squared_slope,
            model,
            meter,
        ),
        times(2, q_coordinates.y, model, meter),
        model,
        meter,
    )?;
    let numerator = times(
        second_derivative,
        minus(first_slope, second_slope, model, meter),
        model,
        meter,
    );
    let denominator = times(
        minus(q_coordinates.x, q2_coordinates.x, model, meter),
        minus(q_coordinates.x, q3_coordinates.x, model, meter),
        model,
        meter,
    );
    let value = quotient(numerator, denominator, model, meter)?;
    (value != 0)
        .then_some(value)
        .ok_or_else(|| "verifier local coefficient is zero".to_string())
}

fn nonresidue(model: Model, meter: &mut Meter) -> Result<u64, String> {
    for candidate in 2..model.modulus {
        if power(candidate, (model.modulus - 1) / 3, model, meter) != 1 {
            return Ok(candidate);
        }
    }
    Err("verifier found no cubic nonresidue".to_string())
}

fn class_of(
    value: u64,
    nonresidue_key: u64,
    model: Model,
    meter: &mut Meter,
) -> Result<u8, String> {
    if value == 0 {
        return Err("verifier zero cubic class".to_string());
    }
    meter.class += 1;
    let key = power(value, (model.modulus - 1) / 3, model, meter);
    if key == 1 {
        Ok(0)
    } else if key == nonresidue_key {
        Ok(1)
    } else if key == times_plain(nonresidue_key, nonresidue_key, model.modulus) {
        Ok(2)
    } else {
        Err("verifier cubic class key mismatch".to_string())
    }
}

fn fixed_markers(model: Model, meter: &mut Meter) -> Result<[Element; 8], String> {
    let mut output = [Element::Infinity; 8];
    let mut point = Element::Infinity;
    for slot in &mut output {
        point = compose(point, model.base, model, meter)?;
        *slot = point;
    }
    Ok(output)
}

fn fingerprint(
    model: Model,
    q: Element,
    markers: [Element; 8],
    nonresidue_key: u64,
    meter: &mut Meter,
) -> Result<Fingerprint, String> {
    let q2 = compose(q, q, model, meter)?;
    let q3 = compose(q2, q, model, meter)?;
    if q == Element::Infinity || q2 == Element::Infinity || q3 == Element::Infinity {
        return Err("verifier exceptional target".to_string());
    }
    let first_slope = tangent(q, model, meter)?;
    let second_slope = chord(q2, q, model, meter)?;
    let leading = local_coefficient(q, q2, q3, first_slope, second_slope, model, meter)?;
    let inverse_leading = reciprocal(leading, model, meter)?;
    let mut normalized = [Mark::Branch; 8];
    let mut raw = [Mark::Branch; 8];
    let mut values = [0_u64; 8];
    for (index, marker) in markers.into_iter().enumerate() {
        meter.marker += 1;
        if marker == q {
            normalized[index] = Mark::Branch;
            raw[index] = Mark::Branch;
        } else if marker == q3 {
            normalized[index] = Mark::Pole;
            raw[index] = Mark::Pole;
        } else {
            let value =
                evaluate_miller(marker, q, q2, q3, first_slope, second_slope, model, meter)?;
            values[index] = value;
            raw[index] = Mark::Residue(class_of(value, nonresidue_key, model, meter)?);
            normalized[index] = Mark::Residue(class_of(
                times(value, inverse_leading, model, meter),
                nonresidue_key,
                model,
                meter,
            )?);
        }
    }
    Ok(Fingerprint {
        normalized,
        raw,
        leading,
        values,
    })
}

fn all_affine(model: Model) -> Vec<Affine> {
    let mut output = Vec::new();
    for x in 0..model.modulus {
        for y in 0..model.modulus {
            let point = Affine { x, y };
            if belongs(Element::Finite(point), model) {
                output.push(point);
            }
        }
    }
    output
}

fn transformed_point(point: Element, scale: u64, modulus: u64) -> Element {
    match point {
        Element::Infinity => Element::Infinity,
        Element::Finite(point) => {
            let square = times_plain(scale, scale, modulus);
            Element::Finite(Affine {
                x: times_plain(square, point.x, modulus),
                y: times_plain(times_plain(square, scale, modulus), point.y, modulus),
            })
        }
    }
}

fn transformed_model(model: Model, scale: u64) -> Model {
    let square = times_plain(scale, scale, model.modulus);
    let fourth = times_plain(square, square, model.modulus);
    Model {
        modulus: model.modulus,
        coefficient_a: times_plain(fourth, model.coefficient_a, model.modulus),
        coefficient_b: times_plain(
            times_plain(fourth, square, model.modulus),
            model.coefficient_b,
            model.modulus,
        ),
        order: model.order,
        base: transformed_point(model.base, scale, model.modulus),
    }
}

fn trace_audit(path: &Path) -> Result<(u64, u64, u64), String> {
    let input = fs::read_to_string(path).map_err(|error| error.to_string())?;
    let mut lines = input.lines();
    let expected_header =
        "curve_id\tx\ty\tcount0\tcount1\tcount2\ttau0\ttau1\ttau2\te2\te3\tfeature_a\tfeature_b";
    if lines.next() != Some(expected_header) {
        return Err("verifier H125 header mismatch".to_string());
    }
    let mut rows = BTreeMap::new();
    let mut nonzero = 0_u64;
    for (index, line) in lines.enumerate() {
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() != 13 || columns[0] != "h125-fp157-a1-b4-r151" {
            return Err(format!("verifier trace row {} mismatch", index + 2));
        }
        let parse_unsigned = |field: usize| -> Result<u64, String> {
            columns[field]
                .parse()
                .map_err(|_| format!("verifier bad trace field at row {}", index + 2))
        };
        let parse_signed = |field: usize| -> Result<i64, String> {
            columns[field]
                .parse()
                .map_err(|_| format!("verifier bad trace field at row {}", index + 2))
        };
        let point = Affine {
            x: parse_unsigned(1)?,
            y: parse_unsigned(2)?,
        };
        let traces = [parse_signed(6)?, parse_signed(7)?, parse_signed(8)?];
        let delta = (traces[0] - traces[1]) * (traces[1] - traces[2]) * (traces[2] - traces[0]);
        nonzero += u64::from(delta != 0);
        if rows.insert(point, traces).is_some() {
            return Err("verifier duplicate trace point".to_string());
        }
    }
    if rows.len() != 150 {
        return Err(format!(
            "verifier expected 150 trace rows, got {}",
            rows.len()
        ));
    }
    let mut pairs = 0;
    let mut differences = 0;
    for (&point, &traces) in &rows {
        let negative = opposite(point, BASE_MODEL.modulus);
        if point < negative {
            pairs += 1;
            differences += u64::from(rows.get(&negative).copied() != Some(traces));
        }
    }
    Ok((pairs, differences, nonzero))
}

fn vector_text(values: &[Mark; 8]) -> String {
    values
        .iter()
        .map(|value| value.text())
        .collect::<Vec<_>>()
        .join(",")
}

fn verify(trace_path: &Path, output_dir: &Path) -> Result<(), String> {
    let mut order_meter = Meter::default();
    if multiply_point(
        BASE_MODEL.order,
        BASE_MODEL.base,
        BASE_MODEL,
        &mut order_meter,
    )? != Element::Infinity
    {
        return Err("verifier generator order mismatch".to_string());
    }
    let points = all_affine(BASE_MODEL);
    if points.len() as u64 + 1 != BASE_MODEL.order {
        return Err("verifier curve census mismatch".to_string());
    }
    let (trace_pairs, trace_differences, nonzero_vandermonde) = trace_audit(trace_path)?;
    let mut primary = Meter::default();
    let markers = fixed_markers(BASE_MODEL, &mut primary)?;
    let nu = nonresidue(BASE_MODEL, &mut primary)?;
    let nonresidue_key = power(nu, (BASE_MODEL.modulus - 1) / 3, BASE_MODEL, &mut primary);
    let mut scaled_total = Meter::default();
    let mut expected_phases = String::from("x\ty\tphi1\tphi2\tphi3\tphi4\tphi5\tphi6\tphi7\tphi8\traw1\traw2\traw3\traw4\traw5\traw6\traw7\traw8\n");
    let mut fingerprints = BTreeMap::new();
    let mut vectors = BTreeSet::new();
    let mut branch_entries = 0_u64;
    let mut pole_entries = 0_u64;
    let mut raw_scale_mismatch_rows = 0_u64;
    for &point in &points {
        let mut target_meter = Meter::default();
        let observed = fingerprint(
            BASE_MODEL,
            Element::Finite(point),
            markers,
            nonresidue_key,
            &mut target_meter,
        )?;
        primary.absorb(target_meter);
        vectors.insert(vector_text(&observed.normalized));
        branch_entries += observed
            .normalized
            .iter()
            .filter(|&&value| value == Mark::Branch)
            .count() as u64;
        pole_entries += observed
            .normalized
            .iter()
            .filter(|&&value| value == Mark::Pole)
            .count() as u64;
        let mut raw_changed = false;
        for scale in [2_u64, 3] {
            let scaled_model = transformed_model(BASE_MODEL, scale);
            let mut scaled_meter = Meter::default();
            let scaled_markers = fixed_markers(scaled_model, &mut scaled_meter)?;
            let scaled = fingerprint(
                scaled_model,
                transformed_point(Element::Finite(point), scale, BASE_MODEL.modulus),
                scaled_markers,
                nonresidue_key,
                &mut scaled_meter,
            )?;
            scaled_total.absorb(scaled_meter);
            let square = times_plain(scale, scale, BASE_MODEL.modulus);
            let fourth = times_plain(square, square, BASE_MODEL.modulus);
            let expected_leading = times_plain(
                observed.leading,
                power_plain(fourth, BASE_MODEL.modulus - 2, BASE_MODEL.modulus),
                BASE_MODEL.modulus,
            );
            if scaled.leading != expected_leading || scaled.normalized != observed.normalized {
                return Err(format!(
                    "verifier scale law failure at {point:?}, u={scale}"
                ));
            }
            for marker in 0..8 {
                if observed.normalized[marker].regular()
                    && scaled.values[marker]
                        != times_plain(square, observed.values[marker], BASE_MODEL.modulus)
                {
                    return Err(format!(
                        "verifier value scale law failure at {point:?}, marker={marker}, u={scale}"
                    ));
                }
            }
            raw_changed |= scaled.raw != observed.raw;
        }
        raw_scale_mismatch_rows += u64::from(raw_changed);
        expected_phases.push_str(&format!("{}\t{}", point.x, point.y));
        for value in observed.normalized {
            expected_phases.push('\t');
            expected_phases.push_str(&value.text());
        }
        for value in observed.raw {
            expected_phases.push('\t');
            expected_phases.push_str(&value.text());
        }
        expected_phases.push('\n');
        fingerprints.insert(point, observed);
    }
    let actual_phases =
        fs::read_to_string(output_dir.join("phases.tsv")).map_err(|error| error.to_string())?;
    if actual_phases != expected_phases {
        return Err("verifier phase stream mismatch".to_string());
    }
    let mut pairs = 0_u64;
    let mut complete_differences = 0_u64;
    let mut regular_differences = 0_u64;
    let mut regular_entries = 0_u64;
    for (&point, observed) in &fingerprints {
        let negative = opposite(point, BASE_MODEL.modulus);
        if point < negative {
            pairs += 1;
            let other = fingerprints
                .get(&negative)
                .ok_or_else(|| "verifier missing negated phase row".to_string())?;
            complete_differences += u64::from(observed.normalized != other.normalized);
            let mut differs = false;
            for marker in 0..8 {
                let left = observed.normalized[marker];
                let right = other.normalized[marker];
                if left.regular() && right.regular() {
                    regular_entries += 1;
                    differs |= left != right;
                }
            }
            regular_differences += u64::from(differs);
        }
    }
    let admitted = vectors.len() >= 2 && regular_differences >= 1;
    let expected_summary = format!(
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
        trace_differences,
        nonzero_vandermonde,
        vectors.len(),
        branch_entries,
        pole_entries,
        pairs,
        complete_differences,
        regular_entries,
        regular_differences,
        raw_scale_mismatch_rows,
        admitted,
    );
    let actual_summary =
        fs::read_to_string(output_dir.join("summary.json")).map_err(|error| error.to_string())?;
    if actual_summary != expected_summary {
        return Err("verifier summary mismatch".to_string());
    }
    let mut expected_costs = String::from("stream\tfield_add_sub\tfield_mul\tfield_inv\tfield_pow_mul\tgroup_add\tgroup_double\tmarker_evaluations\tclass_evaluations\n");
    for (name, values) in [
        ("primary", primary.columns()),
        ("scale_controls", scaled_total.columns()),
    ] {
        expected_costs.push_str(name);
        for value in values {
            expected_costs.push_str(&format!("\t{value}"));
        }
        expected_costs.push('\n');
    }
    let actual_costs =
        fs::read_to_string(output_dir.join("costs.tsv")).map_err(|error| error.to_string())?;
    if actual_costs != expected_costs {
        return Err("verifier semantic cost mismatch".to_string());
    }
    println!(
        "h126 derivation verifier: pass targets={} vectors={} regular-negation={}/{} admitted={}",
        points.len(),
        vectors.len(),
        regular_differences,
        pairs,
        admitted
    );
    Ok(())
}

fn self_test() -> Result<(), String> {
    if all_affine(BASE_MODEL).len() != 150 {
        return Err("verifier self-test census mismatch".to_string());
    }
    let mut meter = Meter::default();
    let markers = fixed_markers(BASE_MODEL, &mut meter)?;
    let nu = nonresidue(BASE_MODEL, &mut meter)?;
    let key = power_plain(nu, 52, 157);
    let observed = fingerprint(BASE_MODEL, BASE_MODEL.base, markers, key, &mut meter)?;
    if observed.normalized[0] != Mark::Branch {
        return Err("verifier self-test branch mismatch".to_string());
    }
    println!("h126 derivation verifier self-test: pass");
    Ok(())
}

fn main() {
    let arguments: Vec<String> = env::args().collect();
    let result = match arguments.as_slice() {
        [_, flag] if flag == "--self-test" => self_test(),
        [_, trace_path, output_dir] => verify(Path::new(trace_path), Path::new(output_dir)),
        _ => Err(format!(
            "usage: {} --self-test | <h125-features.tsv> <output-dir>",
            arguments
                .first()
                .map(String::as_str)
                .unwrap_or("h126-verify")
        )),
    };
    if let Err(error) = result {
        eprintln!("h126 derivation verifier: {error}");
        std::process::exit(1);
    }
}

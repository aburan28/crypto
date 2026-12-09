//! Native correctness controls that precede every structural or solver result.

use crate::formula::{sha256_hex, PinnedFormulae};
use crate::native::{add_full, add_mixed, evaluate_tree, independent_affine_sum, ProjectivePoint};
use crate::seed::{sampled_b2_assignment, validate_f127_seed_set};
use crate::topology::ordered_eight_leaf_trees;
use prime31_selector_sat::{AffinePoint, Curve, W8_ODD_WEIGHTS};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

const AMENDMENT_JSON: &str = include_str!("../../control-curve-amendment.json");
const AUDIT_TSV: &str = include_str!("../../control-curve-audit.tsv");
const AUDIT_VERIFIER_RS: &str = include_str!("../../verify_control_curve_audit.rs");
const PROTOCOL_JSON: &str = include_str!("../../protocol.json");
const AUDIT_HEADER: &str = "field_modulus\tfield_bits\ta\tb\tdiscriminant\tcurve_order\tfactorization\trational_two_torsion_x\tselected";

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct CurvePairControl {
    pub field_modulus: u64,
    pub finite_points: usize,
    pub full_pairs_checked: u64,
    pub mixed_pairs_checked: u64,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct TopologyControl {
    pub field_modulus: u64,
    pub base_size: usize,
    pub assignments_checked: u64,
    pub topologies_per_assignment: usize,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
pub struct FrozenControlCurve {
    pub field_bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub discriminant: u64,
    pub split: String,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct CounterexampleControl {
    pub field_modulus: u64,
    pub expected_affine: [u64; 2],
    pub parsed_rcb_output: [u64; 3],
    pub invalid_all_zero_output_rejected: bool,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct AmendmentControl {
    pub amendment_schema: String,
    pub amendment_status: String,
    pub audit_rows_checked: usize,
    pub audit_sha256: String,
    pub verifier_sha256: String,
    pub selected_curves: Vec<FrozenControlCurve>,
    pub original_fixture_counterexample: CounterexampleControl,
    pub candidate_solver_invocations: u64,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct NativeControlReport {
    pub schema: String,
    pub amendment_control: AmendmentControl,
    pub formula_pair_controls: Vec<CurvePairControl>,
    pub topology_controls: Vec<TopologyControl>,
    pub candidate_solver_invocations: u64,
}

#[derive(Debug, Deserialize)]
struct Amendment {
    schema: String,
    status: String,
    counterexample: FrozenCounterexample,
    audit: AuditPin,
    curves: Vec<FrozenControlCurve>,
    candidate_solver_invocations: u64,
    source_execution_authorized: bool,
}

#[derive(Debug, Deserialize)]
struct FrozenCounterexample {
    curve: FrozenCounterexampleCurve,
    input_1_projective: [u64; 3],
    input_2_projective: [u64; 3],
    expected_affine: [u64; 2],
    parsed_rcb_output: [u64; 3],
    classification: String,
}

#[derive(Debug, Deserialize)]
struct FrozenCounterexampleCurve {
    p: u64,
    a: u64,
    b: u64,
    order: u64,
}

#[derive(Debug, Deserialize)]
struct AuditPin {
    path: String,
    sha256: String,
    verifier_path: String,
    verifier_sha256: String,
    rows: usize,
}

#[derive(Debug, Deserialize)]
struct Protocol {
    schema: String,
    amendments: Vec<ProtocolAmendment>,
    correctness: ProtocolCorrectness,
}

#[derive(Debug, Deserialize)]
struct ProtocolAmendment {
    id: String,
    path: String,
    machine_path: String,
}

#[derive(Debug, Deserialize)]
struct ProtocolCorrectness {
    control_curves: Vec<ProtocolControlCurve>,
}

#[derive(Debug, Deserialize)]
struct ProtocolControlCurve {
    field_bits: u32,
    p: u64,
    a: u64,
    b: u64,
    order: u64,
    split: String,
}

#[derive(Debug)]
struct AuditRow {
    p: u64,
    bits: u32,
    a: u64,
    b: u64,
    discriminant: u64,
    order: Option<u64>,
    factorization: String,
    torsion_x: Vec<u64>,
    selected: bool,
}

pub fn toy_curve(modulus: u64) -> Curve {
    Curve {
        p: modulus,
        a: 2,
        b: 3,
        order: None,
    }
}

/// Return a deterministic prime-order control curve from the exact merged
/// machine amendment, after checking that it agrees with `protocol.json`.
pub fn prime_order_control_curve(modulus: u64) -> Result<Curve, String> {
    let amendment = load_amendment()?;
    let frozen = amendment
        .curves
        .iter()
        .find(|curve| curve.p == modulus)
        .ok_or_else(|| format!("no frozen prime-order control curve for F_{modulus}"))?;
    Ok(Curve {
        p: frozen.p,
        a: frozen.a,
        b: frozen.b,
        order: Some(frozen.order),
    })
}

pub fn verify_control_curve_amendment(
    formulae: &PinnedFormulae,
) -> Result<AmendmentControl, String> {
    let amendment = load_amendment()?;
    let audit_rows_checked = verify_audit(&amendment)?;
    let original_fixture_counterexample = replay_counterexample(&amendment, formulae)?;
    Ok(AmendmentControl {
        amendment_schema: amendment.schema,
        amendment_status: amendment.status,
        audit_rows_checked,
        audit_sha256: amendment.audit.sha256,
        verifier_sha256: amendment.audit.verifier_sha256,
        selected_curves: amendment.curves,
        original_fixture_counterexample,
        candidate_solver_invocations: 0,
    })
}

pub fn all_affine_points(curve: &Curve) -> Result<Vec<AffinePoint>, String> {
    curve.validate()?;
    let mut points = Vec::new();
    for x in 0..curve.p {
        let Some(y) = curve.sqrt(curve.rhs(x)) else {
            continue;
        };
        points.push(AffinePoint { x, y });
        let negative = curve.neg(y);
        if negative != y {
            points.push(AffinePoint { x, y: negative });
        }
    }
    points.sort_by_key(|point| (point.x, point.y));
    Ok(points)
}

pub fn check_curve_pairs(
    curve: &Curve,
    formulae: &PinnedFormulae,
) -> Result<CurvePairControl, String> {
    let points = all_affine_points(curve)?;
    let mut extended = Vec::with_capacity(points.len() + 1);
    extended.push(None);
    extended.extend(points.iter().copied().map(Some));
    let mut full_pairs_checked = 0u64;
    for left in &extended {
        for right in &extended {
            let left_projective =
                left.map_or(ProjectivePoint::identity(), ProjectivePoint::from_affine);
            let right_projective =
                right.map_or(ProjectivePoint::identity(), ProjectivePoint::from_affine);
            let actual = add_full(&formulae.full, curve, left_projective, right_projective)?;
            let expected = curve.point_add(*left, *right);
            if !actual.on_curve(curve) || actual.to_affine(curve) != expected {
                return Err(format!(
                    "full RCB mismatch over F_{} for {left:?} + {right:?}",
                    curve.p
                ));
            }
            full_pairs_checked += 1;
        }
    }
    let mut mixed_pairs_checked = 0u64;
    for left in &extended {
        for right in &points {
            let left_projective =
                left.map_or(ProjectivePoint::identity(), ProjectivePoint::from_affine);
            let actual = add_mixed(&formulae.mixed, curve, left_projective, *right)?;
            let expected = curve.point_add(*left, Some(*right));
            if !actual.on_curve(curve) || actual.to_affine(curve) != expected {
                return Err(format!(
                    "mixed RCB mismatch over F_{} for {left:?} + {right:?}",
                    curve.p
                ));
            }
            mixed_pairs_checked += 1;
        }
    }
    Ok(CurvePairControl {
        field_modulus: curve.p,
        finite_points: points.len(),
        full_pairs_checked,
        mixed_pairs_checked,
    })
}

pub fn check_topology_assignments<I>(
    curve: &Curve,
    base_size: usize,
    assignments: I,
    formulae: &PinnedFormulae,
) -> Result<TopologyControl, String>
where
    I: IntoIterator<Item = u16>,
{
    if !matches!(base_size, 1 | 2) {
        return Err("native toy topology control supports only B1 or B2".into());
    }
    let slots = toy_weighted_slots(curve, base_size)?;
    let trees = ordered_eight_leaf_trees();
    let mut assignments_checked = 0u64;
    for assignment in assignments {
        let leaves = decode_assignment(curve, &slots, base_size, assignment);
        let expected = independent_affine_sum(curve, &leaves);
        let mut reference = None;
        for (tree_index, tree) in trees.iter().enumerate() {
            let actual = evaluate_tree(tree, &leaves, curve, formulae)?;
            if !actual.on_curve(curve) || actual.to_affine(curve) != expected {
                return Err(format!(
                    "topology {tree_index} disagrees over F_{} B{base_size} assignment {assignment}",
                    curve.p
                ));
            }
            if let Some(first) = reference {
                if !actual.equivalent(first, curve) {
                    return Err(format!(
                        "topology {tree_index} is not projectively equal over F_{} B{base_size} assignment {assignment}",
                        curve.p
                    ));
                }
            } else {
                reference = Some(actual);
            }
        }
        assignments_checked += 1;
    }
    Ok(TopologyControl {
        field_modulus: curve.p,
        base_size,
        assignments_checked,
        topologies_per_assignment: trees.len(),
    })
}

pub fn dry_run_native_controls() -> Result<NativeControlReport, String> {
    let formulae = PinnedFormulae::load()?;
    validate_f127_seed_set()?;
    let amendment_control = verify_control_curve_amendment(&formulae)?;
    let curve31 = prime_order_control_curve(31)?;
    let curve127 = prime_order_control_curve(127)?;
    let pair31 = check_curve_pairs(&curve31, &formulae)?;
    let pair127 = check_curve_pairs(&curve127, &formulae)?;
    let b1 = check_topology_assignments(&curve31, 1, 0u16..=255, &formulae)?;
    let b2_smoke =
        check_topology_assignments(&curve31, 2, [0, 1, 0x00ff, 0x5aa5, 0xffff], &formulae)?;
    let f127_smoke = check_topology_assignments(
        &curve127,
        2,
        (0..16)
            .map(sampled_b2_assignment)
            .collect::<Result<Vec<_>, _>>()?,
        &formulae,
    )?;
    Ok(NativeControlReport {
        schema: "prime31.rcb-selector-native-control/v2".into(),
        amendment_control,
        formula_pair_controls: vec![pair31, pair127],
        topology_controls: vec![b1, b2_smoke, f127_smoke],
        candidate_solver_invocations: 0,
    })
}

pub fn full_native_controls() -> Result<NativeControlReport, String> {
    let formulae = PinnedFormulae::load()?;
    validate_f127_seed_set()?;
    let amendment_control = verify_control_curve_amendment(&formulae)?;
    let curve31 = prime_order_control_curve(31)?;
    let curve127 = prime_order_control_curve(127)?;
    let pair31 = check_curve_pairs(&curve31, &formulae)?;
    let pair127 = check_curve_pairs(&curve127, &formulae)?;
    let b1 = check_topology_assignments(&curve31, 1, 0u16..=255, &formulae)?;
    let b2 = check_topology_assignments(&curve31, 2, 0u16..=u16::MAX, &formulae)?;
    let f127 = check_topology_assignments(
        &curve127,
        2,
        (0..4096)
            .map(sampled_b2_assignment)
            .collect::<Result<Vec<_>, _>>()?,
        &formulae,
    )?;
    Ok(NativeControlReport {
        schema: "prime31.rcb-selector-native-control/v2".into(),
        amendment_control,
        formula_pair_controls: vec![pair31, pair127],
        topology_controls: vec![b1, b2, f127],
        candidate_solver_invocations: 0,
    })
}

fn load_amendment() -> Result<Amendment, String> {
    let amendment: Amendment = serde_json::from_str(AMENDMENT_JSON)
        .map_err(|error| format!("parse control-curve-amendment.json: {error}"))?;
    let protocol: Protocol = serde_json::from_str(PROTOCOL_JSON)
        .map_err(|error| format!("parse protocol.json control curves: {error}"))?;
    if amendment.schema != "prime31.rcb-selector-control-curve-amendment/v1" {
        return Err(format!(
            "unexpected control-curve amendment schema {:?}",
            amendment.schema
        ));
    }
    if protocol.schema != "prime31.rcb-selector-sat-protocol/v1" {
        return Err(format!("unexpected protocol schema {:?}", protocol.schema));
    }
    if amendment.candidate_solver_invocations != 0 || amendment.source_execution_authorized {
        return Err("control-curve amendment crosses its frozen execution boundary".into());
    }
    if amendment.audit.path != "control-curve-audit.tsv"
        || amendment.audit.verifier_path != "verify_control_curve_audit.rs"
    {
        return Err("control-curve amendment names unexpected audit artifacts".into());
    }
    let pins = protocol
        .amendments
        .iter()
        .filter(|pin| pin.id == "control-curves-prime-order-v1")
        .collect::<Vec<_>>();
    if pins.len() != 1
        || pins[0].path != "CONTROL_CURVE_AMENDMENT.md"
        || pins[0].machine_path != "control-curve-amendment.json"
    {
        return Err("protocol does not bind the expected control-curve amendment".into());
    }
    if protocol.correctness.control_curves.len() != amendment.curves.len() {
        return Err("protocol and amendment control-curve counts differ".into());
    }
    for (protocol_curve, amendment_curve) in protocol
        .correctness
        .control_curves
        .iter()
        .zip(&amendment.curves)
    {
        if protocol_curve.field_bits != amendment_curve.field_bits
            || protocol_curve.p != amendment_curve.p
            || protocol_curve.a != amendment_curve.a
            || protocol_curve.b != amendment_curve.b
            || protocol_curve.order != amendment_curve.order
            || protocol_curve.split != amendment_curve.split
        {
            return Err(format!(
                "protocol and amendment disagree on F_{} control curve",
                amendment_curve.p
            ));
        }
    }
    Ok(amendment)
}

fn verify_audit(amendment: &Amendment) -> Result<usize, String> {
    let audit_sha256 = sha256_hex(AUDIT_TSV.as_bytes());
    if audit_sha256 != amendment.audit.sha256 {
        return Err(format!(
            "control-curve audit hashes to {audit_sha256}; expected {}",
            amendment.audit.sha256
        ));
    }
    let verifier_sha256 = sha256_hex(AUDIT_VERIFIER_RS.as_bytes());
    if verifier_sha256 != amendment.audit.verifier_sha256 {
        return Err(format!(
            "control-curve audit verifier hashes to {verifier_sha256}; expected {}",
            amendment.audit.verifier_sha256
        ));
    }

    let mut lines = AUDIT_TSV.lines();
    if lines.next() != Some(AUDIT_HEADER) {
        return Err("unexpected control-curve audit TSV header".into());
    }
    let rows = lines
        .enumerate()
        .map(|(index, line)| parse_audit_row(index + 2, line))
        .collect::<Result<Vec<_>, _>>()?;
    if rows.len() != amendment.audit.rows {
        return Err(format!(
            "control-curve audit has {} rows; expected {}",
            rows.len(),
            amendment.audit.rows
        ));
    }
    let mut by_field = BTreeMap::<u64, Vec<&AuditRow>>::new();
    for row in &rows {
        by_field.entry(row.p).or_default().push(row);
    }
    if by_field.len() != amendment.curves.len() {
        return Err("control-curve audit field roster differs from amendment".into());
    }

    for frozen in &amendment.curves {
        let field_rows = by_field
            .get(&frozen.p)
            .ok_or_else(|| format!("control-curve audit omits F_{}", frozen.p))?;
        if !is_prime(frozen.p) || !(frozen.p + 1).is_power_of_two() {
            return Err(format!("F_{} is not a Mersenne prime", frozen.p));
        }
        if field_rows.len() != frozen.b as usize {
            return Err(format!(
                "F_{} audit stops at b={}; expected b={}",
                frozen.p,
                field_rows.len(),
                frozen.b
            ));
        }
        let mut saw_selected = false;
        for (index, row) in field_rows.iter().enumerate() {
            if row.bits != frozen.field_bits || row.a != 1 || row.b != index as u64 + 1 {
                return Err(format!("F_{} b={} violates scan order", frozen.p, row.b));
            }
            let expected_discriminant = discriminant(row.p, row.a, row.b);
            if row.discriminant != expected_discriminant {
                return Err(format!("F_{} b={} discriminant mismatch", frozen.p, row.b));
            }
            if expected_discriminant == 0 {
                if row.order.is_some()
                    || row.factorization != "-"
                    || !row.torsion_x.is_empty()
                    || row.selected
                {
                    return Err(format!("F_{} b={} malformed singular row", frozen.p, row.b));
                }
                continue;
            }
            let (order, torsion_x) = count_points(row.p, row.a, row.b);
            if row.order != Some(order) || row.torsion_x != torsion_x {
                return Err(format!(
                    "F_{} b={} point-count replay mismatch",
                    frozen.p, row.b
                ));
            }
            if row.factorization != factor_string(order) {
                return Err(format!("F_{} b={} factorization mismatch", frozen.p, row.b));
            }
            let prime = is_prime(order);
            if row.selected != prime || saw_selected {
                return Err(format!(
                    "F_{} b={} violates first-prime selection",
                    frozen.p, row.b
                ));
            }
            if row.selected {
                if !torsion_x.is_empty()
                    || order % 2 == 0
                    || row.b != frozen.b
                    || row.a != frozen.a
                    || order != frozen.order
                    || row.discriminant != frozen.discriminant
                {
                    return Err(format!("F_{} selected-row certificate mismatch", frozen.p));
                }
                saw_selected = true;
            }
        }
        if !saw_selected {
            return Err(format!("F_{} audit has no selected row", frozen.p));
        }
    }
    if by_field
        .keys()
        .any(|field| !amendment.curves.iter().any(|curve| curve.p == *field))
    {
        return Err("control-curve audit contains an unpinned field".into());
    }
    Ok(rows.len())
}

fn replay_counterexample(
    amendment: &Amendment,
    formulae: &PinnedFormulae,
) -> Result<CounterexampleControl, String> {
    let frozen = &amendment.counterexample;
    if frozen.classification != "inadmissible_even_order_control_fixture" {
        return Err("unexpected original-fixture counterexample classification".into());
    }
    let curve = Curve {
        p: frozen.curve.p,
        a: frozen.curve.a,
        b: frozen.curve.b,
        order: Some(frozen.curve.order),
    };
    curve.validate()?;
    let from_array = |coordinates: [u64; 3]| ProjectivePoint {
        x: coordinates[0],
        y: coordinates[1],
        z: coordinates[2],
    };
    let left = from_array(frozen.input_1_projective);
    let right = from_array(frozen.input_2_projective);
    let expected = curve
        .point_add(left.to_affine(&curve), right.to_affine(&curve))
        .ok_or("counterexample unexpectedly sums to identity")?;
    if [expected.x, expected.y] != frozen.expected_affine {
        return Err("counterexample independent affine replay changed".into());
    }
    let actual = add_full(&formulae.full, &curve, left, right)?;
    let actual_array = [actual.x, actual.y, actual.z];
    if actual_array != frozen.parsed_rcb_output {
        return Err("counterexample parsed RCB output changed".into());
    }
    if actual_array != [0, 0, 0] || actual.on_curve(&curve) {
        return Err("counterexample no longer rejects the all-zero projective triple".into());
    }
    Ok(CounterexampleControl {
        field_modulus: curve.p,
        expected_affine: frozen.expected_affine,
        parsed_rcb_output: actual_array,
        invalid_all_zero_output_rejected: true,
    })
}

fn parse_audit_row(line_number: usize, line: &str) -> Result<AuditRow, String> {
    let fields = line.split('\t').collect::<Vec<_>>();
    if fields.len() != 9 {
        return Err(format!(
            "control-curve audit line {line_number} has {} fields",
            fields.len()
        ));
    }
    let number = |index: usize, label: &str| {
        fields[index]
            .parse::<u64>()
            .map_err(|_| format!("control-curve audit line {line_number} has invalid {label}"))
    };
    let order = if fields[5] == "singular" {
        None
    } else {
        Some(number(5, "curve order")?)
    };
    let torsion_x = if fields[7] == "-" {
        Vec::new()
    } else {
        fields[7]
            .split(',')
            .map(|value| {
                value.parse::<u64>().map_err(|_| {
                    format!("control-curve audit line {line_number} has invalid torsion root")
                })
            })
            .collect::<Result<Vec<_>, _>>()?
    };
    let selected = match fields[8] {
        "true" => true,
        "false" => false,
        _ => {
            return Err(format!(
                "control-curve audit line {line_number} has invalid selected flag"
            ))
        }
    };
    Ok(AuditRow {
        p: number(0, "field modulus")?,
        bits: number(1, "field bits")? as u32,
        a: number(2, "curve a")?,
        b: number(3, "curve b")?,
        discriminant: number(4, "discriminant")?,
        order,
        factorization: fields[6].into(),
        torsion_x,
        selected,
    })
}

fn discriminant(p: u64, a: u64, b: u64) -> u64 {
    let modulus = u128::from(p);
    let a = u128::from(a);
    let b = u128::from(b);
    ((4 * ((a * a % modulus) * a % modulus) + 27 * (b * b % modulus)) % modulus) as u64
}

fn count_points(p: u64, a: u64, b: u64) -> (u64, Vec<u64>) {
    let modulus = u128::from(p);
    let mut square_roots = vec![0u8; p as usize];
    for y in 0..p {
        square_roots[((u128::from(y) * u128::from(y)) % modulus) as usize] += 1;
    }
    let mut order = 1u64;
    let mut torsion_x = Vec::new();
    for x in 0..p {
        let x128 = u128::from(x);
        let rhs = ((x128 * x128 % modulus) * x128 % modulus
            + u128::from(a) * x128 % modulus
            + u128::from(b))
            % modulus;
        order += u64::from(square_roots[rhs as usize]);
        if rhs == 0 {
            torsion_x.push(x);
        }
    }
    (order, torsion_x)
}

fn factor_string(mut value: u64) -> String {
    let mut factors = Vec::new();
    let mut divisor = 2u64;
    while divisor <= value / divisor {
        let mut exponent = 0;
        while value.is_multiple_of(divisor) {
            value /= divisor;
            exponent += 1;
        }
        if exponent != 0 {
            factors.push(if exponent == 1 {
                divisor.to_string()
            } else {
                format!("{divisor}^{exponent}")
            });
        }
        divisor = if divisor == 2 { 3 } else { divisor + 2 };
    }
    if value != 1 {
        factors.push(value.to_string());
    }
    factors.join("*")
}

fn is_prime(value: u64) -> bool {
    if value < 2 || value.is_multiple_of(2) {
        return value == 2;
    }
    let mut divisor = 3u64;
    while divisor <= value / divisor {
        if value.is_multiple_of(divisor) {
            return false;
        }
        divisor += 2;
    }
    true
}

fn toy_weighted_slots(curve: &Curve, base_size: usize) -> Result<Vec<Vec<AffinePoint>>, String> {
    let base = curve.canonical_base(base_size)?;
    W8_ODD_WEIGHTS
        .iter()
        .enumerate()
        .map(|(slot, weight)| {
            base.iter()
                .map(|point| {
                    curve.scalar_mul(*weight, *point).ok_or_else(|| {
                        format!(
                            "toy F_{} slot {slot} weight {weight} reached identity",
                            curve.p
                        )
                    })
                })
                .collect()
        })
        .collect()
}

fn decode_assignment(
    curve: &Curve,
    slots: &[Vec<AffinePoint>],
    base_size: usize,
    assignment: u16,
) -> [AffinePoint; 8] {
    let bits_per_slot = if base_size == 1 { 1 } else { 2 };
    std::array::from_fn(|slot| {
        let offset = slot * bits_per_slot;
        let index = if base_size == 1 {
            0
        } else {
            usize::from((assignment >> offset) & 1)
        };
        let sign_bit = offset + usize::from(base_size == 2);
        let point = slots[slot][index];
        if (assignment >> sign_bit) & 1 != 0 {
            curve.point_neg(Some(point)).expect("finite point")
        } else {
            point
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frozen_protocol_fixture_exposes_two_torsion_blocker() {
        let curve = toy_curve(31);
        let torsion = all_affine_points(&curve)
            .unwrap()
            .into_iter()
            .find(|point| point.y == 0)
            .expect("the frozen fixture has rational two-torsion");
        let formulae = PinnedFormulae::load().unwrap();
        let output = add_full(
            &formulae.full,
            &curve,
            ProjectivePoint::identity(),
            ProjectivePoint::from_affine(torsion),
        )
        .unwrap();
        assert_eq!(output, ProjectivePoint { x: 0, y: 0, z: 0 });
        assert!(check_curve_pairs(&curve, &formulae)
            .unwrap_err()
            .contains("full RCB mismatch"));
    }

    #[test]
    fn complete_formula_matches_every_prime_order_f31_curve_pair() {
        let formulae = PinnedFormulae::load().unwrap();
        let report = check_curve_pairs(&prime_order_control_curve(31).unwrap(), &formulae).unwrap();
        assert!(report.finite_points > 0);
        assert_eq!(
            report.full_pairs_checked,
            (report.finite_points as u64 + 1).pow(2)
        );
    }

    #[test]
    fn topology_smoke_spans_all_429_trees() {
        let formulae = PinnedFormulae::load().unwrap();
        let report = check_topology_assignments(
            &prime_order_control_curve(31).unwrap(),
            2,
            [0, 0x5aa5, 0xffff],
            &formulae,
        )
        .unwrap();
        assert_eq!(report.assignments_checked, 3);
        assert_eq!(report.topologies_per_assignment, 429);
    }

    #[test]
    fn merged_amendment_and_all_audit_rows_replay() {
        let formulae = PinnedFormulae::load().unwrap();
        let report = verify_control_curve_amendment(&formulae).unwrap();
        assert_eq!(report.audit_rows_checked, 49);
        assert_eq!(report.selected_curves.len(), 5);
        assert!(
            report
                .original_fixture_counterexample
                .invalid_all_zero_output_rejected
        );
        assert_eq!(report.candidate_solver_invocations, 0);
    }
}

//! Independent affine replay and B2 truth control for pair-incremental reports.
//!
//! This binary intentionally does not import candidate curve, panel, pair, or
//! circuit code. Only serialization crates are shared.

use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::BTreeSet;
use std::env;
use std::fs;

const P: u64 = 2_147_483_647;
const A: u64 = 847_514_846;
const B_COEFFICIENT: u64 = 2_087_444_724;
const N: u64 = 2_147_446_831;
const GENERATOR: Point = Point {
    x: 625_037_715,
    y: 2_100_627_251,
};
const WEIGHTS: [u64; 8] = [1, 3, 5, 7, 11, 13, 17, 19];
const PANEL_SEED: u64 = 0x7738_4234_4238_3231;

#[derive(Clone, Copy, Debug, Deserialize, Eq, Ord, PartialEq, PartialOrd, Serialize)]
struct Point {
    x: u64,
    y: u64,
}

#[derive(Debug, Deserialize)]
struct Recovery {
    indices: [usize; 8],
    signs: [bool; 8],
}

#[derive(Debug, Deserialize)]
struct Query {
    kind: String,
    index: usize,
    public_target: Point,
    status: String,
    recovery: Option<Recovery>,
}

#[derive(Debug, Deserialize)]
struct RunnerReport {
    schema: String,
    source_commit: String,
    base_size: usize,
    arm: String,
    formula_sha256: String,
    queries: Vec<Query>,
    forbidden: Value,
}

fn add(left: u64, right: u64) -> u64 {
    ((u128::from(left) + u128::from(right)) % u128::from(P)) as u64
}

fn neg(value: u64) -> u64 {
    if value == 0 {
        0
    } else {
        P - value
    }
}

fn sub(left: u64, right: u64) -> u64 {
    add(left, neg(right))
}

fn mul(left: u64, right: u64) -> u64 {
    (u128::from(left) * u128::from(right) % u128::from(P)) as u64
}

fn pow(mut base: u64, mut exponent: u64) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 != 0 {
            result = mul(result, base);
        }
        base = mul(base, base);
        exponent >>= 1;
    }
    result
}

fn rhs(x: u64) -> u64 {
    add(add(mul(mul(x, x), x), mul(A, x)), B_COEFFICIENT)
}

fn point_neg(point: Option<Point>) -> Option<Point> {
    point.map(|point| Point {
        x: point.x,
        y: neg(point.y),
    })
}

fn point_add(left: Option<Point>, right: Option<Point>) -> Option<Point> {
    let (left, right) = match (left, right) {
        (None, point) | (point, None) => return point,
        (Some(left), Some(right)) => (left, right),
    };
    if left.x == right.x && left.y == neg(right.y) {
        return None;
    }
    let slope = if left == right {
        if left.y == 0 {
            return None;
        }
        mul(
            add(mul(3, mul(left.x, left.x)), A),
            pow(mul(2, left.y), P - 2),
        )
    } else {
        mul(sub(right.y, left.y), pow(sub(right.x, left.x), P - 2))
    };
    let x = sub(sub(mul(slope, slope), left.x), right.x);
    let y = sub(mul(slope, sub(left.x, x)), left.y);
    Some(Point { x, y })
}

fn scalar_mul(mut scalar: u64, point: Point) -> Option<Point> {
    let mut result = None;
    let mut addend = Some(point);
    while scalar != 0 {
        if scalar & 1 != 0 {
            result = point_add(result, addend);
        }
        addend = point_add(addend, addend);
        scalar >>= 1;
    }
    result
}

fn canonical_base(size: usize) -> Result<Vec<Point>, String> {
    let mut result = Vec::with_capacity(size);
    for x in 0..P {
        let value = rhs(x);
        let y = pow(value, (P + 1) / 4);
        if mul(y, y) == value && y != 0 {
            result.push(Point { x, y: y.min(P - y) });
            if result.len() == size {
                return Ok(result);
            }
        }
    }
    Err("insufficient canonical base points".into())
}

fn weighted_slots(size: usize) -> Result<[Vec<Point>; 8], String> {
    let base = canonical_base(size)?;
    let slots = WEIGHTS.map(|weight| {
        base.iter()
            .map(|point| scalar_mul(weight, *point).expect("weighted point is finite"))
            .collect::<Vec<_>>()
    });
    Ok(slots)
}

fn replay(slots: &[Vec<Point>; 8], indices: &[usize; 8], signs: &[bool; 8]) -> Option<Point> {
    let mut sum = None;
    for slot in 0..8 {
        let point = Some(slots[slot][indices[slot]]);
        sum = point_add(sum, if signs[slot] { point_neg(point) } else { point });
    }
    sum
}

fn planted_word(size: usize, trial: usize) -> ([usize; 8], [bool; 8]) {
    let mut indices = [0usize; 8];
    let mut signs = [false; 8];
    for slot in 0..8 {
        indices[slot] = (3 * trial + 7 * slot + slot * slot) % size;
        signs[slot] = (trial + 3 * slot) % 4 >= 2;
    }
    (indices, signs)
}

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut value = *state;
    value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^ (value >> 31)
}

fn sample_nonzero_scalar(state: &mut u64) -> u64 {
    let threshold = N.wrapping_neg() % N;
    loop {
        let value = splitmix64(state);
        if value >= threshold {
            let scalar = value % N;
            if scalar != 0 {
                return scalar;
            }
        }
    }
}

fn expected_targets(size: usize, reverse: bool) -> Result<Vec<(String, usize, Point)>, String> {
    let slots = weighted_slots(size)?;
    let mut targets = Vec::new();
    for trial in 0..32 {
        let (indices, signs) = planted_word(size, trial);
        if let Some(target) = replay(&slots, &indices, &signs) {
            targets.push(("planted".into(), trial, target));
            if targets.len() == 4 {
                break;
            }
        }
    }
    if targets.len() != 4 {
        return Err("independent panel did not find four finite planted targets".into());
    }
    if reverse {
        targets.reverse();
    }
    let mut state = PANEL_SEED ^ size as u64;
    let natural = scalar_mul(sample_nonzero_scalar(&mut state), GENERATOR)
        .ok_or_else(|| "natural target is infinity".to_owned())?;
    targets.push(("natural".into(), 0, natural));
    Ok(targets)
}

fn exact_b2_outputs(slots: &[Vec<Point>; 8]) -> (BTreeSet<Point>, bool, u64) {
    let mut finite = BTreeSet::new();
    let mut infinity = false;
    let mut assignments = 0u64;
    for mut word in 0usize..256 {
        let mut indices = [0usize; 8];
        for index in &mut indices {
            *index = word & 1;
            word >>= 1;
        }
        for mask in 0u16..256 {
            let signs = std::array::from_fn(|slot| mask & (1 << slot) != 0);
            assignments += 1;
            match replay(slots, &indices, &signs) {
                Some(point) => {
                    finite.insert(point);
                }
                None => infinity = true,
            }
        }
    }
    (finite, infinity, assignments)
}

fn sha256(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

fn main() -> Result<(), String> {
    let arguments = env::args().skip(1).collect::<Vec<_>>();
    if arguments.len() != 3 {
        return Err(
            "usage: prime31_pair_verify <runner-report.json> <verification.json> <source-commit>"
                .into(),
        );
    }
    let input_bytes = fs::read(&arguments[0])
        .map_err(|error| format!("read runner report {}: {error}", arguments[0]))?;
    let report: RunnerReport =
        serde_json::from_slice(&input_bytes).map_err(|error| error.to_string())?;
    if !matches!(
        report.schema.as_str(),
        "prime31.kummer-pair-incremental-run/v1" | "prime31.kummer-pair-cms-run/v1"
    ) {
        return Err("runner report schema mismatch".into());
    }
    if report.source_commit != arguments[2] {
        return Err("runner report/source commit mismatch".into());
    }
    let reverse = report.arm == "incremental-reverse";
    let expected = expected_targets(report.base_size, reverse)?;
    if report.queries.len() > expected.len() {
        return Err("runner report has too many queries".into());
    }
    let slots = weighted_slots(report.base_size)?;
    let exact_b2 = (report.base_size == 2).then(|| exact_b2_outputs(&slots));
    let mut rows = Vec::new();
    let mut all_terminal_match = true;
    let mut all_sat_replay = true;

    for (query, (expected_kind, expected_index, expected_target)) in
        report.queries.iter().zip(&expected)
    {
        if query.kind != *expected_kind
            || query.index != *expected_index
            || query.public_target != *expected_target
        {
            return Err("runner query does not match independently generated panel".into());
        }
        let truth = exact_b2
            .as_ref()
            .map(|(finite, _, _)| finite.contains(&query.public_target));
        let terminal_match = match (query.status.as_str(), truth) {
            ("sat", Some(value)) => Some(value),
            ("unsat", Some(value)) => Some(!value),
            ("unknown", Some(_)) | (_, None) => None,
            (status, _) => return Err(format!("invalid runner status {status:?}")),
        };
        if terminal_match == Some(false) {
            all_terminal_match = false;
        }
        let (replay_ok, sign_mutation_rejected, index_mutation_rejected) = if query.status == "sat"
        {
            let recovery = query
                .recovery
                .as_ref()
                .ok_or_else(|| "SAT row omits recovery".to_owned())?;
            if recovery
                .indices
                .iter()
                .any(|index| *index >= report.base_size)
            {
                return Err("recovery index outside factor base".into());
            }
            let replay_ok =
                replay(&slots, &recovery.indices, &recovery.signs) == Some(query.public_target);
            let mut changed_signs = recovery.signs;
            changed_signs[0] ^= true;
            let sign_mutation_rejected =
                replay(&slots, &recovery.indices, &changed_signs) != Some(query.public_target);
            let mut changed_indices = recovery.indices;
            changed_indices[0] = (changed_indices[0] + 1) % report.base_size;
            let index_mutation_rejected =
                replay(&slots, &changed_indices, &recovery.signs) != Some(query.public_target);
            all_sat_replay &= replay_ok && sign_mutation_rejected;
            (
                Some(replay_ok),
                Some(sign_mutation_rejected),
                Some(index_mutation_rejected),
            )
        } else {
            if query.recovery.is_some() {
                return Err("non-SAT row contains a recovery".into());
            }
            (None, None, None)
        };
        rows.push(json!({
            "kind":query.kind,
            "index":query.index,
            "public_target":query.public_target,
            "status":query.status,
            "independent_truth":truth,
            "terminal_status_matches_truth":terminal_match,
            "independent_affine_replay":replay_ok,
            "leaf_sign_mutation_rejected":sign_mutation_rejected,
            "leaf_index_mutation_rejected":index_mutation_rejected
        }));
    }
    let forbidden_zero = report.forbidden["secret_scalars_consumed"] == 0
        && report.forbidden["witness_indices_or_signs_consumed_by_solver"] == 0
        && report.forbidden["four_slot_entries"] == 0
        && report.forbidden["half_table_entries"] == 0
        && report.forbidden["complete_selector_assignments_enumerated_by_solver"] == 0
        && report.forbidden["grader_records_consumed_after_target_extraction"] == 0;
    if !forbidden_zero || !all_terminal_match || !all_sat_replay {
        return Err("independent verification gate failed".into());
    }
    let output = json!({
        "schema":"prime31.kummer-pair-independent-verification/v1",
        "source_commit":arguments[2],
        "runner_report_sha256":sha256(&input_bytes),
        "formula_sha256":report.formula_sha256,
        "base_size":report.base_size,
        "arm":report.arm,
        "independent_implementation":"standalone u128 field and affine group law; no candidate arithmetic imports",
        "b2_complete_signed_assignments":exact_b2.as_ref().map(|(_, _, count)| *count),
        "b2_finite_output_count":exact_b2.as_ref().map(|(finite, _, _)| finite.len()),
        "b2_infinity_reachable":exact_b2.as_ref().map(|(_, infinity, _)| *infinity),
        "forbidden_zero":forbidden_zero,
        "all_terminal_statuses_match_independent_truth":all_terminal_match,
        "all_sat_witnesses_replay":all_sat_replay,
        "rows":rows,
        "pcc":"unverified"
    });
    let mut bytes = serde_json::to_vec_pretty(&output).map_err(|error| error.to_string())?;
    bytes.push(b'\n');
    fs::write(&arguments[1], bytes)
        .map_err(|error| format!("write verification {}: {error}", arguments[1]))?;
    println!("verified {} {} rows", report.arm, report.queries.len());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn independent_curve_and_panel_primitives_match_frozen_constants() {
        assert_eq!(scalar_mul(N, GENERATOR), None);
        assert_eq!(
            canonical_base(8)
                .unwrap()
                .iter()
                .map(|point| point.x)
                .collect::<Vec<_>>(),
            vec![0, 1, 2, 3, 5, 6, 8, 9]
        );
        let forward = expected_targets(2, false).unwrap();
        let reverse = expected_targets(2, true).unwrap();
        assert_eq!(forward.len(), 5);
        assert_eq!(reverse.len(), 5);
        assert_eq!(forward[4], reverse[4]);
        assert_eq!(
            forward[..4].iter().rev().cloned().collect::<Vec<_>>(),
            reverse[..4]
        );
    }

    #[test]
    fn independent_b2_truth_control_exhausts_frozen_space() {
        let slots = weighted_slots(2).unwrap();
        let (finite, infinity, assignments) = exact_b2_outputs(&slots);
        assert_eq!(assignments, 65_536);
        assert!(!finite.is_empty());
        assert!(infinity);
    }
}

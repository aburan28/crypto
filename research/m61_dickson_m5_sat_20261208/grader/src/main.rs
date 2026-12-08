use e40_m5_selector_sat::{RelationSpec, SelectorWitness, SLOTS};
use serde::Serialize;
use sha2::{Digest, Sha256};
use std::env;
use std::fs::{self, OpenOptions};
use std::io::Write;

#[derive(Serialize)]
struct GradeRecord {
    schema: &'static str,
    case_id: String,
    relation_sha256: String,
    semantic_assignment_count: u64,
    complete_assignments_enumerated: u64,
    affine_additions_charged: u64,
    positive: bool,
    first_witness: Option<SelectorWitness>,
    pcc: &'static str,
}

fn digest(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

fn grade(relation: &RelationSpec) -> Result<GradeRecord, String> {
    fn choose(
        relation: &RelationSpec,
        slot: usize,
        start: usize,
        indices: &mut [usize; SLOTS],
        enumerated: &mut u64,
        first_witness: &mut Option<SelectorWitness>,
    ) {
        if slot == SLOTS {
            for mask in 0_u32..1 << SLOTS {
                let signs = std::array::from_fn(|bit| mask & (1 << bit) != 0);
                *enumerated += 1;
                if first_witness.is_none()
                    && relation.replay(indices, &signs) == Some(relation.target)
                {
                    *first_witness = Some(SelectorWitness {
                        indices: *indices,
                        signs,
                    });
                }
            }
            return;
        }
        let remaining = SLOTS - slot;
        for index in start..=relation.points.len() - remaining {
            indices[slot] = index;
            choose(
                relation,
                slot + 1,
                index + 1,
                indices,
                enumerated,
                first_witness,
            );
        }
    }

    relation.validate()?;
    let relation_bytes = serde_json::to_vec(relation).map_err(|error| error.to_string())?;
    let mut enumerated = 0_u64;
    let mut first_witness = None;
    choose(
        relation,
        0,
        0,
        &mut [0; SLOTS],
        &mut enumerated,
        &mut first_witness,
    );
    let expected = relation.semantic_assignment_count()?;
    if enumerated != expected {
        return Err(format!(
            "enumerated {enumerated} assignments; expected {expected}"
        ));
    }
    Ok(GradeRecord {
        schema: "e40.m5-selector-truth-grade/v1",
        case_id: relation.case_id.clone(),
        relation_sha256: digest(&relation_bytes),
        semantic_assignment_count: expected,
        complete_assignments_enumerated: enumerated,
        affine_additions_charged: enumerated
            .checked_mul(SLOTS as u64)
            .ok_or("addition count overflow")?,
        positive: first_witness.is_some(),
        first_witness,
        pcc: "unverified",
    })
}

fn write_new(path: &str, value: &impl Serialize) -> Result<(), String> {
    let mut bytes = serde_json::to_vec_pretty(value).map_err(|error| error.to_string())?;
    bytes.push(b'\n');
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|error| format!("create {path}: {error}"))?;
    file.write_all(&bytes)
        .map_err(|error| format!("write {path}: {error}"))
}

fn main() -> Result<(), String> {
    let arguments = env::args().skip(1).collect::<Vec<_>>();
    if arguments.len() != 2 {
        return Err("usage: e40-m5-truth-grader <relation.json> <grade.json>".into());
    }
    let bytes =
        fs::read(&arguments[0]).map_err(|error| format!("read {}: {error}", arguments[0]))?;
    let relation = serde_json::from_slice::<RelationSpec>(&bytes)
        .map_err(|error| format!("parse {}: {error}", arguments[0]))?;
    write_new(&arguments[1], &grade(&relation)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_frozen_truth_rows_are_recovered_from_public_relations() {
        for &(p, degree, target, expected) in &[
            (8191, 8, (7706, 1806), true),
            (8191, 8, (0, 2791), false),
            (8191, 16, (1283, 3333), true),
            (8191, 16, (1, 1857), false),
            (131071, 16, (79498, 55590), true),
            (131071, 16, (0, 81538), false),
            (131071, 32, (48707, 113968), true),
            (131071, 32, (0, 81538), false),
        ] {
            let relation = RelationSpec::frozen(p, degree, target.0, target.1).unwrap();
            let record = grade(&relation).unwrap();
            assert_eq!(record.positive, expected, "{}", relation.case_id);
            assert_eq!(
                record.complete_assignments_enumerated,
                relation.semantic_assignment_count().unwrap()
            );
        }
    }
}

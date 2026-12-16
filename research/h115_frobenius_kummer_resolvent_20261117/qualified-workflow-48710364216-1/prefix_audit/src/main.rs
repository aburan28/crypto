#[path = "../../../h115_sha256.rs"]
#[allow(clippy::chunks_exact_to_as_chunks)]
mod h115_sha256;

use h115_sha256::{digest, hex};
use serde::Serialize;
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;
use std::path::Path;

const EVIDENCE_SHA256: &str = "a755a9aac94370dfa30c7cffb36a09d08d1e380922b426be7a9cacaef2247dee";
const EVIDENCE_BYTES: usize = 13_161;
const CURVE: &str = "h115-fp7-a1-b1-r5-d4";
const ORDER: u64 = 5;
const CHANNEL_COUNT: usize = 54;
const PREDICATE_COUNT: usize = 648;
const REQUESTED_RANDOM_CONTROLS: usize = 8;
const PERMUTATIONS_THREE: [[u64; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

#[derive(Clone, Debug)]
struct MomentRow {
    channels: [u64; CHANNEL_COUNT],
    label: u64,
}

#[derive(Debug, Serialize)]
struct ScoreAudit {
    class: String,
    replicate: Option<u64>,
    line_id: Option<u64>,
    targets: usize,
    best_score: u64,
    best_id_count: usize,
}

#[derive(Debug, Serialize)]
struct AuditReceipt {
    schema: &'static str,
    evidence_sha256: String,
    evidence_bytes: usize,
    canonical_json_lines: usize,
    curve: &'static str,
    order: u64,
    candidate_moments: usize,
    random_line_moments: usize,
    candidate_summaries: usize,
    random_line_summaries: usize,
    observed_line_ids: Vec<u64>,
    maximum_distinct_nonzero_normalized_line_ids: usize,
    requested_distinct_random_line_controls: usize,
    score_audits: Vec<ScoreAudit>,
    terminal_summary_present: bool,
    conclusion: &'static str,
}

fn object<'a>(
    value: &'a Value,
    context: &str,
) -> Result<&'a serde_json::Map<String, Value>, String> {
    value
        .as_object()
        .ok_or_else(|| format!("{context} is not an object"))
}

fn integer(value: Option<&Value>, context: &str) -> Result<u64, String> {
    value
        .and_then(Value::as_u64)
        .ok_or_else(|| format!("{context} is not a nonnegative integer"))
}

fn text<'a>(value: Option<&'a Value>, context: &str) -> Result<&'a str, String> {
    value
        .and_then(Value::as_str)
        .ok_or_else(|| format!("{context} is not a string"))
}

fn integer_list(value: Option<&Value>, context: &str) -> Result<Vec<u64>, String> {
    let items = value
        .and_then(Value::as_array)
        .ok_or_else(|| format!("{context} is not an array"))?;
    items
        .iter()
        .enumerate()
        .map(|(index, item)| {
            item.as_u64()
                .ok_or_else(|| format!("{context}[{index}] is not a nonnegative integer"))
        })
        .collect()
}

fn predicate(predicate_id: usize, values: &[u64; CHANNEL_COUNT]) -> Result<u64, String> {
    if predicate_id >= PREDICATE_COUNT {
        return Err(format!("predicate ID {predicate_id} is out of range"));
    }
    let channel = predicate_id / 12;
    let remainder = predicate_id % 12;
    let permutation_two = remainder / 6;
    let permutation_three = remainder % 6;
    let value = values[channel];
    let residue_two = value % 2;
    let mapped_two = if permutation_two == 0 {
        residue_two
    } else {
        1 - residue_two
    };
    let residue_three = usize::try_from(value % 3).expect("small residue");
    let mapped_three = PERMUTATIONS_THREE[permutation_three][residue_three];
    Ok((3 * mapped_two + 4 * mapped_three) % 6)
}

fn score(rows: &BTreeMap<u64, MomentRow>) -> Result<(u64, Vec<u64>, Vec<bool>), String> {
    let expected_scalars: BTreeSet<u64> = (1..ORDER).collect();
    if rows.keys().copied().collect::<BTreeSet<_>>() != expected_scalars {
        return Err("moment row does not contain exactly scalars 1..4".to_string());
    }
    let mut scores = vec![0_u64; PREDICATE_COUNT];
    for (scalar, row) in rows {
        if row.label != scalar % 6 {
            return Err(format!("scalar {scalar} has label {}", row.label));
        }
        for (predicate_id, slot) in scores.iter_mut().enumerate() {
            if predicate(predicate_id, &row.channels)? == row.label {
                *slot += 1;
            }
        }
    }
    let best = scores.iter().copied().max().unwrap_or(0);
    let best_ids = scores
        .iter()
        .enumerate()
        .filter_map(|(index, &value)| (value == best).then_some(index as u64))
        .collect();
    let exact = scores.iter().map(|&value| value == ORDER - 1).collect();
    Ok((best, best_ids, exact))
}

fn validate_summary(
    record: &serde_json::Map<String, Value>,
    rows: &BTreeMap<u64, MomentRow>,
    class: &str,
    replicate: Option<u64>,
) -> Result<ScoreAudit, String> {
    let (expected_best, expected_ids, expected_exact) = score(rows)?;
    let actual_best = integer(record.get("best_score"), "summary.best_score")?;
    let actual_ids = integer_list(record.get("best_ids"), "summary.best_ids")?;
    if actual_best != expected_best || actual_ids != expected_ids {
        return Err(format!(
            "{class} replicate {replicate:?} score mismatch: best {actual_best}/{expected_best}, IDs {}/{}",
            actual_ids.len(),
            expected_ids.len()
        ));
    }
    if class == "candidate" {
        if integer(record.get("targets"), "row_summary.targets")? != ORDER - 1 {
            return Err("candidate target count mismatch".to_string());
        }
        let actual_exact = record
            .get("exact")
            .and_then(Value::as_array)
            .ok_or_else(|| "row_summary.exact is not an array".to_string())?;
        if actual_exact.len() != PREDICATE_COUNT
            || actual_exact
                .iter()
                .zip(expected_exact.iter())
                .any(|(actual, expected)| actual.as_bool() != Some(*expected))
        {
            return Err("candidate exact bitmap mismatch".to_string());
        }
    }
    let line_id = if class == "random-line" {
        Some(integer(record.get("line_id"), "control_summary.line_id")?)
    } else {
        None
    };
    Ok(ScoreAudit {
        class: class.to_string(),
        replicate,
        line_id,
        targets: rows.len(),
        best_score: expected_best,
        best_id_count: expected_ids.len(),
    })
}

fn audit(payload: &[u8]) -> Result<AuditReceipt, String> {
    if payload.len() != EVIDENCE_BYTES {
        return Err(format!(
            "evidence byte count {} != {EVIDENCE_BYTES}",
            payload.len()
        ));
    }
    let payload_digest = hex(&digest(payload));
    if payload_digest != EVIDENCE_SHA256 {
        return Err(format!(
            "evidence SHA-256 {payload_digest} != {EVIDENCE_SHA256}"
        ));
    }
    if !payload.ends_with(b"\n") {
        return Err("evidence is not newline terminated".to_string());
    }
    let mut records = Vec::new();
    for (index, line) in payload.split(|&byte| byte == b'\n').enumerate() {
        if line.is_empty() {
            if index + 1 == payload.split(|&byte| byte == b'\n').count() {
                continue;
            }
            return Err(format!("empty evidence line {}", index + 1));
        }
        let record: Value = serde_json::from_slice(line)
            .map_err(|error| format!("invalid JSON on line {}: {error}", index + 1))?;
        records.push(record);
    }
    if records.len() != 27 {
        return Err(format!("record count {} != 27", records.len()));
    }

    let mut meta_count = 0;
    let mut curve_count = 0;
    let mut candidate = BTreeMap::new();
    let mut random: BTreeMap<u64, BTreeMap<u64, MomentRow>> = BTreeMap::new();
    let mut candidate_summaries = 0;
    let mut random_summaries = 0;
    let mut score_audits = Vec::new();
    let mut observed_line_ids = BTreeSet::new();
    let mut terminal_summary_present = false;

    for (index, value) in records.iter().enumerate() {
        let record = object(value, &format!("record {}", index + 1))?;
        let record_type = text(record.get("type"), "record.type")?;
        match record_type {
            "meta" => {
                meta_count += 1;
                if index != 0
                    || text(record.get("schema"), "meta.schema")? != "h115.raw/v1"
                    || integer(record.get("predicate_count"), "meta.predicate_count")?
                        != PREDICATE_COUNT as u64
                    || integer(record.get("channel_count"), "meta.channel_count")?
                        != CHANNEL_COUNT as u64
                    || integer(record.get("radix"), "meta.radix")? != 6
                {
                    return Err("metadata mismatch".to_string());
                }
            }
            "curve" => {
                curve_count += 1;
                if text(record.get("curve"), "curve.curve")? != CURVE
                    || integer(record.get("kernel_count"), "curve.kernel_count")? != ORDER
                    || integer(record.get("torsion_count"), "curve.torsion_count")? != ORDER * ORDER
                {
                    return Err("curve/order record mismatch".to_string());
                }
            }
            "moment" => {
                if text(record.get("curve"), "moment.curve")? != CURVE
                    || integer(record.get("multiplier"), "moment.multiplier")? != 1
                {
                    return Err("moment scope mismatch".to_string());
                }
                let scalar = integer(record.get("scalar"), "moment.scalar")?;
                let label = integer(record.get("label"), "moment.label")?;
                let channels = integer_list(record.get("channels"), "moment.channels")?;
                let channels: [u64; CHANNEL_COUNT] =
                    channels.try_into().map_err(|values: Vec<u64>| {
                        format!("moment channel count {} != {CHANNEL_COUNT}", values.len())
                    })?;
                let row = MomentRow { channels, label };
                match text(record.get("class"), "moment.class")? {
                    "candidate" => {
                        if !record.get("replicate").is_some_and(Value::is_null)
                            || candidate.insert(scalar, row).is_some()
                        {
                            return Err("candidate replicate or scalar duplication".to_string());
                        }
                    }
                    "random-line" => {
                        let replicate = integer(record.get("replicate"), "moment.replicate")?;
                        if random
                            .entry(replicate)
                            .or_default()
                            .insert(scalar, row)
                            .is_some()
                        {
                            return Err("random-control scalar duplication".to_string());
                        }
                    }
                    other => return Err(format!("unexpected partial-prefix moment class {other}")),
                }
            }
            "row_summary" => {
                candidate_summaries += 1;
                score_audits.push(validate_summary(record, &candidate, "candidate", None)?);
            }
            "control_summary" => {
                if text(record.get("class"), "control_summary.class")? != "random-line" {
                    return Err("unexpected control-summary class".to_string());
                }
                let replicate = integer(record.get("replicate"), "control_summary.replicate")?;
                let rows = random.get(&replicate).ok_or_else(|| {
                    format!("control summary lacks moments for replicate {replicate}")
                })?;
                let receipt = validate_summary(record, rows, "random-line", Some(replicate))?;
                let line_id = receipt.line_id.expect("random line ID");
                if line_id == 0 || line_id >= ORDER || !observed_line_ids.insert(line_id) {
                    return Err(format!(
                        "line ID {line_id} is zero, out of range, or duplicated"
                    ));
                }
                random_summaries += 1;
                score_audits.push(receipt);
            }
            "summary" => terminal_summary_present = true,
            other => return Err(format!("unexpected record type {other}")),
        }
    }
    if meta_count != 1
        || curve_count != 1
        || candidate.len() != 4
        || random.values().map(BTreeMap::len).sum::<usize>() != 16
        || random.keys().copied().collect::<Vec<_>>() != vec![0, 1, 2, 3]
        || candidate_summaries != 1
        || random_summaries != 4
        || terminal_summary_present
    {
        return Err("partial-prefix record cardinality mismatch".to_string());
    }
    let maximum_line_ids = usize::try_from(ORDER - 1).expect("small order");
    if observed_line_ids.len() != maximum_line_ids
        || observed_line_ids.iter().copied().collect::<Vec<_>>() != vec![1, 2, 3, 4]
        || REQUESTED_RANDOM_CONTROLS <= maximum_line_ids
    {
        return Err("random-line cardinality audit mismatch".to_string());
    }
    Ok(AuditReceipt {
        schema: "h115.retained-prefix-audit/v1",
        evidence_sha256: payload_digest,
        evidence_bytes: payload.len(),
        canonical_json_lines: records.len(),
        curve: CURVE,
        order: ORDER,
        candidate_moments: candidate.len(),
        random_line_moments: random.values().map(BTreeMap::len).sum(),
        candidate_summaries,
        random_line_summaries: random_summaries,
        observed_line_ids: observed_line_ids.into_iter().collect(),
        maximum_distinct_nonzero_normalized_line_ids: maximum_line_ids,
        requested_distinct_random_line_controls: REQUESTED_RANDOM_CONTROLS,
        score_audits,
        terminal_summary_present,
        conclusion: "CENSORED_FROZEN_RANDOM_LINE_CARDINALITY",
    })
}

fn usage(program: &str) {
    eprintln!("usage: {program} --audit EVIDENCE_JSONL | --selftest");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let result = match args.as_slice() {
        [_, flag, path] if flag == "--audit" => fs::read(Path::new(path))
            .map_err(|error| format!("read {path}: {error}"))
            .and_then(|payload| audit(&payload))
            .and_then(|receipt| {
                serde_json::to_string(&receipt)
                    .map_err(|error| format!("serialize audit receipt: {error}"))
            }),
        [_, flag] if flag == "--selftest" => h115_sha256::selftest().and_then(|()| {
            let payload = include_bytes!("../../evidence/h115.jsonl");
            audit(payload).map(|receipt| {
                format!(
                    "h115 prefix audit selftest passed: {} score summaries, {} line IDs",
                    receipt.score_audits.len(),
                    receipt.observed_line_ids.len()
                )
            })
        }),
        _ => {
            usage(&args[0]);
            Err("invalid arguments".to_string())
        }
    };
    match result {
        Ok(output) => println!("{output}"),
        Err(error) => {
            eprintln!("h115 prefix audit error: {error}");
            std::process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn retained_prefix_recomputes_all_five_scores_and_exhausts_four_line_ids() {
        let receipt = audit(include_bytes!("../../evidence/h115.jsonl"))
            .expect("retained prefix passes bounded audit");
        assert_eq!(receipt.score_audits.len(), 5);
        assert!(receipt.score_audits.iter().all(|row| row.best_score == 2));
        assert_eq!(receipt.score_audits[0].best_id_count, 67);
        assert!(receipt.score_audits[1..]
            .iter()
            .all(|row| row.best_id_count == 73));
        assert_eq!(receipt.observed_line_ids, vec![1, 2, 3, 4]);
        assert!(!receipt.terminal_summary_present);
    }

    #[test]
    fn digest_binding_rejects_a_score_mutation_before_interpretation() {
        let mut payload = include_bytes!("../../evidence/h115.jsonl").to_vec();
        let marker = b"\"best_score\":2";
        let position = payload
            .windows(marker.len())
            .position(|window| window == marker)
            .expect("score marker");
        payload[position + marker.len() - 1] = b'3';
        let error = audit(&payload).expect_err("mutated evidence must fail closed");
        assert!(error.contains("SHA-256"));
    }
}

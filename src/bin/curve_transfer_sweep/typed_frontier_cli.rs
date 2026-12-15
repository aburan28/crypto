//! Strict artifact I/O for the typed, resumable transfer frontier.
//!
//! This module deliberately does not evaluate a search provider.  It imports
//! already-produced attempt rows, validates every content-addressed record
//! against an exact plan, and constructs shard/frontier/result artifacts from
//! those rows.  The binary entry point owns path/stdin handling and exit-code
//! policy.

use crypto_lib::cryptanalysis::transfer_frontier::{
    canonical_identity_bytes, AttemptRecord, FrontierError, SearchFrontier, SearchPlan,
    ShardResult, ShardStop, SweepResult,
};
use serde::{de::DeserializeOwned, Serialize};
use std::fmt;

/// Matches the existing `curve-transfer-sweep` input ceiling.
pub const MAX_ARTIFACT_BYTES: u64 = 64 * 1024 * 1024;

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ArtifactError {
    EmptyArtifact { kind: &'static str },
    InputTooLarge { bytes: u64, limit: u64 },
    OutputTooLarge { bytes: u64, limit: u64 },
    Json { kind: &'static str, reason: String },
    Invalid { kind: &'static str, reason: String },
    EmptyJsonlRow { line: usize },
    ArtifactMismatch { kind: &'static str },
}

impl fmt::Display for ArtifactError {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyArtifact { kind } => write!(out, "empty {kind} artifact"),
            Self::InputTooLarge { bytes, limit } => {
                write!(
                    out,
                    "input has {bytes} bytes and exceeds the {limit}-byte limit"
                )
            }
            Self::OutputTooLarge { bytes, limit } => {
                write!(
                    out,
                    "output has {bytes} bytes and exceeds the {limit}-byte limit"
                )
            }
            Self::Json { kind, reason } => write!(out, "invalid {kind} JSON: {reason}"),
            Self::Invalid { kind, reason } => write!(out, "invalid {kind}: {reason}"),
            Self::EmptyJsonlRow { line } => {
                write!(out, "attempt JSONL contains an empty row at line {line}")
            }
            Self::ArtifactMismatch { kind } => {
                write!(
                    out,
                    "saved {kind} differs from deterministic reconstruction"
                )
            }
        }
    }
}

impl std::error::Error for ArtifactError {}

fn check_input_size(bytes: &[u8]) -> Result<(), ArtifactError> {
    let len = bytes.len() as u64;
    if len > MAX_ARTIFACT_BYTES {
        Err(ArtifactError::InputTooLarge {
            bytes: len,
            limit: MAX_ARTIFACT_BYTES,
        })
    } else {
        Ok(())
    }
}

fn decode_json<T: DeserializeOwned>(bytes: &[u8], kind: &'static str) -> Result<T, ArtifactError> {
    check_input_size(bytes)?;
    if bytes.is_empty() {
        return Err(ArtifactError::EmptyArtifact { kind });
    }
    serde_json::from_slice(bytes).map_err(|error| ArtifactError::Json {
        kind,
        reason: error.to_string(),
    })
}

fn invalid(kind: &'static str, error: FrontierError) -> ArtifactError {
    ArtifactError::Invalid {
        kind,
        reason: error.to_string(),
    }
}

pub fn decode_plan(bytes: &[u8]) -> Result<SearchPlan, ArtifactError> {
    let plan: SearchPlan = decode_json(bytes, "search plan")?;
    plan.validate()
        .map_err(|error| invalid("search plan", error))?;
    Ok(plan)
}

pub fn decode_attempts_jsonl(
    bytes: &[u8],
    plan: &SearchPlan,
) -> Result<Vec<AttemptRecord>, ArtifactError> {
    check_input_size(bytes)?;
    if bytes.is_empty() {
        return Err(ArtifactError::EmptyArtifact {
            kind: "attempt JSONL",
        });
    }

    let mut attempts = Vec::new();
    let mut rows = bytes.split(|byte| *byte == b'\n').peekable();
    let mut line = 0usize;
    while let Some(row) = rows.next() {
        line += 1;
        if row.is_empty() {
            if rows.peek().is_none() && bytes.ends_with(b"\n") {
                break;
            }
            return Err(ArtifactError::EmptyJsonlRow { line });
        }
        let attempt: AttemptRecord =
            serde_json::from_slice(row).map_err(|error| ArtifactError::Json {
                kind: "attempt JSONL row",
                reason: format!("line {line}: {error}"),
            })?;
        attempt
            .validate(plan)
            .map_err(|error| invalid("attempt JSONL row", error))?;
        attempts.push(attempt);
    }
    if attempts.is_empty() {
        return Err(ArtifactError::EmptyArtifact {
            kind: "attempt JSONL",
        });
    }
    Ok(attempts)
}

pub fn encode_attempts_jsonl(
    attempts: &[AttemptRecord],
    plan: &SearchPlan,
) -> Result<Vec<u8>, ArtifactError> {
    if attempts.is_empty() {
        return Err(ArtifactError::EmptyArtifact {
            kind: "attempt JSONL",
        });
    }
    let mut encoded = Vec::new();
    for attempt in attempts {
        attempt
            .validate(plan)
            .map_err(|error| invalid("attempt JSONL row", error))?;
        encoded.extend_from_slice(
            &canonical_identity_bytes(attempt)
                .map_err(|error| invalid("attempt JSONL row", error))?,
        );
        encoded.push(b'\n');
        if encoded.len() as u64 > MAX_ARTIFACT_BYTES {
            return Err(ArtifactError::OutputTooLarge {
                bytes: encoded.len() as u64,
                limit: MAX_ARTIFACT_BYTES,
            });
        }
    }
    Ok(encoded)
}

pub fn build_shard(
    plan: &SearchPlan,
    shard_index: u32,
    shard_count: u32,
    attempts: Vec<AttemptRecord>,
    stop: ShardStop,
) -> Result<ShardResult, ArtifactError> {
    ShardResult::for_shard(plan, shard_index, shard_count, attempts, stop)
        .map_err(|error| invalid("shard result", error))
}

pub fn decode_shard(bytes: &[u8], plan: &SearchPlan) -> Result<ShardResult, ArtifactError> {
    let shard: ShardResult = decode_json(bytes, "shard result")?;
    shard
        .validate(plan)
        .map_err(|error| invalid("shard result", error))?;
    Ok(shard)
}

pub fn partial_frontier(
    plan: &SearchPlan,
    shards: &[ShardResult],
) -> Result<SearchFrontier, ArtifactError> {
    SearchFrontier::from_shards(plan, shards).map_err(|error| invalid("search frontier", error))
}

pub fn verify_frontier(
    bytes: &[u8],
    plan: &SearchPlan,
    shards: &[ShardResult],
) -> Result<SearchFrontier, ArtifactError> {
    let saved: SearchFrontier = decode_json(bytes, "search frontier")?;
    let expected = partial_frontier(plan, shards)?;
    if saved != expected {
        return Err(ArtifactError::ArtifactMismatch {
            kind: "search frontier",
        });
    }
    Ok(saved)
}

pub fn merge_result(
    plan: &SearchPlan,
    shards: &[ShardResult],
) -> Result<SweepResult, ArtifactError> {
    SweepResult::merge(plan, shards).map_err(|error| invalid("sweep result", error))
}

pub fn decode_result(bytes: &[u8], plan: &SearchPlan) -> Result<SweepResult, ArtifactError> {
    let result: SweepResult = decode_json(bytes, "sweep result")?;
    result
        .validate(plan)
        .map_err(|error| invalid("sweep result", error))?;
    Ok(result)
}

pub fn verify_result(
    bytes: &[u8],
    plan: &SearchPlan,
    shards: &[ShardResult],
) -> Result<SweepResult, ArtifactError> {
    let saved = decode_result(bytes, plan)?;
    let expected = merge_result(plan, shards)?;
    if saved != expected {
        return Err(ArtifactError::ArtifactMismatch {
            kind: "sweep result",
        });
    }
    Ok(saved)
}

/// Deterministic human-readable JSON. Identity digests remain defined by the
/// core module's compact canonical encoding, not by whitespace here.
pub fn encode_pretty<T: Serialize>(value: &T) -> Result<Vec<u8>, ArtifactError> {
    // Match the parent CLI, which serializes command records through
    // `serde_json::Value`. With serde_json's map implementation this produces
    // stable lexical object-key order independent of Rust struct field order.
    let value = serde_json::to_value(value).map_err(|error| ArtifactError::Json {
        kind: "output",
        reason: error.to_string(),
    })?;
    let mut encoded = serde_json::to_vec_pretty(&value).map_err(|error| ArtifactError::Json {
        kind: "output",
        reason: error.to_string(),
    })?;
    encoded.push(b'\n');
    if encoded.len() as u64 > MAX_ARTIFACT_BYTES {
        return Err(ArtifactError::OutputTooLarge {
            bytes: encoded.len() as u64,
            limit: MAX_ARTIFACT_BYTES,
        });
    }
    Ok(encoded)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crypto_lib::cryptanalysis::transfer_frontier::{
        AttemptDisposition, EnumerationState, ProviderIdentity, ScientificDisposition,
        SearchTargetIdentity, StopPolicy,
    };
    use serde_json::{json, Value};
    use std::collections::BTreeMap;

    fn fixture_plan(cardinality: u64) -> SearchPlan {
        SearchPlan::new(
            SearchTargetIdentity {
                object_uid: "urn:test:object".to_owned(),
                representation_uid: "urn:test:representation".to_owned(),
                declared_field_uid: "urn:test:field".to_owned(),
            },
            ProviderIdentity {
                provider_id: "fixture-provider".to_owned(),
                provider_version: "1".to_owned(),
                semantic_source_sha256: "1".repeat(64),
            },
            BTreeMap::from([("registry".to_owned(), "2".repeat(64))]),
            (0..cardinality)
                .rev()
                .map(|ordinal| json!({"ordinal": ordinal}))
                .collect(),
            StopPolicy::default(),
        )
        .unwrap()
    }

    fn attempt(plan: &SearchPlan, ordinal: u64, verified: bool) -> AttemptRecord {
        AttemptRecord::new(
            plan,
            ordinal,
            AttemptDisposition::Scientific {
                scientific_disposition: if verified {
                    ScientificDisposition::VerifiedConstruction
                } else {
                    ScientificDisposition::UnsupportedInput
                },
                reason_code: if verified {
                    "verified_fixture"
                } else {
                    "unsupported_fixture"
                }
                .to_owned(),
            },
            if verified {
                vec![format!("urn:test:candidate:{ordinal}")]
            } else {
                Vec::new()
            },
            BTreeMap::from([("field_multiplications".to_owned(), ordinal + 1)]),
        )
        .unwrap()
    }

    #[test]
    fn strict_plan_round_trip_and_unknown_field_rejection() {
        let plan = fixture_plan(2);
        assert_eq!(decode_plan(&encode_pretty(&plan).unwrap()).unwrap(), plan);

        let mut value = serde_json::to_value(&plan).unwrap();
        value["unexpected"] = Value::Bool(true);
        let error = decode_plan(&serde_json::to_vec(&value).unwrap()).unwrap_err();
        assert!(matches!(error, ArtifactError::Json { .. }));
    }

    #[test]
    fn jsonl_shards_partial_frontier_and_full_merge_replay() {
        let plan = fixture_plan(4);
        let first_attempts = vec![attempt(&plan, 0, true), attempt(&plan, 1, false)];
        let jsonl = encode_attempts_jsonl(&first_attempts, &plan).unwrap();
        assert_eq!(
            decode_attempts_jsonl(&jsonl, &plan).unwrap(),
            first_attempts
        );

        let first = build_shard(&plan, 0, 2, first_attempts, ShardStop::Complete).unwrap();
        let frontier = partial_frontier(&plan, std::slice::from_ref(&first)).unwrap();
        assert_eq!(
            frontier.enumeration_state,
            EnumerationState::PartialCoverage
        );
        assert_eq!(frontier.completed[0].start, 0);
        assert_eq!(frontier.completed[0].end, 2);
        assert_eq!(frontier.pending[0].start, 2);
        assert_eq!(frontier.pending[0].end, 4);
        let frontier_bytes = encode_pretty(&frontier).unwrap();
        assert_eq!(
            verify_frontier(&frontier_bytes, &plan, std::slice::from_ref(&first)).unwrap(),
            frontier
        );

        let second = build_shard(
            &plan,
            1,
            2,
            vec![attempt(&plan, 2, false), attempt(&plan, 3, false)],
            ShardStop::Complete,
        )
        .unwrap();
        let shards = [first, second];
        let result = merge_result(&plan, &shards).unwrap();
        let encoded = encode_pretty(&result).unwrap();
        assert_eq!(verify_result(&encoded, &plan, &shards).unwrap(), result);
    }

    #[test]
    fn rejects_blank_jsonl_rows_and_tampered_result_identity() {
        let plan = fixture_plan(1);
        let row = encode_attempts_jsonl(&[attempt(&plan, 0, true)], &plan).unwrap();
        let mut blank = row.clone();
        blank.extend_from_slice(b"\n");
        assert_eq!(
            decode_attempts_jsonl(&blank, &plan).unwrap_err(),
            ArtifactError::EmptyJsonlRow { line: 2 }
        );

        let shard = build_shard(
            &plan,
            0,
            1,
            vec![attempt(&plan, 0, true)],
            ShardStop::Complete,
        )
        .unwrap();
        let result = merge_result(&plan, std::slice::from_ref(&shard)).unwrap();
        let mut value = serde_json::to_value(result).unwrap();
        value["result_uid"] = json!("urn:tampered");
        let error = decode_result(&serde_json::to_vec(&value).unwrap(), &plan).unwrap_err();
        assert!(matches!(error, ArtifactError::Invalid { .. }));
    }
}

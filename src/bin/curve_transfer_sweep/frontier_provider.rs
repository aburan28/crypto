//! Deterministic frontier adapter for the existing integrated sweep providers.
//!
//! The adapter deliberately reuses `sweep_request_value` instead of creating a
//! second constructor implementation.  A frontier parameter is one complete,
//! strict legacy sweep request. Plans bind the exact runtime registry bytes,
//! this adapter's selected replay-source manifest, one target identity, and
//! the finite canonical parameter set. The selected manifest is source custody
//! for this adapter, not a proved complete transitive executable closure.
//! Resource timing remains outside deterministic artifacts; v1 enforces only
//! an attempt-count budget.

use crypto_lib::cryptanalysis::transfer_frontier::{
    canonical_identity_bytes, AttemptDisposition, AttemptRecord, ProviderIdentity, ResourceKind,
    ScientificDisposition, SearchPlan, SearchTargetIdentity, ShardResult, ShardStop, StopPolicy,
};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

pub const SEARCH_REQUEST_SCHEMA: &str = "curve-transfer-search-request/v1";
pub const PROVIDER_ID: &str = "integrated_curve_transfer_sweep_v1";
pub const PROVIDER_VERSION: &str = "1";

/// One exact target and an explicit finite list of complete legacy sweep
/// requests.  `parameters` are canonicalized and sorted by `SearchPlan::new`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SearchRequest {
    pub schema_version: String,
    pub provider_id: String,
    pub target: SearchTargetIdentity,
    pub parameters: Vec<Value>,
    pub stop_policy: StopPolicy,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ProviderError {
    InvalidRequest(String),
    UnsupportedBudget(&'static str),
    InvalidPlan(String),
    RuntimeSnapshotMismatch(&'static str),
    InvalidResume(String),
    InvalidShard(String),
    AttemptReplayMismatch { ordinal: u64 },
    ArithmeticOverflow,
}

impl fmt::Display for ProviderError {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidRequest(reason) => write!(out, "invalid search request: {reason}"),
            Self::UnsupportedBudget(name) => {
                write!(
                    out,
                    "provider v1 does not enforce stop-policy budget `{name}`"
                )
            }
            Self::InvalidPlan(reason) => write!(out, "invalid search plan: {reason}"),
            Self::RuntimeSnapshotMismatch(name) => {
                write!(out, "runtime snapshot differs from plan binding `{name}`")
            }
            Self::InvalidResume(reason) => write!(out, "invalid resume shard: {reason}"),
            Self::InvalidShard(reason) => write!(out, "invalid provider shard: {reason}"),
            Self::AttemptReplayMismatch { ordinal } => {
                write!(out, "provider replay differs at attempt ordinal {ordinal}")
            }
            Self::ArithmeticOverflow => write!(out, "frontier ordinal arithmetic overflow"),
        }
    }
}

impl std::error::Error for ProviderError {}

#[derive(Clone)]
struct ParameterContract {
    selector: super::TargetSelector,
    selector_value: Value,
    family: super::SweepFamily,
}

/// Build a content-addressed plan from actual runtime inputs.  The caller does
/// not supply snapshot hashes: this function computes them from bytes used by
/// the provider.
pub fn plan_from_request(
    request: SearchRequest,
    registry_bytes: &[u8],
) -> Result<SearchPlan, ProviderError> {
    if request.schema_version != SEARCH_REQUEST_SCHEMA {
        return Err(ProviderError::InvalidRequest(format!(
            "unsupported schema `{}`",
            request.schema_version
        )));
    }
    if request.provider_id != PROVIDER_ID {
        return Err(ProviderError::InvalidRequest(format!(
            "unsupported provider `{}`",
            request.provider_id
        )));
    }
    reject_unenforced_budgets(&request.stop_policy)?;
    let contract = validate_parameters(&request.parameters)?;
    let derived_target = derive_target_identity(&contract.selector, registry_bytes)?;
    if request.target != derived_target {
        return Err(ProviderError::InvalidRequest(
            "target identity differs from the exact common selector and registry".to_owned(),
        ));
    }

    let source_sha256 = provider_source_sha256();
    let snapshots = BTreeMap::from([
        ("provider_source".to_owned(), source_sha256.clone()),
        (
            "registry".to_owned(),
            super::checker::digest(registry_bytes),
        ),
    ]);
    SearchPlan::new(
        request.target,
        ProviderIdentity {
            provider_id: PROVIDER_ID.to_owned(),
            provider_version: PROVIDER_VERSION.to_owned(),
            semantic_source_sha256: source_sha256,
        },
        snapshots,
        request.parameters,
        request.stop_policy,
    )
    .map_err(|error| ProviderError::InvalidPlan(error.to_string()))
}

/// Recheck all content identities against the bytes and executable source
/// actually used for a run.
pub fn validate_runtime_plan(
    plan: &SearchPlan,
    registry_bytes: &[u8],
) -> Result<(), ProviderError> {
    plan.validate()
        .map_err(|error| ProviderError::InvalidPlan(error.to_string()))?;
    reject_unenforced_budgets(&plan.stop_policy)?;
    if plan.provider.provider_id != PROVIDER_ID
        || plan.provider.provider_version != PROVIDER_VERSION
        || plan.provider.semantic_source_sha256 != provider_source_sha256()
    {
        return Err(ProviderError::RuntimeSnapshotMismatch("provider_source"));
    }
    if plan.snapshot_sha256.get("provider_source") != Some(&plan.provider.semantic_source_sha256) {
        return Err(ProviderError::RuntimeSnapshotMismatch("provider_source"));
    }
    let registry_sha256 = super::checker::digest(registry_bytes);
    if plan.snapshot_sha256.get("registry") != Some(&registry_sha256) {
        return Err(ProviderError::RuntimeSnapshotMismatch("registry"));
    }
    if plan.snapshot_sha256.len() != 2 {
        return Err(ProviderError::InvalidPlan(
            "provider v1 requires exactly registry and provider_source snapshots".to_owned(),
        ));
    }
    let contract = validate_parameters(&plan.parameters)?;
    let derived_target = derive_target_identity(&contract.selector, registry_bytes)?;
    if plan.target != derived_target {
        return Err(ProviderError::InvalidPlan(
            "target identity differs from the exact common selector and registry".to_owned(),
        ));
    }
    Ok(())
}

/// Evaluate one deterministic contiguous shard.  If `resume` is present, its
/// attempts must be the validated prefix of the same assignment.  A configured
/// `max_attempts` applies to newly evaluated ordinals in this invocation; it
/// never rewrites or drops the retained prefix.
pub fn run_shard(
    plan: &SearchPlan,
    registry_bytes: &[u8],
    shard_index: u32,
    shard_count: u32,
    resume: Option<&ShardResult>,
) -> Result<ShardResult, ProviderError> {
    validate_runtime_plan(plan, registry_bytes)?;
    let assigned = plan
        .shard_interval(shard_index, shard_count)
        .map_err(|error| ProviderError::InvalidPlan(error.to_string()))?;
    let mut attempts = if let Some(saved) = resume {
        saved
            .validate(plan)
            .map_err(|error| ProviderError::InvalidResume(error.to_string()))?;
        if saved.assigned != assigned {
            return Err(ProviderError::InvalidResume(
                "saved assignment differs from requested shard".to_owned(),
            ));
        }
        validate_provider_stop(plan, saved)
            .map_err(|error| ProviderError::InvalidResume(error.to_string()))?;
        match saved.stop {
            ShardStop::BudgetExhausted { .. } => {}
            ShardStop::Complete => {
                return Err(ProviderError::InvalidResume(
                    "a complete shard has no pending ordinal to resume".to_owned(),
                ));
            }
        }
        // Structural and assignment checks above are cheap, but cannot
        // authenticate an attempt prefix: a caller can recompute generic
        // content IDs for forged rows. Re-run the bound provider only after
        // those checks pass, before retaining or extending history.
        verify_shard_attempts(plan, registry_bytes, saved)?;
        saved.attempts.clone()
    } else {
        Vec::new()
    };

    let prefix_len =
        u64::try_from(attempts.len()).map_err(|_| ProviderError::ArithmeticOverflow)?;
    let mut ordinal = assigned
        .start
        .checked_add(prefix_len)
        .ok_or(ProviderError::ArithmeticOverflow)?;
    let limit = plan.stop_policy.max_attempts.unwrap_or(u64::MAX);
    let mut evaluated = 0u64;
    while ordinal < assigned.end && evaluated < limit {
        let parameter = plan
            .parameter(ordinal)
            .map_err(|error| ProviderError::InvalidPlan(error.to_string()))?;
        attempts.push(evaluate_parameter(
            plan,
            ordinal,
            parameter,
            registry_bytes,
        )?);
        ordinal = ordinal
            .checked_add(1)
            .ok_or(ProviderError::ArithmeticOverflow)?;
        evaluated = evaluated
            .checked_add(1)
            .ok_or(ProviderError::ArithmeticOverflow)?;
    }
    let stop = if ordinal == assigned.end {
        ShardStop::Complete
    } else {
        ShardStop::BudgetExhausted {
            resource: ResourceKind::AttemptCount,
            limit,
            observed: evaluated,
        }
    };
    ShardResult::for_interval(plan, assigned, attempts, stop)
        .map_err(|error| ProviderError::InvalidPlan(error.to_string()))
}

/// Re-run every recorded ordinal against the runtime provider and registry.
/// This upgrades a structurally valid generic shard into provider-replayed
/// evidence for the integrated CLI. Stop metadata remains operational and is
/// checked by `ShardResult::validate`; it is not regenerated here.
pub fn verify_shard_attempts(
    plan: &SearchPlan,
    registry_bytes: &[u8],
    shard: &ShardResult,
) -> Result<(), ProviderError> {
    validate_runtime_plan(plan, registry_bytes)?;
    shard
        .validate(plan)
        .map_err(|error| ProviderError::InvalidPlan(error.to_string()))?;
    validate_provider_stop(plan, shard)?;
    for attempt in &shard.attempts {
        let parameter = plan
            .parameter(attempt.ordinal)
            .map_err(|error| ProviderError::InvalidPlan(error.to_string()))?;
        let replay = evaluate_parameter(plan, attempt.ordinal, parameter, registry_bytes)?;
        if replay != *attempt {
            return Err(ProviderError::AttemptReplayMismatch {
                ordinal: attempt.ordinal,
            });
        }
    }
    Ok(())
}

fn validate_provider_stop(plan: &SearchPlan, shard: &ShardResult) -> Result<(), ProviderError> {
    match shard.stop {
        ShardStop::Complete => Ok(()),
        ShardStop::BudgetExhausted {
            resource: ResourceKind::AttemptCount,
            limit,
            observed,
        } if plan.stop_policy.max_attempts == Some(limit) && observed == limit => Ok(()),
        ShardStop::BudgetExhausted { .. } => Err(ProviderError::InvalidShard(
            "partial provider-v1 shards must bind the configured attempt-count limit and observe that exact limit"
                .to_owned(),
        )),
    }
}

/// Source digest for this provider's selected replay-source manifest. Files
/// are sorted and length-framed so concatenation ambiguity cannot change
/// identity. This is not asserted to be a complete transitive source closure.
pub fn provider_source_sha256() -> String {
    let mut sources = vec![
        ("Cargo.lock", include_str!("../../../Cargo.lock")),
        ("Cargo.toml", include_str!("../../../Cargo.toml")),
        (
            "src/bin/curve_cover_check/checker.rs",
            include_str!("../curve_cover_check/checker.rs"),
        ),
        (
            "src/bin/curve_cover_check/models.rs",
            include_str!("../curve_cover_check/models.rs"),
        ),
        (
            "src/bin/curve_cover_check/transfer.rs",
            include_str!("../curve_cover_check/transfer.rs"),
        ),
        (
            "src/bin/curve_transfer_sweep.rs",
            include_str!("../curve_transfer_sweep.rs"),
        ),
        (
            "src/bin/curve_transfer_sweep/frontier_provider.rs",
            include_str!("frontier_provider.rs"),
        ),
        (
            "src/bin/curve_transfer_sweep/typed_frontier_cli.rs",
            include_str!("typed_frontier_cli.rs"),
        ),
        (
            "src/binary_ecc/cover_transfer.rs",
            include_str!("../../binary_ecc/cover_transfer.rs"),
        ),
        (
            "src/cryptanalysis/mod.rs",
            include_str!("../../cryptanalysis/mod.rs"),
        ),
        (
            "src/cryptanalysis/plane_quartic_pic.rs",
            include_str!("../../cryptanalysis/plane_quartic_pic.rs"),
        ),
        (
            "src/cryptanalysis/plane_quartic_transfer.rs",
            include_str!("../../cryptanalysis/plane_quartic_transfer.rs"),
        ),
        (
            "src/cryptanalysis/transfer_frontier.rs",
            include_str!("../../cryptanalysis/transfer_frontier.rs"),
        ),
        (
            "src/prime_hyperelliptic/cover_transfer.rs",
            include_str!("../../prime_hyperelliptic/cover_transfer.rs"),
        ),
        (
            "src/prime_hyperelliptic/rational_cover.rs",
            include_str!("../../prime_hyperelliptic/rational_cover.rs"),
        ),
    ];
    sources.sort_unstable_by_key(|(path, _)| *path);
    let mut framed = Vec::new();
    for (path, source) in sources {
        framed.extend_from_slice(&(path.len() as u64).to_be_bytes());
        framed.extend_from_slice(path.as_bytes());
        framed.extend_from_slice(&(source.len() as u64).to_be_bytes());
        framed.extend_from_slice(source.as_bytes());
    }
    super::checker::digest(&framed)
}

fn reject_unenforced_budgets(stop: &StopPolicy) -> Result<(), ProviderError> {
    if !stop.exhaustive {
        return Err(ProviderError::InvalidRequest(
            "provider v1 requires exhaustive=true; sampling is not implemented".to_owned(),
        ));
    }
    if stop.max_attempts == Some(0) {
        return Err(ProviderError::InvalidRequest(
            "max_attempts must be null or a positive integer".to_owned(),
        ));
    }
    for (name, value) in [
        ("max_wall_ms", stop.max_wall_ms),
        ("max_cpu_ms", stop.max_cpu_ms),
        ("max_memory_bytes", stop.max_memory_bytes),
        ("max_output_bytes", stop.max_output_bytes),
    ] {
        if value.is_some() {
            return Err(ProviderError::UnsupportedBudget(name));
        }
    }
    Ok(())
}

fn validate_parameters(parameters: &[Value]) -> Result<ParameterContract, ProviderError> {
    let Some(first) = parameters.first() else {
        return Err(ProviderError::InvalidRequest(
            "parameter set must not be empty".to_owned(),
        ));
    };
    let contract = parameter_contract(first)?;
    for parameter in &parameters[1..] {
        let next = parameter_contract(parameter)?;
        if next.selector_value != contract.selector_value {
            return Err(ProviderError::InvalidRequest(
                "all parameter requests must use one identical selector".to_owned(),
            ));
        }
    }
    Ok(contract)
}

fn parameter_contract(parameter: &Value) -> Result<ParameterContract, ProviderError> {
    let schema = parameter
        .get("schema")
        .and_then(Value::as_str)
        .ok_or_else(|| {
            ProviderError::InvalidRequest("parameter is missing string `schema`".to_owned())
        })?;
    let (selector, families) = match schema {
        super::REQUEST_SCHEMA => {
            let request: super::SweepRequest = serde_json::from_value(parameter.clone())
                .map_err(|error| ProviderError::InvalidRequest(error.to_string()))?;
            super::validate_request(&request).map_err(ProviderError::InvalidRequest)?;
            (request.selector, request.families)
        }
        super::REQUEST_SCHEMA_V2 => {
            let request: super::SweepRequestV2 = serde_json::from_value(parameter.clone())
                .map_err(|error| ProviderError::InvalidRequest(error.to_string()))?;
            super::validate_request_v2(&request).map_err(ProviderError::InvalidRequest)?;
            (request.selector, request.families)
        }
        super::REQUEST_SCHEMA_V3 => {
            let request: super::SweepRequestV3 = serde_json::from_value(parameter.clone())
                .map_err(|error| ProviderError::InvalidRequest(error.to_string()))?;
            super::validate_request_v3(&request).map_err(ProviderError::InvalidRequest)?;
            (request.selector, request.families)
        }
        other => {
            return Err(ProviderError::InvalidRequest(format!(
                "unsupported parameter schema `{other}`"
            )));
        }
    };
    if families.len() != 1 {
        return Err(ProviderError::InvalidRequest(
            "provider v1 requires exactly one family in each parameter request".to_owned(),
        ));
    }
    let family = families[0];
    let selector_value = serde_json::to_value(&selector)
        .map_err(|error| ProviderError::InvalidRequest(error.to_string()))?;
    Ok(ParameterContract {
        selector,
        selector_value,
        family,
    })
}

fn derive_target_identity(
    selector: &super::TargetSelector,
    registry_bytes: &[u8],
) -> Result<SearchTargetIdentity, ProviderError> {
    let registry = super::parse_registry(registry_bytes).map_err(ProviderError::InvalidRequest)?;
    let resolved =
        super::resolve_target(&registry, selector).map_err(ProviderError::InvalidRequest)?;
    let selector_value = serde_json::to_value(selector)
        .map_err(|error| ProviderError::InvalidRequest(error.to_string()))?;
    let selector_bytes = canonical_identity_bytes(&selector_value)
        .map_err(|error| ProviderError::InvalidRequest(error.to_string()))?;
    let field_material = json!({
        "field": resolved.model.get("field").cloned().unwrap_or(Value::Null),
        "p": resolved.model.get("p").cloned().unwrap_or(Value::Null),
        "k": resolved.model.get("k").cloned().unwrap_or(Value::Null),
        "modulus": resolved.model.get("modulus").cloned().unwrap_or(Value::Null),
    });
    let field_bytes = canonical_identity_bytes(&field_material)
        .map_err(|error| ProviderError::InvalidRequest(error.to_string()))?;
    Ok(SearchTargetIdentity {
        object_uid: format!(
            "urn:curve-transfer-target-model:1:sha256:{}",
            resolved.model_sha256
        ),
        representation_uid: format!(
            "urn:curve-transfer-selector:1:sha256:{}",
            super::checker::digest(&selector_bytes)
        ),
        declared_field_uid: format!(
            "urn:curve-transfer-declared-field:1:sha256:{}",
            super::checker::digest(&field_bytes)
        ),
    })
}

fn evaluate_parameter(
    plan: &SearchPlan,
    ordinal: u64,
    parameter: &Value,
    registry_bytes: &[u8],
) -> Result<AttemptRecord, ProviderError> {
    let contract = parameter_contract(parameter)?;
    let result = match super::sweep_request_value(parameter.clone(), registry_bytes) {
        Ok(result) => result,
        // Planning already parsed and validated this exact request.  The
        // legacy provider reports scientific incompatibility and rejected
        // candidates in its successful result summary.  Any remaining error
        // is therefore an execution/provider fault, not negative evidence.
        Err(reason) => {
            let reason_code = format!(
                "provider_runtime_error_{}",
                super::checker::digest(reason.as_bytes())
            );
            return implementation_error(plan, ordinal, &reason_code);
        }
    };
    result_attempt(plan, ordinal, contract.family, result)
}

fn result_attempt(
    plan: &SearchPlan,
    ordinal: u64,
    family: super::SweepFamily,
    result: Value,
) -> Result<AttemptRecord, ProviderError> {
    if result.get("record_state").and_then(Value::as_str) != Some("bounded_search_result") {
        return implementation_error(plan, ordinal, "provider_output_contract_error");
    }
    let Some(summary) = result.get("summary").and_then(Value::as_object) else {
        return implementation_error(plan, ordinal, "provider_output_contract_error");
    };
    let mut counts = BTreeMap::new();
    for (output_name, count_name) in [
        ("parameter_points_attempted", "parameter_points_attempted"),
        ("verified_candidates", "verified_candidates"),
        ("rejected_invalid_candidates", "rejected_invalid_candidates"),
        ("incompatible_families", "incompatible_families"),
    ] {
        let Some(value) = summary.get(output_name).and_then(Value::as_u64) else {
            return implementation_error(plan, ordinal, "provider_output_contract_error");
        };
        counts.insert(count_name.to_owned(), value);
    }
    let Some(candidates) = result.get("candidates").and_then(Value::as_array) else {
        return implementation_error(plan, ordinal, "provider_output_contract_error");
    };
    let mut candidate_uids = Vec::with_capacity(candidates.len());
    let mut seen_candidate_uids = BTreeSet::new();
    for candidate in candidates {
        if candidate.get("family").and_then(Value::as_str) != Some(family_name(family)) {
            return implementation_error(plan, ordinal, "provider_family_mismatch");
        }
        // The legacy display `candidate_id` is truncated for some families.
        // Bind the typed frontier to the full content-addressed map identity.
        let Some(uid) = candidate.pointer("/map/map_uid").and_then(Value::as_str) else {
            return implementation_error(plan, ordinal, "provider_output_contract_error");
        };
        if !seen_candidate_uids.insert(uid) {
            return implementation_error(plan, ordinal, "provider_duplicate_candidate_uid");
        }
        candidate_uids.push(uid.to_owned());
    }
    let verified = counts.get("verified_candidates").copied().unwrap_or(0);
    if verified != candidate_uids.len() as u64 {
        return implementation_error(plan, ordinal, "provider_summary_mismatch");
    }
    let (scientific_disposition, reason_code) = if !candidate_uids.is_empty() {
        if family == super::SweepFamily::PrimeRationalQuadraticPullbackGenus3V1 {
            (
                ScientificDisposition::GeometryOnly,
                "verified_geometry_only",
            )
        } else {
            (
                ScientificDisposition::VerifiedConstruction,
                "verified_explicit_construction",
            )
        }
    } else if counts
        .get("rejected_invalid_candidates")
        .copied()
        .unwrap_or(0)
        > 0
    {
        (
            ScientificDisposition::InvalidParameter,
            "rejected_invalid_candidates",
        )
    } else if counts.get("incompatible_families").copied().unwrap_or(0) > 0 {
        (
            ScientificDisposition::UnsupportedInput,
            "incompatible_target",
        )
    } else {
        (
            ScientificDisposition::NoVerifiedCandidate,
            "bounded_parameter_miss",
        )
    };
    AttemptRecord::new(
        plan,
        ordinal,
        AttemptDisposition::Scientific {
            scientific_disposition,
            reason_code: reason_code.to_owned(),
        },
        candidate_uids,
        counts,
    )
    .map_err(|error| ProviderError::InvalidPlan(error.to_string()))
}

fn implementation_error(
    plan: &SearchPlan,
    ordinal: u64,
    reason_code: &str,
) -> Result<AttemptRecord, ProviderError> {
    AttemptRecord::new(
        plan,
        ordinal,
        AttemptDisposition::ImplementationError {
            reason_code: reason_code.to_owned(),
        },
        Vec::new(),
        BTreeMap::new(),
    )
    .map_err(|error| ProviderError::InvalidPlan(error.to_string()))
}

fn family_name(family: super::SweepFamily) -> &'static str {
    match family {
        super::SweepFamily::BinaryCubicPullbackV1 => "binary_cubic_pullback_v1",
        super::SweepFamily::PrimeQuadraticPullbackV1 => "prime_quadratic_pullback_v1",
        super::SweepFamily::PrimeRationalQuadraticPullbackGenus3V1 => {
            "prime_rational_quadratic_pullback_genus3_v1"
        }
        super::SweepFamily::PrimePlaneQuarticPicardV1 => "prime_plane_quartic_picard_v1",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crypto_lib::cryptanalysis::transfer_frontier::{
        EnumerationState, ScientificState, SearchFrontier, SweepResult,
    };
    use std::{fs, path::Path, path::PathBuf};

    fn write_fixture<T: Serialize>(path: &Path, value: &T) {
        let encoded =
            super::super::typed_frontier_cli::encode_pretty(value).expect("encode fixture");
        fs::write(path, encoded).expect("write fixture");
    }

    fn registry() -> Vec<u8> {
        br#"{"schema_version":1,"curves":[]}"#.to_vec()
    }

    fn binary_model() -> Value {
        let modulus = num_bigint::BigUint::from(0xbu32);
        let hash = super::super::checker::digest(format!("f2m-modulus:0x{modulus:x}").as_bytes());
        json!({
            "v":"1", "form":"y^2+xy=x^3+a*x^2+b", "modulus":"0xb",
            "field":format!("f2m-3-{}", &hash[..8]), "a":"1", "b":"1"
        })
    }

    fn parameter(max_attempts: u32) -> Value {
        json!({
            "schema": super::super::REQUEST_SCHEMA,
            "selector": {"kind":"model", "value": binary_model()},
            "families": ["binary_cubic_pullback_v1"],
            "bounds": {
                "prime_shift_start": 0,
                "prime_shift_end": 0,
                "max_attempts": max_attempts,
                "max_field_bits": 3,
                "max_genus": 3,
                "max_degree": 3
            }
        })
    }

    fn request(parameters: Vec<Value>, stop_policy: StopPolicy) -> SearchRequest {
        let registry = registry();
        let contract = validate_parameters(&parameters).unwrap();
        SearchRequest {
            schema_version: SEARCH_REQUEST_SCHEMA.to_owned(),
            provider_id: PROVIDER_ID.to_owned(),
            target: derive_target_identity(&contract.selector, &registry).unwrap(),
            parameters,
            stop_policy,
        }
    }

    fn provider_result(
        candidates: Vec<Value>,
        attempted: u64,
        rejected: u64,
        incompatible: u64,
    ) -> Value {
        json!({
            "record_state": "bounded_search_result",
            "summary": {
                "parameter_points_attempted": attempted,
                "verified_candidates": candidates.len() as u64,
                "rejected_invalid_candidates": rejected,
                "incompatible_families": incompatible
            },
            "candidates": candidates
        })
    }

    #[test]
    fn monolithic_equals_two_shards() {
        let registry = registry();
        let plan = plan_from_request(
            request(vec![parameter(1), parameter(2)], StopPolicy::default()),
            &registry,
        )
        .unwrap();
        let monolithic = run_shard(&plan, &registry, 0, 1, None).unwrap();
        let first = run_shard(&plan, &registry, 0, 2, None).unwrap();
        let second = run_shard(&plan, &registry, 1, 2, None).unwrap();
        assert_eq!(
            SweepResult::merge(&plan, &[monolithic]).unwrap(),
            SweepResult::merge(&plan, &[first, second]).unwrap()
        );
    }

    #[test]
    fn budget_resume_retains_exact_prefix() {
        let registry = registry();
        let stop = StopPolicy {
            max_attempts: Some(1),
            ..StopPolicy::default()
        };
        let plan =
            plan_from_request(request(vec![parameter(1), parameter(2)], stop), &registry).unwrap();
        let first = run_shard(&plan, &registry, 0, 1, None).unwrap();
        assert_eq!(first.attempts.len(), 1);
        assert!(matches!(first.stop, ShardStop::BudgetExhausted { .. }));
        let frontier = crypto_lib::cryptanalysis::transfer_frontier::SearchFrontier::from_shards(
            &plan,
            std::slice::from_ref(&first),
        )
        .unwrap();
        assert_eq!(
            frontier.enumeration_state,
            EnumerationState::PartialBudgetExhausted
        );
        // Enumeration is incomplete, but the evaluated prefix already
        // contains a verified construction.  Preserve that positive evidence
        // while keeping the pending interval explicit.
        assert_eq!(
            frontier.scientific_state,
            ScientificState::VerifiedCandidatesFound
        );
        let resumed = run_shard(&plan, &registry, 0, 1, Some(&first)).unwrap();
        assert_eq!(resumed.attempts.len(), 2);
        assert!(matches!(resumed.stop, ShardStop::Complete));
        assert_eq!(resumed.attempts[0], first.attempts[0]);
    }

    #[test]
    fn runtime_failures_after_plan_validation_are_implementation_errors() {
        let registry = registry();
        let mut runtime_failure = parameter(1);
        runtime_failure["bounds"]["max_field_bits"] = json!(1);
        let plan = plan_from_request(
            request(vec![runtime_failure], StopPolicy::default()),
            &registry,
        )
        .expect("parameter is syntactically valid at planning time");
        let shard = run_shard(&plan, &registry, 0, 1, None).expect("record provider fault");
        assert!(matches!(
            &shard.attempts[0].disposition,
            AttemptDisposition::ImplementationError { reason_code }
                if reason_code.starts_with("provider_runtime_error_")
                    && reason_code.len() == "provider_runtime_error_".len() + 64
        ));
    }

    #[test]
    fn empty_provider_results_preserve_scientific_failure_kind() {
        let registry = registry();
        let plan = plan_from_request(
            request(vec![parameter(1)], StopPolicy::default()),
            &registry,
        )
        .unwrap();
        for (result, expected, reason) in [
            (
                provider_result(Vec::new(), 1, 1, 0),
                ScientificDisposition::InvalidParameter,
                "rejected_invalid_candidates",
            ),
            (
                provider_result(Vec::new(), 3, 0, 1),
                ScientificDisposition::UnsupportedInput,
                "incompatible_target",
            ),
            (
                provider_result(Vec::new(), 1, 0, 0),
                ScientificDisposition::NoVerifiedCandidate,
                "bounded_parameter_miss",
            ),
        ] {
            let attempt = result_attempt(
                &plan,
                0,
                super::super::SweepFamily::BinaryCubicPullbackV1,
                result,
            )
            .unwrap();
            assert!(matches!(
                attempt.disposition,
                AttemptDisposition::Scientific {
                    scientific_disposition,
                    reason_code
                } if scientific_disposition == expected && reason_code == reason
            ));
        }
    }

    #[test]
    fn duplicate_candidate_ids_are_provider_errors_not_silently_deduplicated() {
        let registry = registry();
        let plan = plan_from_request(
            request(vec![parameter(1)], StopPolicy::default()),
            &registry,
        )
        .unwrap();
        let candidate = json!({
            "family": "binary_cubic_pullback_v1",
            "candidate_id": "CV1-duplicate",
            "map": {
                "map_uid": "urn:curve-cover-map:1:sha256:aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa"
            }
        });
        let attempt = result_attempt(
            &plan,
            0,
            super::super::SweepFamily::BinaryCubicPullbackV1,
            provider_result(vec![candidate.clone(), candidate], 2, 0, 0),
        )
        .unwrap();
        assert!(matches!(
            attempt.disposition,
            AttemptDisposition::ImplementationError { reason_code }
                if reason_code == "provider_duplicate_candidate_uid"
        ));
        assert!(attempt.candidate_uids.is_empty());
    }

    #[test]
    fn provider_replay_rejects_unenforced_stop_metadata() {
        let registry = registry();
        let stop = StopPolicy {
            max_attempts: Some(1),
            ..StopPolicy::default()
        };
        let plan =
            plan_from_request(request(vec![parameter(1), parameter(2)], stop), &registry).unwrap();
        let mut shard = run_shard(&plan, &registry, 0, 1, None).unwrap();
        shard.stop = ShardStop::BudgetExhausted {
            resource: ResourceKind::MemoryBytes,
            limit: 1,
            observed: 1,
        };
        assert!(matches!(
            verify_shard_attempts(&plan, &registry, &shard),
            Err(ProviderError::InvalidShard(_))
        ));

        shard.stop = ShardStop::BudgetExhausted {
            resource: ResourceKind::AttemptCount,
            limit: 1,
            observed: 0,
        };
        assert!(matches!(
            verify_shard_attempts(&plan, &registry, &shard),
            Err(ProviderError::InvalidShard(_))
        ));
    }

    #[test]
    fn resume_replays_prefix_before_extending_it() {
        let registry = registry();
        let stop = StopPolicy {
            max_attempts: Some(1),
            ..StopPolicy::default()
        };
        let plan =
            plan_from_request(request(vec![parameter(1), parameter(2)], stop), &registry).unwrap();
        let honest = run_shard(&plan, &registry, 0, 1, None).unwrap();
        let ordinal = honest.assigned.start;
        let forged_attempt = AttemptRecord::new(
            &plan,
            ordinal,
            AttemptDisposition::Scientific {
                scientific_disposition: ScientificDisposition::VerifiedConstruction,
                reason_code: "forged_but_content_addressed".to_owned(),
            },
            vec!["urn:curve-transfer-candidate:forged".to_owned()],
            BTreeMap::new(),
        )
        .unwrap();
        let forged =
            ShardResult::for_interval(&plan, honest.assigned, vec![forged_attempt], honest.stop)
                .unwrap();
        assert_eq!(
            run_shard(&plan, &registry, 0, 1, Some(&forged)).unwrap_err(),
            ProviderError::AttemptReplayMismatch { ordinal }
        );
    }

    #[test]
    fn provider_replay_rejects_a_self_consistent_forged_attempt() {
        let registry = registry();
        let plan = plan_from_request(
            request(vec![parameter(1), parameter(2)], StopPolicy::default()),
            &registry,
        )
        .unwrap();
        let honest = run_shard(&plan, &registry, 0, 2, None).unwrap();
        verify_shard_attempts(&plan, &registry, &honest).unwrap();

        let ordinal = honest.assigned.start;
        let forged_attempt = AttemptRecord::new(
            &plan,
            ordinal,
            AttemptDisposition::Scientific {
                scientific_disposition: ScientificDisposition::VerifiedConstruction,
                reason_code: "forged_but_content_addressed".to_owned(),
            },
            vec!["urn:curve-transfer-candidate:forged".to_owned()],
            BTreeMap::new(),
        )
        .unwrap();
        let forged = ShardResult::for_interval(
            &plan,
            honest.assigned,
            vec![forged_attempt],
            ShardStop::Complete,
        )
        .unwrap();
        assert_eq!(
            verify_shard_attempts(&plan, &registry, &forged).unwrap_err(),
            ProviderError::AttemptReplayMismatch { ordinal }
        );
    }

    #[test]
    fn rejects_mixed_target_and_runtime_snapshot_changes() {
        let registry = registry();
        let mut other = parameter(2);
        other["selector"]["value"]["b"] = json!("0");
        let error = plan_from_request(
            request(vec![parameter(1)], StopPolicy::default()),
            &registry,
        )
        .unwrap();
        let contract = validate_parameters(&[parameter(1)]).unwrap();
        let mixed = SearchRequest {
            schema_version: SEARCH_REQUEST_SCHEMA.to_owned(),
            provider_id: PROVIDER_ID.to_owned(),
            target: derive_target_identity(&contract.selector, &registry).unwrap(),
            parameters: vec![parameter(1), other],
            stop_policy: StopPolicy::default(),
        };
        assert!(matches!(
            plan_from_request(mixed, &registry),
            Err(ProviderError::InvalidRequest(_))
        ));
        assert_eq!(
            validate_runtime_plan(
                &error,
                br#"{"schema_version":1,"curves":[],"changed":true}"#
            )
            .unwrap_err(),
            ProviderError::RuntimeSnapshotMismatch("registry")
        );
    }

    #[test]
    fn rejects_forged_provider_source_and_unenforced_budget() {
        let registry = registry();
        let base = request(vec![parameter(1)], StopPolicy::default());
        let plan = plan_from_request(base, &registry).unwrap();
        let forged = SearchPlan::new(
            plan.target.clone(),
            ProviderIdentity {
                semantic_source_sha256: "0".repeat(64),
                ..plan.provider.clone()
            },
            BTreeMap::from([
                ("provider_source".to_owned(), "0".repeat(64)),
                (
                    "registry".to_owned(),
                    super::super::checker::digest(&registry),
                ),
            ]),
            plan.parameters.clone(),
            plan.stop_policy.clone(),
        )
        .unwrap();
        assert_eq!(
            validate_runtime_plan(&forged, &registry).unwrap_err(),
            ProviderError::RuntimeSnapshotMismatch("provider_source")
        );

        let unsupported = SearchRequest {
            stop_policy: StopPolicy {
                max_wall_ms: Some(1),
                ..StopPolicy::default()
            },
            ..request(vec![parameter(1)], StopPolicy::default())
        };
        assert_eq!(
            plan_from_request(unsupported, &registry).unwrap_err(),
            ProviderError::UnsupportedBudget("max_wall_ms")
        );

        let non_exhaustive = SearchRequest {
            stop_policy: StopPolicy {
                exhaustive: false,
                ..StopPolicy::default()
            },
            ..request(vec![parameter(1)], StopPolicy::default())
        };
        assert!(matches!(
            plan_from_request(non_exhaustive, &registry),
            Err(ProviderError::InvalidRequest(_))
        ));

        let zero_attempts = SearchRequest {
            stop_policy: StopPolicy {
                max_attempts: Some(0),
                ..StopPolicy::default()
            },
            ..request(vec![parameter(1)], StopPolicy::default())
        };
        assert!(matches!(
            plan_from_request(zero_attempts, &registry),
            Err(ProviderError::InvalidRequest(_))
        ));
    }

    #[test]
    fn committed_live_registry_frontier_fixtures_replay() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let fixture_root = root.join("research/curve_transfer_infrastructure_20261118");
        let registry = fs::read(root.join("docs/curves/registry.json")).expect("registry");
        let mut first_parameter: Value = serde_json::from_slice(
            &fs::read(fixture_root.join("binary-sweep-v3-request.json")).expect("binary request"),
        )
        .expect("request JSON");
        first_parameter["schema"] = json!(super::super::REQUEST_SCHEMA);
        first_parameter
            .as_object_mut()
            .expect("request object")
            .remove("evidence");
        first_parameter["bounds"]["max_attempts"] = json!(1);
        let mut second_parameter = first_parameter.clone();
        second_parameter["bounds"]["max_attempts"] = json!(2);
        let parameters = vec![first_parameter, second_parameter];
        let contract = validate_parameters(&parameters).expect("parameter contract");
        let request = SearchRequest {
            schema_version: SEARCH_REQUEST_SCHEMA.to_owned(),
            provider_id: PROVIDER_ID.to_owned(),
            target: derive_target_identity(&contract.selector, &registry).expect("target"),
            parameters,
            stop_policy: StopPolicy::default(),
        };
        let plan = plan_from_request(request.clone(), &registry).expect("plan");
        let monolithic = run_shard(&plan, &registry, 0, 1, None).expect("monolithic shard");
        let shard_zero = run_shard(&plan, &registry, 0, 2, None).expect("shard zero");
        let shard_one = run_shard(&plan, &registry, 1, 2, None).expect("shard one");
        let monolithic_result = SweepResult::merge(&plan, std::slice::from_ref(&monolithic))
            .expect("monolithic result");
        let merged_result = SweepResult::merge(&plan, &[shard_zero.clone(), shard_one.clone()])
            .expect("merged result");
        assert_eq!(monolithic_result, merged_result);
        let partial_frontier =
            SearchFrontier::from_shards(&plan, std::slice::from_ref(&shard_zero))
                .expect("partial frontier");
        let complete_frontier =
            SearchFrontier::from_shards(&plan, &[shard_zero.clone(), shard_one.clone()])
                .expect("complete frontier");
        let attempts_zero =
            super::super::typed_frontier_cli::encode_attempts_jsonl(&shard_zero.attempts, &plan)
                .expect("attempt log zero");
        let attempts_one =
            super::super::typed_frontier_cli::encode_attempts_jsonl(&shard_one.attempts, &plan)
                .expect("attempt log one");

        let request_path = fixture_root.join("search-plan-request.json");
        let plan_path = fixture_root.join("search-plan.json");
        let shard_zero_path = fixture_root.join("search-shard-0-of-2.json");
        let shard_one_path = fixture_root.join("search-shard-1-of-2.json");
        let attempts_zero_path = fixture_root.join("search-shard-0-of-2.attempts.jsonl");
        let attempts_one_path = fixture_root.join("search-shard-1-of-2.attempts.jsonl");
        let monolithic_path = fixture_root.join("search-monolithic-result.json");
        let merged_path = fixture_root.join("search-merged-result.json");
        let partial_path = fixture_root.join("search-partial-frontier.json");
        let complete_path = fixture_root.join("search-complete-frontier.json");
        if std::env::var_os("CURVE_TRANSFER_REFRESH_TYPED_FIXTURES").is_some() {
            write_fixture(&request_path, &request);
            write_fixture(&plan_path, &plan);
            write_fixture(&shard_zero_path, &shard_zero);
            write_fixture(&shard_one_path, &shard_one);
            fs::write(&attempts_zero_path, &attempts_zero).expect("write attempts zero");
            fs::write(&attempts_one_path, &attempts_one).expect("write attempts one");
            write_fixture(&monolithic_path, &monolithic_result);
            write_fixture(&merged_path, &merged_result);
            write_fixture(&partial_path, &partial_frontier);
            write_fixture(&complete_path, &complete_frontier);
        }

        let saved_request: SearchRequest =
            serde_json::from_slice(&fs::read(&request_path).expect("read request"))
                .expect("decode request");
        assert_eq!(saved_request, request);
        let saved_plan = super::super::typed_frontier_cli::decode_plan(
            &fs::read(&plan_path).expect("read plan"),
        )
        .expect("decode plan");
        assert_eq!(saved_plan, plan);
        let saved_zero = super::super::typed_frontier_cli::decode_shard(
            &fs::read(&shard_zero_path).expect("read shard zero"),
            &plan,
        )
        .expect("decode shard zero");
        let saved_one = super::super::typed_frontier_cli::decode_shard(
            &fs::read(&shard_one_path).expect("read shard one"),
            &plan,
        )
        .expect("decode shard one");
        assert_eq!(saved_zero, shard_zero);
        assert_eq!(saved_one, shard_one);
        assert_eq!(
            super::super::typed_frontier_cli::decode_attempts_jsonl(
                &fs::read(&attempts_zero_path).expect("read attempts zero"),
                &plan,
            )
            .expect("decode attempts zero"),
            shard_zero.attempts
        );
        assert_eq!(
            super::super::typed_frontier_cli::decode_attempts_jsonl(
                &fs::read(&attempts_one_path).expect("read attempts one"),
                &plan,
            )
            .expect("decode attempts one"),
            shard_one.attempts
        );
        assert_eq!(
            super::super::typed_frontier_cli::verify_frontier(
                &fs::read(&partial_path).expect("read partial frontier"),
                &plan,
                std::slice::from_ref(&shard_zero),
            )
            .expect("verify partial frontier"),
            partial_frontier
        );
        assert_eq!(
            super::super::typed_frontier_cli::verify_frontier(
                &fs::read(&complete_path).expect("read complete frontier"),
                &plan,
                &[shard_zero.clone(), shard_one.clone()],
            )
            .expect("verify complete frontier"),
            complete_frontier
        );
        assert_eq!(
            super::super::typed_frontier_cli::decode_result(
                &fs::read(&monolithic_path).expect("read monolithic result"),
                &plan,
            )
            .expect("decode monolithic result"),
            monolithic_result
        );
        assert_eq!(
            super::super::typed_frontier_cli::verify_result(
                &fs::read(&merged_path).expect("read merged result"),
                &plan,
                &[shard_zero, shard_one],
            )
            .expect("verify merged result"),
            merged_result
        );
    }
}

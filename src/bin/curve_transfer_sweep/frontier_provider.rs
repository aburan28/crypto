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
use num_traits::ToPrimitive;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

pub const SEARCH_REQUEST_SCHEMA: &str = "curve-transfer-search-request/v1";
pub const SEARCH_REQUEST_SCHEMA_V2: &str = "curve-transfer-search-request/v2";
pub const PROVIDER_ID: &str = "integrated_curve_transfer_sweep_v1";
pub const PROVIDER_VERSION: &str = "1";
pub const PROVIDER_ID_V2: &str = "integrated_curve_transfer_sweep_v2";
pub const PROVIDER_VERSION_V2: &str = "2";
pub const ATOMIC_PARAMETER_SCHEMA: &str = "curve-transfer-atomic-parameter/v1";
const HARD_MAX_PARAMETERS: u64 = 100_000;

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

/// One exact target and a finite collection of strict family-specific boxes.
/// `max_parameters` is an allocation/planning guard and is deliberately not
/// included in the resulting mathematical plan identity.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SearchRequestV2 {
    pub schema_version: String,
    pub provider_id: String,
    pub selector: super::TargetSelector,
    pub target: SearchTargetIdentity,
    pub parameter_boxes: Vec<ParameterBox>,
    pub max_parameters: u64,
    pub stop_policy: StopPolicy,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EvidenceProfileV2 {
    ConstructionOnly,
    ExactRegistryNamedSubgroups,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ParameterLimits {
    pub max_field_bits: u32,
    pub max_genus: u32,
    pub max_degree: u32,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "family", rename_all = "snake_case", deny_unknown_fields)]
pub enum ParameterBox {
    BinaryCubicPullbackV1 {
        limits: ParameterLimits,
        evidence_profile: EvidenceProfileV2,
    },
    PrimeQuadraticPullbackV1 {
        prime_shift_start: u32,
        prime_shift_end: u32,
        limits: ParameterLimits,
        evidence_profile: EvidenceProfileV2,
    },
    PrimeRationalQuadraticPullbackGenus3V1 {
        gamma_start: u32,
        gamma_end: u32,
        limits: ParameterLimits,
        evidence_profile: EvidenceProfileV2,
    },
    PrimePlaneQuarticPicardV1 {
        limits: ParameterLimits,
        evidence_profile: EvidenceProfileV2,
    },
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct AtomicParameter {
    schema_version: String,
    selector: super::TargetSelector,
    family: super::SweepFamily,
    coordinate: AtomicCoordinate,
    limits: ParameterLimits,
    evidence_profile: EvidenceProfileV2,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
enum AtomicCoordinate {
    Unit,
    PrimeSubfieldShift { value: u32 },
    Gamma { value: u32 },
}

#[derive(Deserialize)]
struct SearchRequestProbe {
    schema_version: String,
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
                    "integrated providers do not enforce stop-policy budget `{name}`"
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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ProviderGeneration {
    V1,
    V2,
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

/// Decode either strict request generation and build its bound plan.  The
/// schema probe selects a concrete `deny_unknown_fields` request type; it is
/// not itself a permissive request decoder.
pub fn plan_from_request_bytes(
    request_bytes: &[u8],
    registry_bytes: &[u8],
) -> Result<SearchPlan, ProviderError> {
    let probe: SearchRequestProbe = serde_json::from_slice(request_bytes)
        .map_err(|error| ProviderError::InvalidRequest(format!("search request JSON: {error}")))?;
    match probe.schema_version.as_str() {
        SEARCH_REQUEST_SCHEMA => serde_json::from_slice::<SearchRequest>(request_bytes)
            .map_err(|error| ProviderError::InvalidRequest(format!("request/v1 JSON: {error}")))
            .and_then(|request| plan_from_request(request, registry_bytes)),
        SEARCH_REQUEST_SCHEMA_V2 => serde_json::from_slice::<SearchRequestV2>(request_bytes)
            .map_err(|error| ProviderError::InvalidRequest(format!("request/v2 JSON: {error}")))
            .and_then(|request| plan_from_request_v2(request, registry_bytes)),
        schema => Err(ProviderError::InvalidRequest(format!(
            "unsupported schema `{schema}`"
        ))),
    }
}

/// Expand strict family boxes into one canonical parameter per constructor
/// coordinate.  Every resulting plan ordinal is therefore independently
/// checkpointable and invokes exactly one singleton legacy constructor.
pub fn plan_from_request_v2(
    request: SearchRequestV2,
    registry_bytes: &[u8],
) -> Result<SearchPlan, ProviderError> {
    if request.schema_version != SEARCH_REQUEST_SCHEMA_V2 {
        return Err(ProviderError::InvalidRequest(format!(
            "unsupported schema `{}`",
            request.schema_version
        )));
    }
    if request.provider_id != PROVIDER_ID_V2 {
        return Err(ProviderError::InvalidRequest(format!(
            "unsupported provider `{}`",
            request.provider_id
        )));
    }
    reject_unenforced_budgets(&request.stop_policy)?;
    if request.parameter_boxes.is_empty() {
        return Err(ProviderError::InvalidRequest(
            "parameter_boxes must not be empty".to_owned(),
        ));
    }
    if !(1..=HARD_MAX_PARAMETERS).contains(&request.max_parameters) {
        return Err(ProviderError::InvalidRequest(format!(
            "max_parameters must be in 1..={HARD_MAX_PARAMETERS}"
        )));
    }

    let derived_target = derive_target_identity(&request.selector, registry_bytes)?;
    if request.target != derived_target {
        return Err(ProviderError::InvalidRequest(
            "target identity differs from the exact selector and registry".to_owned(),
        ));
    }
    let parameters = expand_parameter_boxes(
        &request.selector,
        &request.parameter_boxes,
        request.max_parameters,
        registry_bytes,
    )?;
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
            provider_id: PROVIDER_ID_V2.to_owned(),
            provider_version: PROVIDER_VERSION_V2.to_owned(),
            semantic_source_sha256: source_sha256,
        },
        snapshots,
        parameters,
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
    let generation = provider_generation(plan)?;
    if plan.provider.semantic_source_sha256 != provider_source_sha256() {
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
            "integrated providers require exactly registry and provider_source snapshots"
                .to_owned(),
        ));
    }
    let contract = match generation {
        ProviderGeneration::V1 => validate_parameters(&plan.parameters)?,
        ProviderGeneration::V2 => validate_atomic_parameters(&plan.parameters, registry_bytes)?,
    };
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
            "partial integrated-provider shards must bind the configured attempt-count limit and observe that exact limit"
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
            "integrated providers require exhaustive=true; sampling is not implemented".to_owned(),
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

fn provider_generation(plan: &SearchPlan) -> Result<ProviderGeneration, ProviderError> {
    match (
        plan.provider.provider_id.as_str(),
        plan.provider.provider_version.as_str(),
    ) {
        (PROVIDER_ID, PROVIDER_VERSION) => Ok(ProviderGeneration::V1),
        (PROVIDER_ID_V2, PROVIDER_VERSION_V2) => Ok(ProviderGeneration::V2),
        _ => Err(ProviderError::RuntimeSnapshotMismatch("provider_source")),
    }
}

fn validate_parameter_limits(limits: &ParameterLimits) -> Result<(), ProviderError> {
    if !(1..=4096).contains(&limits.max_field_bits) {
        return Err(ProviderError::InvalidRequest(
            "max_field_bits must be in 1..=4096".to_owned(),
        ));
    }
    if limits.max_genus == 0 || limits.max_degree == 0 {
        return Err(ProviderError::InvalidRequest(
            "max_genus and max_degree must be positive".to_owned(),
        ));
    }
    Ok(())
}

fn inclusive_count(start: u32, end: u32, label: &str) -> Result<u64, ProviderError> {
    if start > end {
        return Err(ProviderError::InvalidRequest(format!(
            "{label}_start must not exceed {label}_end"
        )));
    }
    Ok(u64::from(end) - u64::from(start) + 1)
}

fn atomic_parameter_value(
    selector: &super::TargetSelector,
    family: super::SweepFamily,
    coordinate: AtomicCoordinate,
    limits: &ParameterLimits,
    evidence_profile: EvidenceProfileV2,
) -> Result<Value, ProviderError> {
    serde_json::to_value(AtomicParameter {
        schema_version: ATOMIC_PARAMETER_SCHEMA.to_owned(),
        selector: selector.clone(),
        family,
        coordinate,
        limits: limits.clone(),
        evidence_profile,
    })
    .map_err(|error| ProviderError::InvalidRequest(format!("serialize atomic parameter: {error}")))
}

fn canonical_prime_shift(model: &super::checker::Model, value: u32) -> u32 {
    if !super::family_compatible(&model.field, super::SweepFamily::PrimeQuadraticPullbackV1) {
        return value;
    }
    let characteristic = match &model.field {
        super::checker::Field::Prime(p) | super::checker::Field::Extension { p, .. } => p,
        super::checker::Field::Binary(_) => return value,
    };
    (num_bigint::BigUint::from(value) % characteristic)
        .to_u32()
        .expect("a residue of a u32 representative fits u32")
}

fn direct_prime_characteristic(model: &super::checker::Model) -> Option<&num_bigint::BigUint> {
    if model.normalization.is_some() {
        return None;
    }
    match &model.field {
        super::checker::Field::Prime(p) => Some(p),
        super::checker::Field::Binary(_) | super::checker::Field::Extension { .. } => None,
    }
}

fn resolved_model(
    selector: &super::TargetSelector,
    registry_bytes: &[u8],
) -> Result<super::checker::Model, ProviderError> {
    let registry = super::parse_registry(registry_bytes).map_err(ProviderError::InvalidRequest)?;
    let target =
        super::resolve_target(&registry, selector).map_err(ProviderError::InvalidRequest)?;
    super::checker::model(&target.model)
        .map_err(|error| ProviderError::InvalidRequest(super::model_error(error)))
}

fn expand_parameter_boxes(
    selector: &super::TargetSelector,
    boxes: &[ParameterBox],
    max_parameters: u64,
    registry_bytes: &[u8],
) -> Result<Vec<Value>, ProviderError> {
    let mut cardinality = 0u64;
    for parameter_box in boxes {
        let (limits, count) = match parameter_box {
            ParameterBox::BinaryCubicPullbackV1 { limits, .. }
            | ParameterBox::PrimePlaneQuarticPicardV1 { limits, .. } => (limits, 1),
            ParameterBox::PrimeQuadraticPullbackV1 {
                prime_shift_start,
                prime_shift_end,
                limits,
                ..
            } => (
                limits,
                inclusive_count(*prime_shift_start, *prime_shift_end, "prime_shift")?,
            ),
            ParameterBox::PrimeRationalQuadraticPullbackGenus3V1 {
                gamma_start,
                gamma_end,
                limits,
                ..
            } => (limits, inclusive_count(*gamma_start, *gamma_end, "gamma")?),
        };
        validate_parameter_limits(limits)?;
        cardinality = cardinality
            .checked_add(count)
            .ok_or(ProviderError::ArithmeticOverflow)?;
        if cardinality > max_parameters || cardinality > HARD_MAX_PARAMETERS {
            return Err(ProviderError::InvalidRequest(format!(
                "expanded parameter count exceeds the declared max_parameters={max_parameters} or provider ceiling={HARD_MAX_PARAMETERS}"
            )));
        }
    }

    let model = resolved_model(selector, registry_bytes)?;
    let capacity = usize::try_from(cardinality).map_err(|_| ProviderError::ArithmeticOverflow)?;
    let mut parameters = Vec::with_capacity(capacity);
    let mut identities = BTreeSet::new();
    let mut push = |family: super::SweepFamily,
                    coordinate: AtomicCoordinate,
                    limits: &ParameterLimits,
                    evidence_profile: EvidenceProfileV2|
     -> Result<(), ProviderError> {
        let value = atomic_parameter_value(selector, family, coordinate, limits, evidence_profile)?;
        let identity = canonical_identity_bytes(&value)
            .map_err(|error| ProviderError::InvalidRequest(error.to_string()))?;
        if !identities.insert(identity) {
            return Err(ProviderError::InvalidRequest(
                "parameter boxes overlap after field-semantic normalization".to_owned(),
            ));
        }
        parameters.push(value);
        Ok(())
    };

    for parameter_box in boxes {
        match parameter_box {
            ParameterBox::BinaryCubicPullbackV1 {
                limits,
                evidence_profile,
            } => push(
                super::SweepFamily::BinaryCubicPullbackV1,
                AtomicCoordinate::Unit,
                limits,
                *evidence_profile,
            )?,
            ParameterBox::PrimeQuadraticPullbackV1 {
                prime_shift_start,
                prime_shift_end,
                limits,
                evidence_profile,
            } => {
                for shift in *prime_shift_start..=*prime_shift_end {
                    push(
                        super::SweepFamily::PrimeQuadraticPullbackV1,
                        AtomicCoordinate::PrimeSubfieldShift {
                            value: canonical_prime_shift(&model, shift),
                        },
                        limits,
                        *evidence_profile,
                    )?;
                }
            }
            ParameterBox::PrimeRationalQuadraticPullbackGenus3V1 {
                gamma_start,
                gamma_end,
                limits,
                evidence_profile,
            } => {
                if let Some(characteristic) = direct_prime_characteristic(&model) {
                    if num_bigint::BigUint::from(*gamma_end) >= *characteristic {
                        return Err(ProviderError::InvalidRequest(format!(
                            "gamma_end must be smaller than prime characteristic {characteristic}; canonical field representatives are required"
                        )));
                    }
                }
                for gamma in *gamma_start..=*gamma_end {
                    push(
                        super::SweepFamily::PrimeRationalQuadraticPullbackGenus3V1,
                        AtomicCoordinate::Gamma { value: gamma },
                        limits,
                        *evidence_profile,
                    )?;
                }
            }
            ParameterBox::PrimePlaneQuarticPicardV1 {
                limits,
                evidence_profile,
            } => push(
                super::SweepFamily::PrimePlaneQuarticPicardV1,
                AtomicCoordinate::Unit,
                limits,
                *evidence_profile,
            )?,
        }
    }
    Ok(parameters)
}

fn atomic_parameter(parameter: &Value) -> Result<AtomicParameter, ProviderError> {
    let atom: AtomicParameter = serde_json::from_value(parameter.clone()).map_err(|error| {
        ProviderError::InvalidRequest(format!("atomic parameter JSON: {error}"))
    })?;
    if atom.schema_version != ATOMIC_PARAMETER_SCHEMA {
        return Err(ProviderError::InvalidRequest(format!(
            "unsupported atomic parameter schema `{}`",
            atom.schema_version
        )));
    }
    validate_parameter_limits(&atom.limits)?;
    let coordinate_matches = matches!(
        (atom.family, &atom.coordinate),
        (
            super::SweepFamily::BinaryCubicPullbackV1,
            AtomicCoordinate::Unit
        ) | (
            super::SweepFamily::PrimeQuadraticPullbackV1,
            AtomicCoordinate::PrimeSubfieldShift { .. }
        ) | (
            super::SweepFamily::PrimeRationalQuadraticPullbackGenus3V1,
            AtomicCoordinate::Gamma { .. }
        ) | (
            super::SweepFamily::PrimePlaneQuarticPicardV1,
            AtomicCoordinate::Unit
        )
    );
    if !coordinate_matches {
        return Err(ProviderError::InvalidRequest(
            "atomic coordinate kind does not match its family".to_owned(),
        ));
    }
    Ok(atom)
}

fn validate_atomic_parameters(
    parameters: &[Value],
    registry_bytes: &[u8],
) -> Result<ParameterContract, ProviderError> {
    if parameters.is_empty() {
        return Err(ProviderError::InvalidRequest(
            "parameter set must not be empty".to_owned(),
        ));
    }
    if parameters.len() as u64 > HARD_MAX_PARAMETERS {
        return Err(ProviderError::InvalidRequest(format!(
            "atomic parameter count exceeds provider ceiling={HARD_MAX_PARAMETERS}"
        )));
    }
    let atoms = parameters
        .iter()
        .map(atomic_parameter)
        .collect::<Result<Vec<_>, _>>()?;
    let selector = atoms[0].selector.clone();
    let selector_value = serde_json::to_value(&selector)
        .map_err(|error| ProviderError::InvalidRequest(error.to_string()))?;
    for atom in &atoms[1..] {
        let next = serde_json::to_value(&atom.selector)
            .map_err(|error| ProviderError::InvalidRequest(error.to_string()))?;
        if next != selector_value {
            return Err(ProviderError::InvalidRequest(
                "all atomic parameters must use one identical selector".to_owned(),
            ));
        }
    }

    let model = resolved_model(&selector, registry_bytes)?;
    for atom in &atoms {
        match atom.coordinate {
            AtomicCoordinate::PrimeSubfieldShift { value } => {
                if canonical_prime_shift(&model, value) != value {
                    return Err(ProviderError::InvalidRequest(
                        "prime shift is not canonical modulo the target characteristic".to_owned(),
                    ));
                }
            }
            AtomicCoordinate::Gamma { value } => {
                if direct_prime_characteristic(&model).is_some_and(|characteristic| {
                    num_bigint::BigUint::from(value) >= *characteristic
                }) {
                    return Err(ProviderError::InvalidRequest(
                        "gamma is not a canonical target-field representative".to_owned(),
                    ));
                }
            }
            AtomicCoordinate::Unit => {}
        }
    }
    Ok(ParameterContract {
        selector,
        selector_value,
        family: atoms[0].family,
    })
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
    match provider_generation(plan)? {
        ProviderGeneration::V1 => {
            evaluate_legacy_parameter(plan, ordinal, parameter, registry_bytes)
        }
        ProviderGeneration::V2 => {
            evaluate_atomic_parameter(plan, ordinal, parameter, registry_bytes)
        }
    }
}

fn evaluate_legacy_parameter(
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

fn singleton_legacy_request(atom: &AtomicParameter) -> Result<Value, ProviderError> {
    let (prime_shift, gamma) = match atom.coordinate {
        AtomicCoordinate::Unit => (0, None),
        AtomicCoordinate::PrimeSubfieldShift { value } => (value, None),
        AtomicCoordinate::Gamma { value } => (0, Some(value)),
    };
    let bounds = super::SweepBoundsV2 {
        prime_shift_start: prime_shift,
        prime_shift_end: prime_shift,
        gamma_start: gamma,
        gamma_end: gamma,
        max_attempts: 1,
        max_field_bits: atom.limits.max_field_bits,
        max_genus: atom.limits.max_genus,
        max_degree: atom.limits.max_degree,
    };
    match atom.evidence_profile {
        EvidenceProfileV2::ConstructionOnly => serde_json::to_value(super::SweepRequestV2 {
            schema: super::REQUEST_SCHEMA_V2.to_owned(),
            selector: atom.selector.clone(),
            families: vec![atom.family],
            bounds,
        }),
        EvidenceProfileV2::ExactRegistryNamedSubgroups => {
            serde_json::to_value(super::SweepRequestV3 {
                schema: super::REQUEST_SCHEMA_V3.to_owned(),
                selector: atom.selector.clone(),
                families: vec![atom.family],
                bounds,
                evidence: super::SweepEvidence {
                    certificate_replay: super::CertificateReplayMode::ExactRegistryNamedSubgroups,
                },
            })
        }
    }
    .map_err(|error| ProviderError::InvalidRequest(format!("serialize singleton request: {error}")))
}

fn evaluate_atomic_parameter(
    plan: &SearchPlan,
    ordinal: u64,
    parameter: &Value,
    registry_bytes: &[u8],
) -> Result<AttemptRecord, ProviderError> {
    let atom = atomic_parameter(parameter)?;
    let request = singleton_legacy_request(&atom)?;
    let result = match super::sweep_request_value(request, registry_bytes) {
        Ok(result) => result,
        Err(reason) => {
            let reason_code = format!(
                "provider_runtime_error_{}",
                super::checker::digest(reason.as_bytes())
            );
            return implementation_error(plan, ordinal, &reason_code);
        }
    };
    atomic_result_attempt(plan, ordinal, atom.family, result)
}

fn result_count(result: &Value, pointer: &str) -> Option<u64> {
    result.pointer(pointer).and_then(Value::as_u64)
}

fn atomic_result_attempt(
    plan: &SearchPlan,
    ordinal: u64,
    family: super::SweepFamily,
    result: Value,
) -> Result<AttemptRecord, ProviderError> {
    if result.get("record_state").and_then(Value::as_str) != Some("bounded_search_result") {
        return implementation_error(plan, ordinal, "provider_output_contract_error");
    }
    let Some(attempts) = result.get("attempts").and_then(Value::as_array) else {
        return implementation_error(plan, ordinal, "provider_output_contract_error");
    };
    if attempts.len() != 1 {
        return implementation_error(plan, ordinal, "provider_atomicity_error");
    }
    let Some(candidates) = result.get("candidates").and_then(Value::as_array) else {
        return implementation_error(plan, ordinal, "provider_output_contract_error");
    };
    let Some(constructor_attempts) = result_count(&result, "/summary/parameter_points_attempted")
    else {
        return implementation_error(plan, ordinal, "provider_output_contract_error");
    };
    let Some(verified_candidates) = result_count(&result, "/summary/verified_candidates") else {
        return implementation_error(plan, ordinal, "provider_output_contract_error");
    };
    let Some(rejected) = result_count(&result, "/summary/rejected_invalid_candidates") else {
        return implementation_error(plan, ordinal, "provider_output_contract_error");
    };
    let Some(incompatible) = result_count(&result, "/summary/incompatible_families") else {
        return implementation_error(plan, ordinal, "provider_output_contract_error");
    };
    if constructor_attempts > 1
        || verified_candidates > 1
        || rejected > 1
        || incompatible > 1
        || verified_candidates != candidates.len() as u64
        || (verified_candidates > 0 && (rejected > 0 || incompatible > 0))
        || (rejected > 0 && incompatible > 0)
    {
        return implementation_error(plan, ordinal, "provider_atomicity_error");
    }

    let mut candidate_uids = Vec::with_capacity(candidates.len() * 2);
    let mut seen_candidate_uids = BTreeSet::new();
    let mut companion_maps = 0u64;
    let mut companion_maps_unsupported = 0u64;
    for candidate in candidates {
        if candidate.get("family").and_then(Value::as_str) != Some(family_name(family)) {
            return implementation_error(plan, ordinal, "provider_family_mismatch");
        }
        let Some(primary_uid) = candidate.pointer("/map/map_uid").and_then(Value::as_str) else {
            return implementation_error(plan, ordinal, "provider_output_contract_error");
        };
        if !seen_candidate_uids.insert(primary_uid.to_owned()) {
            return implementation_error(plan, ordinal, "provider_duplicate_candidate_uid");
        }
        candidate_uids.push(primary_uid.to_owned());

        if family == super::SweepFamily::PrimeQuadraticPullbackV1 {
            let Some(companion) = candidate.get("companion_quotient") else {
                return implementation_error(plan, ordinal, "provider_output_contract_error");
            };
            let Some(status) = companion
                .pointer("/statuses/explicit_construction")
                .and_then(Value::as_str)
            else {
                return implementation_error(plan, ordinal, "provider_output_contract_error");
            };
            if status == "verified" {
                let Some(companion_uid) = companion.pointer("/map/map_uid").and_then(Value::as_str)
                else {
                    return implementation_error(plan, ordinal, "provider_output_contract_error");
                };
                if !seen_candidate_uids.insert(companion_uid.to_owned()) {
                    return implementation_error(plan, ordinal, "provider_duplicate_candidate_uid");
                }
                candidate_uids.push(companion_uid.to_owned());
                companion_maps += 1;
            } else {
                companion_maps_unsupported += 1;
            }
        } else if candidate
            .get("companion_quotient")
            .is_some_and(|companion| !companion.is_null())
        {
            return implementation_error(plan, ordinal, "provider_output_contract_error");
        }
    }

    for (pointer, expected) in [
        (
            "/summary/companion_quotients/primary_candidates_with_outcome",
            if family == super::SweepFamily::PrimeQuadraticPullbackV1 {
                verified_candidates
            } else {
                0
            },
        ),
        (
            "/summary/companion_quotients/exact_constructions",
            companion_maps,
        ),
        (
            "/summary/companion_quotients/structured_unsupported",
            companion_maps_unsupported,
        ),
        (
            "/summary/companion_quotients/nested_map_count",
            companion_maps,
        ),
    ] {
        if result_count(&result, pointer) != Some(expected) {
            return implementation_error(plan, ordinal, "provider_summary_mismatch");
        }
    }

    let counts = BTreeMap::from([
        ("atomic_parameters_evaluated".to_owned(), 1),
        (
            "constructor_parameter_points_attempted".to_owned(),
            constructor_attempts,
        ),
        ("primary_maps".to_owned(), verified_candidates),
        ("companion_maps".to_owned(), companion_maps),
        (
            "companion_maps_unsupported".to_owned(),
            companion_maps_unsupported,
        ),
        ("rejected_invalid_candidates".to_owned(), rejected),
        ("incompatible_families".to_owned(), incompatible),
    ]);
    let (scientific_disposition, reason_code) = if verified_candidates > 0 {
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
    } else if rejected > 0 {
        (
            ScientificDisposition::InvalidParameter,
            "rejected_invalid_candidates",
        )
    } else if incompatible > 0 {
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

    fn prime_model(p: u32) -> Value {
        json!({
            "v": "1",
            "form": "y^2=x^3+a*x+b",
            "p": p.to_string(),
            "field": format!("fp-{p}"),
            "a": "0",
            "b": "1"
        })
    }

    fn limits(max_degree: u32) -> ParameterLimits {
        ParameterLimits {
            max_field_bits: 64,
            max_genus: 3,
            max_degree,
        }
    }

    fn request_v2(
        selector: super::super::TargetSelector,
        parameter_boxes: Vec<ParameterBox>,
        max_parameters: u64,
        stop_policy: StopPolicy,
    ) -> SearchRequestV2 {
        let registry = registry();
        SearchRequestV2 {
            schema_version: SEARCH_REQUEST_SCHEMA_V2.to_owned(),
            provider_id: PROVIDER_ID_V2.to_owned(),
            target: derive_target_identity(&selector, &registry).unwrap(),
            selector,
            parameter_boxes,
            max_parameters,
            stop_policy,
        }
    }

    fn prime_selector(p: u32) -> super::super::TargetSelector {
        super::super::TargetSelector::Model {
            value: prime_model(p),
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
    fn provider_v2_normalizes_shifts_and_rejects_semantic_overlap() {
        let registry = registry();
        let request = request_v2(
            prime_selector(5),
            vec![ParameterBox::PrimeQuadraticPullbackV1 {
                prime_shift_start: 5,
                prime_shift_end: 6,
                limits: limits(2),
                evidence_profile: EvidenceProfileV2::ConstructionOnly,
            }],
            2,
            StopPolicy::default(),
        );
        let encoded = serde_json::to_vec(&request).unwrap();
        let plan = plan_from_request_bytes(&encoded, &registry).unwrap();
        assert_eq!(plan.provider.provider_id, PROVIDER_ID_V2);
        assert_eq!(plan.cardinality(), 2);
        let shifts = plan
            .parameters
            .iter()
            .map(|parameter| parameter["coordinate"]["value"].as_u64().unwrap())
            .collect::<BTreeSet<_>>();
        assert_eq!(shifts, BTreeSet::from([0, 1]));
        validate_runtime_plan(&plan, &registry).unwrap();

        let overlapping = request_v2(
            prime_selector(5),
            vec![
                ParameterBox::PrimeQuadraticPullbackV1 {
                    prime_shift_start: 0,
                    prime_shift_end: 0,
                    limits: limits(2),
                    evidence_profile: EvidenceProfileV2::ConstructionOnly,
                },
                ParameterBox::PrimeQuadraticPullbackV1 {
                    prime_shift_start: 5,
                    prime_shift_end: 5,
                    limits: limits(2),
                    evidence_profile: EvidenceProfileV2::ConstructionOnly,
                },
            ],
            2,
            StopPolicy::default(),
        );
        assert!(matches!(
            plan_from_request_v2(overlapping, &registry),
            Err(ProviderError::InvalidRequest(reason)) if reason.contains("overlap")
        ));
    }

    #[test]
    fn provider_v2_enforces_box_bounds_without_truncation() {
        let registry = registry();
        let too_many = request_v2(
            prime_selector(5),
            vec![ParameterBox::PrimeQuadraticPullbackV1 {
                prime_shift_start: 0,
                prime_shift_end: 1,
                limits: limits(2),
                evidence_profile: EvidenceProfileV2::ConstructionOnly,
            }],
            1,
            StopPolicy::default(),
        );
        assert!(matches!(
            plan_from_request_v2(too_many, &registry),
            Err(ProviderError::InvalidRequest(reason)) if reason.contains("exceeds")
        ));

        let reversed = request_v2(
            prime_selector(5),
            vec![ParameterBox::PrimeRationalQuadraticPullbackGenus3V1 {
                gamma_start: 2,
                gamma_end: 1,
                limits: limits(2),
                evidence_profile: EvidenceProfileV2::ConstructionOnly,
            }],
            2,
            StopPolicy::default(),
        );
        assert!(matches!(
            plan_from_request_v2(reversed, &registry),
            Err(ProviderError::InvalidRequest(reason)) if reason.contains("gamma_start")
        ));

        let noncanonical_gamma = request_v2(
            prime_selector(5),
            vec![ParameterBox::PrimeRationalQuadraticPullbackGenus3V1 {
                gamma_start: 5,
                gamma_end: 5,
                limits: limits(2),
                evidence_profile: EvidenceProfileV2::ConstructionOnly,
            }],
            1,
            StopPolicy::default(),
        );
        assert!(matches!(
            plan_from_request_v2(noncanonical_gamma, &registry),
            Err(ProviderError::InvalidRequest(reason)) if reason.contains("gamma_end")
        ));
    }

    #[test]
    fn provider_v2_retains_incompatible_coordinates_as_atomic_attempts() {
        let registry = registry();
        let selector = super::super::TargetSelector::Model {
            value: binary_model(),
        };
        let request = request_v2(
            selector,
            vec![ParameterBox::PrimeRationalQuadraticPullbackGenus3V1 {
                gamma_start: 9,
                gamma_end: 9,
                limits: limits(2),
                evidence_profile: EvidenceProfileV2::ConstructionOnly,
            }],
            1,
            StopPolicy::default(),
        );
        let plan = plan_from_request_v2(request, &registry).unwrap();
        assert_eq!(plan.parameters[0]["coordinate"]["value"], 9);
        let shard = run_shard(&plan, &registry, 0, 1, None).unwrap();
        assert!(matches!(
            shard.attempts[0].disposition,
            AttemptDisposition::Scientific {
                scientific_disposition: ScientificDisposition::UnsupportedInput,
                ..
            }
        ));
        assert_eq!(
            shard.attempts[0].operation_counts["atomic_parameters_evaluated"],
            1
        );
        assert_eq!(
            shard.attempts[0].operation_counts["incompatible_families"],
            1
        );
    }

    #[test]
    fn provider_v2_incompatibility_precedes_too_small_shape_limits() {
        let registry = registry();
        let selector = super::super::TargetSelector::Model {
            value: binary_model(),
        };
        let small_limits = ParameterLimits {
            max_field_bits: 64,
            max_genus: 1,
            max_degree: 1,
        };
        let request = request_v2(
            selector,
            vec![
                ParameterBox::PrimeRationalQuadraticPullbackGenus3V1 {
                    gamma_start: 9,
                    gamma_end: 9,
                    limits: small_limits.clone(),
                    evidence_profile: EvidenceProfileV2::ConstructionOnly,
                },
                ParameterBox::PrimePlaneQuarticPicardV1 {
                    limits: small_limits,
                    evidence_profile: EvidenceProfileV2::ConstructionOnly,
                },
            ],
            2,
            StopPolicy::default(),
        );
        let plan = plan_from_request_v2(request, &registry).unwrap();
        let shard = run_shard(&plan, &registry, 0, 1, None).unwrap();
        assert_eq!(shard.attempts.len(), 2);
        for attempt in &shard.attempts {
            assert!(matches!(
                attempt.disposition,
                AttemptDisposition::Scientific {
                    scientific_disposition: ScientificDisposition::UnsupportedInput,
                    ..
                }
            ));
            assert_eq!(attempt.operation_counts["incompatible_families"], 1);
        }
    }

    #[test]
    fn provider_v2_binary_success_accepts_null_companion_field() {
        let registry = registry();
        let selector = super::super::TargetSelector::Model {
            value: binary_model(),
        };
        let request = request_v2(
            selector,
            vec![ParameterBox::BinaryCubicPullbackV1 {
                limits: limits(3),
                evidence_profile: EvidenceProfileV2::ConstructionOnly,
            }],
            1,
            StopPolicy::default(),
        );
        let plan = plan_from_request_v2(request, &registry).unwrap();
        let shard = run_shard(&plan, &registry, 0, 1, None).unwrap();
        let attempt = &shard.attempts[0];
        assert!(matches!(
            attempt.disposition,
            AttemptDisposition::Scientific {
                scientific_disposition: ScientificDisposition::VerifiedConstruction,
                ..
            }
        ));
        assert_eq!(attempt.candidate_uids.len(), 1);
        assert_eq!(attempt.operation_counts.len(), 7);
        assert_eq!(attempt.operation_counts["primary_maps"], 1);
        assert_eq!(attempt.operation_counts["companion_maps"], 0);
    }

    #[test]
    fn provider_v2_normalized_prime_genus3_retains_noncanonical_gamma() {
        let registry = registry();
        let selector = super::super::TargetSelector::Model {
            value: json!({
                "v": "1",
                "form": "B*y^2=x^3+A*x^2+x",
                "p": "11",
                "field": "fp-11",
                "A": "3",
                "B": "2"
            }),
        };
        let request = request_v2(
            selector,
            vec![ParameterBox::PrimeRationalQuadraticPullbackGenus3V1 {
                gamma_start: 11,
                gamma_end: 11,
                limits: ParameterLimits {
                    max_field_bits: 64,
                    max_genus: 1,
                    max_degree: 1,
                },
                evidence_profile: EvidenceProfileV2::ConstructionOnly,
            }],
            1,
            StopPolicy::default(),
        );
        let plan = plan_from_request_v2(request, &registry).unwrap();
        assert_eq!(plan.parameters[0]["coordinate"]["value"], 11);
        let shard = run_shard(&plan, &registry, 0, 1, None).unwrap();
        assert!(matches!(
            shard.attempts[0].disposition,
            AttemptDisposition::Scientific {
                scientific_disposition: ScientificDisposition::UnsupportedInput,
                ..
            }
        ));
        assert_eq!(
            shard.attempts[0].operation_counts["incompatible_families"],
            1
        );
    }

    #[test]
    fn provider_v2_records_primary_and_supported_companion_map_uids() {
        let registry = registry();
        let request = request_v2(
            prime_selector(5),
            vec![ParameterBox::PrimeQuadraticPullbackV1 {
                prime_shift_start: 0,
                prime_shift_end: 0,
                limits: limits(2),
                evidence_profile: EvidenceProfileV2::ConstructionOnly,
            }],
            1,
            StopPolicy::default(),
        );
        let plan = plan_from_request_v2(request, &registry).unwrap();
        let shard = run_shard(&plan, &registry, 0, 1, None).unwrap();
        let attempt = &shard.attempts[0];
        assert!(matches!(
            attempt.disposition,
            AttemptDisposition::Scientific {
                scientific_disposition: ScientificDisposition::VerifiedConstruction,
                ..
            }
        ));
        assert_eq!(attempt.candidate_uids.len(), 2);
        assert_eq!(attempt.operation_counts["primary_maps"], 1);
        assert_eq!(attempt.operation_counts["companion_maps"], 1);
        assert_eq!(attempt.operation_counts["companion_maps_unsupported"], 0);
    }

    #[test]
    fn provider_v2_runtime_rejects_a_forged_noncanonical_atom() {
        let registry = registry();
        let request = request_v2(
            prime_selector(5),
            vec![ParameterBox::PrimeQuadraticPullbackV1 {
                prime_shift_start: 0,
                prime_shift_end: 0,
                limits: limits(2),
                evidence_profile: EvidenceProfileV2::ConstructionOnly,
            }],
            1,
            StopPolicy::default(),
        );
        let plan = plan_from_request_v2(request, &registry).unwrap();
        let mut forged_parameter = plan.parameters[0].clone();
        forged_parameter["coordinate"]["value"] = json!(5);
        let forged = SearchPlan::new(
            plan.target.clone(),
            plan.provider.clone(),
            plan.snapshot_sha256.clone(),
            vec![forged_parameter],
            plan.stop_policy.clone(),
        )
        .unwrap();
        assert!(matches!(
            validate_runtime_plan(&forged, &registry),
            Err(ProviderError::InvalidRequest(reason)) if reason.contains("not canonical")
        ));
    }

    #[test]
    fn provider_v2_nine_atoms_are_shard_invariant_and_resume_each_ordinal() {
        let registry = registry();
        let boxes = vec![
            ParameterBox::PrimeQuadraticPullbackV1 {
                prime_shift_start: 0,
                prime_shift_end: 2,
                limits: limits(2),
                evidence_profile: EvidenceProfileV2::ConstructionOnly,
            },
            ParameterBox::PrimeRationalQuadraticPullbackGenus3V1 {
                gamma_start: 0,
                gamma_end: 4,
                limits: limits(2),
                evidence_profile: EvidenceProfileV2::ConstructionOnly,
            },
            ParameterBox::PrimePlaneQuarticPicardV1 {
                limits: limits(2),
                evidence_profile: EvidenceProfileV2::ConstructionOnly,
            },
        ];
        let plan = plan_from_request_v2(
            request_v2(prime_selector(5), boxes.clone(), 9, StopPolicy::default()),
            &registry,
        )
        .unwrap();
        assert_eq!(plan.cardinality(), 9);
        let monolithic = run_shard(&plan, &registry, 0, 1, None).unwrap();
        let shard_zero = run_shard(&plan, &registry, 0, 2, None).unwrap();
        let shard_one = run_shard(&plan, &registry, 1, 2, None).unwrap();
        assert_eq!(shard_zero.assigned.len(), 4);
        assert_eq!(shard_one.assigned.len(), 5);
        assert_eq!(
            SweepResult::merge(&plan, &[monolithic]).unwrap(),
            SweepResult::merge(&plan, &[shard_zero, shard_one]).unwrap()
        );

        let resumable = plan_from_request_v2(
            request_v2(
                prime_selector(5),
                boxes,
                9,
                StopPolicy {
                    max_attempts: Some(1),
                    ..StopPolicy::default()
                },
            ),
            &registry,
        )
        .unwrap();
        let mut resumed = run_shard(&resumable, &registry, 0, 1, None).unwrap();
        for expected_len in 2..=9 {
            assert!(matches!(resumed.stop, ShardStop::BudgetExhausted { .. }));
            resumed = run_shard(&resumable, &registry, 0, 1, Some(&resumed)).unwrap();
            assert_eq!(resumed.attempts.len(), expected_len);
        }
        assert!(matches!(resumed.stop, ShardStop::Complete));
        for (ordinal, attempt) in resumed.attempts.iter().enumerate() {
            assert_eq!(attempt.ordinal, ordinal as u64);
            assert_eq!(attempt.operation_counts["atomic_parameters_evaluated"], 1);
        }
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

    #[test]
    fn committed_live_registry_atomic_frontier_fixtures_replay() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let fixture_root = root.join("research/curve_transfer_infrastructure_20261118");
        let registry = fs::read(root.join("docs/curves/registry.json")).expect("registry");
        let selector = super::super::TargetSelector::Ec1 {
            value: "EC1P3Cfphe20cb33f3186".to_owned(),
        };
        let limits = ParameterLimits {
            max_field_bits: 3,
            max_genus: 3,
            max_degree: 2,
        };
        let request = SearchRequestV2 {
            schema_version: SEARCH_REQUEST_SCHEMA_V2.to_owned(),
            provider_id: PROVIDER_ID_V2.to_owned(),
            target: derive_target_identity(&selector, &registry).expect("target"),
            selector,
            parameter_boxes: vec![
                ParameterBox::PrimeQuadraticPullbackV1 {
                    prime_shift_start: 0,
                    prime_shift_end: 2,
                    limits: limits.clone(),
                    evidence_profile: EvidenceProfileV2::ExactRegistryNamedSubgroups,
                },
                ParameterBox::PrimeRationalQuadraticPullbackGenus3V1 {
                    gamma_start: 0,
                    gamma_end: 4,
                    limits: limits.clone(),
                    evidence_profile: EvidenceProfileV2::ConstructionOnly,
                },
                ParameterBox::PrimePlaneQuarticPicardV1 {
                    limits,
                    evidence_profile: EvidenceProfileV2::ExactRegistryNamedSubgroups,
                },
            ],
            max_parameters: 9,
            stop_policy: StopPolicy::default(),
        };
        let plan = plan_from_request_v2(request.clone(), &registry).expect("atomic plan");
        assert_eq!(plan.cardinality(), 9);

        let monolithic = run_shard(&plan, &registry, 0, 1, None).expect("monolithic shard");
        let shard_zero = run_shard(&plan, &registry, 0, 2, None).expect("shard zero");
        let shard_one = run_shard(&plan, &registry, 1, 2, None).expect("shard one");
        assert_eq!(shard_zero.assigned.start, 0);
        assert_eq!(shard_zero.assigned.end, 4);
        assert_eq!(shard_zero.attempts.len(), 4);
        assert_eq!(shard_one.assigned.start, 4);
        assert_eq!(shard_one.assigned.end, 9);
        assert_eq!(shard_one.attempts.len(), 5);

        let mut exact_profile_atoms = 0usize;
        for (ordinal, parameter) in plan.parameters.iter().enumerate() {
            let atom = atomic_parameter(parameter).expect("atomic parameter");
            if atom.evidence_profile == EvidenceProfileV2::ExactRegistryNamedSubgroups {
                exact_profile_atoms += 1;
                let singleton = singleton_legacy_request(&atom).expect("singleton request/v3");
                assert_eq!(singleton["schema"], super::super::REQUEST_SCHEMA_V3);
                assert_eq!(
                    singleton["evidence"]["certificate_replay"],
                    "exact_registry_named_subgroups"
                );
                assert!(matches!(
                    &monolithic.attempts[ordinal].disposition,
                    AttemptDisposition::Scientific { .. }
                ));
            }
        }
        assert_eq!(exact_profile_atoms, 4);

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

        let request_path = fixture_root.join("atomic-search-plan-request.json");
        let plan_path = fixture_root.join("atomic-search-plan.json");
        let shard_zero_path = fixture_root.join("atomic-search-shard-0-of-2.json");
        let shard_one_path = fixture_root.join("atomic-search-shard-1-of-2.json");
        let attempts_zero_path = fixture_root.join("atomic-search-shard-0-of-2.attempts.jsonl");
        let attempts_one_path = fixture_root.join("atomic-search-shard-1-of-2.attempts.jsonl");
        let monolithic_path = fixture_root.join("atomic-search-monolithic-result.json");
        let merged_path = fixture_root.join("atomic-search-merged-result.json");
        let partial_path = fixture_root.join("atomic-search-partial-frontier.json");
        let complete_path = fixture_root.join("atomic-search-complete-frontier.json");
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

        let saved_request: SearchRequestV2 =
            serde_json::from_slice(&fs::read(&request_path).expect("read atomic request"))
                .expect("decode atomic request");
        assert_eq!(
            serde_json::to_value(&saved_request).expect("saved request value"),
            serde_json::to_value(&request).expect("request value")
        );
        assert_eq!(
            plan_from_request_v2(saved_request, &registry).expect("replay atomic request"),
            plan
        );
        let saved_plan = super::super::typed_frontier_cli::decode_plan(
            &fs::read(&plan_path).expect("read atomic plan"),
        )
        .expect("decode atomic plan");
        assert_eq!(saved_plan, plan);
        validate_runtime_plan(&saved_plan, &registry).expect("replay atomic plan");
        let saved_zero = super::super::typed_frontier_cli::decode_shard(
            &fs::read(&shard_zero_path).expect("read atomic shard zero"),
            &plan,
        )
        .expect("decode atomic shard zero");
        let saved_one = super::super::typed_frontier_cli::decode_shard(
            &fs::read(&shard_one_path).expect("read atomic shard one"),
            &plan,
        )
        .expect("decode atomic shard one");
        assert_eq!(saved_zero, shard_zero);
        assert_eq!(saved_one, shard_one);
        verify_shard_attempts(&plan, &registry, &saved_zero).expect("replay atomic shard zero");
        verify_shard_attempts(&plan, &registry, &saved_one).expect("replay atomic shard one");
        assert_eq!(
            super::super::typed_frontier_cli::decode_attempts_jsonl(
                &fs::read(&attempts_zero_path).expect("read atomic attempts zero"),
                &plan,
            )
            .expect("decode atomic attempts zero"),
            shard_zero.attempts
        );
        assert_eq!(
            super::super::typed_frontier_cli::decode_attempts_jsonl(
                &fs::read(&attempts_one_path).expect("read atomic attempts one"),
                &plan,
            )
            .expect("decode atomic attempts one"),
            shard_one.attempts
        );
        assert_eq!(
            super::super::typed_frontier_cli::verify_frontier(
                &fs::read(&partial_path).expect("read atomic partial frontier"),
                &plan,
                std::slice::from_ref(&shard_zero),
            )
            .expect("verify atomic partial frontier"),
            partial_frontier
        );
        assert_eq!(
            super::super::typed_frontier_cli::verify_frontier(
                &fs::read(&complete_path).expect("read atomic complete frontier"),
                &plan,
                &[shard_zero.clone(), shard_one.clone()],
            )
            .expect("verify atomic complete frontier"),
            complete_frontier
        );
        assert_eq!(
            super::super::typed_frontier_cli::verify_result(
                &fs::read(&monolithic_path).expect("read atomic monolithic result"),
                &plan,
                std::slice::from_ref(&monolithic),
            )
            .expect("verify atomic monolithic result"),
            monolithic_result
        );
        assert_eq!(
            super::super::typed_frontier_cli::verify_result(
                &fs::read(&merged_path).expect("read atomic merged result"),
                &plan,
                &[shard_zero, shard_one],
            )
            .expect("verify atomic merged result"),
            merged_result
        );
    }
}
